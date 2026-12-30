"""
Reads of ExpansionHunter at one repeat, lined up along each allele.

ExpansionHunter (3.0 or newer) writes <prefix>_realigned.bam: the reads near each locus, aligned to a graph of the
locus. The tag XG holds the alignment, e.g. ``HTT,979,0[21M]1[3M]1[3M]2[1X17M]``: the locus, the first base in the first
node, and one piece for every node the read passes. Node 0 is the sequence before the repeat, a repeat is passed once
for each copy, and the last node is the sequence behind it. A locus with two repeats has more nodes.
"""

import os
import re
import threading
from collections import Counter
from typing import Any, Dict, Iterator, List, Optional, Sequence, Tuple

import pysam

try:
    from .callers import IUPAC, MAX_UNINDEXED_BAM
except ImportError:  # running as a plain script (python main.py)
    from callers import IUPAC, MAX_UNINDEXED_BAM

LOW_QUALITY = 20
MAX_READS = 300                # drawn for one group
_lock = threading.Lock()
_index: Dict[Tuple[str, int, int], Dict[str, Dict[str, Any]]] = {}


def realigned_bam(vcf_path: str) -> Optional[str]:
    """<prefix>_realigned.bam next to <prefix>.vcf, also after sorting."""
    stem = re.sub(r"\.(vcf\.b?gz|vcf|bcf)$", "", str(vcf_path))
    for s in dict.fromkeys((stem, re.sub(r"[._-]sort(ed)?$", "", stem))):
        for end in ("_realigned.sorted.bam", "_realigned_sorted.bam", "_realigned.bam"):
            if os.path.isfile(s + end):
                return s + end
    return None


def _touches_repeat(tag: str) -> bool:
    return tag.count("[") > 1                           # one node only: beside the repeat


def _loci(path: str, bam) -> Dict[str, Dict[str, Any]]:
    """Where the reads of each locus are in a file without an index."""
    st = os.stat(path)
    key = (path, st.st_mtime_ns, st.st_size)
    if st.st_size > MAX_UNINDEXED_BAM:
        name = os.path.basename(path)
        raise ValueError(f"{name} is large and has no index. Run 'samtools sort -o {name[:-4]}.sorted.bam {name}' and "
                         f"'samtools index {name[:-4]}.sorted.bam', and keep the result next to the VCF.")
    with _lock:
        if key not in _index:
            loci: Dict[str, Dict[str, Any]] = {}
            at = bam.tell()
            for r in bam:
                tag = r.get_tag("XG") if r.has_tag("XG") else ""
                if _touches_repeat(tag):
                    x = loci.setdefault(tag.rsplit(",", 2)[0], {"chrom": r.reference_name, "from": r.reference_start,
                                                                "to": r.reference_start, "at": []})
                    x["from"], x["to"] = min(x["from"], r.reference_start), max(x["to"], r.reference_start)
                    x["at"].append(at)
                at = bam.tell()
            if len(_index) > 4:
                _index.pop(next(iter(_index)))
            _index[key] = loci
        return _index[key]


def _reads(path: str, rec) -> Iterator[Tuple[str, Any]]:
    """(locus, read) for the reads that can belong to a record. The second repeat of a locus has its own name in the
    VCF (HTT_CCG), but its reads are listed under the locus (HTT)."""
    with pysam.AlignmentFile(path, "rb", check_sq=False) as bam:
        if bam.has_index():
            for r in bam.fetch(rec.chrom, max(0, rec.pos - 1000), rec.stop + 1000):
                if r.has_tag("XG") and _touches_repeat(r.get_tag("XG")):
                    yield r.get_tag("XG").rsplit(",", 2)[0], r
            return
        loci = _loci(path, bam)
        names = [rec.name] if rec.name in loci else [
            k for k, x in loci.items() if x["chrom"] == rec.chrom and x["from"] - 1000 <= rec.pos <= x["to"] + 1000]
        for name in names:
            for at in loci[name]["at"]:
                bam.seek(at)
                yield name, next(bam)


Piece = Tuple[int, int, List[Tuple[str, str, bool]]]     # node, first base in it, (operation, bases of the read, low quality)


def _parse(r) -> List[Piece]:
    _, first, path = r.get_tag("XG").rsplit(",", 2)
    seq = (r.query_sequence or "").upper()
    quality = r.query_qualities
    out: List[Piece] = []
    at, offset = 0, int(first)
    for node, ops in re.findall(r"(\d+)\[([^\]]*)\]", path):
        steps: List[Tuple[str, str, bool]] = []
        for n, op in re.findall(r"(\d+)([A-Z=])", ops):
            for _ in range(int(n)):
                if op == "D":
                    steps.append(("D", "-", False))
                    continue
                if at >= len(seq):
                    raise ValueError("the alignment is longer than the read")
                if op != "S":
                    steps.append(("M" if op == "=" else op, seq[at], quality is not None and quality[at] < LOW_QUALITY))
                at += 1
        out.append((int(node), offset, steps))
        offset = 0
    return out


def _fits(bases: str, unit: str) -> bool:
    return len(bases) == len(unit) and all(b in IUPAC.get(u, u) for b, u in zip(bases, unit))


def _repeat_node(reads: Sequence[Tuple[Any, List[Piece]]], unit: str, start: int) -> Optional[int]:
    """The node of this repeat: its bases are the motif, and it begins where the record does."""
    bases: Dict[int, Counter] = {}
    begins: Dict[int, Counter] = {}
    for r, pieces in reads:
        begins.setdefault(pieces[0][0], Counter())[r.reference_start - pieces[0][1]] += 1
        for node, offset, steps in pieces:
            if offset == 0 and steps and all(op in "MN" for op, _, _ in steps):
                bases.setdefault(node, Counter())["".join(b for _, b, _ in steps)] += 1
    nodes = [k for k, c in bases.items() if k > 0 and any(_fits(b, unit) for b, _ in c.most_common(3))]
    exact = [k for k in nodes if begins.get(k) and begins[k].most_common(1)[0][0] == start]
    rest = [k for k in nodes if not begins.get(k)] or nodes
    pick = exact or rest
    return max(pick, key=lambda k: sum(n for b, n in bases[k].items() if _fits(b, unit))) if pick else None


def _side(pieces: List[Piece]) -> List[Tuple[str, str, bool]]:
    return [s for _, _, steps in pieces for s in steps]


def _reaches(side: List[Tuple[str, str, bool]]) -> bool:
    """A few bases can fit beside the repeat by chance, also those of an adapter."""
    good = sum(op in "MN" for op, _, _ in side)
    return good >= 1 and good >= 0.8 * len(side)


class _Read:
    def __init__(self, r, pieces: List[Piece], node: int):
        self.name, self.strand, self.first = r.query_name, "-" if r.is_reverse else "+", r.is_read1
        self.left = _side([p for p in pieces if p[0] < node])
        self.copies = [p for p in pieces if p[0] == node]
        self.right = _side([p for p in pieces if p[0] > node])
        self.at_left, self.at_right = _reaches(self.left), _reaches(self.right)
        self.beside = bool(self.left) != bool(self.right) and not self.copies
        # copies that the read has from end to end
        self.n = len(self.copies)
        self.whole = self.n

    def finish(self, k: int) -> None:
        if self.copies:
            if not self.at_left and self.copies[0][1] > 0:
                self.whole -= 1
            if not self.at_right and self.n and self.copies[-1][1] + self._length(self.copies[-1]) < k and self.whole:
                self.whole -= 1

    @staticmethod
    def _length(piece: Piece) -> int:
        return sum(op != "I" for op, _, _ in piece[2])

    @property
    def spans(self) -> bool:
        return self.at_left and self.at_right

    def lay(self, copies: int, k: int, shift: int = 0) -> Dict[str, Any]:
        """Bases in the columns of an allele: column 0 is the first base of the repeat. Lower case = another base than
        expected, "-" = missing, "=" = a whole copy less than the allele."""
        columns: Dict[int, str] = {}
        extra: List[Tuple[int, str]] = []
        low: List[int] = []

        def put(steps: List[Tuple[str, str, bool]], at: int) -> int:
            for op, base, poor in steps:
                if op == "I":
                    if extra and extra[-1][0] == at:
                        extra[-1] = (at, extra[-1][1] + base)
                    else:
                        extra.append((at, base))
                    continue
                columns[at] = base.lower() if op == "X" else base
                if op == "X" and poor:
                    low.append(at)
                at += 1
            return at

        end = copies * k
        if self.at_left:
            put(self.left, -sum(op != "I" for op, _, _ in self.left))
        if self.at_right:
            put(self.right, end)
        kept = self.copies
        if self.spans and self.n > copies:
            kept = self.copies[:copies]
            extra.append((end, "".join(b for _, _, steps in self.copies[copies:] for op, b, _ in steps if op != "D")))
        from_right = self.at_right and not self.at_left
        at = end - len(kept) * k if from_right else shift * k
        for i, (_, offset, steps) in enumerate(kept):
            put(steps, at + i * k + offset)
        if self.spans and self.n < copies:
            for c in range(self.n * k, end):
                columns[c] = "="
        first, last = min(columns, default=0), max(columns, default=-1)
        return {"read": self.name, "strand": self.strand, "mate": 1 if self.first else 2, "copies": self.n, "start": first,
                "bases": "".join(columns.get(c, " ") for c in range(first, last + 1)), "extra": sorted(extra), "low": sorted(low),
                "kind": "spans" if self.spans else "left" if self.at_left else "right" if self.at_right else "inside"}


def _consensus(rows: List[Dict[str, Any]], copies: int, unit: str) -> Dict[str, Any]:
    """The allele as the reads show it. Lower case: most of the reads have another base than the motif."""
    seen: Dict[int, Counter] = {}
    for x in rows:
        if x["kind"] == "inside":                       # where these lie is not known
            continue
        for i, b in enumerate(x["bases"]):
            if b not in " =":
                seen.setdefault(x["start"] + i, Counter())[b] += 1
    end = copies * len(unit)
    first = min([x["start"] for x in rows] + [0])
    last = max([x["start"] + len(x["bases"]) for x in rows] + [end])
    bases, changed = [], []
    for c in range(first, last):
        best, n = seen[c].most_common(1)[0] if c in seen else ("", 0)
        total = sum(seen[c].values()) if c in seen else 0
        differs = bool(best) and not best.isupper() and n >= 3 and n > total / 2
        if differs:
            changed.append({"column": c, "base": best.upper(), "reads": n, "of": total, "inside": 0 <= c < end})
        if 0 <= c < end:
            bases.append(best if differs else unit[c % len(unit)])
        elif differs:
            bases.append(best)
        else:
            known = next((b for b, _ in seen.get(c, Counter()).most_common() if b.isupper()), None)
            bases.append(known or "N")
    return {"start": first, "bases": "".join(bases), "changed": changed}


def expansionhunter_reads(path: str, rec) -> Dict[str, Any]:
    """The reads that touch one repeat, sorted to the alleles of the VCF."""
    unit = (rec.motifs[0] if rec.motifs else "").upper()
    k = len(unit)
    found: Dict[str, List[Tuple[Any, List[Piece]]]] = {}
    for locus, r in _reads(path, rec):
        found.setdefault(locus, []).append((r, _parse(r)))
    # by name first, then the locus whose name the record extends, then the one with most reads
    order = sorted(found, key=lambda x: (x != rec.name, not str(rec.name or "").startswith(x), -len(found[x])))
    node, reads = None, []
    for locus in order:
        node = _repeat_node(found[locus], unit, rec.pos) if k else None
        if node is not None:
            reads = found[locus]
            break
    counts = [None if n is None else int(n) for n in (rec.copy_numbers or [None if m is None else len(m) for m in rec.motif_ids])]
    if node is None or not any(n is not None for n in counts):
        return {"unit": unit, "copies": counts, "panels": [], "crossing": []}

    rows = [_Read(r, pieces, node) for r, pieces in reads]
    rows = [x for x in rows if not x.beside and (x.copies or x.spans)]
    for x in rows:
        x.finish(k)
    alleles = {str(i + 1): n for i, n in enumerate(counts) if n is not None}
    if len(set(alleles.values())) == 1 and len(alleles) == 2:
        alleles = {"1,2": next(iter(alleles.values()))}
    longest = max(alleles.values())

    def fits(x: _Read) -> List[str]:
        if x.spans:
            near = min(abs(x.n - n) for n in alleles.values())
            return [a for a, n in alleles.items() if abs(x.n - n) == near]
        return [a for a, n in alleles.items() if x.whole <= n]

    options = {id(x): fits(x) for x in rows}
    pairs: Dict[str, List[_Read]] = {}
    for x in rows:
        pairs.setdefault(x.name, []).append(x)
    groups: Dict[str, List[_Read]] = {}
    for x in rows:
        keys = options[id(x)]
        if len(keys) > 1:                               # both reads of a pair are from one allele
            sure = {options[id(m)][0] for m in pairs[x.name] if len(options[id(m)]) == 1}
            if len(sure) == 1:
                keys = [next(iter(sure))]
        groups.setdefault("longer" if not keys else keys[0] if len(keys) == 1 else "both", []).append(x)

    panels = []
    for key in [*alleles, "both", "longer"]:
        mine = groups.get(key, [])
        if not mine and key not in alleles:
            continue
        copies = alleles.get(key, longest if key == "both" else max((x.n for x in mine), default=0))
        kinds = ("spans", "left", "inside", "right")
        inside = [x for x in mine if not x.at_left and not x.at_right]
        shifts = {id(x): round(i * max(0, copies - x.n) / max(1, len(inside) - 1)) for i, x in enumerate(inside)}
        laid = [x.lay(copies, k, shifts.get(id(x), 0)) for x in mine]
        laid.sort(key=lambda x: (kinds.index(x["kind"]), x["start"], x["read"]))
        panels.append({"key": key, "copies": copies, "total": len(laid), "kinds": {q: sum(x["kind"] == q for x in laid) for q in kinds},
                       "allele": _consensus(laid, copies, unit), "reads": laid[:MAX_READS]})
    crossing = Counter(x.n for x in rows if x.spans)
    return {"unit": unit, "copies": counts, "panels": panels,
            "crossing": [{"copies": n, "reads": c} for n, c in sorted(crossing.items())]}
