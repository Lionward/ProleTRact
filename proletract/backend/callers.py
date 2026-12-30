"""
Reading the VCFs of other tandem repeat genotypers than TandemTwister.

``open_vcf`` opens every VCF of ProleTRact. For TandemTwister it returns the pysam file. The files of TRGT, LongTR,
STRdust, ATaRVa, STRkit, TREAT, HipSTR, ExpansionHunter, GangSTR, vamos, Straglr and inquiSTR are wrapped, so that their records have the fields of TandemTwister (CN, MI,
SP, DP, MF, CN_ref, ...) and the rest of ProleTRact needs to know only one format. The values are computed when they
are read, so that a scan of a whole genome does not split alleles that nobody looks at.
"""
import gzip
import hashlib
import os
import re
import threading
from pathlib import Path
from typing import Any, Dict, Iterator, List, Optional, Sequence, Tuple

import pysam
import pysam.bcftools

# ---------------------------------------------------------------- copies of the motifs in a sequence

# one base of a copy, and one base between two copies: closest to the runs of TRGT 5.1.0 in reference alleles of HG002
MATCH, MISMATCH, GAP, SKIP = 1.0, -1.5, -3.0, -0.25
# STRkit takes motifs with ambiguous bases, such as AARRG for RFC1; X is any base
IUPAC = {"R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT", "M": "AC", "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG",
         "N": "ACGTN", "X": "ACGTN"}
MAX_CELLS = 2_000_000                    # bases x motif bases; longer alleles are cut into equal copies


def segment(seq: str, motifs: Sequence[str], gaps: bool = True, bonus: float = 0.0) -> List[Tuple[int, int, int]]:
    """
    Cut a sequence into copies of the motifs: [(motif index, start, end)], 0-based, end exclusive.

    Best alignment of the sequence to any order of whole copies, each with mismatches and gaps. With ``gaps``
    bases can be left out between the copies; without, the copies cover the whole sequence. A ``bonus`` for
    each copy gives more copies, a negative one fewer.
    """
    seq = seq.upper()
    use = [(k, m.upper()) for k, m in enumerate(motifs) if m]
    n = len(seq)
    if not n or not use:
        return []
    if len(use) == 1:
        k, m = use[0]
        if n % len(m) == 0 and seq == m * (n // len(m)):
            return [(k, i, i + len(m)) for i in range(0, n, len(m))]
    if n * sum(len(m) for _, m in use) > MAX_CELLS:
        k, m = use[0]
        copies = max(1, round(n / len(m)))
        cuts = [round(i * n / copies) for i in range(copies + 1)]
        return [(k, a, b) for a, b in zip(cuts, cuts[1:])]
    low = float("-inf")
    best = [0.0] + [low] * n                                   # best[i]: the first i bases are cut into copies
    back: List[Optional[Tuple[int, int]]] = [None] * (n + 1)   # the copy that ends at i, None: a base between copies
    # rows[k][j]: (score, start) of an open copy that has used j bases of the motif
    rows = []
    fits = [[IUPAC.get(x, x) for x in m] for _, m in use]
    for _, m in use:
        rows.append([(j * GAP, 0) for j in range(len(m) + 1)])
    for i in range(1, n + 1):
        base = seq[i - 1]
        if gaps:
            best[i] = best[i - 1] + SKIP
        for r, (k, _) in enumerate(use):
            old = rows[r]
            left = (old[0][0] + GAP, old[0][1])
            new = [left]
            for j, x in enumerate(fits[r], 1):
                diagonal, up = old[j - 1], old[j]
                score = diagonal[0] + (MATCH if base in x else MISMATCH)
                start = diagonal[1]
                if up[0] + GAP > score:
                    score, start = up[0] + GAP, up[1]
                if left[0] + GAP > score:
                    score, start = left[0] + GAP, left[1]
                left = (score, start)
                new.append(left)
            rows[r] = new
            if new[-1][0] + bonus > best[i]:
                best[i], back[i] = new[-1][0] + bonus, (k, new[-1][1])
        for r, (_, m) in enumerate(use):                       # a new copy can start here
            row = rows[r]
            for j in range(len(m) + 1):
                score = best[i] + j * GAP
                if score <= row[j][0]:
                    break
                row[j] = (score, i)
    out = []
    i = n
    while i > 0:
        if back[i] is None:
            i -= 1
            continue
        k, start = back[i]
        out.append((k, start, i))
        i = start
    return out[::-1]


def _spans(copies: Sequence[Tuple[int, int, int]]) -> str:
    """The SP field of TandemTwister: 1-based with the anchor base, both ends inclusive."""
    return "_".join(f"({a + 2}-{b + 1})" for _, a, b in copies)


# ---------------------------------------------------------------- TRGT

_MS = re.compile(r"(\d+)\((\d+)-(\d+)\)")


def _values(value: Any) -> List[Any]:
    """Values of one FORMAT field, one for each allele."""
    if value is None:
        return []
    out = list(value) if isinstance(value, (tuple, list)) else str(value).split(",")
    return [None if x in (None, ".", "") else x for x in out]


def to_int(value: Any) -> Optional[int]:
    return int(value) if value is not None and re.fullmatch(r"\d+", str(value)) else None


class TrgtSample:
    """The FORMAT fields of a TRGT record under the names of TandemTwister."""
    _FIELDS = ("GT", "CN", "MI", "SP", "DP", "MF", "MC", "MR")

    def __init__(self, record: "TrgtRecord", sample):
        self._record, self._sample = record, sample
        gt = tuple(sample["GT"] or (None,))
        # up to v5 a no-call is "." on every chromosome
        if gt == (None,) and not re.search(r"[XYM]", record.chrom.upper().replace("CHR", "")):
            gt = (None, None)
        self._gt = gt
        self.phased = bool(sample.phased) and len(gt) > 1
        self._copies: Dict[int, List[Tuple[int, int, int]]] = {}

    def keys(self) -> List[str]:
        return list(self._FIELDS)

    def __contains__(self, key: str) -> bool:
        return key in self._FIELDS

    def get(self, key: str, default: Any = None) -> Any:
        return self[key] if key in self._FIELDS else default

    @property
    def alleles(self) -> Tuple[Optional[str], ...]:
        return tuple(None if a is None else self._record.alleles[a] for a in self._gt)

    def _per_allele(self, key: str) -> List[Any]:
        """The values in the order of GT. TRGT lists them by allele index, also if the phased GT is 1|0 or 2|1."""
        values = _values(self._sample[key]) if key in self._sample.keys() else []
        if len(values) != len(self._gt):
            values = (values + [None] * len(self._gt))[:len(self._gt)]
        if len(self._gt) == 2 and None not in self._gt and self._gt[0] > self._gt[1]:
            values.reverse()
        return values

    def copies(self, i: int) -> List[Tuple[int, int, int]]:
        """The copies of the motifs in one allele. TRGT gives runs of copies (MS), each run is cut here."""
        if i not in self._copies:
            allele, runs, count = self.alleles[i], self._per_allele("MS")[i], to_int(self["CN"][i])
            best: List[Tuple[int, int, int]] = []
            if allele and runs:
                seq, motifs = allele[1:], self._record.motifs
                blocks = [tuple(int(x) for x in m) for m in _MS.findall(str(runs))]
                blocks = [(k, a, b) for k, a, b in blocks if k < len(motifs) and 0 <= a < b <= len(seq)]
                # imperfect copies can be cut in more than one way: take the one with the count of TRGT (MC)
                for bonus in (0.0, 1.5, -1.5, 3.0, -3.0, 6.0, -6.0, 12.0, -12.0, 24.0, -24.0, 48.0):
                    out = [(k, a + s, a + e) for k, a, b in blocks for _, s, e in segment(seq[a:b], [motifs[k]], gaps=False, bonus=bonus)]
                    if not best or count is not None and abs(len(out) - count) < abs(len(best) - count):
                        best = out
                    if count is None or len(best) == count:
                        break
            self._copies[i] = best
        return self._copies[i]

    def __getitem__(self, key: str) -> Any:
        if key == "GT":
            return self._gt
        if key not in self._FIELDS:
            raise KeyError(key)
        n = range(len(self._gt))
        if key == "CN":
            counts = [None if x is None else re.findall(r"\d+", str(x)) for x in self._per_allele("MC")]
            return tuple("." if c is None else str(sum(map(int, c))) for c in counts)
        if key == "MI":
            return tuple("_".join(str(k) for k, _, _ in self.copies(i)) or "." for i in n)
        if key == "SP":
            return tuple(_spans(self.copies(i)) or "." for i in n)
        reads = self._per_allele("SD")
        if key in ("DP", "MR"):
            return tuple("." if x is None else str(x) for x in reads)
        level = self._per_allele("AM")
        if key == "MF":
            return tuple("." if x is None else f"{float(x):.4g}" for x in level)
        # MC, the CpG calls: TRGT does not count them. Each spanning read has all CpGs of the allele.
        return tuple("." if x is None or r is None else str((a or "").upper().count("CG") * int(r))
                     for x, r, a in zip(level, reads, self.alleles))


class _TrgtInfo:
    """The INFO fields of a TRGT record under the names of TandemTwister."""

    def __init__(self, record: "TrgtRecord"):
        self._record = record

    def get(self, key: str, default: Any = None) -> Any:
        rec = self._record
        if key == "MOTIFS":
            return tuple(rec.motifs)
        if key == "TR_type":
            return "VNTR" if max((len(m) for m in rec.motifs), default=0) > 6 else "STR"
        if key == "MOTIF_IDs_REF":
            return "_".join(str(k) for k, _, _ in rec.reference_copies) or None
        if key == "REF_SPAN":
            return _spans(rec.reference_copies) or None
        if key == "CN_ref":
            return len(rec.reference_copies)
        if key == "REF_FOUND_HERE":     # the reference is cut into motifs by ProleTRact, not by TRGT
            return not (rec.samples and 0 in rec.samples[0]["GT"])
        if key == "NOT_SPANNING":       # reads that end inside the repeat, in TRGT since v6
            sample = rec.samples[0] if rec.samples else None
            return sum(int(x) for x in sample._per_allele("FD") if x is not None) if sample else 0
        return default


class TrgtRecord:
    """A TRGT record. POS is the base before the repeat and REF/ALT begin with it, as in TandemTwister."""

    def __init__(self, rec):
        self._rec = rec
        self.chrom, self.pos, self.stop = rec.chrom, rec.pos, rec.stop
        self.id = f"{rec.chrom}:{rec.pos}-{rec.stop}"
        self.name = str(rec.info.get("TRID") or "") or None
        self.ref, self.alts, self.alleles = rec.ref, rec.alts, rec.alleles
        self.filter = rec.filter
        motifs = rec.info.get("MOTIFS") or ()
        self.motifs = [str(m) for m in (motifs if isinstance(motifs, (tuple, list)) else str(motifs).split(",")) if m]
        self.info = _TrgtInfo(self)
        self.samples = [TrgtSample(self, rec.samples[0])] if len(rec.samples) else []
        self._reference: Optional[List[Tuple[int, int, int]]] = None

    @property
    def reference_copies(self) -> List[Tuple[int, int, int]]:
        """Copies in the reference: of TRGT if the sample has the reference allele, otherwise found here."""
        if self._reference is None:
            sample = self.samples[0] if self.samples else None
            if sample and 0 in sample["GT"]:
                self._reference = sample.copies(sample["GT"].index(0))
            else:
                self._reference = segment((self.ref or "")[1:], self.motifs)
        return self._reference


class _TrgtHeader:
    def __init__(self, header):
        self.records, self.contigs, self.samples = header.records, header.contigs, list(header.samples)
        self.formats = {"GT", "CN", "MI", "SP", "DP"} | ({"MF", "MC", "MR"} if "AM" in header.formats else set())
        self.info = {"MOTIFS", "TR_type", "MOTIF_IDs_REF", "REF_SPAN", "CN_ref"} | (
            {"NOT_SPANNING"} if "FD" in header.formats else set())


class TrgtFile:
    """pysam.VariantFile of a TRGT VCF, with the records and the header in the format of TandemTwister."""

    def __init__(self, vcf):
        self._vcf = vcf
        self.header = _TrgtHeader(vcf.header)

    def fetch(self, *args, **kwargs) -> Iterator[TrgtRecord]:
        records = self._vcf.fetch(*args, **kwargs)     # an unknown chromosome fails here, not at the first record
        return (TrgtRecord(r) for r in records)

    def __iter__(self) -> Iterator[TrgtRecord]:
        return (TrgtRecord(r) for r in self._vcf)

    def close(self) -> None:
        self._vcf.close()

    def __enter__(self) -> "TrgtFile":
        return self

    def __exit__(self, *exc) -> None:
        self.close()


# ---------------------------------------------------------------- LongTR, STRdust, ATaRVa, STRkit, vamos, Straglr, inquiSTR

# What a file says about an allele. "full": its bases. "motifs": only the order of the motifs, the bases are put
# together from them. "length": only its length, the bases are N.
SEQUENCES = {"LongTR": "full", "STRdust": "full", "ATaRVa": "full", "STRkit": "full",
             "TREAT": "full", "HipSTR": "full", "ExpansionHunter": "counts", "GangSTR": "counts",
             "vamos": "motifs", "Straglr": "length", "inquiSTR": "length"}


def find_motif(seq: str, longest: int = 100) -> Optional[str]:
    """The motif of a repeat for which the file names none: the shortest period that explains the sequence nearly as
    well as the best one, in its most frequent form. None if nothing repeats."""
    seq = seq.upper()[:600]
    n = len(seq)
    shares = []
    for k in range(1, min(n // 2, longest) + 1):
        shares.append((sum(map(str.__eq__, seq, seq[k:])) / (n - k), k))
    if not shares:
        return None
    top = max(s for s, _ in shares)
    if top < 0.6:
        return None
    k = next(k for s, k in shares if s >= top - 0.1)
    return "".join(max("ACGT", key=seq[i::k].count) for i in range(k))


def _same_unit(a: str, b: str) -> bool:
    """The same motif, read from another base (CAG and GCA) or repeated (CA and CACA)."""
    long, short = (a, b) if len(a) >= len(b) else (b, a)
    return len(long) % len(short) == 0 and long in short * (len(long) // len(short) + 1)


class CallerSample:
    """The FORMAT fields of a ``CallerRecord`` under the names of TandemTwister."""

    def __init__(self, record: "CallerRecord", phased: bool):
        self._record = record
        self.phased = phased and len(record.gt) > 1
        self._copies: Dict[int, List[Tuple[int, int, int]]] = {}

    def keys(self) -> List[str]:
        return ["GT", "CN", "MI", "SP"] + (["DP"] if self._record.reads is not None else []) \
            + (["MF", "MC", "MR"] if self._record.methylation is not None else [])

    def __contains__(self, key: str) -> bool:
        return key in self.keys()

    def get(self, key: str, default: Any = None) -> Any:
        return self[key] if key in self.keys() else default

    @property
    def alleles(self) -> Tuple[Optional[str], ...]:
        return tuple(None if a is None else self._record.alleles[a] for a in self._record.gt)

    def copies(self, i: int) -> List[Tuple[int, int, int]]:
        rec, allele = self._record, self.alleles[i]
        if not allele or rec.sequences == "length":
            return []
        if i not in self._copies:
            if rec.sequences in ("motifs", "counts"):
                out, at = [], 0
                for k in rec.motif_ids[i] or []:
                    out.append((k, at, at + len(rec.motifs[k])))
                    at = out[-1][2]
                self._copies[i] = out
            else:
                self._copies[i] = segment(allele[1:], rec.motifs)
        return self._copies[i]

    def about_copies(self) -> Tuple[Optional[float], ...]:
        """The copy numbers without cutting the alleles, for the scans of a whole genome."""
        rec = self._record
        if rec.copy_numbers is not None:
            return tuple(rec.copy_numbers)
        if rec.sequences in ("motifs", "counts"):
            return tuple(None if x is None else len(x) for x in rec.motif_ids)
        unit = len(rec.motifs[0]) if rec.motifs else 0
        return tuple(None if a is None or not unit else round((len(a) - 1) / unit, 1) for a in self.alleles)

    def __getitem__(self, key: str) -> Any:
        rec, n = self._record, range(len(self._record.gt))
        if key == "GT":
            return rec.gt
        if key not in self.keys():
            raise KeyError(key)
        if key == "CN":
            counts = [len(self.copies(i)) if a is not None and rec.motifs else None for i, a in enumerate(rec.gt)] \
                if rec.sequences == "full" else self.about_copies()
            return tuple("." if c is None else f"{c:g}" for c in counts)
        if key == "MI":
            return tuple("_".join(str(k) for k, _, _ in self.copies(i)) or "." for i in n)
        if key == "SP":
            return tuple(_spans(self.copies(i)) or "." for i in n)
        if key == "DP":
            return tuple("." if x is None else str(x) for x in rec.reads)
        cells = [x if a is not None and None not in x else None for x, a in zip(rec.methylation, rec.gt)]
        if key == "MF":
            return tuple("." if x is None else f"{x[0]:.4g}" for x in cells)
        if key == "MR":
            return tuple("." if x is None else str(x[1]) for x in cells)
        # the CpG calls are not counted in the file: all CpGs of the allele in each read
        return tuple("." if x is None else str(a.count("CG") * x[1]) for x, a in zip(cells, self.alleles))


class _CallerInfo:
    """The INFO fields of a ``CallerRecord`` under the names of TandemTwister."""

    def __init__(self, record: "CallerRecord"):
        self._record = record

    def get(self, key: str, default: Any = None) -> Any:
        rec = self._record
        if key == "MOTIFS":
            return tuple(rec.motifs)
        if key == "TR_type":
            return ("VNTR" if max(len(m) for m in rec.motifs) > 6 else "STR") if rec.motifs else None
        if key == "MOTIF_IDs_REF":
            return "_".join(str(k) for k, _, _ in rec.reference_copies) or None
        if key == "REF_SPAN":
            return _spans(rec.reference_copies) or None
        if key == "CN_ref":
            if rec.sequences == "full":
                return len(rec.reference_copies) if rec.motifs else None
            return round((len(rec.ref) - 1) / len(rec.motifs[0]), 1) if rec.motifs else None
        if key == "REF_FOUND_HERE":
            return rec.sequences == "full"
        return default


class CallerRecord:
    """
    One locus of one of the callers in SEQUENCES in the form of TandemTwister: POS is the base before the
    repeat and REF/ALT begin with it. Most of these files do not name that base, so it is N.
    """

    def __init__(self, rec, start: int, end: int, sequences: str, reference: str, alleles: Sequence[Optional[str]],
                 motifs: Sequence[str], reads: Optional[Sequence[Optional[int]]] = None, phased: bool = False,
                 name: Optional[str] = None, motif_ids: Sequence[Optional[List[int]]] = (),
                 copy_numbers: Optional[Sequence[Optional[float]]] = None, motifs_found_here: bool = False,
                 methylation: Optional[Sequence[Tuple[Optional[float], Optional[int]]]] = None,
                 ranges: Optional[Sequence[Optional[Tuple[int, int]]]] = None, notes: Sequence[str] = ()):
        self.chrom, self.pos, self.stop = rec.chrom, start, end
        self.id = f"{rec.chrom}:{start}-{end}"
        self.name, self.filter = name, rec.filter
        self.sequences, self.motifs_found_here = sequences, motifs_found_here
        self.motifs = [m for m in motifs if m]
        self.motif_ids, self.copy_numbers = motif_ids, copy_numbers
        self.methylation = methylation      # (mean level, reads) of each allele
        self.ranges = ranges                # confidence interval of the copy number of each allele
        self.notes = list(notes)            # what one has to know about this locus, in sentences
        table = ["N" + reference.upper()]
        gt: List[Optional[int]] = []
        for a in alleles:
            a = None if a is None else "N" + a.upper()
            # bases that are not known are never "the reference": only the length can be the same
            if a is not None and a not in table:
                table.append(a)
            gt.append(None if a is None else table.index(a))
        self.gt = tuple(gt)
        self.alleles, self.ref, self.alts = tuple(table), table[0], tuple(table[1:]) or None
        # one number for both alleles is the count of the locus, as in TandemTwister
        self.reads = None if reads is None or all(x is None for x in reads) else tuple(reads)
        self.info = _CallerInfo(self)
        self.samples = [CallerSample(self, phased)]
        self._reference: Optional[List[Tuple[int, int, int]]] = None

    @property
    def reference_copies(self) -> List[Tuple[int, int, int]]:
        if self._reference is None:
            self._reference = segment(self.ref[1:], self.motifs) if self.sequences in ("full", "counts") else []
        return self._reference


def _genotype(rec) -> List[Optional[int]]:
    """GT of the only sample; a single "." is a no-call of both alleles, except on X, Y and M."""
    gt = list((rec.samples[0]["GT"] if len(rec.samples) else None) or (None,))
    if gt == [None] and not re.search(r"[XYM]", rec.chrom.upper().replace("CHR", "")):
        gt = [None, None]
    return gt[:2]


def _field(rec, key: str) -> List[Any]:
    sample = rec.samples[0]
    return _values(sample[key]) if key in sample.keys() else []


def _words(value: Any) -> List[str]:
    """An INFO value that is a list of words, whatever the header says about it."""
    return [x.upper() for x in ",".join(str(v) for v in _values(value)).split(",") if x and x != "."]


def _whole(value: Any) -> Optional[int]:
    try:
        return int(round(float(value)))
    except (TypeError, ValueError, OverflowError):
        return None


def _info(rec, key: str) -> Any:
    try:
        return rec.info.get(key)
    except (KeyError, ValueError):      # not in the header
        return None


def _longtr(rec, motif_of_period: bool = False) -> CallerRecord:
    """Also HipSTR, from which LongTR was made: it writes the length of the motif, not the motif. REF and ALT hold the repeat, and up to a few bases next to it if a read differs there: START and END are the repeat."""
    start = int(_info(rec, "START") or rec.pos)
    # pysam does not give END, and stop is the end of REF if that is longer
    found = re.search(r"[;\t]END=(\d+)", str(rec))
    end = int(found.group(1)) if found else rec.stop
    left = max(0, start - rec.pos)
    right = max(0, rec.pos + len(rec.ref) - 1 - end)

    def cut(allele: str) -> str:
        return allele[left:max(left, len(allele) - right)]
    gt = _genotype(rec)
    depth = _whole(rec.samples[0]["DP"]) if "DP" in rec.samples[0].keys() else None
    reads = [_whole(x) for x in "|".join(str(x) for x in _field(rec, "PDP")).split("|")]
    if len(gt) != 2 or len(reads) != 2 or None in reads or gt[0] == gt[1]:
        reads = [depth]
    # both write 0|1 for each call; PQ is 0.5 if the phase is not known
    sure = [x for x in _field(rec, "PQ") if x is not None]
    phased = rec.samples[0].phased and not (sure and float(sure[0]) < 0.9)
    alleles = [None if a is None else cut(rec.alleles[a]) for a in gt]
    motifs = _words(_info(rec, "MOTIF"))
    if motif_of_period:
        unit = _most_common_unit(cut(rec.ref), _whole(_info(rec, "PERIOD"))) \
            or _most_common_unit(max((a for a in alleles if a), key=len, default=""), _whole(_info(rec, "PERIOD")))
        motifs = [unit] if unit else []
    return CallerRecord(rec, start - 1, end, "full", cut(rec.ref), alleles, motifs, reads, phased, rec.id,
                        motifs_found_here=motif_of_period)


def _most_common_unit(seq: str, k: Optional[int]) -> Optional[str]:
    """The word of k bases that is most often in the sequence, the first one if several are."""
    seq = seq.upper()
    if not k or len(seq) < k:
        return None
    seen: Dict[str, int] = {}
    for i in range(len(seq) - k + 1):
        seen[seq[i:i + k]] = seen.get(seq[i:i + k], 0) + 1
    return max(seen, key=lambda w: seen[w])


_OTHER_STRAND = str.maketrans("ACGT", "TGCA")


def _as_in(seq: str, unit: str) -> Tuple[str, float]:
    """The motif on the strand and with the first base that fit the sequence, and the part of the sequence it covers.
    TREAT writes AAG for a repeat of TTC."""
    seq, unit = seq.upper(), unit.upper()
    if not seq or not unit:
        return unit, 0.0
    best, most = unit, 0
    for strand in (unit, unit.translate(_OTHER_STRAND)[::-1]):
        for i in range(len(unit)):
            word = strand[i:] + strand[:i]
            n = seq.count(word)
            if n > most or n == most > 0 and seq.find(word) < seq.find(best):
                best, most = word, n
    return best, most * len(unit) / len(seq)


def _treat(rec, lengths_only: bool) -> CallerRecord:
    """REF and ALT begin with the base before the repeat, as in TandemTwister. ``TREAT reads`` writes only lengths."""
    end = _whole(_info(rec, "REF_LEN"))
    end = rec.pos + (len(rec.ref) - 1 if end is None else end)
    reference = rec.ref[1:]
    first = [w for w in "+".join(_words(_info(rec, "REF_MOTIF"))).split("+") if re.fullmatch(r"[ACGTacgt]+", w)]
    motifs = [_as_in(reference, w)[0] for w in first]
    found = not motifs                                  # NA for many short loci
    if found:
        unit = find_motif(reference)
        motifs = [unit] if unit else []
    gt = _genotype(rec)
    reads = [_whole(x) for x in _field(rec, "DP")]
    sizes = [_whole(x) for x in _field(rec, "GT_LEN")]
    if lengths_only:
        k = len(motifs[0]) if motifs else 0
        sizes = (sizes + [None, None])[:2]
        same = sizes[0] == sizes[1] and len(set(reads)) == 1
        return CallerRecord(rec, rec.pos, end, "length", "N" * len(reference), [None if n is None else "N" * n for n in sizes],
                            motifs, reads[:1] if same else reads or None,
                            copy_numbers=[None if n is None or not k else round(n / k, 1) for n in sizes], motifs_found_here=found)
    alleles = [None if a is None else rec.alleles[a][1:] for a in gt]
    for allele, words in zip(alleles, [str(x or "").split("+") for x in _field(rec, "MOTIF")]):
        # an allele of another motif than the reference, as at RFC1
        if allele and max((_as_in(allele, m)[1] for m in motifs), default=0) < 0.5:
            for w in words:
                unit, share = _as_in(allele, w) if re.fullmatch(r"[ACGTacgt]+", w) else ("", 0.0)
                if share >= 0.5 and not any(_same_unit(unit, m) for m in motifs):
                    motifs.append(unit)
    if len(gt) == 2 and gt[0] == gt[1] and len(set(reads)) == 1:
        reads = reads[:1]                               # all reads of the locus, written twice
    return CallerRecord(rec, rec.pos, end, "full", reference, alleles, motifs, reads if len(reads) in (1, len(gt)) else None,
                        motifs_found_here=found)


def _counted(rec, start: int, end: int, unit: str, reference: int, counts: List[Optional[int]], **more) -> CallerRecord:
    """A locus of a caller that writes copy numbers. A count of a motif with ambiguous bases, such as AARRG for RFC1,
    does not say which motif the allele has: then only its length is known."""
    unit = unit.upper()
    if not re.fullmatch(r"[ACGT]+", unit):
        k = len(unit)
        return CallerRecord(rec, start, end, "length", "N" * (reference * k), [None if n is None else "N" * (n * k) for n in counts],
                            [unit] if unit else [], copy_numbers=counts, **more)
    return CallerRecord(rec, start, end, "counts", unit * reference, [None if n is None else unit * n for n in counts], [unit],
                        motif_ids=[None if n is None else [0] * n for n in counts], **more)


def _intervals(text: str, separator: str, counts: List[Optional[int]]) -> Optional[List[Optional[Tuple[int, int]]]]:
    found = [re.fullmatch(r"(\d+)-(\d+)", x.strip()) for x in text.split(separator)]
    if len(found) < len(counts):
        return None
    return [(int(m.group(1)), int(m.group(2))) if m and n is not None else None for m, n in zip(found, counts)]


def _expansionhunter(rec) -> Optional[CallerRecord]:
    """Copy numbers of the motif of the catalog. POS is the base before the repeat. Small variants of the catalog are left out."""
    unit = str(_info(rec, "RU") or "")
    if not unit:
        return None
    gt = list(rec.samples[0]["GT"] or ()) or [None]

    def values(key: str) -> List[str]:
        return "/".join(str(x) for x in _field(rec, key)).split("/")
    counts = [_whole(x) for x in values("REPCN")][:len(gt)]
    counts += [None] * (len(gt) - len(counts))
    length, reference = _whole(_info(rec, "RL")) or 0, _whole(_info(rec, "REF")) or 0
    kinds = [[_whole(x) for x in values(k)] for k in ("ADSP", "ADFL", "ADIR")]
    reads = [None if n is None else sum(k[i] or 0 for k in kinds if i < len(k)) for i, n in enumerate(counts)]
    if len(counts) == 2 and counts[0] == counts[1]:
        reads = reads[:1]                               # the reads of the locus, written twice
    notes = []
    if any(n is not None and s.strip() in ("FLANKING", "INREPEAT") for n, s in zip(counts, values("SO"))):
        notes.append("No read crosses the whole repeat of an allele, so its size is an estimate and it can be longer.")
    if length % len(unit):
        notes.append("The region in the catalog of ExpansionHunter is not a whole number of copies: it can then count more copies than there are.")
    name = str(_info(rec, "VARID") or _info(rec, "REPID") or "") or None
    return _counted(rec, rec.pos, rec.pos + length, unit, reference, counts, reads=reads, name=name,
                    ranges=_intervals("/".join(values("REPCI")), "/", counts), notes=notes)


def _gangstr(rec) -> CallerRecord:
    """Copy numbers; the bases of REF and ALT are only the motif, repeated. POS is the first base of the repeat."""
    unit = str(_info(rec, "RU") or "")
    found = re.search(r"[;\t]END=(\d+)", str(rec))
    end = int(found.group(1)) if found else rec.stop
    gt = list(rec.samples[0]["GT"] or ()) or [None]
    counts = [_whole(x) for x in _field(rec, "REPCN")][:len(gt)] if any(a is not None for a in gt) else []
    counts += [None] * (len(gt) - len(counts))
    called = any(n is not None for n in counts)
    text = ",".join(str(x) for x in _field(rec, "REPCI"))
    ranges = _intervals(text, ",", counts) if called else None
    classes = [_whole(x) for x in ",".join(str(x) for x in _field(rec, "RC")).split(",")]
    notes = []
    if called and classes and classes[0] == 0:          # enclosing reads
        notes.append("No read crosses the whole repeat, so the sizes are estimates and an allele can be longer.")
    return _counted(rec, rec.pos - 1, end, unit, _whole(_info(rec, "REF")) or 0, counts,
                    reads=[_whole(x) for x in _field(rec, "DP")][:1] if called else None, ranges=ranges, notes=notes)


def _strdust(rec) -> CallerRecord:
    """The file names no motif of the locus. MOT are the units that STRdust found in each allele, strongest first."""
    gt = _genotype(rec)
    alleles = [None if a is None else rec.alleles[a] for a in gt]
    motifs: List[str] = []
    for value in _field(rec, "MOT"):
        unit = str(value or "").split("/")[0].upper()
        if re.fullmatch(r"[ACGT]+", unit) and not any(_same_unit(unit, m) for m in motifs):
            motifs.append(unit)
    found = not motifs
    if found:
        unit = find_motif(rec.ref) or find_motif(max((a for a in alleles if a), key=len, default=""))
        motifs = [unit] if unit else []
    reads = [_whole(x) for x in _field(rec, "SUP")]
    phased = rec.samples[0].phased
    if len(reads) != len(gt):
        reads = []
    elif len(gt) == 2 and gt[0] == gt[1] and reads[0] == reads[1] and not phased:
        reads = reads[:1]                               # all reads of the locus, written twice
    return CallerRecord(rec, rec.pos - 1, rec.stop, "full", rec.ref, alleles, motifs, reads or None, phased, rec.id,
                        motifs_found_here=found)


def _atarva(rec) -> CallerRecord:
    """REF and ALT are the catalog interval, START and END its BED coordinates. A deleted repeat is <DEL>."""
    gt = _genotype(rec)
    alleles = [None if a is None else "" if rec.alleles[a].startswith("<") else rec.alleles[a] for a in gt]

    def both(values: List[Any]) -> List[Any]:           # one value if a homozygous call was not phased
        return values if len(values) == len(gt) else (values[:1] or [None]) * len(gt)
    reads = [_whole(x) for x in _field(rec, "SD")]
    level, informative = both(_field(rec, "MA")), both(_field(rec, "MR"))
    name = str(_info(rec, "ID") or ".")
    return CallerRecord(rec, rec.pos - 1, rec.pos - 1 + len(rec.ref), "full", rec.ref, alleles, _words(_info(rec, "MOTIF")),
                        reads if len(reads) in (1, len(gt)) else None, rec.samples[0].phased, None if name == "." else name,
                        methylation=[(None if x is None else float(x), _whole(r)) for x, r in zip(level, informative)])


def _strkit(rec) -> Optional[CallerRecord]:
    """REF and ALT hold ANCH bases before the repeat, and STRkit can widen the locus: BED_START and BED_END are the catalog.
    The records of SNVs are left out."""
    if (_info(rec, "VT") or "str") != "str":
        return None
    first = rec.pos - 1
    start, end = _whole(_info(rec, "BED_START")), _whole(_info(rec, "BED_END"))
    if start is None or end is None or not first <= start <= end <= first + len(rec.ref):
        start, end = first + (_whole(_info(rec, "ANCH")) or 0), first + len(rec.ref)
    left, right = start - first, first + len(rec.ref) - end

    def cut(allele: str) -> str:
        return allele[left:max(left, len(allele) - right)]
    gt = _genotype(rec)
    reads = [_whole(x) for x in _field(rec, "AD")]
    name = rec.id if rec.id and not re.fullmatch(r"locus\d+", rec.id) else None      # numbered if the catalog names none
    return CallerRecord(rec, start, end, "full", cut(rec.ref), [None if a is None else cut(rec.alleles[a]) for a in gt],
                        _words(_info(rec, "MOTIF")), reads if len(reads) in (1, len(gt)) else None, rec.samples[0].phased, name)


def _vamos(rec, zero_based: bool) -> CallerRecord:
    """Only the order of the motifs. POS is the start of the catalog, one more with ``-Z``."""
    motifs = _words(_info(rec, "RU"))

    def ids(key: str) -> Optional[List[int]]:
        text = "-".join(str(x) for x in _values(_info(rec, key)))
        numbers = [int(x) for x in re.split(r"[-,]", text) if x.strip().isdigit()]
        numbers = [k for k in numbers if k < len(motifs)]
        return numbers or None                          # "DEL" is also written if no read covers the locus
    first, second = ids("ALTANNO_H1"), ids("ALTANNO_H2")
    gt = list(rec.samples[0]["GT"] or ()) if len(rec.samples) else []
    order = [first] if len(gt) == 1 else [first, first if len(set(gt)) == 1 else second]   # 1/2 with one ALT: (1, None)
    start = rec.pos - (1 if zero_based else 0)
    return CallerRecord(rec, start, rec.stop, "motifs", "N" * max(0, rec.stop - start),
                        [None if x is None else "".join(motifs[k] for k in x) for x in order], motifs, motif_ids=order)


def _straglr(rec) -> CallerRecord:
    """Only lengths (RB) or copy numbers (RUC) of the alleles that are not like the reference."""
    length = max(0, rec.stop - rec.pos)
    unit = _words(_info(rec, "RUS_REF")) or _words(_info(rec, "RUS"))
    size = _whole((_values(_info(rec, "RUL_REF")) or _values(_info(rec, "RUL")) or [None])[0])
    motifs = unit[:1] or (["N" * size] if size else [])         # of a VNTR the file gives only the length of the motif
    k = len(motifs[0]) if motifs else 0
    bases, counts = _values(_info(rec, "RB")), _values(_info(rec, "RUC"))
    gt = _genotype(rec)
    haploid = re.search(r"[XYM]", rec.chrom.upper().replace("CHR", ""))
    if len(gt) == 1 and not haploid:                    # one cluster of reads
        gt = gt * 2
    sizes: List[Optional[int]] = []
    copies: List[Optional[float]] = []
    for a in gt:
        n = c = None
        if a == 0:
            n, c = length, round(length / k, 1) if k else None
        elif a:
            c = float(counts[a - 1]) if len(counts) >= a and counts[a - 1] is not None else None
            n = _whole(bases[a - 1]) if len(bases) >= a else _whole(c * k) if c is not None and k else None
            c = round(n / k, 1) if c is None and n is not None and k else c
        sizes.append(n)
        copies.append(c)
    reads = [_whole(x) for x in _field(rec, "AS") or _field(rec, "AD")]
    if len(reads) not in (1, len(gt)):
        reads = [_whole(x) for x in _field(rec, "DP")]
    locus = _values(_info(rec, "LOCUS"))
    return CallerRecord(rec, rec.pos, rec.stop, "length", "N" * length, [None if n is None else "N" * n for n in sizes], motifs,
                        reads or None, name=str(locus[0]) if locus else None, copy_numbers=copies)


def _inquistr(rec) -> CallerRecord:
    """Only lengths: RB is the change against the reference, FRB the length."""
    length = max(0, rec.stop - rec.pos + 1)
    n = 1 if len(rec.samples[0]["GT"] or ()) == 1 else 2
    full, change = _field(rec, "FRB"), _field(rec, "RB")
    sizes = [_whole(x) for x in full] or [None if x is None else length + (_whole(x) or 0) for x in change]
    sizes = [None if x is None else max(0, x) for x in (sizes + [None, None])[:n]]
    reads = [_whole(x) for x in _field(rec, "SUPPORT")][:n]
    return CallerRecord(rec, rec.pos - 1, rec.stop, "length", "N" * length, [None if x is None else "N" * x for x in sizes], [],
                        reads if len(reads) == n else None, rec.samples[0].phased)


class _CallerHeader:
    def __init__(self, header, name: str):
        self.caller = caller(header)
        self.records, self.contigs, self.samples = header.records, header.contigs, list(header.samples)
        depth = {"LongTR": "DP", "STRdust": "SUP", "ATaRVa": "SD", "STRkit": "AD",
                 "TREAT": "DP", "HipSTR": "DP", "ExpansionHunter": "ADSP", "GangSTR": "DP", "Straglr": "DP", "inquiSTR": "SUPPORT"}.get(name)
        self.formats = {"GT", "CN", "MI", "SP"} | ({"DP"} if depth and depth in header.formats else set()) \
            | ({"MF", "MC", "MR"} if name == "ATaRVa" else set())
        self.info = {"MOTIFS", "TR_type", "MOTIF_IDs_REF", "REF_SPAN", "CN_ref"}


class CallerFile:
    """pysam.VariantFile of another genotyper, with the records and the header in the format of TandemTwister."""

    def __init__(self, vcf, name: str):
        self._vcf = vcf
        self.header = _CallerHeader(vcf.header, name)
        self.sequences = SEQUENCES[name]
        if name == "vamos":
            zero = re.search(r"\s(-Z|--zero_based)\b", _header_value(vcf.header, "vamosCommand") or "") is not None
            self._read = lambda rec: _vamos(rec, zero)
        elif name == "TREAT":
            short = "read" in (_header_value(vcf.header, "source") or "")
            self.sequences = "length" if short else "full"
            self._read = lambda rec: _treat(rec, short)
        elif name == "HipSTR":
            self._read = lambda rec: _longtr(rec, motif_of_period=True)
        else:
            self._read = {"LongTR": _longtr, "STRdust": _strdust, "ATaRVa": _atarva, "STRkit": _strkit,
                          "ExpansionHunter": _expansionhunter, "GangSTR": _gangstr,
                          "Straglr": _straglr, "inquiSTR": _inquistr}[name]

    def fetch(self, *args, **kwargs) -> Iterator[CallerRecord]:
        records = self._vcf.fetch(*args, **kwargs)
        return (x for x in map(self._read, records) if x is not None)

    def __iter__(self) -> Iterator[CallerRecord]:
        return (x for x in map(self._read, self._vcf) if x is not None)

    def close(self) -> None:
        self._vcf.close()

    def __enter__(self) -> "CallerFile":
        return self

    def __exit__(self, *exc) -> None:
        self.close()


def _repaired_line(line: str) -> str:
    """A line of vamos, Straglr or inquiSTR as htslib can read it."""
    if line.startswith("#"):
        return line
    x = line.rstrip("\r\n").split("\t")
    if len(x) < 8:
        return line
    x[4] = x[4] or "."                                  # Straglr: empty ALT
    x[7] = ";".join(i for i in x[7].split(";") if i and not i.startswith("READANNO_")) or "."
    if len(x) > 9:
        n = x[8].count(":") + 1                         # vamos -S: a value without a name in FORMAT
        # inquiSTR up to 0.28: NaN in fields of whole numbers
        x[9:] = [":".join(",".join("." if w.lower() == "nan" else w for w in v.split(",")) for v in s.split(":")[:n]) for s in x[9:]]
    return "\t".join(x) + "\n"


# ---------------------------------------------------------------- opening a file

def _header_value(header, key: str) -> Optional[str]:
    try:
        return next((str(r.value).strip() for r in header.records if r.key == key and r.value), None)
    except Exception:
        return None


def caller(header) -> Optional[Dict[str, Optional[str]]]:
    """{'name': 'TRGT', 'version': '5.1.0'}, None if the header names no genotyper that ProleTRact knows."""
    if isinstance(header, _CallerHeader):
        return header.caller
    version = _header_value(header, "trgtVersion")
    if version or _header_value(header, "trgtCommand"):
        return {"name": "TRGT", "version": re.split(r"-(?=[0-9a-f]{7})", version)[0] if version else None}
    source = _header_value(header, "source") or ""
    if "tandemTwister" in source:
        return {"name": "TandemTwister", "version": source.replace("tandemTwister", "").strip() or None}
    if source.lower() == "strkit":
        return {"name": "STRkit", "version": _header_value(header, "strkitVersion")}
    m = re.match(r"(STRdust|ATaRVa|vamos|Straglr|inquiSTR)[\s_-]*[vV]?(\d[\w.]*)?", source)
    if m:
        return {"name": m.group(1), "version": m.group(2)}
    m = re.match(r"(LongTR|HipSTR|GangSTR)(?:-v?(\d+(?:\.\d+)+))?", _header_value(header, "command") or "")
    if m:                                               # other builds name a commit instead of a version
        return {"name": m.group(1), "version": m.group(2)}
    if re.match(r"TREAT \((assembly|read)", source):
        return {"name": "TREAT", "version": None}
    if "REPID" in header.info and "REPCN" in header.formats and "ADSP" in header.formats:   # names no program
        return {"name": "ExpansionHunter", "version": None}
    return None


def _like_tandemtwister(header) -> bool:
    """A file without the source line, for example filtered or simulated, but with the fields of TandemTwister."""
    return "MOTIFS" in header.info and "MI" in header.formats and "CN" in header.formats


KNOWN = ("TandemTwister, TRGT, LongTR, STRdust, ATaRVa, STRkit, TREAT, vamos, Straglr, inquiSTR, HipSTR, ExpansionHunter "
         "and GangSTR")


def _unknown(header) -> str:
    source = _header_value(header, "source")
    made = f" Its header says that it was made by '{source[:80]}'." if source else ""
    return f"ProleTRact does not know the format of this VCF.{made} It reads the VCFs of {KNOWN}."


_lock = threading.Lock()
_checked: Dict[str, Tuple[int, int]] = {}


def _has_index(path: str) -> bool:
    return any(os.path.exists(path + x) for x in (".tbi", ".csi"))


def _repair(path: str, out: str) -> None:
    with open(path, "rb") as f:
        packed = f.read(2) == b"\x1f\x8b"
    opened = gzip.open if packed else open
    # ExpansionHunter does not declare the chromosomes, and bcftools does not sort without them
    declared, used = set(), {}
    with opened(path, "rt") as lines:
        for line in lines:
            if not line.startswith("#"):
                used[line.split("\t", 1)[0]] = None
            elif line.startswith("##contig="):
                declared.update(re.findall(r"[<,]ID=([^,>]+)", line))
    with opened(path, "rt") as lines, pysam.BGZFile(out, "w") as f:
        for line in lines:
            if line.startswith("#CHROM"):
                f.write("".join(f"##contig=<ID={c}>\n" for c in used if c.strip() and c not in declared).encode())
            f.write(_repaired_line(line).encode())


def _indexed(path: str, repair: bool = False) -> str:
    """The file itself if it has an index, otherwise a sorted and indexed copy in the cache of ProleTRact:
    some genotypers write the records in the order in which they are ready, without an index. With ``repair``
    always a copy, in which htslib can read each line."""
    if _has_index(path) and not repair:
        return path
    st = os.stat(path)
    folder = Path(os.environ.get("PROLETRACT_CACHE_DIR") or os.path.join(os.path.expanduser("~"), ".cache", "proletract")) / "sorted"
    stem = hashlib.sha1(os.path.abspath(path).encode()).hexdigest()[:20]
    out = folder / f"{stem}.{st.st_mtime_ns}-{st.st_size}.vcf.gz"
    with _lock:
        if out.exists() and _has_index(str(out)):
            return str(out)
        folder.mkdir(parents=True, exist_ok=True)
        tmp = folder / f"{stem}.{os.getpid()}.tmp.vcf.gz"
        fixed = folder / f"{stem}.{os.getpid()}.fixed.tmp.vcf.gz"
        try:
            if repair:
                _repair(path, str(fixed))
            pysam.bcftools.sort("-Oz", "-o", str(tmp), "-T", str(folder / f"{stem}.{os.getpid()}.parts"), str(fixed) if repair else path, catch_stdout=False)
            pysam.tabix_index(str(tmp), preset="vcf", force=True)
            os.replace(str(tmp) + ".tbi", str(out) + ".tbi")
            os.replace(tmp, out)
        finally:
            for x in (tmp, Path(str(tmp) + ".tbi"), fixed):
                x.unlink(missing_ok=True)
        for old in folder.glob(f"{stem}.*"):     # copies of earlier versions of the same file
            if old.name.endswith((".vcf.gz", ".vcf.gz.tbi")) and not old.name.startswith(out.name) and ".tmp." not in old.name:
                old.unlink(missing_ok=True)
    return str(out)


def _check_samples(vcf, name: str) -> None:
    n = len(vcf.header.samples)
    if n > 1:
        raise ValueError(f"This {name} file has {n} samples. ProleTRact reads one sample per file: split it with "
                         "'bcftools +split merged.vcf.gz -Oz -o folder', then load the folder as a cohort.")
    if not n:
        raise ValueError(f"This {name} file has no sample.")


def _check_trgt(path: str, vcf) -> None:
    """Refuse the TRGT files that would be shown wrong."""
    st = os.stat(path)
    if _checked.get(path) == (st.st_mtime_ns, st.st_size):
        return
    for rec in vcf:
        s = rec.samples[0] if len(rec.samples) else None
        called = sorted(a for a in (s["GT"] if s else ()) or () if a is not None)
        lengths = _values(s["AL"]) if called and "AL" in s.keys() else []
        if len(lengths) != len(called) or None in lengths:
            continue
        # the alleles have the base before the repeat, AL does not count it
        if any(len(rec.alleles[a]) - 1 != int(n) for a, n in zip(called, lengths)):
            raise ValueError("The alleles of this TRGT file do not begin with the base before the repeat. "
                             "Genotype the sample again with TRGT 1.0 or newer.")
        break
    _checked[path] = (st.st_mtime_ns, st.st_size)


def command_line(header) -> Optional[str]:
    """The command of the run, from the header."""
    return next((v for v in (_header_value(header, k) for k in ("command", "trgtCommand", "vamosCommand")) if v), None)


def caller_label(header) -> Optional[str]:
    """'TRGT 5.1.0' or 'TandemTwister v0.8.1'."""
    c = caller(header)
    return " ".join(x for x in (c["name"], c["version"]) if x) if c else None


def open_vcf(path: str):
    """Open a VCF of a tandem repeat genotyper. Use this instead of pysam.VariantFile."""
    path = str(path)
    level = pysam.set_verbosity(0)      # htslib warns about each file without an index
    try:
        vcf = pysam.VariantFile(path)
        name = (caller(vcf.header) or {}).get("name")
        if name == "TandemTwister" or name is None and _like_tandemtwister(vcf.header):
            return vcf
        try:
            if name is None:
                raise ValueError(_unknown(vcf.header))
            _check_samples(vcf, name)
            if name == "TRGT":
                _check_trgt(path, vcf)
        finally:
            vcf.close()
        if name == "TRGT":
            return TrgtFile(pysam.VariantFile(_indexed(path)))
        return CallerFile(pysam.VariantFile(_indexed(path, repair=name in ("vamos", "Straglr", "inquiSTR", "ExpansionHunter"))), name)
    finally:
        pysam.set_verbosity(level)


# ---------------------------------------------------------------- reads of TRGT

MAX_UNINDEXED_BAM = 1_000_000_000
_offsets: Dict[Tuple[str, int, int], Dict[str, List[int]]] = {}


def spanning_bam(vcf_path: str) -> Optional[str]:
    """The reads that TRGT writes next to the VCF (<output>.spanning.bam), also after sorting."""
    stem = re.sub(r"\.(vcf\.b?gz|vcf|bcf)$", "", str(vcf_path))
    for s in dict.fromkeys((stem, re.sub(r"[._-]sort(ed)?$", "", stem))):
        for end in (".spanning.sorted.bam", ".spanning.bam", ".sorted.spanning.bam"):
            if os.path.isfile(s + end):
                return s + end
    return None


def _reads_of_locus(path: str, rec: TrgtRecord) -> Iterator[Any]:
    with pysam.AlignmentFile(path, "rb", check_sq=False) as bam:
        if bam.has_index():
            for r in bam.fetch(rec.chrom, max(0, rec.pos - 1), rec.stop + 1):
                if r.has_tag("TR") and r.get_tag("TR") == rec.name:
                    yield r
            return
        st = os.stat(path)
        key = (path, st.st_mtime_ns, st.st_size)
        if st.st_size > MAX_UNINDEXED_BAM:
            raise ValueError(f"{os.path.basename(path)} has no index. Run 'samtools sort -o {os.path.basename(path)[:-4]}.sorted.bam "
                             f"{os.path.basename(path)}' and 'samtools index' on the result, next to the VCF.")
        with _lock:
            if key not in _offsets:
                offsets: Dict[str, List[int]] = {}
                at = bam.tell()
                for r in bam:
                    if r.has_tag("TR"):
                        offsets.setdefault(str(r.get_tag("TR")), []).append(at)
                    at = bam.tell()
                if len(_offsets) > 4:
                    _offsets.pop(next(iter(_offsets)))
                _offsets[key] = offsets
        for at in _offsets[key].get(rec.name or "", []):
            bam.seek(at)
            yield next(bam)


def _cut_like(seq: str, allele: str, copies: List[Tuple[int, int, int]], motifs: List[str]) -> List[Tuple[int, int, int]]:
    """Copies of the motifs in a read: those of its allele where the bases are the same, cut anew between them."""
    n = min(len(seq), len(allele))
    left = next((i for i in range(n) if seq[i] != allele[i]), n)
    right = next((i for i in range(n - left) if seq[-1 - i] != allele[-1 - i]), n - left)
    head = [c for c in copies if c[2] <= left]
    tail = [c for c in copies if c[1] >= len(allele) - right and c[1] >= (head[-1][2] if head else 0)]
    shift = len(seq) - len(allele)
    a = head[-1][2] if head else 0
    b = tail[0][1] + shift if tail else len(seq)
    if b < a:
        return segment(seq, motifs)
    return head + [(k, a + s, a + e) for k, s, e in segment(seq[a:b], motifs)] + [(k, s + shift, e + shift) for k, s, e in tail]


def trgt_reads(path: str, rec: TrgtRecord, per_group: int = 100) -> Dict[str, Any]:
    """Reads of one locus from the BAM file of TRGT, in the form of ``somatic.region_reads``."""
    sample = rec.samples[0] if rec.samples else None
    gt = sample["GT"] if sample else ()
    order = sorted(range(len(gt)), key=lambda i: (gt[i] is None, gt[i] or 0))   # AL counts the alleles by index
    groups: Dict[str, List[Dict[str, Any]]] = {}
    for r in _reads_of_locus(path, rec):
        seq = (r.query_sequence or "").upper()
        if not seq or not r.has_tag("FL"):
            continue
        left, right = (int(x) for x in r.get_tag("FL"))
        end = len(seq) - right
        al = int(r.get_tag("AL")) if r.has_tag("AL") else -1
        spans = left > 0 and right > 0
        key = "ends" if not spans else str(order[al] + 1) if 0 <= al < len(order) else "."
        # one value for each CpG of the read (0-255), here only those in the repeat
        level = list(r.get_tag("MC")) if r.has_tag("MC") else []
        sites = [m.start() for m in re.finditer("CG", seq)]
        inside = [v for v, i in zip(level, sites) if left <= i < end] if len(level) == len(sites) else []
        quality = list(r.query_qualities or [])[left:end]
        groups.setdefault(key, []).append({
            "read": r.query_name, "status": "spanning" if spans else "ends_in_repeat", "length": end - left,
            "side": None if spans else "left" if left else "right",
            "sequence": seq[left - 1:end] if spans else seq[left:end],
            "haplotype": int(r.get_tag("HP")) if r.has_tag("HP") else None, "strand": "-" if r.is_reverse else "+",
            "mapq": r.mapping_quality, "base_quality": round(sum(quality) / len(quality), 1) if quality else None, "read_length": None,
            "methylation": round(sum(inside) / len(inside) / 255, 4) if inside else None, "cpgs": len(inside) if inside else None,
        })
    out = []
    unit = min((len(m) for m in rec.motifs), default=1)
    known: Dict[Tuple[str, str], List[Tuple[int, int, int]]] = {}
    for key in sorted(groups):
        rows = sorted(groups[key], key=lambda x: (-x["length"], x["read"]))
        i = int(key) - 1 if key.isdigit() else None
        allele = sample.alleles[i] if i is not None else None
        allele = allele.upper() if allele else None
        n = max(1, per_group)
        kept = rows if len(rows) <= n else [rows[round(j * (len(rows) - 1) / max(1, n - 1))] for j in range(n)]
        for x in kept:
            anchor = 0 if key == "ends" else 1
            bases = x["sequence"][anchor:]
            if (key, bases) not in known:
                known[key, bases] = _cut_like(bases, allele[1:], sample.copies(i), rec.motifs) if allele else segment(bases, rec.motifs)
            copies = known[key, bases]
            x["spans"] = "_".join(f"({a + 1 + anchor}-{b + anchor})" for _, a, b in copies)
            x["motif_ids"] = [str(k) for k, _, _ in copies]
            x["identical"] = x["sequence"] == allele if allele else None
        out.append({"key": key, "total": len(rows), "reads": kept,
                    "identical": sum(x["sequence"] == allele for x in rows) if allele else None,
                    "within_one_motif": sum(abs(len(x["sequence"]) - len(allele)) <= unit for x in rows) if allele else None})
    return {"has_sequences": True, "motifs": rec.motifs, "groups": out}
