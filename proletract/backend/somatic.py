"""
TandemTwister v0.6.0 side tables: the somatic table, the error model and the molecule table.

TandemTwister >= v0.6.0 writes, next to ``<output>.vcf.gz``:

* ``<output>.somatic.tsv.gz``  (``tandemtwister somatic``) one row per copy of each repeat:
  inherited length, the reads with another length, the fraction of changed reads with its
  95% interval, p and q, and a status (``mosaic``, ``not_mosaic`` or why it was not tested).
  The VCF of a somatic run holds only the two inherited alleles.
* ``<output>.error_model.tsv`` the learned sequencing errors (rate per motif size, repeat
  length, size and direction of the change), the wrong-haplotype-tag rate and the factors per
  kind of read (strand x base quality).
* ``<output>.molecules.tsv.gz`` (``-mol true``, germline and somatic) one row per read: the
  repeat length in the read, the haplotype, and why a read was not used.

Column layouts follow TandemTwister v0.6.0 (src/SomaticModel.cpp, src/MoleculeTable.cpp).
"""
from __future__ import annotations

import gzip
import os
import re
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

SOMATIC_COLUMNS = ["region", "motif", "haplotype", "reads", "inherited_length", "status", "direction",
                   "min_change", "changed_reads", "fraction", "fraction_low", "fraction_high",
                   "changed_median", "changed_min", "changed_max", "expected_noise", "p", "q",
                   "like_other_haplotype", "lengths", "phasing", "read_kinds"]
MOLECULE_COLUMNS = ["region", "motifs", "read", "status", "length", "min_length", "units", "motif_path",
                    "haplotype", "phase_block", "phase", "strand", "mapq", "base_quality", "read_length"]
# added by TandemTwister >= 0.8.1 with -rs true, behind the columns above
READ_COLUMNS = MOLECULE_COLUMNS + ["allele", "sequence", "spans", "side", "methylation", "cpgs"]

# status -> (group, short label, plain-language explanation), wording after SOMATIC.md
STATUS_INFO: Dict[str, Tuple[str, str, str]] = {
    "mosaic": ("mosaic", "Mosaic",
               "More reads have a new length than sequencing errors can explain."),
    "not_mosaic": ("not_mosaic", "Not mosaic",
                   "Sequencing errors can explain all reads with another length."),
    "few_reads": ("not_tested", "Few reads", "Less than 10 reads of this copy, so it was not tested."),
    "not_phased": ("not_tested", "Not phased",
                   "The reads could not be separated into the two copies, so it was not tested."),
    "high_depth": ("not_tested", "High depth",
                   "Far more reads than usual: they probably come from several places of the genome."),
    "no_model": ("not_tested", "No error model",
                 "Not enough data to know the errors of such a repeat (mostly very long alleles)."),
    "no_normal": ("not_tested", "No normal",
                  "The normal sample has not enough reads here (tumour/normal runs only)."),
    "in_normal": ("probably_not", "In normal",
                  "The normal sample has the new length as well, so it is not tumour-specific."),
    "like_other_copy": ("probably_not", "Like other copy",
                        "The new length is the length of the other copy: the reads may carry the wrong "
                        "haplotype tag."),
    "uneven_copies": ("probably_not", "Uneven copies",
                      "One copy has far more reads than the other: the reads of both copies are probably mixed."),
    "both_copies": ("probably_not", "Both copies",
                    "Both copies have the same new length: a wrong tag or a typical error (CLR/ONT)."),
    "irregular": ("probably_not", "Irregular",
                  "Many reads have lengths that do not differ by whole motifs: errors (CLR/ONT)."),
}
GROUP_LABELS = {
    "mosaic": "Mosaic",
    "not_mosaic": "Not mosaic",
    "probably_not": "Changed reads, probably not mosaic",
    "not_tested": "Not tested",
}
PHASING_INFO = {
    "HP": "haplotype tags (HP) of a phased BAM",
    "length": "two clearly different lengths",
    "close": "two lengths less than 3 motifs apart: only shorter reads of the short copy and longer reads "
             "of the long copy can be tested",
    "same": "both copies have the same length",
    "haploid": "only one copy (e.g. chrX of a male sample)",
    "none": "could not be separated",
}
# molecule status -> used for the genotype?
MOLECULE_USED = {"spanning": True, "clipped_spanning": True}
MOLECULE_STATUS_INFO = {
    "spanning": "Spans the repeat",
    "clipped_spanning": "Spans the repeat after cutting a soft clip",
    "ends_in_repeat": "Ends inside the repeat: the allele may be longer",
    "partial": "Covers only part of the region",
    "low_mapq": "Mapping quality below -qs",
    "not_sampled": "Not among the reads sampled (-maxR)",
    "secondary": "Secondary alignment",
    "supplementary": "Supplementary alignment",
    "duplicate": "Duplicate",
    "qc_fail": "Failed QC",
    "not_cut": "Could not be cut at the repeat",
}
READ_KIND_LABELS = ["motif strand, BQ<28", "motif strand, BQ 28-35", "motif strand, BQ>=36",
                    "other strand, BQ<28", "other strand, BQ 28-35", "other strand, BQ>=36"]
MAX_SCATTER = 4000

_table_cache: Dict[Tuple[str, float, int], Dict[str, Any]] = {}
_mol_index_cache: Dict[Tuple[str, float, int], Dict[str, Tuple[int, int]]] = {}
_model_cache: Dict[Tuple[str, float, int], Dict[str, Any]] = {}


def _key(path: str) -> Tuple[str, float, int]:
    st = os.stat(path)
    return path, st.st_mtime, st.st_size


def _prefix(vcf_path: str) -> str:
    for ext in (".vcf.gz", ".vcf.bgz", ".vcf", ".bcf"):
        if vcf_path.endswith(ext):
            return vcf_path[: -len(ext)]
    return vcf_path


def companion_paths(vcf_path: str, overrides: Optional[Dict[str, Optional[str]]] = None) -> Dict[str, Optional[str]]:
    """Paths of the side tables of a VCF (``None`` if missing). ``overrides`` may set any of
    ``somatic``, ``error_model``, ``molecules`` to another file."""
    p = _prefix(vcf_path)
    found = {
        "somatic": p + ".somatic.tsv.gz",
        "error_model": p + ".error_model.tsv",
        "molecules": p + ".molecules.tsv.gz",
    }
    for k, v in (overrides or {}).items():
        if v:
            found[k] = v
    return {k: (v if v and os.path.isfile(v) else None) for k, v in found.items()}


def _flag(command: str, *names: str) -> Optional[str]:
    for n in names:
        m = re.search(r"(?:^|\s)" + re.escape(n) + r"\s+(\S+)", command)
        if m:
            return m.group(1)
    return None


def run_mode(command: Optional[str]) -> Dict[str, Any]:
    """What a TandemTwister ``##command`` line says about the run."""
    if not command:
        return {"subcommand": None}
    m = re.search(r"tandemtwister\S*\s+(germline|somatic|assembly)\b", command, re.I)
    sub = m.group(1).lower() if m else None
    rt = _flag(command, "-rt", "--reads_type")
    hpm = _flag(command, "-hpm", "--homopolymer_model")
    long_noisy = (rt or "CCS").upper() in ("ONT", "CLR")
    return {
        "subcommand": sub,
        "reads_type": rt,
        "tumour_normal": _flag(command, "-nm", "--normal") is not None,
        "normal_table": _flag(command, "-nm", "--normal"),
        "background": _flag(command, "-bg", "--background"),
        "error_model_input": _flag(command, "-em", "--error_model"),
        "somatic_p": _flag(command, "-sp", "--somatic_p"),
        "tagged_bam": (_flag(command, "-btg", "--bamIsTagged") or "").lower() in ("1", "true"),
        "homopolymer_model": (hpm.lower() in ("1", "true")) if hpm else long_noisy,
        "molecules": (_flag(command, "-mol", "--molecules") or "").lower() in ("1", "true"),
        "max_reads": _flag(command, "-maxR", "--maxReadsInRegion"),
    }


def _num(v: str) -> Optional[float]:
    if v in ("", "."):
        return None
    try:
        f = float(v)
    except ValueError:
        return None
    return int(f) if f.is_integer() and "." not in v and "e" not in v.lower() else f


def _parse_lengths(v: str) -> List[List[int]]:
    if v in ("", "."):
        return []
    out = []
    for item in v.split(","):
        L, _, n = item.partition(":")
        try:
            out.append([int(L), int(n)])
        except ValueError:
            continue
    return out


def _parse_kinds(v: str) -> List[Dict[str, Any]]:
    if v in ("", "."):
        return []
    out = []
    for item in v.split(","):
        L, _, counts = item.partition(":")
        try:
            out.append({"length": int(L), "counts": [int(x) for x in counts.split(".")]})
        except ValueError:
            continue
    return out


def parse_somatic_row(line: str) -> Optional[Dict[str, Any]]:
    f = line.rstrip("\n").split("\t")
    if len(f) != len(SOMATIC_COLUMNS):
        return None
    status = f[5]
    group, label, explanation = STATUS_INFO.get(status, ("not_tested", status, "Unknown status."))
    return {
        "region": f[0],
        "motif": f[1],
        "haplotype": int(f[2]) if f[2].lstrip("-").isdigit() else f[2],
        "reads": _num(f[3]) or 0,
        "inherited_length": _num(f[4]),
        "status": status,
        "status_group": group,
        "status_label": label,
        "status_explanation": explanation,
        "direction": None if f[6] == "." else f[6],
        "min_change": _num(f[7]),
        "changed_reads": _num(f[8]) or 0,
        "fraction": _num(f[9]),
        "fraction_low": _num(f[10]),
        "fraction_high": _num(f[11]),
        "changed_median": _num(f[12]),
        "changed_min": _num(f[13]),
        "changed_max": _num(f[14]),
        "expected_noise": _num(f[15]),
        "p": _num(f[16]),
        "q": _num(f[17]),
        "like_other_haplotype": None if f[18] == "." else f[18] == "yes",
        "lengths": _parse_lengths(f[19]),
        "phasing": f[20],
        "phasing_explanation": PHASING_INFO.get(f[20]),
        "read_kinds": _parse_kinds(f[21]),
    }


def _open_text(path: str):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def read_somatic_table(path: str) -> Dict[str, Any]:
    """{'by_region': {region: [rows by haplotype]}, 'rows': n, 'bad_lines': n}; cached by mtime."""
    key = _key(path)
    if key in _table_cache:
        return _table_cache[key]
    by_region: Dict[str, List[Dict[str, Any]]] = {}
    bad = 0
    with _open_text(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            row = parse_somatic_row(line)
            if row is None:
                bad += 1
                continue
            by_region.setdefault(row["region"], []).append(row)
    for rows in by_region.values():
        rows.sort(key=lambda r: r["haplotype"] if isinstance(r["haplotype"], int) else 99)
    for k in [k for k in _table_cache if k[0] == path]:
        del _table_cache[k]
    res = {"by_region": by_region, "rows": sum(len(v) for v in by_region.values()), "bad_lines": bad}
    _table_cache[key] = res
    return res


_REGION = re.compile(r"^([^:]+):(\d+)-(\d+)$")


def _split_region(r: str) -> Optional[Tuple[str, int, int]]:
    m = _REGION.match(r)
    return (m.group(1), int(m.group(2)), int(m.group(3))) if m else None


def region_rows(path: str, region_id: str, chrom: Optional[str] = None, start0: Optional[int] = None,
                end: Optional[int] = None) -> List[Dict[str, Any]]:
    """Rows of one locus. The table uses the VCF ID (``chr:start-end``, BED coordinates) as the
    region; if the ID does not match, the row with the largest overlap is used."""
    table = read_somatic_table(path)["by_region"]
    if region_id in table:
        return table[region_id]
    if chrom is None or start0 is None or end is None:
        return []
    best, best_ov = None, 0
    for r in table:
        s = _split_region(r)
        if not s or s[0] != chrom:
            continue
        ov = min(s[2], end) - max(s[1], start0)
        if ov > best_ov:
            best, best_ov = r, ov
    return table[best] if best else []


def somatic_summary(path: str, annotate: Optional[Callable[[str, int, int], Optional[Dict[str, Any]]]] = None
                    ) -> Dict[str, Any]:
    """Genome-wide summary: status counts, the mosaic copies, points for a fraction / q plot."""
    t = read_somatic_table(path)
    status_counts: Dict[str, int] = {}
    group_counts: Dict[str, int] = {g: 0 for g in GROUP_LABELS}
    phasing_counts: Dict[str, int] = {}
    direction_counts = {"longer": 0, "shorter": 0}
    mosaic: List[Dict[str, Any]] = []
    flagged: List[Dict[str, Any]] = []
    points: List[Dict[str, Any]] = []
    loci = len(t["by_region"])
    for region, rows in t["by_region"].items():
        s = _split_region(region)
        ann = annotate(s[0], s[1], s[2]) if (annotate and s) else None
        for r in rows:
            status_counts[r["status"]] = status_counts.get(r["status"], 0) + 1
            group_counts[r["status_group"]] = group_counts.get(r["status_group"], 0) + 1
            phasing_counts[r["phasing"]] = phasing_counts.get(r["phasing"], 0) + 1
            brief = {k: r[k] for k in ("region", "motif", "haplotype", "reads", "inherited_length", "status",
                                       "status_label", "status_group", "direction", "changed_reads", "fraction",
                                       "fraction_low", "fraction_high", "changed_median", "changed_min",
                                       "changed_max", "p", "q", "phasing")}
            brief["gene"] = ann.get("gene") if ann else None
            if r["status"] == "mosaic":
                mosaic.append(brief)
                if r["direction"] in direction_counts:
                    direction_counts[r["direction"]] += 1
            elif r["status_group"] == "probably_not":
                flagged.append(brief)
            if r["changed_reads"] and r["fraction"] is not None and r["q"] is not None:
                points.append({"region": region, "haplotype": r["haplotype"], "fraction": r["fraction"],
                               "p": r["p"], "q": r["q"], "status": r["status"], "status_group": r["status_group"],
                               "direction": r["direction"], "gene": brief["gene"],
                               "motif_size": len(r["motif"])})
    mosaic.sort(key=lambda r: (r["q"] if r["q"] is not None else 1, -(r["fraction"] or 0)))
    flagged.sort(key=lambda r: -(r["fraction"] or 0))
    truncated = len(points) > MAX_SCATTER
    if truncated:  # keep every mosaic / flagged point and the smallest q of the rest
        keep = [p for p in points if p["status"] != "not_mosaic"]
        rest = sorted((p for p in points if p["status"] == "not_mosaic"), key=lambda p: p["q"])
        points = keep + rest[: max(0, MAX_SCATTER - len(keep))]
    tested = status_counts.get("mosaic", 0) + status_counts.get("not_mosaic", 0)
    return {
        "loci": loci,
        "copies": t["rows"],
        "tested": tested,
        "bad_lines": t["bad_lines"],
        "status_counts": status_counts,
        "group_counts": group_counts,
        "group_labels": GROUP_LABELS,
        "status_info": {k: {"group": g, "label": l, "explanation": e} for k, (g, l, e) in STATUS_INFO.items()},
        "phasing_counts": phasing_counts,
        "direction_counts": direction_counts,
        "mosaic": mosaic,
        "flagged": flagged[:200],
        "points": points,
        "points_truncated": truncated,
    }


def read_error_model(path: str) -> Dict[str, Any]:
    key = _key(path)
    if key in _model_cache:
        return _model_cache[key]
    rates, kinds = [], []
    wrong_tags = None
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if f[0] == "wrong_tags" and len(f) >= 4:
                wrong_tags = {"rate": _num(f[1]), "rho": _num(f[2]), "haplotypes": _num(f[3])}
            elif f[0] == "kinds" and len(f) >= 3:
                kinds.append({"motif_size": f[1], "units_group": f[2],
                              "factors": [_num(x) for x in f[3:]]})
            elif len(f) >= 7:
                rates.append({"motif_size": f[0], "inherited_length": f[1], "units": _num(f[2]),
                              "direction": f[3], "error_rate": _num(f[4]), "rho": _num(f[5]),
                              "haplotypes": _num(f[6])})
    res = {"rates": rates, "wrong_tags": wrong_tags, "kinds": kinds, "kind_labels": READ_KIND_LABELS,
           "motif_sizes": sorted({r["motif_size"] for r in rates}, key=_size_key),
           "length_classes": sorted({r["inherited_length"] for r in rates}, key=_len_key),
           "units": sorted({r["units"] for r in rates if r["units"] is not None})}
    _model_cache[key] = res
    return res


def _size_key(s: str) -> Tuple[int, str]:
    m = re.match(r"(\d+)", s)
    return (int(m.group(1)) if m else 99, s)


def _len_key(s: str) -> int:
    m = re.match(r"(\d+)", s)
    return int(m.group(1)) if m else 10 ** 9


def _molecule_index(path: str) -> Dict[str, Tuple[int, int]]:
    """region -> (BGZF virtual offset of its first row, number of rows). TandemTwister writes the
    rows of a region together, so one pass gives a seekable index for whole-genome tables."""
    key = _key(path)
    if key in _mol_index_cache:
        return _mol_index_cache[key]
    from pysam.libcbgzf import BGZFile
    idx: Dict[str, Tuple[int, int]] = {}
    with BGZFile(path, "rb") as fh:
        while True:
            off = fh.tell()
            line = fh.readline()
            if not line:
                break
            if line.startswith(b"#"):
                continue
            region = line.split(b"\t", 1)[0].decode()
            if region in idx:
                start, n = idx[region]
                idx[region] = (start, n + 1)
            else:
                idx[region] = (off, 1)
    for k in [k for k in _mol_index_cache if k[0] == path]:
        del _mol_index_cache[k]
    _mol_index_cache[key] = idx
    return idx


def region_molecules(path: str, region_id: str, limit: int = 2000) -> Dict[str, Any]:
    """Reads of one locus from the molecule table, with counts per status."""
    from pysam.libcbgzf import BGZFile
    idx = _molecule_index(path)
    if region_id not in idx:
        return {"reads": [], "status_counts": {}, "total": 0, "truncated": False}
    off, n = idx[region_id]
    reads, counts = [], {}
    with BGZFile(path, "rb") as fh:
        fh.seek(off)
        seen = 0
        while seen < n:
            line = fh.readline()
            if not line:
                break
            f = line.decode().rstrip("\n").split("\t")
            if f[0] != region_id:
                continue  # rows of a region were not contiguous (should not happen)
            seen += 1
            if len(f) < len(MOLECULE_COLUMNS):
                continue
            counts[f[3]] = counts.get(f[3], 0) + 1
            if len(reads) < limit:
                reads.append({
                    "read": f[2], "status": f[3], "used": MOLECULE_USED.get(f[3], False),
                    "length": _num(f[4]), "min_length": _num(f[5]), "units": _num(f[6]),
                    "motif_path": None if f[7] == "." else f[7],
                    "haplotype": _num(f[8]), "phase_block": _num(f[9]), "phase": _num(f[10]),
                    "strand": f[11], "mapq": _num(f[12]), "base_quality": _num(f[13]),
                    "read_length": _num(f[14]),
                })
    return {"reads": reads, "status_counts": counts, "total": n, "truncated": n > len(reads),
            "status_info": MOLECULE_STATUS_INFO}


def _spread(rows: List[Any], n: int) -> List[Any]:
    """At most n rows, evenly spaced, the first and the last one included."""
    if len(rows) <= n:
        return rows
    if n < 2:
        return rows[:n]
    return [rows[round(i * (len(rows) - 1) / (n - 1))] for i in range(n)]


def _motifs_in_read(f: Dict[str, str]) -> Tuple[str, List[str]]:
    """Positions and motif ids of a read. In noisy reads a copy can lie behind the last base: it is left out."""
    ids = [i for run in f["motif_path"].split(",") if "x" in run for i in [run.split("x")[0]] * int(run.split("x")[1])]
    spans = [] if f["spans"] == "." else f["spans"].split("_")
    kept = [(s, i) for s, i in zip(spans, ids) if int(s.strip("()").split("-")[1]) <= len(f["sequence"])]
    return "_".join(s for s, _ in kept), [i for _, i in kept]


def region_reads(path: str, region_id: str, alleles: Sequence[Optional[str]] = (), per_group: int = 100) -> Dict[str, Any]:
    """
    Reads of one locus with their bases (``-rs true``), in groups: the allele of the VCF they
    support ("1", "2", or "1,2" if there is only one), "." (used, but put to no allele) and "ends"
    (they end inside the repeat). ``alleles`` are the two allele sequences of the VCF record. A group with
    more than ``per_group`` reads is thinned out evenly by length; the counts are of all reads.
    """
    from pysam.libcbgzf import BGZFile
    with BGZFile(path, "rb") as fh:
        header = fh.readline().decode().lstrip("#").rstrip("\n").split("\t")
    if header[:len(READ_COLUMNS)] != READ_COLUMNS:
        return {"has_sequences": False, "motifs": [], "groups": []}
    off, n = _molecule_index(path).get(region_id, (0, 0))
    groups: Dict[str, List[Dict[str, Any]]] = {}
    motifs: List[str] = []
    with BGZFile(path, "rb") as fh:
        fh.seek(off)
        for _ in range(n):
            f = dict(zip(READ_COLUMNS, fh.readline().decode().rstrip("\n").split("\t")))
            motifs = f["motifs"].split(",")
            if f["sequence"] == ".":
                continue
            groups.setdefault("ends" if f["length"] == "." else f["allele"], []).append(f)
    out = []
    for key in sorted(groups, key=lambda k: (["1", "1,2", "2", ".", "ends"].index(k) if k in ("1", "1,2", "2", ".", "ends") else 9)):
        rows = groups[key]
        size = "min_length" if key == "ends" else "length"
        rows.sort(key=lambda f: (-int(f[size]), f["read"]))
        index = {"1": 0, "1,2": 0, "2": 1}.get(key)
        allele = alleles[index] if index is not None and index < len(alleles) else None
        reads = [{
            "read": f["read"], "status": f["status"], "length": int(f[size]), "side": None if f["side"] == "." else f["side"],
            "sequence": f["sequence"], **dict(zip(("spans", "motif_ids"), _motifs_in_read(f))),
            "haplotype": _num(f["haplotype"]), "strand": f["strand"], "mapq": _num(f["mapq"]), "base_quality": _num(f["base_quality"]),
            "read_length": _num(f["read_length"]), "methylation": _num(f["methylation"]), "cpgs": _num(f["cpgs"]),
            "identical": f["sequence"] == allele if allele else None,
        } for f in _spread(rows, max(1, per_group))]
        unit = min((len(m) for m in motifs), default=1)
        out.append({
            "key": key, "total": len(rows), "reads": reads,
            "identical": sum(f["sequence"] == allele for f in rows) if allele else None,
            "within_one_motif": sum(abs(len(f["sequence"]) - len(allele)) <= unit for f in rows) if allele else None,
        })
    return {"has_sequences": True, "motifs": motifs, "groups": out}
