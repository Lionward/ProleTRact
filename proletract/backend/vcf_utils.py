"""
Small, dependency-light helpers for reading TandemTwister VCF records.

Kept separate from main.py so they can be unit tested without FastAPI.
"""
import re
from typing import Any, List, Optional, Tuple

try:
    from .callers import caller, caller_label, command_line
except ImportError:  # running main.py from the backend folder
    from callers import caller, caller_label, command_line  # type: ignore

_REGION_RE = re.compile(r"^\s*([^:\s]+):([\d,]+)-([\d,]+)\s*$")


def parse_region(region: str) -> Optional[Tuple[str, int, int]]:
    """Parse 'chr:start-end' (1-based, inclusive) -> (chrom, start, end) or None."""
    m = _REGION_RE.match(region or "")
    if not m:
        return None
    return m.group(1), int(m.group(2).replace(",", "")), int(m.group(3).replace(",", ""))


def fetch_record(vcf, region: str):
    """
    Return the record that *exactly* matches region ``chr:pos-stop``.

    ``vcf.fetch(region)`` yields every record that overlaps the window, so
    simply taking the first one returns the wrong locus when TRs are adjacent
    or nested. We prefer an exact (pos, stop) match, then the record with the
    largest overlap, so free-text regions (e.g. from gene search) still work.
    """
    parsed = parse_region(region)
    if parsed is None:
        return next(iter(vcf.fetch(region=region)), None)
    chrom, start, end = parsed
    best, best_ov = None, -1
    try:
        it = vcf.fetch(chrom, max(0, start - 1), end)
    except ValueError:
        return None
    for rec in it:
        if rec.pos == start and rec.stop == end:
            return rec
        ov = min(rec.stop, end) - max(rec.pos, start)
        if ov > best_ov:
            best, best_ov = rec, ov
    return best


def fmt_get(sample, key: str) -> Any:
    """FORMAT value or None. pysam raises for keys the header does not define
    (e.g. DP in TandemTwister assembly VCFs, MF without -meth)."""
    try:
        if key not in sample.keys():
            return None
        return sample[key]
    except (KeyError, ValueError):
        return None


def info_get(rec, key: str) -> Any:
    try:
        return rec.info.get(key)
    except (KeyError, ValueError):
        return None


def as_list(value: Any) -> List[Any]:
    if value is None:
        return []
    if isinstance(value, (tuple, list)):
        return list(value)
    return [value]


def motif_list(rec) -> List[str]:
    return [str(m) for m in hap_values(info_get(rec, "MOTIFS")) if m]


def split_ids(value: Any) -> List[str]:
    """MI / MOTIF_IDs_REF value (string 'a_b_c' or tuple) -> ['a','b','c']."""
    if value is None:
        return []
    if isinstance(value, (tuple, list)):
        value = "_".join(str(x) for x in value if x is not None)
    s = str(value)
    if s in ("", "."):
        return []
    return s.split("_")


def hap_values(value: Any) -> List[Any]:
    """
    Per-allele FORMAT value -> list of raw values.

    TandemTwister declares CN/MI/SP/DP/MF/MC/MR as Number=1,Type=String and
    joins the alleles with ','. pysam splits such strings into a tuple, but
    other readers (or older pysam) may hand back the joined string, so split
    it here as well. SP/MI themselves never contain ','.
    """
    if isinstance(value, str) and "," in value:
        return value.split(",")
    return as_list(value)


def per_hap(value: Any, ploidy: int) -> List[Any]:
    """
    Split a per-allele FORMAT value into one entry per haplotype.

    For a diploid call with a single value (TandemTwister writes one MI/SP/DP
    for homozygous calls) the value applies to both haplotypes.
    """
    vals = hap_values(value)
    if ploidy == 1:
        return [vals[0] if vals else None]
    if len(vals) == 0:
        return [None, None]
    if len(vals) == 1:
        return [vals[0], vals[0]]
    return [vals[0], vals[1]]


def genotype(sample) -> Tuple[List[Optional[int]], bool]:
    """Return (allele indices with None for missing, phased flag)."""
    gt = fmt_get(sample, "GT")
    if gt is None:
        return [None], False
    alleles = list(gt) if isinstance(gt, (tuple, list)) else [gt]
    if not alleles:
        alleles = [None]
    phased = bool(getattr(sample, "phased", False)) and len(alleles) > 1
    return alleles, phased


def gt_string(alleles: List[Optional[int]]) -> str:
    """Unphased display string; missing alleles are '.'."""
    return "/".join("." if a is None else str(a) for a in alleles)


def allele_seq(rec, idx: Optional[int]) -> Optional[str]:
    """Sequence for allele index into the *original* allele list (REF=0)."""
    if idx is None:
        return None
    alleles = rec.alleles or ()
    if 0 <= idx < len(alleles):
        seq = alleles[idx]
        if seq in (None, ".", "*"):
            return None
        return seq
    return None


def alts_per_haplotype(header) -> bool:
    """
    True for VCFs of TandemTwister before v0.4.0 (including the early "v2.0.1"
    builds). They list one ALT per haplotype, and GT only says whether the
    *copy number* differs from the reference: GT 0 can come with an ALT that
    is not REF, and in a 0/1 call the second ALT is haplotype 2.
    """
    m = re.match(r"v?(\d+)\.(\d+)", tt_version(header) or "")
    if not m:
        return False
    major, minor = int(m.group(1)), int(m.group(2))
    return (major, minor) == (2, 0) or (major == 0 and minor < 4)


def sample_seqs(rec, alleles: List[Optional[int]], per_haplotype: bool) -> List[Optional[str]]:
    """
    Sequence of each haplotype (None = no call). An allele equal to the
    reference (GT 0, or ALT '.') gives REF.

    With ``per_haplotype`` (see alts_per_haplotype) and an ALT that GT does not
    refer to, haplotype i is the i-th ALT. Otherwise GT decides.
    """
    alts = rec.alts or ()
    if per_haplotype and len(alts) == len(alleles):
        used = set(alleles)
        if any(i not in used for i in range(1, len(alts) + 1)):
            return [None if a is None else (rec.ref if s in (None, ".", "*") else s)
                    for a, s in zip(alleles, alts)]
    return [None if a is None else (allele_seq(rec, a) or rec.ref) for a in alleles]


def to_number(value: Any) -> Optional[float]:
    if value is None or value == ".":
        return None
    try:
        f = float(value)
    except (TypeError, ValueError):
        return None
    return int(f) if f.is_integer() else f


def sample_cn_max(rec) -> float:
    """Max copy number across the sample's haplotypes (reference CN excluded)."""
    best = 0.0
    try:
        sample = rec.samples[0]
        about = getattr(sample, "about_copies", None)    # other callers: the exact number needs the alleles to be cut
        for c in about() if about else hap_values(fmt_get(sample, "CN")):
            n = to_number(c)
            if n is not None:
                best = max(best, float(n))
    except Exception:
        pass
    return best


_ID_RE = re.compile(r"^([^:]+):(\d+)-(\d+)$")


def tr_interval(rec) -> Tuple[str, int, int]:
    """
    Repeat interval in BED coordinates (0-based start, end exclusive).

    TandemTwister writes the catalog interval as ID (``chrom:start-end``, BED
    coordinates) and this is stable across versions. POS is not: since v0.4.0
    POS is the anchor base before the repeat (= BED start), in v0.1-v0.3 it
    was one base further right. REF/ALT always start with the anchor base.
    """
    m = _ID_RE.match(rec.id or "")
    if m and m.group(1) == rec.chrom:
        return rec.chrom, int(m.group(2)), int(m.group(3))
    # No usable ID: REF = anchor base + repeat, so the repeat starts after POS.
    return rec.chrom, rec.pos, rec.stop


def tt_version(header) -> Optional[str]:
    """'v0.4.0' from '##source=tandemTwisterv0.4.0' (None if not TandemTwister)."""
    try:
        for rec in header.records:
            if rec.key == "source" and rec.value and "tandemTwister" in rec.value:
                v = rec.value.replace("tandemTwister", "").strip()
                return v or None
    except Exception:
        pass
    return None


def methylation(sample, ploidy: int) -> Optional[List[Optional[dict]]]:
    """
    Per-allele CpG methylation written by TandemTwister >= v0.4.0 with -meth:
    MF (mean 5mC probability, '.' if no CpG call), MC (CpG calls), MR (reads).
    Returns None when the record has no methylation fields.
    """
    try:
        keys = set(sample.keys())
    except Exception:
        return None
    if "MF" not in keys:
        return None
    mf = per_hap(fmt_get(sample, "MF"), ploidy)
    mc = per_hap(fmt_get(sample, "MC"), ploidy) if "MC" in keys else [None] * len(mf)
    mr = per_hap(fmt_get(sample, "MR"), ploidy) if "MR" in keys else [None] * len(mf)
    out = []
    for f, c, r in zip(mf, mc, mr):
        out.append({"mean_5mC": to_number(f), "cpg_calls": to_number(c), "reads": to_number(r)})
    return out


def filters(rec) -> List[str]:
    try:
        return list(rec.filter.keys())
    except Exception:
        return []


_SEX_RE = re.compile(r"(?:^|\s)(?:-s|--sex)\s+(\S+)")
_KARYOTYPE_RE = re.compile(r"(?:^|\s)(?:-k|--karyotype)[\s=]+(\S+)")


def sample_sex(header) -> Optional[str]:
    """
    'male' / 'female' from the command: -s/--sex of TandemTwister, --karyotype of TRGT.
    TandemTwister writes chrX/chrY calls of males as diploid GTs (e.g. 1/1),
    so the viewer needs the sex to show them as hemizygous.
    """
    command = command_line(header) or ""
    if (caller(header) or {}).get("name") not in (None, "TandemTwister", "TRGT"):
        return None      # -s is the sample name in vamos; LongTR and STRdust write haploid calls where they are told to
    m = _KARYOTYPE_RE.search(command) if "trgt" in command.lower() else _SEX_RE.search(command)
    v = m.group(1).lower() if m else None
    return {"1": "male", "male": "male", "m": "male", "xy": "male",
            "0": "female", "female": "female", "f": "female", "xx": "female"}.get(v)


# GRCh38 pseudo-autosomal regions (1-based, inclusive)
_PAR_HG38 = {
    "chrX": [(10001, 2781479), (155701383, 156030895)],
    "chrY": [(10001, 2781479), (56887903, 57217415)],
}


def is_hemizygous_locus(chrom: str, pos: int, sex: Optional[str]) -> bool:
    if sex != "male":
        return False
    c = chrom if chrom.startswith("chr") else f"chr{chrom}"
    if c not in ("chrX", "chrY"):
        return False
    return not any(s <= pos <= e for s, e in _PAR_HG38.get(c, []))


def is_somatic_run(header) -> bool:
    """True for VCFs of ``tandemtwister somatic`` (v0.6.0+): they hold only the inherited alleles."""
    c = command_line(header) or ""
    return re.search(r"tandemtwister\S*\s+somatic\b", c, re.I) is not None


def header_info(vcf) -> dict:
    h = vcf.header
    return {"tt_version": tt_version(h), "sample_sex": sample_sex(h), "somatic_run": is_somatic_run(h),
            "alts_per_haplotype": alts_per_haplotype(h), "caller": caller_label(h)}


def model_changes(rec) -> dict:
    """What the models of TandemTwister >= v0.8.1 changed at a locus, None for a model that changed nothing.

    ``stutter``: two alleles were made one (STM, STM_LEN, STM_DP), the kept allele is first.
    ``runs``: for each allele the runs of one base that got another length (HPM_RUNS, "A14>15&T9>10,.")."""
    stutter = None
    lengths = [to_number(x) for x in as_list(info_get(rec, "STM_LEN"))]
    if len(lengths) == 2 and None not in lengths:
        reads = [to_number(x) for x in as_list(info_get(rec, "STM_DP"))]
        posterior = to_number(info_get(rec, "STM"))
        stutter = {"posterior": None if posterior is None else round(posterior, 3), "lengths": [int(x) for x in lengths],
                   "reads": [int(x) for x in reads] if len(reads) == 2 and None not in reads else None}
    text = ",".join(str(x) for x in as_list(info_get(rec, "HPM_RUNS")))
    runs = [[{"base": b, "from": int(n), "to": int(m)} for b, n, m in re.findall(r"([ACGTN])(\d+)>(\d+)", allele)]
            for allele in text.split(",")] if text else []
    return {"stutter": stutter, "runs": runs if any(runs) else None}
