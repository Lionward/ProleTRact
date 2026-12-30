"""
Cohort statistics at one catalog locus.

Input: the interpreted records of every sample (from main.py's cohort
loaders) plus optional metadata from a cohort manifest. Output: allele-unit
distributions per superpopulation, a carrier table with Wilson 95 % CIs,
genotype verdict counts, interruption frequencies, an outlier list and
per-sample waterfall data.

Manifest (cohort.tsv, tab-separated, '#' comments allowed). Columns, all
optional except ``sample``:

    sample  vcf | vcf_h1 vcf_h2  type  superpopulation  sex  family  father  mother

VCF paths are relative to the manifest. Without vcf columns the sample name
is matched to the VCF header name or the file name (``<sample>.vcf.gz``,
``<sample>_h1.vcf.gz``). The simulator's ``samples.tsv`` (same columns, no
vcf) one folder up is used when there is no cohort.tsv.
"""
import csv
import math
import re
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Tuple

try:
    from .interpret import genotype_verdict
except ImportError:  # pragma: no cover
    from interpret import genotype_verdict

MANIFEST_NAMES = ("cohort.tsv", "samples.tsv")
# Categories counted in the carrier table, mildest first
CARRIER_CATEGORIES = ["intermediate", "premutation", "reduced_penetrance", "pathogenic"]
HAP_RE = re.compile(r"^(.+?)[._-](?:h|hap|haplotype[_-]?)([12])$", re.IGNORECASE)
OUTLIER_Z = 3.5  # cohort-internal robust z (MAD) for the upper tail


# ------------------------------------------------------------------ manifest

def find_manifest(folder: str) -> Optional[Path]:
    f = Path(folder)
    for d in (f, f.parent):
        for name in MANIFEST_NAMES:
            p = d / name
            if p.is_file():
                return p
    return None


def _norm_sex(v: str) -> Optional[str]:
    v = (v or "").strip().lower()
    if v in ("m", "male", "1", "xy"):
        return "male"
    if v in ("f", "female", "2", "xx"):
        return "female"
    return None


def load_manifest(folder: str) -> Dict[str, Any]:
    """
    {'path': manifest or None, 'samples': {sample: meta}, 'files': {resolved vcf path: (sample, hap)}}.
    hap is 1/2 for vcf_h1/vcf_h2 and None for a diploid vcf.
    """
    path = find_manifest(folder)
    out: Dict[str, Any] = {"path": str(path) if path else None, "samples": {}, "files": {}}
    if path is None:
        return out
    with open(path, newline="") as f:
        lines = [ln for ln in f if ln.strip() and not ln.startswith("#")]
    for row in csv.DictReader(lines, delimiter="\t"):
        row = {(k or "").strip().lower(): (v or "").strip() for k, v in row.items()}
        name = row.get("sample")
        if not name:
            continue
        meta = {
            "sample": name,
            "superpopulation": row.get("superpopulation") or row.get("superpop") or None,
            "population": row.get("population") or None,
            "sex": _norm_sex(row.get("sex", "")),
            "family": row.get("family") or None,
            "father": row.get("father") or None,
            "mother": row.get("mother") or None,
            "type": row.get("type") or None,
        }
        out["samples"][name] = meta
        for col, hap in (("vcf", None), ("vcf_h1", 1), ("vcf_h2", 2)):
            if row.get(col):
                p = Path(row[col])
                p = p if p.is_absolute() else (path.parent / p)
                out["files"][str(p.resolve())] = (name, hap)
    return out


def sample_of(file_path: str, header_name: str, manifest: Dict[str, Any]) -> Tuple[str, Optional[int]]:
    """(sample, haplotype) of a VCF: manifest first, then header/file-name patterns."""
    hit = manifest["files"].get(str(Path(file_path).resolve()))
    if hit:
        return hit
    names = manifest["samples"]
    stem = Path(file_path).name
    for ext in (".vcf.gz", ".vcf.bgz", ".vcf"):
        if stem.endswith(ext):
            stem = stem[: -len(ext)]
            break
    for cand in (header_name, stem):
        if cand in names:
            return cand, None
        m = HAP_RE.match(cand or "")
        if m:
            return m.group(1), int(m.group(2))
    return header_name or stem, None


# ------------------------------------------------------------------ statistics

def wilson(k: int, n: int, z: float = 1.96) -> Dict[str, Any]:
    """Proportion k/n with the Wilson score interval (sensible at k=0 and small n)."""
    if n <= 0:
        return {"k": k, "n": n, "p": None, "lo": None, "hi": None}
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return {"k": k, "n": n, "p": round(p, 6), "lo": round(max(0.0, c - h), 6), "hi": round(min(1.0, c + h), 6)}


def _median(xs: List[float]) -> Optional[float]:
    if not xs:
        return None
    s = sorted(xs)
    n = len(s)
    return float(s[n // 2]) if n % 2 else (s[n // 2 - 1] + s[n // 2]) / 2


def _quantile(xs: List[float], q: float) -> Optional[float]:
    if not xs:
        return None
    s = sorted(xs)
    pos = q * (len(s) - 1)
    lo = int(math.floor(pos))
    hi = min(len(s) - 1, lo + 1)
    return s[lo] + (s[hi] - s[lo]) * (pos - lo)


def _hist(units: Iterable[int]) -> List[List[int]]:
    return [[u, n] for u, n in sorted(Counter(units).items())]


def _rank(cat: Optional[str]) -> int:
    order = ["no_call", "not_classified", "unknown", "normal", "indeterminate"] + CARRIER_CATEGORIES
    return order.index(cat) if cat in order else 0


def group_samples(items: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
    """
    Merge haploid assembly records of one sample. Each item:
    {'sample', 'hap', 'record', 'meta'}; returns one entry per sample with
    'alleles' (interpretation alleles) and 'verdict'.
    """
    by_sample: Dict[str, Dict[str, Any]] = {}
    for it in items:
        s = by_sample.setdefault(it["sample"], {"sample": it["sample"], "meta": it.get("meta") or {},
                                                "parts": [], "files": []})
        s["parts"].append(it)
        s["files"].append(it["record"].get("source_file"))
    out = []
    for s in by_sample.values():
        parts = sorted(s["parts"], key=lambda p: p.get("hap") or 0)
        alleles, verdicts, hemi = [], [], False
        for p in parts:
            interp = p["record"].get("interpretation") or {}
            for i, a in enumerate(interp.get("alleles") or []):
                hap = p.get("hap") or (i + 1)
                alleles.append({**a, "hap": hap})
            verdicts.append(interp.get("verdict"))
            hemi = hemi or bool(p["record"].get("hemizygous"))
        # assembly samples: one verdict over both haplotypes, same rules as interpret.py
        if len(parts) == 1:
            verdict = verdicts[0]
        else:
            inh = (parts[0]["record"].get("interpretation") or {}).get("inheritance") or []
            verdict = genotype_verdict(inh, [a.get("category") or "no_call" for a in alleles],
                                       single=False, hemizygous=hemi, sex=s["meta"].get("sex"))
        out.append({"sample": s["sample"], "meta": s["meta"], "alleles": alleles, "verdict": verdict,
                    "hemizygous": hemi, "files": s["files"]})
    return out


def locus_stats(samples: List[Dict[str, Any]], entry: Optional[Dict[str, Any]] = None) -> Dict[str, Any]:
    """Statistics for one locus over grouped samples (see group_samples)."""
    groups = sorted({(s["meta"].get("superpopulation") or "unknown") for s in samples})
    called = [(s, a) for s in samples for a in s["alleles"]
              if a.get("units") is not None and a.get("category") not in ("no_call", None)]
    units_all = [a["units"] for _, a in called]

    # distributions (alleles), overall and per superpopulation / sex
    dist = {"all": _hist(units_all)}
    by_group: Dict[str, List[int]] = defaultdict(list)
    by_sex: Dict[str, List[int]] = defaultdict(list)
    for s, a in called:
        by_group[s["meta"].get("superpopulation") or "unknown"].append(a["units"])
        by_sex[s["meta"].get("sex") or "unknown"].append(a["units"])
    for g, us in by_group.items():
        dist[g] = _hist(us)

    def summary(us: List[int]) -> Dict[str, Any]:
        return {"n_alleles": len(us), "median": _median(us), "p05": _quantile(us, 0.05),
                "p95": _quantile(us, 0.95), "min": min(us) if us else None, "max": max(us) if us else None}

    # carrier table: per category, samples with >= 1 allele in exactly that
    # category, and the allele frequency of the category
    def carrier_rows(subset: List[Dict[str, Any]]) -> Dict[str, Any]:
        genotyped = [s for s in subset if any(a.get("category") not in ("no_call", None) for a in s["alleles"])]
        alleles = [a for s in genotyped for a in s["alleles"] if a.get("category") not in ("no_call", None)]
        rows = {}
        for cat in CARRIER_CATEGORIES:
            k_s = sum(1 for s in genotyped if any(a.get("category") == cat for a in s["alleles"]))
            k_a = sum(1 for a in alleles if a.get("category") == cat)
            rows[cat] = {"carriers": wilson(k_s, len(genotyped)), "alleles": wilson(k_a, len(alleles))}
        at_risk = sum(1 for s in genotyped if s["verdict"] in ("pathogenic_range", "pathogenic_range_single_allele"))
        rows["pathogenic_genotype"] = {"carriers": wilson(at_risk, len(genotyped))}
        return {"n_samples": len(genotyped), "n_alleles": len(alleles), "rows": rows}

    carriers = {"all": carrier_rows(samples)}
    for g in groups:
        carriers[g] = carrier_rows([s for s in samples if (s["meta"].get("superpopulation") or "unknown") == g])

    verdicts = Counter(s["verdict"] or "no_call" for s in samples)

    # interruptions: share of called alleles with >= 1, and the common interruption sequences
    # callers that write only copy numbers do not see interruptions
    seen = [a for _, a in called if "n_interruptions" not in a or a["n_interruptions"] is not None]
    interrupted = [a for a in seen if (a.get("n_interruptions") or 0) > 0]
    seqs = Counter(i.get("sequence") for _, a in called for i in (a.get("interruptions") or []) if i.get("sequence"))
    by_cat = {}
    for cat in sorted({a.get("category") for _, a in called}, key=_rank):
        sub = [a for a in seen if a.get("category") == cat]
        by_cat[cat] = wilson(sum(1 for a in sub if (a.get("n_interruptions") or 0) > 0), len(sub))
    interruptions = {"alleles_interrupted": wilson(len(interrupted), len(seen)),
                     "by_category": by_cat,
                     "top_sequences": [[q, n] for q, n in seqs.most_common(10)]}

    # outliers: cohort-internal robust z (upper tail), gnomAD rarity, or out-of-normal category
    med = _median(units_all)
    mad = _median([abs(u - med) for u in units_all]) if med is not None else None
    outliers = []
    for s, a in called:
        reasons = []
        z = None
        if mad:
            z = (a["units"] - med) / (1.4826 * mad)
            if z >= OUTLIER_Z:
                reasons.append("cohort")
        bg = a.get("background") or {}
        if bg.get("outlier"):
            reasons.append("reference")
        if a.get("category") in CARRIER_CATEGORIES:
            reasons.append(a["category"])
        if reasons:
            outliers.append({"sample": s["sample"], "hap": a.get("hap"), "units": a["units"],
                             "category": a.get("category"), "robust_z": round(z, 2) if z is not None else None,
                             "percentile": bg.get("percentile"), "rarity": bg.get("rarity"),
                             "superpopulation": s["meta"].get("superpopulation"), "reasons": reasons})
    outliers.sort(key=lambda o: (-_rank(o["category"]), -(o["units"] or 0)))

    # waterfall: one bar per sample (longest allele), longest first
    waterfall = []
    for s in samples:
        us = [a for a in s["alleles"] if a.get("units") is not None and a.get("category") not in ("no_call", None)]
        if not us:
            continue
        top = max(us, key=lambda a: a["units"])
        other = [a["units"] for a in us if a is not top]
        waterfall.append({"sample": s["sample"], "units": top["units"], "other_units": other[0] if other else None,
                          "category": top.get("category"), "verdict": s["verdict"],
                          "superpopulation": s["meta"].get("superpopulation"), "sex": s["meta"].get("sex"),
                          "percentile": (top.get("background") or {}).get("percentile")})
    waterfall.sort(key=lambda w: (-w["units"], w["sample"]))

    # every called allele, for the distribution plot and ancestry-matched percentiles
    alleles_out = []
    for s, a in called:
        m = a.get("methylation") or {}
        intr = a.get("interruptions") or []
        alleles_out.append({
            "sample": s["sample"], "hap": a.get("hap"), "units": a["units"], "category": a.get("category"),
            "superpopulation": s["meta"].get("superpopulation"), "sex": s["meta"].get("sex"),
            "n_interruptions": a.get("n_interruptions"), "purity": a.get("purity"),
            "interruption_seqs": sorted({i.get("sequence") for i in intr if i.get("sequence")})[:4],
            "structure": a.get("structure"), "mean_5mC": m.get("mean_5mC"),
            "percentile": (a.get("background") or {}).get("percentile"), "verdict": s["verdict"],
        })

    return {
        "gene": entry.get("gene") if entry else None,
        "catalog_id": entry.get("id") if entry else None,
        "n_samples": len(samples),
        "n_alleles_called": len(called),
        "superpopulations": groups,
        "summary": {"all": summary(units_all), **{g: summary(us) for g, us in by_group.items()}},
        "sex_summary": {k: summary(v) for k, v in by_sex.items()},
        "distributions": dist,
        "carriers": carriers,
        "verdicts": dict(verdicts),
        "interruptions": interruptions,
        "outliers": outliers,
        "outlier_rule": f"cohort robust z >= {OUTLIER_Z} (upper tail), rare in the reference background, "
                        f"or an allele outside the normal range",
        "waterfall": waterfall,
        "alleles": alleles_out,
    }
