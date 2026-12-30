"""
Interpretation of the per-allele CpG methylation that TandemTwister >= v0.4.0
writes with ``-meth``: ``MF`` (mean 5mC probability of the allele's CpG calls),
``MC`` (CpG calls = CpGs x reads) and ``MR`` (reads with a call).

MF is a mean of *soft* per-call probabilities. Uncertain calls in GC-rich repeats
pull unmethylated loci up (HG002 ONT: median ~0.27 instead of ~0), so a fixed
cut-off such as 0.5 is not reliable. Alleles are therefore read against

* the sample's own baseline (median and IQR of all well-covered alleles), and
* the other allele of the same sample (allele-specific methylation), and
* in a cohort, the other samples at the same locus (see ``cohort_points``).

The biological questions this answers, per locus:

* Is an expanded allele silenced? FMR1, AFF2, XYLT1, DIP2B, C9orf72 ... expansions
  become methylated (loss of function); unmethylated or mosaic full mutations
  are reported with milder phenotypes.
* Do the two haplotypes differ? X inactivation in females (one chrX allele
  methylated; skewing), imprinting, or silencing of only the expanded allele.
* Is the call trustworthy? Few CpG calls / reads, or no CpG in the repeat at all
  (CAG/CTG loci, use TandemTwister ``-mflank`` to include flanking CpGs).
"""
from __future__ import annotations

import os
import statistics
from typing import Any, Dict, List, Optional

try:
    from .callers import open_vcf
except ImportError:  # running main.py from the backend folder
    from callers import open_vcf  # type: ignore

MIN_CPG_CALLS = 20     # MC below this: too few calls for a per-allele estimate
MIN_READS = 3          # MR below this: too few reads
HYPER_ABOVE_BASELINE = 0.30  # MF this far above the sample median ...
HYPER_MIN = 0.60             # ... and at least this high = hypermethylated
ASM_DELTA = 0.25       # |H1 - H2| at least this = allele-specific methylation
UNMETHYLATED_MAX_ABOVE_BASELINE = 0.10

EXPANDED = ("pathogenic", "reduced_penetrance", "premutation", "full_mutation")

# Loci where methylation is part of the disease mechanism or its clinical reading.
# Short, hedged statements; research use.
GENE_NOTES: Dict[str, Dict[str, str]] = {
    "FMR1": {"role": "silencing",
             "text": "Full mutations (>200 CGG) are usually methylated, which silences FMR1 (fragile X syndrome). "
                     "Unmethylated or mosaic full mutations are reported with milder phenotypes; premutations are "
                     "normally unmethylated. In females one X is methylated by X inactivation."},
    "AFF2": {"role": "silencing",
             "text": "FRAXE: methylated full mutations (>200 GCC) silence AFF2. In females one X is methylated by "
                     "X inactivation."},
    "XYLT1": {"role": "silencing",
              "text": "Baratela-Scott syndrome: expanded GGC repeats are methylated and silence XYLT1; methylation "
                      "of the expanded allele is part of the mechanism."},
    "DIP2B": {"role": "silencing",
              "text": "FRA12A: expanded CGG repeats are methylated, with reduced DIP2B expression."},
    "C9orf72": {"role": "modifier",
                "text": "Expanded G4C2 alleles are often hypermethylated (repeat and promoter CpG island), which lowers "
                        "C9orf72 expression; reported as a disease modifier (later onset / longer survival in some "
                        "studies)."},
    "DMPK": {"role": "modifier",
             "text": "Methylation of the CTCF sites flanking the CTG repeat is associated with congenital DM1 and "
                     "maternal transmission. The repeat itself has no CpG; use TandemTwister -mflank to include the "
                     "flanks."},
    "FRA10AC1": {"role": "silencing",
                 "text": "FRA10A: expanded CGG repeats are methylated, with reduced FRA10AC1 expression."},
    "ZNF713": {"role": "silencing",
               "text": "FRA7A: expanded CGG repeats are methylated, with reduced ZNF713 expression."},
    "NOTCH2NLC": {"role": "modifier",
                  "text": "Methylation of long GGC expansions has been reported in unaffected carriers (possible "
                          "protective silencing)."},
}

_baseline_cache: Dict[Any, Dict[str, Any]] = {}


def _num(v) -> Optional[float]:
    try:
        return None if v in (None, ".") else float(v)
    except (TypeError, ValueError):
        return None


def _split(v) -> List[str]:
    """FORMAT value as a list of per-allele strings (pysam gives a tuple or a joined string)."""
    if v is None:
        return ["."]
    if isinstance(v, (tuple, list)):
        out: List[str] = []
        for x in v:
            out.extend(str(x).split(","))
        return out
    return str(v).split(",")


def reliable(m: Optional[Dict[str, Any]]) -> bool:
    return bool(m) and m.get("mean_5mC") is not None and (m.get("cpg_calls") or 0) >= MIN_CPG_CALLS \
        and (m.get("reads") or 0) >= MIN_READS


def baseline_from_values(values: List[float]) -> Optional[Dict[str, Any]]:
    if len(values) < 5:
        return None
    q = statistics.quantiles(values, n=4) if len(values) >= 4 else [min(values), statistics.median(values), max(values)]
    return {"median": round(statistics.median(values), 3), "q1": round(q[0], 3), "q3": round(q[2], 3),
            "n": len(values)}


def sample_baseline(vcf_path: str, max_records: int = 50000) -> Optional[Dict[str, Any]]:
    """Median / IQR of MF over the well-covered alleles of a VCF (first ``max_records`` records). Cached."""
    try:
        st = os.stat(vcf_path)
    except OSError:
        return None
    key = (vcf_path, st.st_mtime_ns, st.st_size)
    if key in _baseline_cache:
        return _baseline_cache[key]
    values: List[float] = []
    try:
        with open_vcf(vcf_path) as v:
            if "MF" not in v.header.formats or not v.header.samples:
                _baseline_cache[key] = None
                return None
            for i, rec in enumerate(v.fetch()):
                if i >= max_records:
                    break
                s = rec.samples[0]
                mf, mc, mr = (_split(s.get(k) if k in s else d) for k, d in (("MF", "."), ("MC", "0"), ("MR", "0")))
                for j, f in enumerate(mf):
                    x = _num(f)
                    c = _num(mc[j] if j < len(mc) else mc[0]) or 0
                    r = _num(mr[j] if j < len(mr) else mr[0]) or 0
                    if x is not None and c >= MIN_CPG_CALLS and r >= MIN_READS:
                        values.append(x)
    except Exception:
        values = []
    b = baseline_from_values(values)
    if len(_baseline_cache) > 64:
        _baseline_cache.pop(next(iter(_baseline_cache)))
    _baseline_cache[key] = b
    return b


def _has_cpg(entry: Dict[str, Any]) -> bool:
    motifs = (entry.get("pathogenic_motifs") or []) + (entry.get("benign_motifs") or []) + \
        (entry.get("reference_motifs") or [])
    return any("CG" in (m + m[:1]).upper() for m in motifs if m)


def interpret_methylation(entry: Dict[str, Any], alleles: List[Dict[str, Any]],
                          meth: Optional[List[Optional[Dict[str, Any]]]],
                          baseline: Optional[Dict[str, Any]] = None, *,
                          chrom: str = "", sex: Optional[str] = None,
                          hemizygous: bool = False, labels: Optional[List[str]] = None) -> Optional[Dict[str, Any]]:
    """
    Methylation block for one locus of one sample, or None when the VCF has no
    methylation fields. ``alleles`` are the interpretation alleles (category).
    """
    if meth is None:
        return None
    gene = entry.get("gene") or ""
    labels = labels or [f"H{i + 1}" for i in range(len(alleles))]
    med = baseline["median"] if baseline else None
    out_alleles = []
    flags: List[Dict[str, str]] = []
    for i, a in enumerate(alleles):
        m = meth[i] if i < len(meth) else None
        mf = m.get("mean_5mC") if m else None
        rel = reliable(m)
        status = "no_data"
        if mf is not None:
            if not rel:
                status = "low_coverage"
            elif med is not None and mf >= max(HYPER_MIN, med + HYPER_ABOVE_BASELINE):
                status = "hyper"
            elif med is not None and mf <= med + UNMETHYLATED_MAX_ABOVE_BASELINE:
                status = "baseline"
            else:
                status = "raised" if med is not None else "measured"
        out_alleles.append({
            "label": labels[i] if i < len(labels) else f"H{i + 1}",
            "mean_5mC": mf, "cpg_calls": (m or {}).get("cpg_calls"), "reads": (m or {}).get("reads"),
            "reliable": rel, "status": status,
            "vs_baseline": round(mf - med, 3) if (mf is not None and med is not None) else None,
            "category": a.get("category"), "units": a.get("units"),
        })

    called = [x for x in out_alleles if x["mean_5mC"] is not None]
    if not called:
        if not _has_cpg(entry):
            flags.append({"level": "info", "text": "No CpG in the repeat, so it has no CpG calls. "
                          "TandemTwister -mflank adds the flanking CpGs."})
        else:
            flags.append({"level": "info", "text": "No CpG calls for this locus (no reads with 5mC tags here)."})

    for x in out_alleles:
        if x["status"] == "low_coverage":
            flags.append({"level": "info", "text": f"{x['label']}: only {int(x['cpg_calls'] or 0)} CpG calls from "
                          f"{int(x['reads'] or 0)} reads; the value is a rough estimate."})

    female_x = chrom.lower().replace("chr", "") == "x" and (sex or "").lower() in ("female", "f")
    delta = None
    asm = False
    rel2 = [x for x in out_alleles if x["reliable"]]
    if len(out_alleles) == 2 and len(rel2) == 2 and not hemizygous:
        delta = round(out_alleles[0]["mean_5mC"] - out_alleles[1]["mean_5mC"], 3)
        if abs(delta) >= ASM_DELTA:
            asm = True
            hi, lo = (out_alleles[0], out_alleles[1]) if delta > 0 else (out_alleles[1], out_alleles[0])
            base = f"Allele-specific methylation: {hi['label']} {hi['mean_5mC'] * 100:.0f}% vs {lo['label']} " \
                   f"{lo['mean_5mC'] * 100:.0f}%."
            if female_x:
                exp = [x for x in (hi, lo) if x["category"] in EXPANDED]
                extra = ""
                if exp:
                    extra = (f" The expanded allele ({exp[0]['label']}) is the "
                             f"{'more' if exp[0] is hi else 'less'} methylated one, i.e. it is mostly on the "
                             f"{'inactive' if exp[0] is hi else 'active'} X; the activation ratio can modify the "
                             "phenotype of female carriers.")
                flags.append({"level": "notice", "text": base + " Unequal methylation of the two X alleles suggests "
                              "skewed X inactivation." + extra})
            elif hi["category"] in EXPANDED and lo["category"] not in EXPANDED:
                flags.append({"level": "warn", "text": base + " The expanded allele is the methylated one "
                              "(silencing of the expanded allele)."})
            else:
                flags.append({"level": "notice", "text": base + " Possible imprinting or silencing of one "
                              "haplotype."})

    if female_x and not asm and len(rel2) == 2 and med is not None \
            and all(x["mean_5mC"] > med + UNMETHYLATED_MAX_ABOVE_BASELINE for x in rel2):
        flags.append({"level": "info", "text": "Both X alleles are partly methylated, as expected with random "
                      "X inactivation in a female."})
    note = GENE_NOTES.get(gene)
    for x in out_alleles:
        expanded = x["category"] in EXPANDED
        if not expanded:
            continue
        if x["status"] == "hyper":
            msg = f"{x['label']} is expanded and hypermethylated ({x['mean_5mC'] * 100:.0f}%)"
            if note and note["role"] == "silencing":
                msg += f": consistent with {gene} silencing."
            else:
                msg += "."
            flags.append({"level": "warn", "text": msg})
        elif x["status"] == "baseline" and note and note["role"] == "silencing" and x["category"] != "premutation":
            flags.append({"level": "warn", "text": f"{x['label']} is expanded but not methylated "
                          f"({x['mean_5mC'] * 100:.0f}%, sample baseline {med * 100:.0f}%): an unmethylated "
                          "or mosaic full mutation? Confirm with a methylation-specific assay."})
    if not asm and not any(f["level"] == "warn" for f in flags):
        for x in out_alleles:
            if x["status"] == "hyper" and x["category"] not in EXPANDED:
                flags.append({"level": "notice", "text": f"{x['label']}: {x['mean_5mC'] * 100:.0f}% 5mC, well above "
                              f"the sample baseline ({med * 100:.0f}%). Common for repeats in gene bodies or "
                              "VNTRs; compare with the cohort at this locus."})
                break

    return {
        "alleles": out_alleles, "baseline": baseline, "delta": delta, "allele_specific": asm,
        "flags": flags, "gene_note": note["text"] if note else None,
        "relevant": bool(note), "has_cpg": _has_cpg(entry),
        "thresholds": {"min_cpg_calls": MIN_CPG_CALLS, "min_reads": MIN_READS, "asm_delta": ASM_DELTA,
                       "hyper_above_baseline": HYPER_ABOVE_BASELINE, "hyper_min": HYPER_MIN},
    }


def cohort_points(samples: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
    """Repeat size vs 5mC of every allele of a cohort locus (group_samples output)."""
    pts = []
    for s in samples:
        for a in s.get("alleles") or []:
            m = a.get("methylation") or {}
            if a.get("units") is None or m.get("mean_5mC") is None:
                continue
            pts.append({"sample": s["sample"], "hap": a.get("hap"), "units": a["units"],
                        "mean_5mC": m["mean_5mC"], "cpg_calls": m.get("cpg_calls"), "reads": m.get("reads"),
                        "category": a.get("category"), "sex": (s.get("meta") or {}).get("sex"),
                        "superpopulation": (s.get("meta") or {}).get("superpopulation")})
    return pts
