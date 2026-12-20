"""
Reference population background (bundled data/reference_background.json,
built by proletract/tools/build_background.py from gnomAD STR).

Places one allele in the population distribution of its catalog locus:
percentile, number of population alleles at least as long, median / 99th
percentile, a robust (MAD) z-score and an outlier flag.

The allele is measured in the motif the background was typed in (usually the
disease motif; the reference motif at FAME/SCA37/SCA31 loci; the longest pure
GCG/GCC run at PABPN1/HOXD13/ZIC3), so the comparison uses the same units.
"""
import json
import os
from bisect import bisect_left, bisect_right
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

try:
    from .interpret import scan_motif
except ImportError:  # pragma: no cover
    from interpret import scan_motif

DEFAULT_PATH = Path(__file__).resolve().parent / "data" / "reference_background.json"
SOURCE = "gnomad_str"
# Rarity from the share of population alleles at least as long as the sample's
RARITY = [(0.001, "very_rare"), (0.01, "rare"), (0.05, "uncommon")]

_cache: Optional[Dict[str, Any]] = None


def load_background() -> Dict[str, Any]:
    """Load the background once ($PROLETRACT_REFERENCE_BACKGROUND overrides the bundled file)."""
    global _cache
    if _cache is None:
        path = Path(os.environ.get("PROLETRACT_REFERENCE_BACKGROUND") or DEFAULT_PATH)
        try:
            with open(path) as f:
                _cache = json.load(f)
        except (OSError, ValueError) as e:
            print(f"Reference background not loaded ({path}): {e}")
            _cache = {"sources": {}, "loci": {}}
        # sorted cumulative arrays for fast percentiles
        for loc in _cache.get("loci", {}).values():
            for src in loc.values():
                if not isinstance(src, dict) or "motifs" not in src:
                    continue
                for m in src["motifs"].values():
                    m["_cum"] = {p: _cumulative(h) for p, h in m["populations"].items()}
    return _cache


def _cumulative(hist: List[List[int]]) -> Tuple[List[int], List[int]]:
    sizes, cum, acc = [], [], 0
    for s, n in hist:
        acc += n
        sizes.append(s)
        cum.append(acc)
    return sizes, cum


def locus_background(catalog_id: Optional[str], source: str = SOURCE) -> Optional[Dict[str, Any]]:
    if not catalog_id:
        return None
    loc = load_background().get("loci", {}).get(catalog_id)
    return loc.get(source) if loc else None


def source_info(source: str = SOURCE) -> Dict[str, Any]:
    return load_background().get("sources", {}).get(source, {})


def _count_below(cum, u: int) -> Tuple[int, int, int]:
    """(alleles < u, alleles == u, total)."""
    sizes, acc = cum
    if not sizes:
        return 0, 0, 0
    total = acc[-1]
    i = bisect_left(sizes, u)
    below = acc[i - 1] if i > 0 else 0
    j = bisect_right(sizes, u)
    at_or_below = acc[j - 1] if j > 0 else 0
    return below, at_or_below - below, total


def _quantile(cum, q: float) -> Optional[int]:
    sizes, acc = cum
    if not sizes:
        return None
    target = q * acc[-1]
    return sizes[min(len(sizes) - 1, bisect_left(acc, target))]


def _mad(hist: List[List[int]], median: int) -> float:
    dev = sorted((abs(s - median), n) for s, n in hist)
    total = sum(n for _, n in dev)
    acc = 0
    for d, n in dev:
        acc += n
        if acc >= total / 2:
            return float(d)
    return 0.0


def measure(seq: Optional[str], bg: Dict[str, Any],
            known: Optional[List[str]] = None) -> Tuple[Optional[str], Optional[int]]:
    """Units of the allele in the background's motif (anchor base skipped)."""
    if not seq:
        return None, None
    s = seq[1:]
    if bg.get("measure_motif"):  # e.g. HOXD13: gnomAD "GCG" sizes all alanine codons
        return bg.get("main_motif"), scan_motif(s, bg["measure_motif"], known)["units"]
    best_m, best_u = None, -1
    for m in bg["motifs"]:
        r = scan_motif(s, m, known)
        u = r["longest_pure"] if bg.get("units_mode") == "pure_run" else r["units"]
        if u > best_u:
            best_m, best_u = m, u
    if best_u <= 0:  # nothing of any typed motif: zero units of the main motif
        return bg.get("main_motif"), 0
    return best_m, best_u


def place(units: Optional[int], bg: Dict[str, Any], motif: Optional[str] = None,
          population: str = "all") -> Optional[Dict[str, Any]]:
    """Position of ``units`` in the background distribution of ``motif``."""
    if units is None or not bg:
        return None
    motif = motif if motif in bg["motifs"] else bg.get("main_motif")
    m = bg["motifs"].get(motif)
    if not m:
        return None
    pop = population if population in m["populations"] else "all"
    cum = m["_cum"][pop] if "_cum" in m else _cumulative(m["populations"][pop])
    below, equal, total = _count_below(cum, units)
    if total == 0:
        return None
    median = _quantile(cum, 0.5)
    mad = _mad(m["populations"][pop], median) if median is not None else 0.0
    z = (units - median) / (1.4826 * mad) if mad > 0 and median is not None else None
    pct = 100.0 * (below + 0.5 * equal) / total
    at_or_above = total - below
    frac = at_or_above / total
    rarity = next((label for cut, label in RARITY if frac <= cut), "common")
    if equal == 0 and at_or_above == 0:
        rarity = "very_rare"
    beyond = units * len(motif.replace("N", "G")) > 150
    out = {
        "source": SOURCE,
        "population": pop,
        "motif": motif,
        "units": units,
        "units_mode": bg.get("units_mode", "tract"),
        "percentile": round(pct, 2),
        "n_alleles": total,
        "n_at_or_above": at_or_above,
        "fraction_at_or_above": round(frac, 6),
        "rarity": rarity,
        "seen_in_background": equal > 0,
        "median": median,
        "p01": _quantile(cum, 0.01),
        "p99": _quantile(cum, 0.99),
        "max": cum[0][-1],
        "robust_z": round(z, 2) if z is not None else None,
        # Long tail only; not for alleles longer than short reads can size,
        # where gnomAD's own sizes are truncated/estimated.
        "outlier": rarity in ("rare", "very_rare") and not beyond,
        "beyond_short_read": beyond,
        "percentile_reliable": not beyond,
    }
    if bg.get("multi_motif"):
        out["motif_share"] = bg["motif_share"].get(motif)
    return out


def boundary_offset(ref_seq: Optional[str], bg: Dict[str, Any], motif: Optional[str],
                    known: Optional[List[str]] = None) -> int:
    """
    Units the catalog interval holds beyond gnomAD's region (negative: fewer),
    from the record's own REF allele measured like the sample allele, minus the
    units in gnomAD's reference region. RUNX2: the catalog tract has 3 more
    alanine codons than gnomAD's region, so a sample's 17 is gnomAD's 14.
    """
    ref_n = bg.get("reference_units")
    if not ref_seq or ref_n is None:
        return 0
    if bg.get("measure_motif"):
        ref_units = scan_motif(ref_seq[1:], bg["measure_motif"], known)["units"]
    else:
        r = scan_motif(ref_seq[1:], motif or bg["main_motif"], known)
        ref_units = r["longest_pure"] if bg.get("units_mode") == "pure_run" else r["units"]
    return ref_units - ref_n


def place_allele(seq: Optional[str], catalog_id: Optional[str], population: str = "all",
                 ref_seq: Optional[str] = None, known: Optional[List[str]] = None) -> Optional[Dict[str, Any]]:
    """Place an allele sequence (anchor base first, as in the VCF) in the background."""
    bg = locus_background(catalog_id)
    if not bg:
        return None
    motif, units = measure(seq, bg, known)
    if units is None:
        return None
    offset = boundary_offset(ref_seq, bg, motif, known)
    out = place(max(0, units - offset), bg, motif, population)
    if out is not None:
        out["sample_units"] = units          # in the catalog interval
        out["boundary_offset"] = offset      # units = sample_units - offset (gnomAD frame)
    return out


def locus_summary(catalog_id: str, population: str = "all") -> Optional[Dict[str, Any]]:
    """Histograms (per motif and population) and notes for plotting."""
    bg = locus_background(catalog_id)
    if not bg:
        return None
    motifs = {}
    for name, m in bg["motifs"].items():
        motifs[name] = {
            "n_alleles": m["n_alleles"],
            "populations": {p: h for p, h in m["populations"].items()},
            "sex": m.get("sex", {}),
        }
    return {
        "catalog_id": catalog_id,
        "source": SOURCE,
        "source_info": {k: v for k, v in source_info().items()},
        **{k: bg.get(k) for k in ("source_locus_id", "region", "locus_structure", "main_motif", "units_mode",
                                  "disease_motif_typed", "multi_motif", "n_alleles", "motif_share",
                                  "short_read_max_units", "notes")},
        "motifs": motifs,
        "population": population,
    }
