"""
Run comparison: two calls of the same sample (TandemTwister or TRGT), locus by locus.

Each side is one VCF or two haploid VCFs (assembly h1 + h2), so reads-based
calls can be checked against assembly-based calls. Loci are joined by ID
(the catalog interval). Alleles are paired by the smallest total length
difference, since unphased calls have no fixed order.
"""
from itertools import permutations
from typing import Any, Dict, List, Optional, Tuple

try:
    from .callers import caller_label, open_vcf
    from .vcf_utils import alts_per_haplotype, genotype, model_changes, sample_seqs, motif_list, tr_interval
except ImportError:  # pragma: no cover
    from callers import caller_label, open_vcf
    from vcf_utils import alts_per_haplotype, genotype, model_changes, sample_seqs, motif_list, tr_interval

DIFF_BINS = [0, 1, 2, 5, 10, 20, 50, 100, 500]  # bp; last bin open


def _read_side(paths: List[str]) -> Tuple[Dict[str, Dict[str, Any]], Dict[str, Any]]:
    """ID -> {chrom, start, end, motif, alleles: [(len_bp, hash) | None], gt}. Haploid files are merged."""
    loci: Dict[str, Dict[str, Any]] = {}
    meta: Dict[str, Any] = {"files": [p.rsplit("/", 1)[-1] for p in paths], "samples": []}
    for p in paths:
        with open_vcf(p) as v:
            meta["samples"] += list(v.header.samples)[:1]
            meta["caller"] = caller_label(v.header)
            known = getattr(v, "sequences", "full") == "full"     # other callers may give no bases
            meta["sequences"] = known and meta.get("sequences", True)
            per_haplotype = alts_per_haplotype(v.header)
            for rec in v.fetch():
                chrom, s0, e = tr_interval(rec)
                lid = f"{chrom}:{s0}-{e}"
                gt, _ = genotype(rec.samples[0]) if rec.samples else ([None], False)
                als = []
                for seq in sample_seqs(rec, gt, per_haplotype):
                    als.append(None if seq is None else (len(seq) - 1, hash(seq[1:]) if known else None))
                x = loci.get(lid)
                if x is None:
                    m = motif_list(rec)
                    loci[lid] = {"chrom": chrom, "start": s0, "end": e, "motif": m[0] if m else None,
                                 "alleles": als, "ref_len": len(rec.ref or "") - 1,
                                 "models": model_changes(rec)}
                else:  # second haplotype file
                    x["alleles"] = x["alleles"] + als
    return loci, meta


def _pair(a: List[Optional[Tuple[int, int]]], b: List[Optional[Tuple[int, int]]]):
    """Best pairing of called alleles by total |length difference|."""
    ca = [x for x in a if x is not None]
    cb = [x for x in b if x is not None]
    if not ca or not cb:
        return None
    # male chrX/chrY: diploid 1/1 in reads VCFs vs one haplotype in assembly VCFs
    if len(ca) == 2 and len(cb) == 1 and ca[0] == ca[1]:
        ca = ca[:1]
    elif len(cb) == 2 and len(ca) == 1 and cb[0] == cb[1]:
        cb = cb[:1]
    if len(ca) < len(cb):
        ca, cb, swapped = cb, ca, True
    else:
        swapped = False
    best = None
    for perm in permutations(ca, len(cb)):
        pairs = list(zip(perm, cb))
        cost = sum(abs(x[0] - y[0]) for x, y in pairs)
        if best is None or cost < best[0]:
            best = (cost, pairs)
    pairs = [(y, x) if swapped else (x, y) for x, y in best[1]]
    return pairs, len(ca) != len(cb)


def _bin(d: int) -> str:
    for lo, hi in zip(DIFF_BINS, DIFF_BINS[1:]):
        if lo <= d < hi:
            return f"{lo}" if hi - lo == 1 else f"{lo}-{hi - 1}"
    return f"≥{DIFF_BINS[-1]}"


def _models_behind(this: Dict[str, Any], other: Dict[str, Any]) -> List[str]:
    """Models of one run that explain the difference: without their change, both runs have the same lengths."""
    lengths = [x[0] for x in this["alleles"] if x is not None]
    target = sorted(x[0] for x in other["alleles"] if x is not None)
    stutter, runs = this["models"]["stutter"], this["models"]["runs"]
    if len(lengths) != 2:
        return []

    def before_runs(values):
        return [v - sum(r["to"] - r["from"] for r in (runs[i] if i < len(runs) else [])) for i, v in enumerate(values)]

    if stutter and sorted(stutter["lengths"]) == target:
        return ["stutter"]
    if runs and sorted(before_runs(lengths)) == target:
        return ["homopolymer"]
    # both models: the VCF has the runs of the allele that was kept, not of the one that was given up
    if stutter and runs and before_runs(lengths)[0] in target:
        return ["homopolymer", "stutter"]
    return []


def compare(paths_a: List[str], paths_b: List[str], limit: int = 200) -> Dict[str, Any]:
    A, meta_a = _read_side(paths_a)
    B, meta_b = _read_side(paths_b)
    shared = [k for k in A if k in B]
    n_called_both = n_identical = n_len_equal = n_ploidy = 0
    only_a_called = only_b_called = n_explained = 0
    hist = {(_bin(lo)): 0 for lo in DIFF_BINS}
    discordant = []
    for lid in shared:
        a, b = A[lid], B[lid]
        res = _pair(a["alleles"], b["alleles"])
        ca = any(x is not None for x in a["alleles"])
        cb = any(x is not None for x in b["alleles"])
        if res is None:
            only_a_called += ca and not cb
            only_b_called += cb and not ca
            continue
        pairs, ploidy_diff = res
        n_called_both += 1
        n_ploidy += ploidy_diff
        diffs = [abs(x[0] - y[0]) for x, y in pairs]
        same_seq = all(x[1] == y[1] for x, y in pairs) and not ploidy_diff
        n_identical += same_seq
        dmax = max(diffs)
        n_len_equal += dmax == 0 and not ploidy_diff
        hist[_bin(dmax)] += 1
        if dmax > 0 or ploidy_diff:
            k = len(a["motif"] or "") or 1
            models = {"a": _models_behind(a, b), "b": _models_behind(b, a)}
            n_explained += bool(models["a"] or models["b"])
            discordant.append({
                "models": models,
                "id": lid, "region": f"{a['chrom']}:{a['start'] + 1}-{a['end']}", "motif": a["motif"],
                "len_a": [x[0] for x, _ in pairs], "len_b": [y[0] for _, y in pairs],
                "max_diff_bp": dmax, "max_diff_units": round(dmax / k, 1), "ploidy_differs": ploidy_diff,
                "ref_len": a["ref_len"],
            })
    discordant.sort(key=lambda d: -d["max_diff_bp"])
    hist_list = [[k, v] for k, v in hist.items()]
    return {
        "a": {**meta_a, "n_loci": len(A)}, "b": {**meta_b, "n_loci": len(B)},
        "n_shared": len(shared), "n_only_a": len(A) - len(shared), "n_only_b": len(B) - len(shared),
        "n_called_both": n_called_both, "n_called_only_a": only_a_called, "n_called_only_b": only_b_called,
        "n_identical_sequence": n_identical if meta_a.get("sequences", True) and meta_b.get("sequences", True) else None, "n_identical_length": n_len_equal, "n_ploidy_differs": n_ploidy,
        "length_diff_histogram": hist_list,
        "n_explained_by_models": n_explained,
        "n_discordant": len(discordant), "discordant": discordant[:limit],
    }
