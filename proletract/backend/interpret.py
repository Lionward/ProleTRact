"""
Allele and genotype interpretation at known pathogenic TR loci.

Every view (individual, population, cohort, filters, overview) uses this one
module, so an allele is classified the same way everywhere.

Counting is done on the allele *sequence*, not on TandemTwister's motif
decomposition: the catalog's pathogenic motif is tiled over the sequence and
exact copies are counted. This counts the disease motif only (e.g. AAGGG at
RFC1, not the benign AAAAG; TTTCA at RAI1, not TTTTA), works whatever
rotation TandemTwister chose for the motif (GCG vs CGG at FMR1), and finds
the interruptions inside the repeat tract (AGG in FMR1, CAA in HTT, ...).

Size ranges come from the catalog (STRchive: benign / intermediate /
pathogenic, in repeat units). A few loci have clinically used sub-bands that
STRchive folds into "intermediate"; they are listed in SUB_BANDS.

This is decision support for research use, not a clinical diagnosis.
"""
from typing import Any, Dict, List, Optional, Tuple

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")

# Clinically used sub-bands inside the catalog's intermediate range
# (GeneReviews). (label, min_units, max_units)
SUB_BANDS: Dict[str, List[Tuple[str, int, int]]] = {
    "FMR1": [("premutation", 55, 200)],          # 45-54 intermediate ("gray zone")
    "HTT": [("reduced_penetrance", 36, 39)],     # STRchive pathogenic_min is 36
    "DMPK": [("premutation", 35, 49)],
    "AFF2": [("premutation", 61, 199)],
}

CATEGORY_ORDER = ["no_call", "not_classified", "unknown", "normal", "indeterminate", "intermediate",
                  "premutation", "reduced_penetrance", "pathogenic"]

LOW_DEPTH = 8  # reads; calls supported by fewer reads are flagged


def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]


def rotations(m: str) -> List[str]:
    return [m[i:] + m[:i] for i in range(len(m))] if m else []


def canonical(m: str) -> str:
    m = (m or "").upper()
    if not m:
        return m
    return min(rotations(m) + rotations(revcomp(m)))


def _eq_iupac(a: str, b: str) -> bool:
    """Equal strings where N matches any base (polyalanine loci use GCN)."""
    return len(a) == len(b) and all(x == y or x == "N" or y == "N" for x, y in zip(a, b))


def same_motif(a: str, b: str) -> bool:
    """Same motif up to rotation and strand; N in either motif matches any base."""
    a, b = (a or "").upper(), (b or "").upper()
    if not a or not b or len(a) != len(b):
        return False
    if "N" not in a and "N" not in b:
        return canonical(a) == canonical(b)
    return any(_eq_iupac(r, b) for r in rotations(a) + rotations(revcomp(a)))


def _match_at(seq: str, i: int, motif: str) -> bool:
    if "N" not in motif:
        return seq.startswith(motif, i)
    if i + len(motif) > len(seq):
        return False
    return all(m == "N" or m == seq[i + j] for j, m in enumerate(motif))


def _mismatches_allowed(motif: str) -> int:
    """Long motifs (VNTR-like, e.g. the PRNP octarepeat) are rarely exact copies."""
    return int(len(motif) * 0.15) if len(motif) >= 8 and "N" not in motif else 0


def _approx_at(seq: str, i: int, motif: str, max_mm: int) -> bool:
    k = len(motif)
    if max_mm == 0 or i + k > len(seq):
        return False
    mm = 0
    for j in range(k):
        if seq[i + j] != motif[j]:
            mm += 1
            if mm > max_mm:
                return False
    return True


# ------------------------------------------------------------ sequence scan

GAP_PENALTY = 1.5  # score per unit of an unknown interruption (known ones are free)


def _is_known_gap(gap: str, known: List[str]) -> bool:
    """Gap made only of copies of a known interruption motif (any rotation), e.g. FMR1 AGG."""
    for m in known:
        m = m.upper()
        if not m or len(gap) % len(m):
            continue
        n = len(gap) // len(m)
        if any(gap == r * n for r in rotations(m)):
            return True
    return False


def scan_motif(seq: str, motif: str, known_interruptions: Optional[List[str]] = None) -> Dict[str, Any]:
    """
    Tile ``motif`` over ``seq`` (greedy, exact copies, any phase) and describe
    the repeat tract it forms.

    The best phase is the rotation of the motif with the most copies; e.g. a
    (CGG)n tract written in a GCG frame still counts n CGG units.

    The main tract is the best-scoring stretch of runs: each motif copy scores
    +1, a gap of a known interruption motif (STRchive, e.g. FMR1 AGG, ATXN2 CAA)
    costs nothing and any other gap costs GAP_PENALTY per unit; gaps longer
    than 4 units end the tract. This keeps interrupted disease tracts whole
    but stops at degenerate flanks (e.g. the GCC-like tail at AFF2).
    """
    known = [m for m in (known_interruptions or []) if m]
    seq = (seq or "").upper()
    motif = (motif or "").upper()
    k = len(motif)
    empty = {"units": 0, "pure_units": 0, "longest_pure": 0, "interruptions": [], "tract_start": None,
             "tract_end": None, "motif": motif, "purity": 0.0}
    if not seq or k == 0 or set(motif) <= {"N"}:
        return empty

    max_mm = _mismatches_allowed(motif)
    best = None
    for rot in dict.fromkeys(rotations(motif)):
        copies: List[int] = []  # start positions of copies
        exact: set = set()      # ... of exact copies
        i = 0
        while i <= len(seq) - k:
            if _match_at(seq, i, rot):
                copies.append(i)
                exact.add(i)
                i += k
            elif copies and i == copies[-1] + k and _approx_at(seq, i, rot, max_mm):
                copies.append(i)  # imperfect copy adjacent to the previous one
                i += k
            else:
                i += 1
        key = (len(exact), len(copies))
        if best is None or key > best[0]:
            best = (key, rot, copies, exact)
    _, rot, copies, exact = best
    if not copies:
        return empty

    # runs of adjacent copies; gaps between runs are interruptions
    runs: List[Tuple[int, int]] = []  # (start, n_units)
    for p in copies:
        if runs and p == runs[-1][0] + runs[-1][1] * k:
            runs[-1] = (runs[-1][0], runs[-1][1] + 1)
        else:
            runs.append((p, 1))

    # Maximum-scoring segment of runs (Kadane), gaps scored as described above
    interruptions = []
    best_score, best_span = -1.0, (0, 0)
    score, seg_start = 0.0, 0
    for idx, (st, n) in enumerate(runs):
        if idx > 0:
            prev = runs[idx - 1]
            gap = seq[prev[0] + prev[1] * k:st]
            cost = 0.0 if _is_known_gap(gap, known) else GAP_PENALTY * len(gap) / k
            if len(gap) > 4 * k or score - cost <= 0:
                score, seg_start = 0.0, idx
            else:
                score -= cost
        score += n
        if score > best_score:
            best_score, best_span = score, (seg_start, idx)
    main = runs[best_span[0]:best_span[1] + 1]
    units_before = 0
    for prev, cur in zip(main, main[1:]):
        units_before += prev[1]
        gap_start = prev[0] + prev[1] * k
        interruptions.append({
            "sequence": seq[gap_start:cur[0]],
            "after_unit": units_before,           # number of motif units before it
            "position": gap_start + 1,            # 1-based in the allele sequence
        })
    t_start = main[0][0]
    t_end = main[-1][0] + main[-1][1] * k
    in_main = [p for st, n in main for p in range(st, st + n * k, k)]
    pure = sum(1 for p in in_main if p in exact)
    # longest run of consecutive exact copies
    longest, cur, prev = 0, 0, None
    for p in in_main:
        cur = cur + 1 if (p in exact and prev is not None and p == prev + k and cur > 0) else (1 if p in exact else 0)
        longest = max(longest, cur)
        prev = p
    # Clinical repeat sizes count the whole tract, interruptions included
    # (e.g. ATXN2 (CAG)8 CAA (CAG)4 CAA (CAG)8 = 22 repeats; FMR1 AGGs).
    copies_main = len(in_main)
    units = copies_main + sum(int(round(len(x["sequence"]) / k)) for x in interruptions)
    return {
        "units": units,
        "pure_units": pure,
        "longest_pure": longest,
        "imperfect_copies": copies_main - pure,
        "interruptions": interruptions,
        "tract_start": t_start + 1,
        "tract_end": t_end,
        "motif": rot,
        "purity": round(pure * k / max(1, t_end - t_start), 3),
    }


# ------------------------------------------------------------ classification

def _ranges(entry: Dict[str, Any]) -> Dict[str, Optional[float]]:
    return {k: entry.get(k) for k in ("benign_min", "benign_max", "intermediate_min",
                                      "intermediate_max", "pathogenic_min", "pathogenic_max")}


def is_contraction_locus(entry: Dict[str, Any]) -> bool:
    """Disease caused by *fewer* units than normal (e.g. MIR7-2: 4 benign, 3 pathogenic)."""
    pmax, bmin = entry.get("pathogenic_max"), entry.get("benign_min")
    return pmax is not None and bmin is not None and pmax < bmin


def classify_units(entry: Dict[str, Any], units: Optional[int]) -> str:
    if units is None:
        return "no_call"
    r = _ranges(entry)
    pmin, pmax = r["pathogenic_min"], r["pathogenic_max"]
    imin, imax = r["intermediate_min"], r["intermediate_max"]
    bmin, bmax = r["benign_min"], r["benign_max"]
    if pmin is None and pmax is None:
        # no pathogenic size range published (e.g. POLG, MUC1)
        if bmax is not None and units <= bmax and (bmin is None or units >= bmin):
            return "normal"
        return "unknown"
    if is_contraction_locus(entry):
        if units <= pmax:
            return "pathogenic"
        if bmin is not None and units >= bmin and (bmax is None or units <= bmax):
            return "normal"
        return "indeterminate"
    for label, lo, hi in SUB_BANDS.get(entry.get("gene") or "", []):
        if lo <= units <= hi:
            return label
    if pmin is not None and units >= pmin:
        return "pathogenic"
    if imin is not None and units >= imin and (imax is None or units <= imax):
        return "intermediate"
    if bmax is not None and units <= bmax:
        return "normal"
    if bmax is None and imin is None:
        return "normal"  # only a pathogenic threshold is known and we are below it
    return "indeterminate"  # between published ranges


def distance_to_threshold(entry: Dict[str, Any], units: Optional[int]) -> Optional[int]:
    """Units into the pathogenic range (>= 0 means pathogenic), for expansions and contractions."""
    if units is None:
        return None
    if is_contraction_locus(entry):
        return entry["pathogenic_max"] - units
    pmin = entry.get("pathogenic_min")
    return None if pmin is None else units - pmin


def _motifs(entry: Dict[str, Any], key: str) -> List[str]:
    """Motifs usable for scanning: N wildcards allowed (GCN), degenerate VNTR motifs (several N) are not."""
    v = entry.get(key) or []
    if isinstance(v, str):
        v = [v]
    out = []
    for m in v:
        m = (m or "").upper()
        if m and (m.count("N") <= 1 or len(m) <= 3):
            out.append(m)
    return out


def short_motif(m: Optional[str], keep: int = 12) -> str:
    """Long VNTR motifs abbreviated for text: ``CCGGGG…(61 bp)``."""
    m = m or ""
    return m if len(m) <= keep else f"{m[:6]}…({len(m)} bp)"


def variant_unit_kmers(entry: Dict[str, Any], k: int = 15) -> Optional[List[str]]:
    """
    Frameshift-unit loci (MUC1 dupC): the pathogenic unit is a long VNTR unit that
    differs from the benign unit by a small indel, so a benign unit followed by one
    more base already matches a rotation of the pathogenic motif. For these loci only
    the k-mers that occur in the pathogenic unit and in no benign unit (both read
    circularly) identify a pathogenic copy. Returns them, or None for other loci.
    """
    pathogenic = _motifs(entry, "pathogenic_motifs")
    benign = _motifs(entry, "benign_motifs")
    if not pathogenic or not benign or min(len(m) for m in pathogenic) < 20:
        return None
    if not any(0 < abs(len(p_) - len(b)) <= 3 for p_ in pathogenic for b in benign):
        return None

    def circ_kmers(m: str) -> set:
        ext = m + m[:k - 1]
        return {ext[i:i + k] for i in range(len(m))}

    benign_k = set()
    for b in benign:
        benign_k |= circ_kmers(b) | circ_kmers(revcomp(b))
    uniq = set()
    for p_ in pathogenic:
        uniq |= circ_kmers(p_) - benign_k
        uniq |= circ_kmers(revcomp(p_)) - benign_k
    return sorted(uniq) or None


def _count_variant_units(s: str, kmers: List[str], unit_len: int) -> Tuple[int, List[int]]:
    """Copies of the pathogenic unit: hits of its unique k-mers, merged within one unit length."""
    hits = sorted({i for km in kmers for i in _find_all(s, km)})
    starts: List[int] = []
    for h in hits:
        if not starts or h - starts[-1] >= unit_len:
            starts.append(h)
    return len(starts), starts


def _find_all(s: str, sub: str) -> List[int]:
    out, i = [], s.find(sub)
    while i >= 0:
        out.append(i)
        i = s.find(sub, i + 1)
    return out


def analyze_allele(seq: Optional[str], entry: Dict[str, Any], skip_anchor: bool = True) -> Dict[str, Any]:
    """Count pathogenic and benign motif units of one allele and classify it."""
    if seq is None:
        return {"category": "no_call", "units": None}
    s = seq[1:] if skip_anchor and len(seq) > 0 else seq
    if s and not s.strip("Nn"):     # callers that give only a length: its motifs are not known, so no category
        return {"category": "not_classified", "units": None, "length_bp": len(s), "motif_counts": {}}
    pathogenic = _motifs(entry, "pathogenic_motifs")
    benign = _motifs(entry, "benign_motifs")
    per_motif = {}
    for m in pathogenic + [b for b in benign if b not in pathogenic]:
        per_motif[m] = scan_motif(s, m, entry.get("interruptions_known"))
    if not pathogenic:
        return {"category": "unknown", "units": None, "length_bp": len(s), "motif_counts": {}}
    vk = variant_unit_kmers(entry)
    if vk:
        # frameshift-unit locus: count pathogenic copies; the tract is tiled with the benign unit
        n, starts = _count_variant_units(s, vk, min(len(m) for m in pathogenic))
        tract_b = max(benign, key=lambda b: per_motif[b]["units"])
        tb = per_motif[tract_b]
        out = {
            "units": n, "pure_units": n, "disease_motif": pathogenic[0],
            "tract_motif": tb["motif"], "longest_pure": None,
            "interruptions": [], "n_interruptions": 0, "purity": None,
            "tract_start": tb["tract_start"], "tract_end": tb["tract_end"],
            "length_bp": len(s), "category": classify_units(entry, n if n else None) if n else "unknown",
            "motif_counts": {m: v["units"] for m, v in per_motif.items()},
            "variant_unit": True, "variant_unit_positions": starts[:50],
            "benign_units": tb["units"],
            "distance_to_threshold": None, "contraction_locus": False,
        }
        out["note"] = (f"{n} cop{'y' if n == 1 else 'ies'} of the pathogenic unit (frameshift) among "
                       f"~{tb['units']} {len(tract_b)}-bp repeat units; confirm with a validated assay"
                       if n else f"No copy of the pathogenic unit (frameshift) among ~{tb['units']} "
                       f"{len(tract_b)}-bp repeat units")
        return out
    # disease units: the pathogenic motif with the most units
    best_m = max(pathogenic, key=lambda m: per_motif[m]["units"])
    best = per_motif[best_m]
    units = best["units"]
    cat = classify_units(entry, units)
    out = {
        "units": units,                          # tract length in units (incl. interruptions)
        "pure_units": best["pure_units"],        # exact copies of the motif only
        "disease_motif": best_m,
        "tract_motif": best["motif"],            # rotation (phase) used for counting
        "longest_pure": best["longest_pure"],
        "interruptions": best["interruptions"][:50],
        "n_interruptions": len(best["interruptions"]),
        "purity": best["purity"],
        "tract_start": best["tract_start"],
        "tract_end": best["tract_end"],
        "length_bp": len(s),
        "category": cat,
        "motif_counts": {m: v["units"] for m, v in per_motif.items()},
    }
    out["distance_to_threshold"] = distance_to_threshold(entry, units)
    out["contraction_locus"] = is_contraction_locus(entry)
    # motif-specific loci (RFC1, RAI1, ...): a long tract of a *benign* motif
    benign_units = max((per_motif[b]["units"] for b in benign), default=0)
    if benign and benign_units > units and cat in ("normal", "indeterminate"):
        out["note"] = (f"Repeat consists mainly of the benign motif "
                       f"{max(benign, key=lambda b: per_motif[b]['units'])} ({benign_units} units)")
    return out


def _is_expanded(cat: str) -> bool:
    return cat in ("pathogenic", "reduced_penetrance")


def genotype_verdict(inh: List[str], cats: List[str], single: bool = False,
                     hemizygous: bool = False, sex: Optional[str] = None) -> str:
    """Genotype verdict from allele categories and the inheritance mode(s)."""
    n_exp = sum(_is_expanded(c) for c in cats)
    n_called = sum(c != "no_call" for c in cats)
    if n_called == 0:
        return "no_call"
    if "not_classified" in cats:        # the other allele can be an empty one
        return "not_classified"
    if all(c == "unknown" for c in cats if c != "no_call"):
        return "unknown"
    if n_exp:
        dominant = any(i in ("AD", "XD") for i in inh) or not inh
        x_recessive = "XR" in inh
        recessive = "AR" in inh
        if dominant:
            return "pathogenic_range"
        if x_recessive and (single or sex == "male"):
            return "pathogenic_range"
        if (recessive or x_recessive) and n_exp >= 2:
            return "pathogenic_range"
        if (recessive or x_recessive) and n_exp == 1 and single and not hemizygous:
            return "pathogenic_range_single_allele"  # haploid file: other allele unknown
        return "carrier"
    if "premutation" in cats:
        return "premutation"
    if "intermediate" in cats:
        return "intermediate"
    if "indeterminate" in cats:
        return "indeterminate"
    return "normal"


def interpret_genotype(entry: Dict[str, Any], alleles: List[Optional[str]], *,
                       hemizygous: bool = False, sex: Optional[str] = None,
                       depths: Optional[List[Optional[int]]] = None,
                       filters: Optional[List[str]] = None,
                       tr_motifs: Optional[List[str]] = None) -> Dict[str, Any]:
    """
    Interpret the alleles of one sample at one catalog locus.

    alleles: sequences (REF/ALT strings incl. the anchor base), None = no call.
    One allele for haploid / hemizygous calls.
    """
    if hemizygous and len(alleles) == 2:
        alleles = alleles[:1]
    res = [analyze_allele(a, entry) for a in alleles]
    cats = [r["category"] for r in res]
    inh = [i.upper() for i in (entry.get("inheritance") or [])]
    if isinstance(entry.get("inheritance"), str):
        inh = [p.strip().upper() for p in entry["inheritance"].replace("/", ",").split(",") if p.strip()]
    n_called = sum(c != "no_call" for c in cats)
    verdict = genotype_verdict(inh, cats, single=len(alleles) == 1, hemizygous=hemizygous, sex=sex)

    warnings = []
    if filters and "LOWQUAL" in filters:
        warnings.append("FILTER=LOWQUAL")
    for d in depths or []:
        if d is not None and 0 < d < LOW_DEPTH:
            warnings.append(f"low read support (DP {d} < {LOW_DEPTH})")
            break
    if n_called < len(alleles) and n_called > 0:
        warnings.append("one allele not called")
    if tr_motifs and any(m.strip("Nn") for m in tr_motifs) and not any(same_motif(t, m) for t in tr_motifs
                             for m in _motifs(entry, "pathogenic_motifs") + _motifs(entry, "benign_motifs")
                             + _motifs(entry, "reference_motifs")):
        warnings.append("the motif in the VCF differs from the catalog motif; counts are from the sequence")
    if any(r.get("variant_unit") and r.get("units") for r in res):
        warnings.append("pathogenic frameshift unit found in the repeat; confirm with a validated assay")
    if hemizygous:
        warnings.append("hemizygous (male chrX/chrY): one allele")

    return {
        "locus_id": entry.get("id"),
        "gene": entry.get("gene"),
        "disease": entry.get("disease"),
        "inheritance": inh,
        "verdict": verdict,
        "alleles": res,
        "ranges": _ranges(entry),
        "sub_bands": [{"label": l, "min": lo, "max": hi} for l, lo, hi in SUB_BANDS.get(entry.get("gene") or "", [])],
        "pathogenic_motifs": _motifs(entry, "pathogenic_motifs"),
        "benign_motifs": _motifs(entry, "benign_motifs"),
        "warnings": warnings,
        "summary": summarize(entry, res, verdict, inh),
    }


VERDICT_TEXT = {
    "pathogenic_range": "in the pathogenic range for the inheritance mode",
    "pathogenic_range_single_allele": "one allele in the pathogenic range (single haplotype file; recessive locus)",
    "carrier": "one expanded allele at a recessive locus (carrier)",
    "premutation": "premutation-range allele",
    "intermediate": "intermediate / gray-zone allele",
    "indeterminate": "allele between the published normal and pathogenic ranges",
    "normal": "all alleles in the normal range",
    "no_call": "no call",
    "unknown": "no published size ranges",
    "not_classified": "not classified, the file has no allele sequences",
}


def summarize(entry, res, verdict, inh) -> str:
    parts = []
    for i, r in enumerate(res):
        lab = f"H{i + 1}" if len(res) > 1 else "Allele"
        if r["category"] == "no_call":
            parts.append(f"{lab}: no call")
        elif r.get("units") is None:
            parts.append(f"{lab}: {r.get('length_bp', '?')} bp")
        else:
            intr = f", {r['n_interruptions']} interruption{'' if r['n_interruptions'] == 1 else 's'}" if r.get("n_interruptions") else ""
            if r.get("variant_unit"):
                parts.append(f"{lab}: {r['units']} pathogenic unit{'' if r['units'] == 1 else 's'} among ~{r.get('benign_units')} repeat units")
                continue
            parts.append(f"{lab}: {r['units']} {short_motif(r['disease_motif'])} ({r['category'].replace('_', ' ')}{intr})")
    pmin = entry.get("pathogenic_min")
    if is_contraction_locus(entry):
        thr = f" Pathogenic ≤{entry['pathogenic_max']} units (contraction)."
    else:
        thr = f" Pathogenic ≥{pmin} units." if pmin is not None else ""
    mode = f" {'/'.join(inh)}." if inh else ""
    return f"{entry.get('gene')}: " + "; ".join(parts) + f". {VERDICT_TEXT.get(verdict, verdict).capitalize()}.{thr}{mode}"


def worst_category(cats: List[str]) -> str:
    return max(cats, key=lambda c: CATEGORY_ORDER.index(c) if c in CATEGORY_ORDER else 0) if cats else "unknown"


def _match_iupac(seq: str, i: int, motif: str) -> bool:
    if i + len(motif) > len(seq):
        return False
    return all(m == "N" or m == seq[i + j] for j, m in enumerate(motif))


def run_length(seq: Optional[str], motif: Optional[str], max_literal: int = 24) -> str:
    """
    Run-length notation of an allele, e.g. ``(CTG)8 TTG (CTG)4 TTG (CTG)8``,
    tiling ``motif`` (IUPAC N allowed) left to right; long non-motif stretches
    become ``[n bp]``. Same output as the frontend's runLengthString.
    """
    s = (seq or "").upper()
    m = (motif or "").upper()
    if not s:
        return ""
    if not m:
        return s if len(s) <= max_literal else f"[{len(s)} bp]"
    parts, lit, i = [], "", 0
    while i < len(s):
        if _match_iupac(s, i, m):
            start, n = i, 0
            while _match_iupac(s, i, m):
                n += 1
                i += len(m)
            if lit:
                parts.append(lit if len(lit) <= max_literal else f"[{len(lit)} bp]")
                lit = ""
            unit = m if "N" in m else s[start:start + len(m)]
            parts.append(f"({unit}){n}" if n > 1 else unit)
        else:
            lit += s[i]
            i += 1
    if lit:
        parts.append(lit if len(lit) <= max_literal else f"[{len(lit)} bp]")
    return " ".join(parts)
