"""
Trio analysis: transmission of repeat alleles from parents to child.

For each catalog locus the child's alleles are assigned to the parents (the
assignment with the smallest total size difference; a son's chrX allele
comes from the mother). Each transmission is labelled stable (|change| <=
TOLERANCE units), expanded or contracted, and flagged when the child's allele
falls in a more severe category than the parental allele it came from
(e.g. intermediate -> pathogenic: anticipation).
"""
from itertools import product
from typing import Any, Dict, List, Optional

TOLERANCE = 1  # units; allows for +-1 calling noise
SEVERITY = ["no_call", "not_classified", "unknown", "normal", "indeterminate", "intermediate", "premutation",
            "reduced_penetrance", "pathogenic"]


def _rank(cat: Optional[str]) -> int:
    return SEVERITY.index(cat) if cat in SEVERITY else 0


def _called(alleles: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
    return [a for a in alleles if a.get("units") is not None and a.get("category") not in ("no_call", None)]


def _brief(a: Optional[Dict[str, Any]]) -> Optional[Dict[str, Any]]:
    if a is None:
        return None
    return {"units": a.get("units"), "category": a.get("category"), "structure": a.get("structure"),
            "hap": a.get("hap"), "n_interruptions": a.get("n_interruptions"),
            "percentile": (a.get("background") or {}).get("percentile")}


def _closest(parent: List[Dict[str, Any]], u: int) -> Optional[Dict[str, Any]]:
    return min(parent, key=lambda a: abs(a["units"] - u)) if parent else None


def transmissions(child: List[Dict[str, Any]], father: List[Dict[str, Any]], mother: List[Dict[str, Any]],
                  son_x: bool = False) -> Dict[str, Any]:
    """Assign child alleles to parents and describe each transmission."""
    c, f, m = _called(child), _called(father), _called(mother)
    if not c:
        return {"status": "incomplete", "reason": "child not called", "transmissions": []}
    if son_x:
        options = [[("mother", c[0])]]
    elif len(c) == 1:  # one called child allele: from whichever parent fits best
        options = [[("father", c[0])], [("mother", c[0])]]
    else:
        options = [[("father", c[0]), ("mother", c[1])], [("mother", c[0]), ("father", c[1])]]
    best, best_cost, scored = None, None, []
    for opt in options:
        cost, ok, n_stable = 0, True, 0
        for who, a in opt:
            p = _closest(f if who == "father" else m, a["units"])
            if p is None:
                ok = False
                continue
            d = abs(a["units"] - p["units"])
            cost += d
            n_stable += d <= TOLERANCE
        cost += 0 if ok else 1e6  # prefer assignments where the parent was called
        scored.append((opt, cost, n_stable, ok))
        if best_cost is None or cost < best_cost:
            best, best_cost = opt, cost
    best_stable = next(n for o, c_, n, ok in scored if o is best)
    # Origin is ambiguous when another assignment explains as many alleles
    # unchanged (e.g. child 44/17, both parents carry a 17).
    ambiguous = len(best) > 0 and best_stable < len(best) and \
        sum(1 for o, c_, n, ok in scored if ok and n == best_stable) > 1
    out = []
    for who, a in best:
        p = _closest(f if who == "father" else m, a["units"])
        if p is None:
            out.append({"from": who, "child": _brief(a), "parent": None, "change": None, "kind": "parent_not_called",
                        "category_change": False})
            continue
        d = a["units"] - p["units"]
        kind = "stable" if abs(d) <= TOLERANCE else ("expansion" if d > 0 else "contraction")
        worse = _rank(a.get("category")) > _rank(p.get("category"))
        out.append({"from": who, "child": _brief(a), "parent": _brief(p), "change": d, "kind": kind,
                    "category_change": worse and kind == "expansion",
                    "relative_change": round(d / p["units"], 3) if p["units"] else None})
    if ambiguous:
        for t in out:
            if t["kind"] in ("expansion", "contraction"):
                t["origin_ambiguous"] = True
                other = "mother" if t["from"] == "father" else "father"
                q = _closest(m if other == "mother" else f, t["child"]["units"])
                if q is not None:
                    t["alternative"] = {"from": other, "parent": _brief(q), "change": t["child"]["units"] - q["units"]}
    kinds = {t["kind"] for t in out}
    if any(t["category_change"] for t in out):
        status = "expansion_to_more_severe_category"
    elif kinds & {"expansion", "contraction"}:
        status = "length_change"
    elif "parent_not_called" in kinds:
        status = "incomplete"
    else:
        status = "stable"
    return {"status": status, "transmissions": out, "origin_ambiguous": ambiguous}


STATUS_ORDER = ["expansion_to_more_severe_category", "length_change", "incomplete", "stable"]


def family_report(child: str, father: str, mother: str, samples_by_locus: Dict[str, Dict[str, Dict[str, Any]]],
                  catalog: Dict[str, Dict[str, Any]], child_sex: Optional[str],
                  hemizygous_locus) -> Dict[str, Any]:
    """
    samples_by_locus: catalog_id -> sample -> grouped sample (cohort.group_samples output).
    hemizygous_locus(entry, sex) -> bool.
    """
    loci = []
    for cid, by_sample in samples_by_locus.items():
        cs, fs, ms = by_sample.get(child), by_sample.get(father), by_sample.get(mother)
        if cs is None:
            continue
        e = catalog.get(cid) or {}
        son_x = hemizygous_locus(e, child_sex)
        res = transmissions(cs["alleles"], fs["alleles"] if fs else [], ms["alleles"] if ms else [], son_x)
        loci.append({
            "catalog_id": cid, "gene": e.get("gene"), "disease": e.get("disease"),
            "inheritance": "/".join(e.get("inheritance") or []), "region": e.get("region"),
            "pathogenic_min": e.get("pathogenic_min"), "hemizygous_child": son_x,
            "child": [_brief(a) for a in _called(cs["alleles"])],
            "father": [_brief(a) for a in _called(fs["alleles"])] if fs else [],
            "mother": [_brief(a) for a in _called(ms["alleles"])] if ms else [],
            "child_verdict": cs.get("verdict"),
            **res,
        })
    loci.sort(key=lambda x: (STATUS_ORDER.index(x["status"]),
                             -max((abs(t["change"] or 0) for t in x["transmissions"]), default=0), x["gene"] or ""))
    counts: Dict[str, int] = {}
    for x in loci:
        counts[x["status"]] = counts.get(x["status"], 0) + 1
    return {"child": child, "father": father, "mother": mother, "child_sex": child_sex,
            "n_loci": len(loci), "counts": counts, "loci": loci}
