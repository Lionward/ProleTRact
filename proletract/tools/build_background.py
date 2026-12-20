#!/usr/bin/env python3
"""
Build ProleTRact's bundled reference background: population allele-size
distributions per pathogenic catalog locus, so a single sample can be placed
in a population ("98.7th percentile of 32,652 alleles").

Sources
-------
gnomAD STR (required)
    ExpansionHunter genotypes of 18,511 gnomAD v3.1 genomes (Illumina, 150 bp)
    at ~60 disease loci, as allele-count histograms per ancestry group and sex.
    License: CC0 (https://gnomad.broadinstitute.org/policies). Download:
      https://storage.googleapis.com/gcp-public-data--gnomad/release/3.1.3/json/gnomAD_STR_distributions__2026_07_20.json.gz

All of Us long reads (optional, --aou; parser added once the files are at hand)
    TRGT allele-length percentiles of 2,102 HiFi genomes per ancestry
    (Danzi, Xu, Zuchner; Zenodo 10.5281/zenodo.23835364, CC BY 4.0).

Units
-----
gnomAD sizes are ExpansionHunter repeat counts over gnomAD's locus definition.
For most loci this equals ProleTRact's tract size (interruptions included);
e.g. the gnomAD ATXN2 mode is 22, the (CAG)8 CAA (CAG)4 CAA (CAG)8 allele.
Polyalanine (GCN) loci are an exception: gnomAD counts the pure GCG stretch,
while the clinical ranges count all alanine codons. For those loci the
background stores units_mode = "pure_run" and the sample is compared by its
longest pure run of the gnomAD motif.

Usage
-----
  python -m proletract.tools.build_background \\
      --gnomad gnomAD_STR_distributions__2026_07_20.json.gz \\
      -o proletract/backend/data/reference_background.json
"""
import argparse
import gzip
import json
import sys
from collections import Counter, defaultdict
from datetime import date
from pathlib import Path

try:
    from proletract.backend.interpret import same_motif
except ImportError:  # run as a script from a source checkout
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    from proletract.backend.interpret import same_motif

DATA_DIR = Path(__file__).resolve().parent.parent / "backend" / "data"
DEFAULT_CATALOG = DATA_DIR / "pathogenic_catalog.json"

GNOMAD_POPS = {
    "afr": "African/African American", "ami": "Amish", "amr": "Admixed American",
    "asj": "Ashkenazi Jewish", "eas": "East Asian", "fin": "Finnish",
    "mid": "Middle Eastern", "nfe": "Non-Finnish European", "oth": "Other", "sas": "South Asian",
}
SHORT_READ_SPAN_BP = 150  # alleles longer than the read length are estimated, not spanned


def _open(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def _region(s):
    chrom, rest = s.split(":")
    a, b = rest.split("-")
    return chrom, int(a), int(b)


def _overlap(a, b):
    """Overlap (bp) of two (chrom, start, end) intervals."""
    if a[0] != b[0]:
        return 0
    return max(0, min(a[2], b[2]) - max(a[1], b[1]))


def _hist_list(c: Counter):
    return [[int(s), int(n)] for s, n in sorted(c.items())]


def _match_gnomad(entry, gnomad):
    """
    gnomAD locus for a catalog entry: the same-gene locus with the largest
    interval overlap. gnomAD's STRchiveName is only a fallback because it is
    not unique (all three HOXA13 tracts are labelled HFG_HOXA13-III).
    """
    cat_iv = (entry["chrom"], entry["start"], entry["end"])
    best = None
    for lid, x in gnomad.items():
        reg = x.get("MainReferenceRegion") or x.get("ReferenceRegion")
        if isinstance(reg, list):
            reg = reg[0]
        if not reg:
            continue
        ov = _overlap(cat_iv, _region(reg))
        gene_ok = (x.get("Gene") or "").upper() == (entry.get("gene") or "").upper()
        if ov > 0 and gene_ok and (best is None or ov > best[0]):
            best = (ov, lid, x)
    if best:
        return best[1], best[2]
    for lid, x in gnomad.items():
        if x.get("STRchiveName") == entry["id"]:
            return lid, x
    return None, None


def gnomad_locus(entry, lid, x):
    hist = x.get("AlleleCountHistogram") or {}
    by_motif_pop = defaultdict(Counter)   # (motif, pop) -> size counts
    by_motif_sex = defaultdict(Counter)
    for key, counts in hist.items():
        parts = key.split("/")
        if len(parts) < 3:
            continue
        pop, sex, motif = parts[0], parts[1], parts[2].upper()
        for size, n in counts.items():
            by_motif_pop[(motif, pop)][int(size)] += n
            by_motif_pop[(motif, "all")][int(size)] += n
            by_motif_sex[(motif, sex)][int(size)] += n
    motif_totals = Counter()
    for (motif, pop), c in by_motif_pop.items():
        if pop == "all":
            motif_totals[motif] = sum(c.values())
    if not motif_totals:
        return None
    total = sum(motif_totals.values())
    # keep motifs seen in >= 0.1 % of alleles (RFC1 has a long tail of rare motifs)
    keep = [m for m, n in motif_totals.most_common() if n / total >= 0.001]

    cat_motifs = [m.upper() for m in (entry.get("pathogenic_motifs") or [])]
    main_motif = (x.get("RepeatUnit") or keep[0]).upper()
    # gnomAD types most polyalanine tracts as GCN (all alanine codons, like the
    # clinical ranges) but PABPN1/HOXD13/ZIC3 as one codon (GCG/GCC): compare
    # those by the longest pure run of that codon.
    single_codon = any("N" in m for m in cat_motifs) and "N" not in main_motif
    reg = x.get("MainReferenceRegion") or x.get("ReferenceRegion")
    if isinstance(reg, list):
        reg = reg[0]
    gn_iv = _region(reg)
    cat_iv = (entry["chrom"], entry["start"], entry["end"])
    ov = _overlap(cat_iv, gn_iv)
    shorter = max(1, min(cat_iv[2] - cat_iv[1], gn_iv[2] - gn_iv[1]))
    # PABPN1: gnomAD's region is just the (GCG)6 stretch -> compare the longest
    # pure GCG run. HOXD13/ZIC3: the region spans the whole alanine tract and
    # ExpansionHunter sizes all of it -> compare all alanine codons (GCN).
    gn_len, cat_len = gn_iv[2] - gn_iv[1], cat_iv[2] - cat_iv[1]
    pure_codon = single_codon and gn_len < 0.8 * cat_len
    measure_motif = next((c for c in cat_motifs if "N" in c), None) if single_codon and not pure_codon else None
    disease_motif_typed = not pure_codon and (measure_motif is not None or
                                              any(same_motif(m, c) for m in keep for c in cat_motifs))

    notes = []
    if pure_codon:
        notes.append(f"gnomAD counts the pure {main_motif} stretch, not all alanine codons; "
                     f"the sample is compared by its longest pure {main_motif} run")
    elif not disease_motif_typed:
        notes.append(f"gnomAD sizes this locus in units of {main_motif} (the common/reference motif), "
                     f"not the pathogenic motif {', '.join(cat_motifs)}; the sample is measured in {main_motif} units")
    if ov / shorter < 0.5:
        notes.append("gnomAD locus boundaries differ from the catalog interval")

    motifs = {}
    for m in keep:
        pops = {p: _hist_list(by_motif_pop[(m, p)]) for p in ["all"] + sorted(GNOMAD_POPS)
                if by_motif_pop.get((m, p))}
        sexes = {s: _hist_list(by_motif_sex[(m, s)]) for s in ("XX", "XY") if by_motif_sex.get((m, s))}
        motifs[m] = {"n_alleles": motif_totals[m], "populations": pops, "sex": sexes}

    return {
        "source_locus_id": lid,
        "region": reg,
        "locus_structure": x.get("LocusStructure"),
        "main_motif": main_motif,
        "units_mode": "pure_run" if pure_codon else "tract",
        "measure_motif": measure_motif,
        "disease_motif_typed": disease_motif_typed,
        "multi_motif": len(keep) > 1,
        "n_alleles": total,
        "motif_share": {m: round(motif_totals[m] / total, 5) for m in keep},
        # units gnomAD's reference region holds; with the sample's own REF
        # allele this gives the offset between catalog and gnomAD boundaries
        "reference_units": round(gn_len / max(1, len(measure_motif or main_motif))),
        "short_read_max_units": SHORT_READ_SPAN_BP // max(1, len(keep[0])),
        "comparable": ov / shorter >= 0.5,
        "notes": notes,
        "motifs": motifs,
    }


def build(catalog_path, gnomad_path, aou_paths=None):
    with open(catalog_path) as f:
        catalog = json.load(f)
    with _open(gnomad_path) as f:
        gnomad = json.load(f)
    loci, unmatched = {}, []
    for entry in catalog["loci"]:
        e = dict(entry)
        e["pathogenic_motifs"] = e.get("pathogenic_motif_reference_orientation") or []
        e["benign_motifs"] = e.get("benign_motif_reference_orientation") or []
        lid, x = _match_gnomad(e, gnomad)
        if x is None:
            unmatched.append(e["id"])
            continue
        g = gnomad_locus(e, lid, x)
        if g:
            loci[e["id"]] = {"gene": e.get("gene"), "gnomad_str": g}
    if aou_paths:
        raise SystemExit("All of Us parsing is not implemented yet: share one file's header so the parser can be written.")
    out = {
        "built": date.today().isoformat(),
        "catalog_version": catalog.get("source_version"),
        "sources": {
            "gnomad_str": {
                "name": "gnomAD STR (v3.1.3 genomes)",
                "file": Path(gnomad_path).name,
                "url": "https://gnomad.broadinstitute.org/short-tandem-repeats?dataset=gnomad_r3",
                "license": "CC0 1.0 (https://gnomad.broadinstitute.org/policies)",
                "citation": "gnomAD STR calls: Weisburd et al., ExpansionHunter (Dolzhenko et al. 2019) on gnomAD v3.1 (Chen et al. 2024)",
                "n_genomes": 18511,
                "technology": "Illumina 150 bp short reads, ExpansionHunter",
                "populations": GNOMAD_POPS,
                "caveat": ("Short-read sizes: alleles longer than ~150 bp are estimated, not spanned, "
                           "so percentiles of large expansions are approximate."),
            },
        },
        "unmatched_catalog_loci": unmatched,
        "loci": loci,
    }
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gnomad", required=True, help="gnomAD_STR_distributions__<date>.json(.gz)")
    ap.add_argument("--aou", nargs="*", help="All of Us alleleLengthStats files (not supported yet)")
    ap.add_argument("--catalog", default=str(DEFAULT_CATALOG))
    ap.add_argument("-o", "--output", required=True)
    a = ap.parse_args(argv)
    out = build(a.catalog, a.gnomad, a.aou)
    with open(a.output, "w") as f:
        json.dump(out, f, separators=(",", ":"))
        f.write("\n")
    n = len(out["loci"])
    nc = sum(1 for v in out["loci"].values() if v["gnomad_str"]["comparable"])
    print(f"wrote {n} loci ({nc} directly comparable) to {a.output}; "
          f"not in gnomAD: {len(out['unmatched_catalog_loci'])}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
