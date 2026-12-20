#!/usr/bin/env python3
"""
Build ProleTRact's pathogenic TR catalog from STRchive.

STRchive (https://strchive.org, https://github.com/dashnowlab/STRchive, MIT
license) curates disease-associated tandem repeat loci with normal,
intermediate and pathogenic size ranges in repeat units, the benign and
pathogenic motifs (in reference and gene orientation), inheritance,
interruptions and age of onset.

The output keeps only what ProleTRact needs and records the source version,
so every interpretation in the UI can cite the catalog it came from.

Usage:
  curl -L -o STRchive-loci.json \
      https://raw.githubusercontent.com/dashnowlab/STRchive/main/data/STRchive-loci.json
  python -m proletract.tools.build_catalog STRchive-loci.json \
      --version <commit-or-date> -o proletract/backend/data/pathogenic_catalog.json

Coordinates: STRchive start_hg38/stop_hg38 are BED-style (0-based start,
end exclusive), the same convention as the TandemTwister ID column.
"""
import argparse
import json
import sys
from datetime import date

KEEP = [
    "id", "gene", "disease_id", "disease", "chrom",
    "gene_strand", "inheritance", "motif_len",
    "reference_motif_reference_orientation",
    "pathogenic_motif_reference_orientation",
    "benign_motif_reference_orientation",
    "unknown_motif_reference_orientation",
    "pathogenic_motif_gene_orientation",
    "interruption_reference_orientation",
    "benign_min", "benign_max", "intermediate_min", "intermediate_max",
    "pathogenic_min", "pathogenic_max", "unknown_min", "unknown_max",
    "age_onset_min", "age_onset_max", "typ_age_onset_min", "typ_age_onset_max",
    "location_in_gene", "mechanism", "evidence", "omim", "genereviews", "locus_structure",
]


def convert(loci, version):
    out = []
    for x in loci:
        if x.get("start_hg38") is None or x.get("stop_hg38") is None:
            continue
        e = {k: x.get(k) for k in KEEP}
        e["start"] = int(x["start_hg38"])   # BED, 0-based
        e["end"] = int(x["stop_hg38"])
        e["start_t2t"] = x.get("start_t2t")
        e["end_t2t"] = x.get("stop_t2t")
        e["start_hg19"] = x.get("start_hg19")
        e["end_hg19"] = x.get("stop_hg19")
        out.append(e)
    out.sort(key=lambda e: (e["chrom"], e["start"]))
    return {
        "source": "STRchive",
        "source_url": "https://github.com/dashnowlab/STRchive",
        "source_license": "MIT",
        "source_version": version,
        "built": date.today().isoformat(),
        "coordinates": "hg38, BED (0-based start, end exclusive); units = repeat units of the pathogenic motif",
        "loci": out,
    }


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("strchive_json")
    ap.add_argument("-o", "--output", required=True)
    ap.add_argument("--version", required=True, help="STRchive commit or release used")
    a = ap.parse_args(argv)
    with open(a.strchive_json) as f:
        loci = json.load(f)
    cat = convert(loci, a.version)
    with open(a.output, "w") as f:
        json.dump(cat, f, indent=1)
        f.write("\n")
    print(f"wrote {len(cat['loci'])} loci to {a.output}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
