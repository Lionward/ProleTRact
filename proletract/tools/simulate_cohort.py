#!/usr/bin/env python3
"""
Simulate a tandem repeat cohort in TandemTwister v0.4.0 VCF format.

Purpose: test ProleTRact's population / cohort modes with *known* answers.
Every haplotype's repeat length, motif composition, interruptions and
category (normal / intermediate / full) is written to truth.tsv, so the
numbers shown in the UI and returned by the API can be checked exactly.

Output (in --out):
  reads/<sample>.vcf.gz           one diploid reads-based VCF per sample
  assembly/<sample>_h1.vcf.gz     one haploid VCF per haplotype (--mode assembly|both)
  samples.tsv                     sample, superpopulation, sex, family, father, mother
  reads|assembly/cohort.tsv       cohort manifest: sample, VCF path(s), type and the columns above
  truth.tsv                       one row per sample x haplotype x locus

Format follows TandemTwister v0.4.0 (see RELEASE_NOTES_v0.4.0.md):
  * POS is the anchor base before the repeat; REF/ALT start with it
  * ID is the catalog interval chrom:start-end in BED coordinates
  * CN/MI/SP/DP/MF/MC/MR are Number=1,Type=String, alleles joined with ','
  * homozygous calls write a single MI, SP and DP value
  * loci without reads: GT ./., ALT '.', CN 0,0, MI '.', SP '.', DP 0, LOWQUAL
  * chrX/chrY of males are written as diploid (1/1) calls by TandemTwister;
    the sex is recorded on the ##command line (-s 1)

The repeat sequences are synthetic (anchor base + motif units). With
--reference the anchor base is taken from the FASTA; the repeat itself is not
the reference sequence. This is test data, not a genome simulation.

Usage:
  python -m proletract.tools.simulate_cohort --out sim_cohort --n-samples 60 --seed 1
  python proletract/tools/simulate_cohort.py --out sim --mode both --meth
"""
import argparse
import csv
import math
import os
import random
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import pysam

try:
    from proletract.backend.interpret import classify_units, is_contraction_locus
except ImportError:  # run as a script from a source checkout
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    from proletract.backend.interpret import classify_units, is_contraction_locus

DATA_DIR = Path(__file__).resolve().parent.parent / "backend" / "data"
DEFAULT_CATALOG = DATA_DIR / "pathogenic_catalog.json"   # STRchive ranges (build_catalog.py)
LEGACY_CATALOG = DATA_DIR / "pathogenic_TRs.bed"
TT_VERSION = "v0.4.0"
SUPERPOPS = ["AFR", "AMR", "EAS", "EUR", "SAS"]

HG38_LENGTHS = {
    "chr1": 248956422, "chr2": 242193529, "chr3": 198295559, "chr4": 190214555, "chr5": 181538259,
    "chr6": 170805979, "chr7": 159345973, "chr8": 145138636, "chr9": 138394717, "chr10": 133797422,
    "chr11": 135086622, "chr12": 133275309, "chr13": 114364328, "chr14": 107043718, "chr15": 101991189,
    "chr16": 90338345, "chr17": 83257441, "chr18": 80373285, "chr19": 58617616, "chr20": 64444167,
    "chr21": 46709983, "chr22": 50818468, "chrX": 156040895, "chrY": 57227415, "chrM": 16569,
}
PAR_HG38 = {"chrX": [(10001, 2781479), (155701383, 156030895)], "chrY": [(10001, 2781479), (56887903, 57217415)]}

# Locus-specific realism. units = repeat units of the disease motif.
#   mean/sd: normal-range distribution, pop_shift: per-superpopulation mean shift,
#   interruption: (motif, every_n_units) inserted into normal-size alleles.
LOCUS_MODELS = {
    "HTT":    {"mean": 18, "sd": 3.5, "pop_shift": {"EUR": 1.5, "EAS": -1.0, "AFR": -1.0}},
    "FMR1":   {"mean": 30, "sd": 4.0, "interruption": ("AGG", 10)},
    # interruptions in reference orientation (the catalog motifs are CTG here):
    # ATXN1 CAT -> ATG, ATXN2 CAA -> TTG
    "ATXN1":  {"mean": 30, "sd": 2.5, "interruption": ("ATG", 12)},
    "ATXN2":  {"mean": 22, "sd": 1.5, "interruption": ("TTG", 8)},
    "ATXN3":  {"mean": 23, "sd": 4.0},
    "CACNA1A": {"mean": 12, "sd": 1.5},
    "DMPK":   {"mean": 12, "sd": 5.0},
    "C9orf72": {"mean": 4, "sd": 2.5},
    "FXN":    {"mean": 12, "sd": 6.0},
    "AR":     {"mean": 21, "sd": 3.0, "pop_shift": {"AFR": -2.0, "EAS": 1.5}},
}

COMP = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N"}


def revcomp(s: str) -> str:
    return "".join(COMP.get(b, "N") for b in reversed(s.upper()))


@dataclass
class Locus:
    chrom: str
    start: int  # BED, 0-based
    end: int
    motif: str
    threshold: Optional[float]   # pathogenic_min (kept for the truth table)
    inheritance: str
    disease: str
    gene: str
    ref_units: int = 0
    model: dict = field(default_factory=dict)
    entry: dict = field(default_factory=dict)   # catalog ranges for classify_units
    benign_motif: Optional[str] = None          # normal alleles use it (RFC1, RAI1, ...)
    catalog_id: str = ""

    def rng_(self, key: str) -> Optional[int]:
        v = self.entry.get(key)
        return None if v is None else int(v)

    @property
    def locus_id(self) -> str:
        return f"{self.chrom}:{self.start}-{self.end}"


@dataclass
class Allele:
    units: List[int]          # motif index per unit (0 = disease motif)
    deleted: bool = False
    intr_idx: Optional[int] = None   # motif index of the interruption motif

    def copy(self) -> "Allele":
        return Allele(list(self.units), self.deleted, self.intr_idx)

    def sequence(self, anchor: str, motifs: List[str]) -> str:
        return anchor + "".join(motifs[i] for i in self.units)

    def spans(self, motifs: List[str]) -> str:
        pos, out = 2, []  # 1-based, position 1 is the anchor base
        for i in self.units:
            k = len(motifs[i])
            out.append(f"({pos}-{pos + k - 1})")
            pos += k
        return "_".join(out)

    def mi(self) -> str:
        return "_".join(str(i) for i in self.units)

    @property
    def cn(self) -> int:
        return len(self.units)

    def disease_units(self) -> int:
        """Tract length in units, interruptions included (clinical convention)."""
        if not any(i == 0 for i in self.units):
            return 0
        return sum(1 for i in self.units if i == 0 or i == self.intr_idx)

    def pure_units(self) -> int:
        return sum(1 for i in self.units if i == 0)

    def longest_pure(self) -> int:
        best = cur = 0
        for i in self.units:
            cur = cur + 1 if i == 0 else 0
            best = max(best, cur)
        return best

    def interruptions(self) -> int:
        """Interruption units inside the disease-motif tract."""
        if self.intr_idx is None:
            return 0
        return sum(1 for i in self.units if i == self.intr_idx)


def _usable_motif(m: str, max_unit_len: int) -> Optional[str]:
    m = (m or "").upper()
    if not m or len(m) > max_unit_len:
        return None
    if m.count("N") > 1 or ("N" in m and len(m) > 3):
        return None  # degenerate VNTR motif (e.g. MUC1)
    return m.replace("N", "G")  # GCN -> GCG: a valid alanine codon


def load_json_catalog(path: Path, max_unit_len: int) -> List[Locus]:
    import json
    with open(path) as f:
        data = json.load(f)
    loci = []
    for x in data.get("loci", []):
        pm = x.get("pathogenic_motif_reference_orientation") or []
        motif = _usable_motif(pm[0] if pm else "", max_unit_len)
        if not motif:
            continue
        entry = {k: x.get(k) for k in ("gene", "benign_min", "benign_max", "intermediate_min",
                                       "intermediate_max", "pathogenic_min", "pathogenic_max")}
        if entry["pathogenic_min"] is None and entry["pathogenic_max"] is None:
            continue  # no size threshold to simulate against (POLG, ...)
        benign = [b for b in (_usable_motif(b, max_unit_len) for b in x.get("benign_motif_reference_orientation") or []) if b]
        # Motif-specific loci: normal alleles are a different motif (RFC1 AAAAG,
        # RAI1 ATTTT). Only used when the benign size range is open/zero-based,
        # otherwise the benign range refers to the pathogenic motif (FGF14).
        bmin, bmax = entry["benign_min"], entry["benign_max"]
        benign_motif = benign[0] if benign and (bmax is None or bmin == 0) else None
        loc = Locus(x["chrom"], int(x["start"]), int(x["end"]), motif, entry["pathogenic_min"],
                    "/".join(x.get("inheritance") or []), x.get("disease") or "", x.get("gene") or "",
                    entry=entry, benign_motif=benign_motif, catalog_id=x.get("id") or "")
        loc.ref_units = max(1, round((loc.end - loc.start) / len(motif)))
        loc.model = LOCUS_MODELS.get(loc.gene, {})
        loci.append(loc)
    return loci


def load_bed_catalog(path: Path, max_unit_len: int) -> List[Locus]:
    loci = []
    with open(path) as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 8:
                continue
            motif = p[3].upper()
            if not motif or "N" in motif or len(motif) > max_unit_len:
                continue
            thr = float(p[4]) if p[4] not in ("", ".") else None
            loc = Locus(p[0], int(p[1]), int(p[2]), motif, thr, p[5], p[6], p[7],
                        entry={"gene": p[7], "pathogenic_min": thr, "intermediate_min": int(math.ceil(thr * 0.8)) if thr else None,
                               "intermediate_max": int(math.ceil(thr)) - 1 if thr else None})
            loc.ref_units = max(1, round((loc.end - loc.start) / len(motif)))
            loc.model = LOCUS_MODELS.get(loc.gene, {})
            loci.append(loc)
    return loci


def load_catalog(path: Path, max_unit_len: int) -> List[Locus]:
    loci = load_json_catalog(path, max_unit_len) if path.suffix == ".json" else load_bed_catalog(path, max_unit_len)
    # one entry per locus interval
    seen, uniq = set(), []
    for l in loci:
        if l.locus_id not in seen:
            seen.add(l.locus_id)
            uniq.append(l)
    return uniq


def _clip(n: int, lo: Optional[int], hi: Optional[int]) -> int:
    if lo is not None:
        n = max(lo, n)
    if hi is not None:
        n = min(hi, n)
    return n


def sample_units(rng: random.Random, loc: Locus, pop: str, category: str) -> int:
    """Number of units for one allele, drawn inside the catalog range of ``category``."""
    bmin, bmax = loc.rng_("benign_min"), loc.rng_("benign_max")
    imin, imax = loc.rng_("intermediate_min"), loc.rng_("intermediate_max")
    pmin, pmax = loc.rng_("pathogenic_min"), loc.rng_("pathogenic_max")
    if is_contraction_locus(loc.entry):            # MIR7-2: disease = fewer units
        if category == "full":
            return max(1, pmax)
        return bmin if bmax is None else rng.randint(bmin, bmax)
    if category == "full" and pmin is not None:
        hi = min(pmax if pmax is not None else pmin + 400, pmin + 150)  # keep files small
        return rng.randint(pmin, max(pmin, hi))
    if category == "intermediate" and imin is not None:
        hi = imax if imax is not None else imin + 10
        return rng.randint(imin, max(imin, min(hi, imin + 40)))
    m = loc.model
    mean = m.get("mean", loc.ref_units) + m.get("pop_shift", {}).get(pop, 0.0)
    sd = m.get("sd", max(1.0, 0.12 * mean))
    n = round(rng.gauss(mean, sd))
    upper = bmax
    if upper is None:  # stay clearly below the next published band
        nxt = imin if imin is not None else pmin
        upper = nxt - 1 if nxt is not None else None
    return max(1, _clip(n, bmin, upper))


def build_allele(rng: random.Random, loc: Locus, n_units: int, motifs: List[str],
                 category: str = "normal") -> Allele:
    """``n_units`` disease-motif units, plus interruption units in between."""
    if category == "normal" and loc.benign_motif and loc.benign_motif in motifs:
        return Allele([motifs.index(loc.benign_motif)] * n_units)  # e.g. RFC1 (AAAAG)n
    intr = loc.model.get("interruption")
    if not intr or intr[0] not in motifs or n_units < 2:
        return Allele([0] * n_units)
    ii, every = motifs.index(intr[0]), intr[1]
    # expanded alleles often lose their interruptions (e.g. FMR1 AGG)
    imin = loc.rng_("intermediate_min") or loc.rng_("pathogenic_min")
    keep_p = 0.9 if (imin is None or n_units < imin) else 0.3
    units: List[int] = []
    for k in range(n_units):
        units.append(0)
        if (k + 1) % every == 0 and k < n_units - 1 and rng.random() < keep_p:
            units.append(ii)
    return Allele(units, intr_idx=ii)


def category_of(loc: Locus, disease_units: int) -> str:
    """Truth category, using the same ranges as the interpretation engine."""
    return classify_units(loc.entry, disease_units)


def is_hemizygous(chrom: str, pos: int, sex: str) -> bool:
    if sex != "male" or chrom not in ("chrX", "chrY"):
        return False
    return not any(s <= pos <= e for s, e in PAR_HG38.get(chrom, []))


def make_header(sample: str, sex: str, contigs: List[str], lengths: Dict[str, int],
                meth: bool, reads_mode: bool, cmd_extra: str) -> pysam.VariantHeader:
    h = pysam.VariantHeader()
    h.add_line(f"##source=tandemTwister{TT_VERSION}")
    mode = "germline" if reads_mode else "assembly"
    h.add_line(f"##command=simulate_cohort.py (ProleTRact test data) tandemtwister {mode} "
               f"-s {1 if sex == 'male' else 0} -sn {sample}{cmd_extra}")
    for c in contigs:
        h.add_line(f"##contig=<ID={c},length={lengths.get(c, 1)}>")
    for line in [
        '##INFO=<ID=TR_type,Number=1,Type=String,Description="TR type STR/VNTR">',
        '##INFO=<ID=MOTIFS,Number=1,Type=String,Description="Tandem repeat motif(s)">',
        '##INFO=<ID=UNIT_LENGTH_AVG,Number=1,Type=String,Description="Average Length of the repeat unit">',
        '##INFO=<ID=REF_SPAN,Number=1,Type=String,Description="Span intervals of the TR on the reference sequence">',
        '##INFO=<ID=MOTIF_IDs_REF,Number=1,Type=String,Description="Motif ids for the reference sequence">',
        '##INFO=<ID=CN_ref,Number=1,Type=String,Description="Number of repeats for the reference sequence">',
        '##FORMAT=<ID=CN,Number=1,Type=String,Description="Copy numbeof the TR for the allele(s)">',
        '##FORMAT=<ID=MI,Number=1,Type=String,Description="Motif ids for the haplotype(s)">',
        '##FORMAT=<ID=SP,Number=1,Type=String,Description="Span of the TR for the allele(s)">',
    ]:
        h.add_line(line)
    if reads_mode:
        h.add_line('##FORMAT=<ID=DP,Number=1,Type=String,Description="Number of Reads supporting each allele">')
        if meth:
            h.add_line('##FORMAT=<ID=MF,Number=1,Type=String,Description="Mean 5mC probability of the CpGs in the TR (plus meth_flank) for the allele(s), same order as CN">')
            h.add_line('##FORMAT=<ID=MC,Number=1,Type=String,Description="Number of CpG calls (CpGs x reads) used for MF for the allele(s)">')
            h.add_line('##FORMAT=<ID=MR,Number=1,Type=String,Description="Number of reads with at least one CpG call used for MF for the allele(s)">')
    h.add_line('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">')
    h.add_line('##FILTER=<ID=LOWQUAL,Description="Low quality">')
    h.add_sample(sample)
    return h


def write_indexed(path: Path, header: pysam.VariantHeader, rows: List[dict]) -> None:
    """Write rows (already sorted) as bgzipped VCF + tabix index."""
    plain = path.with_suffix("")  # strip .gz
    with pysam.VariantFile(str(plain), "w", header=header) as out:
        for r in rows:
            alleles = r["alleles"] if len(r["alleles"]) > 1 else (r["alleles"][0], ".")  # ALT '.'
            rec = out.new_record(contig=r["chrom"], start=r["pos"] - 1, alleles=alleles, id=r["id"])
            for k, v in r["info"].items():
                rec.info[k] = v
            rec.filter.add(r["filter"])
            s = rec.samples[0]
            s["GT"] = r["gt"]
            for k, v in r["fmt"].items():
                s[k] = v
            out.write(rec)
    pysam.tabix_index(str(plain), preset="vcf", force=True)  # -> .vcf.gz + .tbi, removes plain


def info_fields(loc: Locus, motifs: List[str], ref: Allele) -> dict:
    return {
        "TR_type": "STR" if len(loc.motif) <= 6 else "VNTR",
        "MOTIFS": ",".join(motifs),
        "UNIT_LENGTH_AVG": f"{sum(map(len, motifs)) / len(motifs):.6f}",
        "REF_SPAN": ref.spans(motifs),
        "MOTIF_IDs_REF": ref.mi(),
        "CN_ref": str(ref.cn),
    }


# expansions that become methylated (silencing), and how often (C9orf72: a subset)
SILENCED_WHEN_EXPANDED = {"FMR1": 0.85, "AFF2": 0.85, "XYLT1": 0.9, "DIP2B": 0.9, "FRA10AC1": 0.9,
                          "ZNF713": 0.9, "C9orf72": 0.4}
MF_FLOOR = 0.3      # soft-probability floor of unmethylated CpGs (as in real ONT data)
MF_METHYLATED = 0.88


def methylation(rng: random.Random, loc: Locus, allele: Allele, motifs: List[str], dp: int,
                xi: Optional[float] = None):
    """
    MF/MC/MR of one allele. ``xi``: share of cells in which this allele's X is the
    inactive one (females on chrX; 0.5 = random X inactivation, near 0/1 = skewed).
    Expanded alleles of silencing loci are methylated (FMR1 full mutations: 85 %,
    the rest unmethylated full mutations).
    """
    cpg = sum(motifs[i].count("CG") for i in allele.units)
    if cpg == 0 or dp == 0:
        return ".", "0", "0"
    base = MF_FLOOR
    if xi is not None:
        base = MF_FLOOR + (MF_METHYLATED - MF_FLOOR) * xi
    p_sil = SILENCED_WHEN_EXPANDED.get(loc.gene)
    if p_sil and loc.threshold and allele.disease_units() >= loc.threshold and rng.random() < p_sil:
        base = MF_METHYLATED
    mf = min(1.0, max(0.0, rng.gauss(base, 0.04)))
    return f"{mf:.3f}", str(cpg * dp), str(dp)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True, help="output directory")
    ap.add_argument("--catalog", default=str(DEFAULT_CATALOG), help="pathogenic catalog: STRchive-derived JSON (default) or legacy 8-column BED")
    ap.add_argument("--reference", help="indexed FASTA for real anchor bases (optional)")
    ap.add_argument("--n-samples", type=int, default=40)
    ap.add_argument("--mode", choices=["reads", "assembly", "both"], default="both")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--intermediate-rate", type=float, default=0.03, help="per-haplotype rate of intermediate alleles")
    ap.add_argument("--expansion-rate", type=float, default=0.01, help="per-haplotype rate of full-mutation alleles")
    ap.add_argument("--nocall-rate", type=float, default=0.01, help="per-locus rate of no-calls (./.) in reads mode")
    ap.add_argument("--deletion-rate", type=float, default=0.002, help="per-haplotype rate of deleted repeats (CN 0)")
    ap.add_argument("--max-unit-len", type=int, default=12, help="skip catalog loci with longer motifs")
    ap.add_argument("--meth", action="store_true", help="write MF/MC/MR methylation fields (TandemTwister -meth)")
    ap.add_argument("--trios", type=int, default=2, help="number of parent-parent-child trios (child inherits one haplotype from each parent)")
    args = ap.parse_args(argv)

    rng = random.Random(args.seed)
    out = Path(args.out)
    loci = load_catalog(Path(args.catalog), args.max_unit_len)
    if not loci:
        print("no usable loci in catalog", file=sys.stderr)
        return 1

    fasta = pysam.FastaFile(args.reference) if args.reference else None
    lengths = dict(zip(fasta.references, fasta.lengths)) if fasta else HG38_LENGTHS
    contig_order = [c for c in lengths if any(l.chrom == c for l in loci)]
    order = {c: i for i, c in enumerate(contig_order)}
    loci.sort(key=lambda l: (order.get(l.chrom, 999), l.start))

    def anchor(loc: Locus) -> str:
        if fasta:
            try:
                return fasta.fetch(loc.chrom, loc.start - 1, loc.start).upper() or "N"
            except (KeyError, ValueError):
                pass
        return rng.choice("ACGT")

    # Per locus: motif list (disease motif first, optional interruption motif) and REF
    loc_motifs: Dict[str, List[str]] = {}
    loc_ref: Dict[str, Allele] = {}
    loc_anchor: Dict[str, str] = {}
    for loc in loci:
        motifs = [loc.motif]
        intr = loc.model.get("interruption")
        if intr:
            motifs.append(intr[0])
        if loc.benign_motif and loc.benign_motif not in motifs:
            motifs.append(loc.benign_motif)
        loc_motifs[loc.locus_id] = motifs
        ref_units = loc.model.get("mean", loc.ref_units)
        loc_ref[loc.locus_id] = build_allele(random.Random(f"ref{loc.locus_id}"), loc, int(round(ref_units)), motifs)
        loc_anchor[loc.locus_id] = anchor(loc)

    # Samples
    samples = []
    n_trio = min(args.trios, args.n_samples // 3)
    for i in range(args.n_samples):
        samples.append({
            "sample": f"SIM{i + 1:04d}",
            "superpopulation": SUPERPOPS[i % len(SUPERPOPS)],
            "sex": "male" if rng.random() < 0.5 else "female",
            "family": "", "father": "", "mother": "",
        })
    for t in range(n_trio):
        f, m, c = samples[3 * t], samples[3 * t + 1], samples[3 * t + 2]
        fam = f"FAM{t + 1}"
        f["sex"], m["sex"] = "male", "female"
        m["superpopulation"] = c["superpopulation"] = f["superpopulation"]
        for s in (f, m, c):
            s["family"] = fam
        c["father"], c["mother"] = f["sample"], m["sample"]

    # Haplotypes: alleles[sample][locus_id] = [h1, h2] (h2 None for hemizygous loci)
    alleles: Dict[str, Dict[str, List[Optional[Allele]]]] = {}
    nocall: Dict[Tuple[str, str], bool] = {}
    for s in samples:
        alleles[s["sample"]] = {}
        for loc in loci:
            motifs = loc_motifs[loc.locus_id]
            haps = []
            for _ in range(2):
                r = rng.random()
                cat = ("full" if r < args.expansion_rate else
                       "intermediate" if r < args.expansion_rate + args.intermediate_rate else "normal")
                if rng.random() < args.deletion_rate:
                    haps.append(Allele([], deleted=True))
                else:
                    haps.append(build_allele(rng, loc, sample_units(rng, loc, s["superpopulation"], cat), motifs, cat))
            if is_hemizygous(loc.chrom, loc.start + 1, s["sex"]):
                haps[1] = None
            alleles[s["sample"]][loc.locus_id] = haps
            nocall[(s["sample"], loc.locus_id)] = rng.random() < args.nocall_rate

    # Trios: child inherits h1 from the father, h2 from the mother; the
    # paternal allele of the first catalog locus with a threshold expands on
    # transmission (anticipation) so the family view has something to show.
    for t in range(n_trio):
        f, m, c = samples[3 * t], samples[3 * t + 1], samples[3 * t + 2]
        for li, loc in enumerate(loci):
            fh = alleles[f["sample"]][loc.locus_id]
            mh = alleles[m["sample"]][loc.locus_id]
            child = alleles[c["sample"]][loc.locus_id]
            pat = fh[0] if not is_hemizygous(loc.chrom, loc.start + 1, c["sex"]) else None
            mat = mh[0] if rng.random() < 0.5 or mh[1] is None else mh[1]
            if is_hemizygous(loc.chrom, loc.start + 1, c["sex"]):
                child[0], child[1] = mat.copy(), None  # son: X from mother
            else:
                child[0] = pat.copy() if pat else child[0]
                child[1] = mat.copy()
            if li == t and loc.threshold and not is_contraction_locus(loc.entry) and child[0] and not child[0].deleted:
                child[0] = build_allele(rng, loc, int(loc.threshold) + rng.randint(1, 15), loc_motifs[loc.locus_id], "full")

    # Write files
    (out / "reads").mkdir(parents=True, exist_ok=True)
    if args.mode in ("assembly", "both"):
        (out / "assembly").mkdir(parents=True, exist_ok=True)

    truth_rows = []
    for s in samples:
        name, sex = s["sample"], s["sex"]
        read_rows, asm_rows = [], {1: [], 2: []}
        # X inactivation: share of cells with haplotype 1 on the inactive X (mostly random, some skewed)
        skew = None
        if sex == "female":
            skew = rng.uniform(0.35, 0.65) if rng.random() < 0.8 else rng.choice([rng.uniform(0.02, 0.1), rng.uniform(0.9, 0.98)])
        for loc in loci:
            motifs = loc_motifs[loc.locus_id]
            ref = loc_ref[loc.locus_id]
            anc = loc_anchor[loc.locus_id]
            ref_seq = ref.sequence(anc, motifs)
            h1, h2 = alleles[name][loc.locus_id]
            hemi = h2 is None
            info = info_fields(loc, motifs, ref)
            miss = nocall[(name, loc.locus_id)]

            for hap, a in ((1, h1), (2, h2)):
                if a is None:
                    continue
                truth_rows.append({
                    "sample": name, "haplotype": hap, "locus_id": loc.locus_id, "gene": loc.gene,
                    "catalog_id": loc.catalog_id, "disease_motif": loc.motif, "threshold": loc.threshold if loc.threshold is not None else "",
                    "inheritance": loc.inheritance,
                    "total_units": 0 if a.deleted else a.cn,
                    "disease_units": 0 if a.deleted else a.disease_units(),
                    "pure_units": 0 if a.deleted else a.pure_units(),
                    "longest_pure_run": 0 if a.deleted else a.longest_pure(),
                    "interruptions": 0 if a.deleted else a.interruptions(),
                    "category": "deleted" if a.deleted else category_of(loc, a.disease_units()),
                    "reads_nocall": int(miss), "hemizygous": int(hemi),
                })

            # ---------- reads-based diploid record ----------
            if miss:
                fmt = {"CN": "0,0", "MI": ".", "SP": ".", "DP": "0"}
                if args.meth:
                    fmt.update({"MF": ".,.", "MC": "0,0", "MR": "0,0"})
                read_rows.append({"chrom": loc.chrom, "pos": loc.start, "id": loc.locus_id,
                                  "alleles": (ref_seq,), "gt": (None, None), "info": info,
                                  "fmt": fmt, "filter": "LOWQUAL"})
            else:
                # TandemTwister writes male chrX/chrY as a diploid homozygous call
                pair = [h1, h1 if hemi else h2]
                seqs = [anc if a.deleted else a.sequence(anc, motifs) for a in pair]
                alts: List[str] = []
                gts = []
                for sq in seqs:
                    if sq == ref_seq:
                        gts.append(0)
                    else:
                        if sq not in alts:
                            alts.append(sq)
                        gts.append(alts.index(sq) + 1)
                homo = pair[0].mi() == pair[1].mi() and not pair[0].deleted and not pair[1].deleted
                dps = [rng.randint(6, 25), rng.randint(6, 25)]
                fmt = {"CN": f"{0 if pair[0].deleted else pair[0].cn},{0 if pair[1].deleted else pair[1].cn}"}
                if homo:
                    fmt["MI"] = pair[0].mi()
                    fmt["SP"] = pair[0].spans(motifs)
                    fmt["DP"] = str(dps[0] + dps[1])
                else:
                    fmt["MI"] = ",".join("." if a.deleted else a.mi() for a in pair)
                    fmt["SP"] = ",".join("." if a.deleted else a.spans(motifs) for a in pair)
                    fmt["DP"] = f"{dps[0]},{dps[1]}"
                if args.meth:
                    chrx = loc.chrom.lower().replace("chr", "") == "x"
                    xis = [skew, 1 - skew] if (skew is not None and chrx) else [None, None]
                    m = [methylation(rng, loc, a, motifs, d, x) for a, d, x in zip(pair, dps, xis)]
                    fmt["MF"] = ",".join(x[0] for x in m)
                    fmt["MC"] = ",".join(x[1] for x in m)
                    fmt["MR"] = ",".join(x[2] for x in m)
                lowq = min(dps) < 8 and not homo
                read_rows.append({"chrom": loc.chrom, "pos": loc.start, "id": loc.locus_id,
                                  "alleles": (ref_seq, *alts) if alts else (ref_seq,),
                                  "gt": tuple(gts), "info": info, "fmt": fmt,
                                  "filter": "LOWQUAL" if lowq else "PASS"})

            # ---------- assembly per-haplotype records ----------
            for hap, a in ((1, h1), (2, h2)):
                if a is None:
                    continue  # male: no second X haplotype in the assembly
                sq = anc if a.deleted else a.sequence(anc, motifs)
                same = sq == ref_seq
                asm_rows[hap].append({
                    "chrom": loc.chrom, "pos": loc.start, "id": loc.locus_id,
                    "alleles": (ref_seq,) if same else (ref_seq, sq), "gt": (0,) if same else (1,),
                    "info": info, "filter": "PASS",
                    "fmt": {"CN": str(0 if a.deleted else a.cn),
                            "MI": "." if a.deleted else a.mi(),
                            "SP": "." if a.deleted else a.spans(motifs)},
                })

        hdr = make_header(name, sex, contig_order, lengths, args.meth, True, " -rt ONT" + (" -meth true" if args.meth else ""))
        if args.mode in ("reads", "both"):
            write_indexed(out / "reads" / f"{name}.vcf.gz", hdr, read_rows)
        if args.mode in ("assembly", "both"):
            for hap in (1, 2):
                hname = f"{name}_h{hap}"
                write_indexed(out / "assembly" / f"{hname}.vcf.gz",
                              make_header(hname, sex, contig_order, lengths, False, False, ""), asm_rows[hap])

    if args.mode == "assembly":
        os.rmdir(out / "reads")

    with open(out / "samples.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["sample", "superpopulation", "sex", "family", "father", "mother"], delimiter="\t")
        w.writeheader()
        w.writerows(samples)
    # cohort manifests (see proletract/backend/cohort.py) next to the VCFs
    meta_cols = ["superpopulation", "sex", "family", "father", "mother"]
    for sub, cols in (("reads", ["vcf"]), ("assembly", ["vcf_h1", "vcf_h2"])):
        if not (out / sub).is_dir():
            continue
        with open(out / sub / "cohort.tsv", "w", newline="") as f:
            w = csv.writer(f, delimiter="\t")
            w.writerow(["sample"] + cols + ["type"] + meta_cols)
            for smp in samples:
                files = ([f"{smp['sample']}.vcf.gz"] if sub == "reads"
                         else [f"{smp['sample']}_h1.vcf.gz", f"{smp['sample']}_h2.vcf.gz"])
                w.writerow([smp["sample"]] + files + [sub] + [smp.get(c, "") for c in meta_cols])
    with open(out / "truth.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(truth_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(truth_rows)

    n_full = sum(1 for r in truth_rows if r["category"] in ("pathogenic", "reduced_penetrance"))
    n_int = sum(1 for r in truth_rows if r["category"] == "intermediate")
    print(f"Wrote {len(samples)} samples x {len(loci)} loci to {out} "
          f"({n_full} pathogenic-range and {n_int} intermediate haplotypes; truth.tsv has every allele)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
