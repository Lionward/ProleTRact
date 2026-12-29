"""
Backend tests: TandemTwister v0.4.0 parsing, catalog matching, filters and
cohort endpoints. Synthetic data comes from proletract.tools.simulate_cohort,
whose truth.tsv holds the expected value of every allele.

Run:  pytest -q tests
"""
import csv
from concurrent.futures import Future
from pathlib import Path

import pysam
import pytest
from fastapi.testclient import TestClient

from proletract.backend import main as backend
from proletract.backend.main import app, parse_record, parse_record_assembly, match_catalog
from proletract.backend.vcf_utils import fetch_record, per_hap, hap_values, tr_interval
from proletract.backend.interpret import scan_motif, classify_units, interpret_genotype, analyze_allele
from proletract.tools import simulate_cohort

REPO = Path(__file__).resolve().parent.parent
REAL_V040 = REPO / "test_vcfs" / "tt_v0.4.0" / "HG002_pathogenic_v0.4.0_meth.vcf.gz"


# ----------------------------------------------------------------- fixtures

@pytest.fixture(scope="session")
def sim(tmp_path_factory):
    out = tmp_path_factory.mktemp("sim")
    rc = simulate_cohort.main([
        "--out", str(out), "--n-samples", "12", "--seed", "7", "--mode", "both", "--meth",
        "--nocall-rate", "0.05", "--expansion-rate", "0.05", "--deletion-rate", "0.02",
    ])
    assert rc == 0
    with open(out / "truth.tsv") as f:
        truth = list(csv.DictReader(f, delimiter="\t"))
    with open(out / "samples.tsv") as f:
        samples = {r["sample"]: r for r in csv.DictReader(f, delimiter="\t")}
    return out, truth, samples


@pytest.fixture(scope="session")
def client():
    return TestClient(app)


def _region_of(vcf_path, locus_id):
    with pysam.VariantFile(str(vcf_path)) as v:
        for rec in v.fetch():
            if rec.id == locus_id:
                return f"{rec.chrom}:{rec.pos}-{rec.stop}"
    raise KeyError(locus_id)


def _truth_index(truth):
    idx = {}
    for r in truth:
        idx[(r["sample"], r["locus_id"], int(r["haplotype"]))] = r
    return idx


# ------------------------------------------------------------ vcf_utils

def test_per_hap_handles_joined_strings_and_homozygous_single_values():
    assert hap_values("24,17") == ["24", "17"]
    assert per_hap(("24", "17"), 2) == ["24", "17"]
    assert per_hap("0_0_0", 2) == ["0_0_0", "0_0_0"]  # homozygous: one MI for both
    assert per_hap("5", 1) == ["5"]
    assert per_hap(None, 2) == [None, None]


def _write_vcf(path, records, sample="S", fmt_lines=(), version="v0.4.0"):
    h = pysam.VariantHeader()
    h.add_line(f"##source=tandemTwister{version}")
    h.add_line("##command=tandemtwister germline -s 0 -sn S")
    h.add_line("##contig=<ID=chr1,length=100000>")
    h.add_line('##INFO=<ID=MOTIFS,Number=1,Type=String,Description="m">')
    for k in ("CN", "MI", "SP"):
        h.add_line(f'##FORMAT=<ID={k},Number=1,Type=String,Description="x">')
    h.add_line('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">')
    h.add_sample(sample)
    plain = str(path).removesuffix(".gz")
    with pysam.VariantFile(plain, "w", header=h) as out:
        for pos, ref, alts, rid, gt in records:
            r = out.new_record(contig="chr1", start=pos - 1, alleles=(ref, *alts) if alts else (ref, "."), id=rid)
            r.info["MOTIFS"] = "CA"
            r.samples[0]["GT"] = gt
            r.samples[0]["CN"] = "3,3"
            r.samples[0]["MI"] = "0_0_0"
            r.samples[0]["SP"] = "(2-3)_(4-5)_(6-7)"
            out.write(r)
    pysam.tabix_index(plain, preset="vcf", force=True)
    return plain + ".gz"


def test_fetch_record_returns_exact_locus_not_first_overlap(tmp_path):
    # a long locus starting before a short nested one: fetch() yields the long one first
    path = _write_vcf(tmp_path / "ov.vcf.gz", [
        (1000, "A" + "CA" * 50, (), "chr1:1000-1100", (0, 0)),
        (1020, "TCACACA", (), "chr1:1020-1026", (0, 0)),
    ])
    with pysam.VariantFile(path) as v:
        assert fetch_record(v, "chr1:1020-1026").id == "chr1:1020-1026"
        assert fetch_record(v, "chr1:1000-1100").id == "chr1:1000-1100"


def test_nocall_genotype_is_reported_not_dropped(tmp_path):
    path = _write_vcf(tmp_path / "nc.vcf.gz", [(500, "TCACACA", (), "chr1:500-506", (None, None))])
    rec = parse_record(path, "chr1:500-506")
    assert rec is not None, "a ./. call used to raise TypeError and come back as 'region not found'"
    assert rec["gt"] == "./."
    assert rec["missing_h1"] and rec["missing_h2"]
    assert rec["alt_allele1"] == "" and rec["CN_H1"] is None


def test_alt_index_not_shifted_by_dot_alt(tmp_path):
    path = _write_vcf(tmp_path / "multi.vcf.gz", [(500, "TCACA", ("TCACACA", "TCA"), "chr1:500-504", (1, 2))])
    rec = parse_record(path, "chr1:500-504")
    assert rec["alt_allele1"] == "TCACACA" and rec["alt_allele2"] == "TCA"
    assert rec["gt"] == "1/2"


@pytest.mark.parametrize("version", ["v2.0.1", "v0.3.0"])
def test_old_files_list_one_alt_per_haplotype(tmp_path, version):
    # GT only compares copy numbers there: an ALT that GT leaves out is still the allele
    path = _write_vcf(tmp_path / "old.vcf.gz", [
        (500, "TCACA", ("TCACACA",), "chr1:499-504", (0,)),
        (600, "TCACA", ("TCACA", "TCATA"), "chr1:599-604", (0, 1)),
        (700, "TCACA", ("TCA", "TCACACA"), "chr1:699-704", (1, 2)),
        (800, "TCACA", ("TCACACA",), "chr1:799-804", (None,)),
    ], version=version)
    hap = parse_record_assembly(path, "chr1:500-504")
    assert hap["alt_allele"] == "TCACACA" and hap["gt"] == "0"  # GT is shown as written
    het = parse_record(path, "chr1:600-604")
    assert (het["alt_allele1"], het["alt_allele2"]) == ("TCACA", "TCATA")
    both = parse_record(path, "chr1:700-704")
    assert (both["alt_allele1"], both["alt_allele2"]) == ("TCA", "TCACACA")
    nocall = parse_record_assembly(path, "chr1:800-804")
    assert nocall["missing"] and nocall["alt_allele"] == ""


def test_new_files_follow_the_genotype(tmp_path):
    path = _write_vcf(tmp_path / "new.vcf.gz", [
        (500, "TCACA", ("TCACACA",), "chr1:499-504", (0,)),
        (600, "TCACA", ("TCACACA",), "chr1:599-604", (0, 1)),
    ])
    assert parse_record_assembly(path, "chr1:500-504")["alt_allele"] == "TCACA"
    het = parse_record(path, "chr1:600-604")
    assert (het["alt_allele1"], het["alt_allele2"]) == ("TCACA", "TCACACA")


# ------------------------------------------------- simulated cohort vs truth

def test_reads_parser_matches_truth(sim):
    out, truth, samples = sim
    idx = _truth_index(truth)
    checked = 0
    for sample in list(samples)[:6]:
        vcf = out / "reads" / f"{sample}.vcf.gz"
        with pysam.VariantFile(str(vcf)) as v:
            locus_ids = [r.id for r in v.fetch()]
        for lid in locus_ids:
            rec = parse_record(str(vcf), _region_of(vcf, lid))
            assert rec is not None
            t1 = idx[(sample, lid, 1)]
            t2 = idx.get((sample, lid, 2))
            if t1["reads_nocall"] == "1":
                assert rec["gt"] == "./."
                continue
            assert rec["CN_H1"] == t1["total_units"]
            if t2 is None:  # male chrX: TandemTwister writes it as diploid 1/1
                assert rec["hemizygous"] is True
                assert rec["CN_H2"] == t1["total_units"]
            else:
                assert rec["hemizygous"] is False
                assert rec["CN_H2"] == t2["total_units"]
            assert rec["tt_version"] == "v0.4.0"
            assert rec["sample_sex"] == samples[sample]["sex"]
            assert rec["tr_start"] == int(lid.split(":")[1].split("-")[0]) + 1
            assert rec["methylation"] is not None and len(rec["methylation"]) == 2
            checked += 1
    assert checked > 100


def test_assembly_parser_matches_truth(sim):
    out, truth, samples = sim
    idx = _truth_index(truth)
    sample = next(iter(samples))
    for hap in (1, 2):
        vcf = out / "assembly" / f"{sample}_h{hap}.vcf.gz"
        with pysam.VariantFile(str(vcf)) as v:
            ids = [r.id for r in v.fetch()]
        for lid in ids:
            rec = parse_record_assembly(str(vcf), _region_of(vcf, lid))
            t = idx[(sample, lid, hap)]
            assert rec["CN_H"] == int(t["total_units"])
            assert rec["ploidy"] == 1
            assert rec["alt_allele"], "REF-identical haplotypes must keep a sequence (not be dropped)"


def test_cohort_endpoints_count_every_sample(sim, client):
    out, truth, samples = sim
    vcf = out / "reads" / f"{next(iter(samples))}.vcf.gz"
    lid = truth[0]["locus_id"]
    region = _region_of(vcf, lid)
    r = client.get(f"/api/population/region/{region}", params={"folder_path": str(out / "reads")})
    assert r.status_code == 200
    assert len(r.json()["records"]) == len(samples)
    r = client.get(f"/api/population/region/{region}", params={"folder_path": str(out / "assembly")})
    assert r.status_code == 200
    # one record per haplotype file (males have no h2 record on non-PAR chrX)
    expected = sum(1 for t in truth if t["locus_id"] == lid)
    assert len(r.json()["records"]) == expected
    # every population record carries the interpretation (incl. the cohort fast path)
    recs = client.get(f"/api/population/region/{region}", params={"folder_path": str(out / "reads")}).json()["records"]
    assert all(v.get("interpretation") for v in recs.values())
    ids = client.get(f"/api/population/region/{region}/ids",
                     params={"folder_path": str(out / "reads"), "mode": "cohort-read"}).json()
    assert ids["first_record"]["interpretation"]["verdict"]


# ----------------------------------------------------- catalog and filters

def test_catalog_matching():
    htt = match_catalog("chr4", 3074877, 3074933)
    assert htt and htt["gene"] == "HTT" and htt["pathogenic_min"] == 36  # STRchive
    assert htt["intermediate_min"] == 27 and htt["pathogenic_motifs"] == ["CAG"]
    assert htt["region"] == f"chr4:{htt['start'] + 1}-{htt['end']}"  # BED -> 1-based
    assert match_catalog("chr4", 3074940, 3074990) is None  # neighbour must not inherit HTT
    assert match_catalog("4", 3074877, 3074933)["gene"] == "HTT"  # chr prefix optional


def test_catalog_has_no_private_paths():
    src = Path(backend.__file__).read_text()
    assert "/confidential/" not in src
    assert "NA13509" not in src


def test_pathogenic_filter_ignores_reference_copy_number(tmp_path, client):
    # HTT locus, sample alleles 17/18 CAG, reference CN 45 (above threshold 36)
    h = pysam.VariantHeader()
    h.add_line("##source=tandemTwisterv0.4.0")
    h.add_line("##contig=<ID=chr4,length=190214555>")
    for k in ("MOTIFS", "CN_ref"):
        h.add_line(f'##INFO=<ID={k},Number=1,Type=String,Description="x">')
    for k in ("CN", "MI", "SP"):
        h.add_line(f'##FORMAT=<ID={k},Number=1,Type=String,Description="x">')
    h.add_line('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">')
    h.add_sample("S")
    plain = str(tmp_path / "htt.vcf")
    with pysam.VariantFile(plain, "w", header=h) as o:
        r = o.new_record(contig="chr4", start=3074876 - 1, alleles=("C" + "CAG" * 45, "C" + "CAG" * 17, "C" + "CAG" * 18),
                         id="chr4:3074876-3074933")
        r.info["MOTIFS"] = "CAG"
        r.info["CN_ref"] = "45"
        r.samples[0]["GT"] = (1, 2)
        r.samples[0]["CN"] = "17,18"
        out = r.samples[0]
        out["MI"] = "0,0"
        out["SP"] = "(2-4),(2-4)"
        o.write(r)
    pysam.tabix_index(plain, preset="vcf", force=True)
    path = plain + ".gz"
    assert client.post("/api/vcf/load", json={"vcf_path": path}).status_code == 200
    d = client.post("/api/vcf/filter-advanced", json={"vcf_path": path, "pathogenic_only": True}).json()
    assert d["total_matching"] == 0


def test_annotation_filter_empty_list_means_no_match(sim, client):
    out, truth, samples = sim
    vcf = str(out / "reads" / f"{next(iter(samples))}.vcf.gz")
    client.post("/api/vcf/load", json={"vcf_path": vcf})
    all_ = client.post("/api/vcf/filter-advanced", json={"vcf_path": vcf}).json()["total_matching"]
    none = client.post("/api/vcf/filter-advanced", json={"vcf_path": vcf, "annotated_regions": []}).json()
    assert all_ > 0 and none["total_matching"] == 0


def test_genotypes_in_index_never_contain_none(sim, client):
    out, truth, samples = sim
    vcf = str(out / "reads" / f"{next(iter(samples))}.vcf.gz")
    gts = client.post("/api/vcf/load", json={"vcf_path": vcf}).json()["available_genotypes"]
    assert not any("None" in g for g in gts)


def test_population_endpoint_rejects_folders_outside_roots(client, monkeypatch, tmp_path):
    monkeypatch.setenv("PROLETRACT_BROWSE_ROOT", str(tmp_path))
    r = client.get("/api/population/regions", params={"folder_path": "/etc"})
    assert r.status_code == 403


# ------------------------------------------------- interpretation engine

def _entry(gene):
    e = next((x for x in backend.load_pathogenic_catalog() if x["gene"] == gene), None)
    assert e is not None, gene
    return e


def test_scan_motif_counts_units_in_any_phase_and_interruptions():
    seq = "CGG" * 9 + "AGG" + "CGG" * 9 + "AGG" + "CGG" * 10
    r = scan_motif("T" + seq[1:], "CGG")  # first unit damaged by a different anchor
    assert r["pure_units"] == 27 and r["longest_pure"] == 10 and len(r["interruptions"]) == 2
    assert r["units"] == 29  # clinical size: AGG interruptions count as repeat units
    assert scan_motif("GCG" * 12, "CGG")["units"] == 12  # rotation GCG of CGG
    assert scan_motif("GCAGCCGCGGCT", "GCN")["units"] == 4  # IUPAC N
    assert scan_motif("AAAAG" * 20, "AAGGG")["units"] == 0


def test_classify_units_uses_published_ranges_and_sub_bands():
    htt, fmr1 = _entry("HTT"), _entry("FMR1")
    assert [classify_units(htt, n) for n in (20, 30, 37, 45)] == \
        ["normal", "intermediate", "reduced_penetrance", "pathogenic"]
    assert [classify_units(fmr1, n) for n in (30, 50, 100, 250)] == \
        ["normal", "intermediate", "premutation", "pathogenic"]
    mir = _entry("MIR7-2")  # contraction: 3 units pathogenic, 4 benign
    assert classify_units(mir, 3) == "pathogenic" and classify_units(mir, 4) == "normal"
    assert classify_units(_entry("POLG"), 15) == "unknown"  # no pathogenic size range


def test_inheritance_aware_verdicts():
    fxn = _entry("FXN")  # AR
    a = lambda n: "C" + "AAG" * n
    assert interpret_genotype(fxn, [a(10), a(10)])["verdict"] == "normal"
    assert interpret_genotype(fxn, [a(300), a(10)])["verdict"] == "carrier"
    assert interpret_genotype(fxn, [a(300), a(250)])["verdict"] == "pathogenic_range"
    htt = _entry("HTT")  # AD: one allele is enough
    assert interpret_genotype(htt, ["C" + "CAG" * 45, "C" + "CAG" * 17])["verdict"] == "pathogenic_range"
    ar = _entry("AR")  # XR: hemizygous male
    v = interpret_genotype(ar, ["C" + "CAG" * 45, "C" + "CAG" * 45], hemizygous=True, sex="male")
    assert v["verdict"] == "pathogenic_range" and len(v["alleles"]) == 1


def test_rfc1_benign_motif_is_not_called_pathogenic():
    rfc1 = _entry("RFC1")
    v = interpret_genotype(rfc1, ["A" + "AAAAG" * 300, "A" + "AAAAG" * 11])
    assert v["verdict"] == "normal" and "benign motif" in v["alleles"][0]["note"]
    v = interpret_genotype(rfc1, ["A" + "AAGGG" * 500, "A" + "AAGGG" * 450])
    assert v["verdict"] == "pathogenic_range"


def test_polyalanine_gcn_counts_mixed_codons():
    pab = _entry("PABPN1")
    seq = "G" + "GCG" * 6 + "GCA" * 3 + "GCC" * 4  # 13 alanine codons
    assert analyze_allele(seq, pab)["units"] == 13
    assert analyze_allele(seq, pab)["category"] == "pathogenic"


def test_interpretation_reproduces_simulated_truth(sim):
    out, truth, samples = sim
    idx = _truth_index(truth)
    checked = 0
    for sample in list(samples)[:4]:
        vcf = out / "reads" / f"{sample}.vcf.gz"
        with pysam.VariantFile(str(vcf)) as v:
            locus_ids = [r.id for r in v.fetch()]
        for lid in locus_ids:
            rec = parse_record(str(vcf), _region_of(vcf, lid))
            interp = backend.interpret_record(rec)
            assert interp is not None, lid
            t1, t2 = idx[(sample, lid, 1)], idx.get((sample, lid, 2))
            if t1["reads_nocall"] == "1":
                assert interp["verdict"] == "no_call"
                continue
            for t, a in zip([t1] + ([t2] if t2 else []), interp["alleles"]):
                if t["category"] == "deleted":
                    continue
                assert a["category"] == t["category"], (lid, t, a)
                if t["gene"] != "GOLGA8A":  # CT also occurs inside the benign CCTT motif
                    assert a["units"] == int(t["disease_units"]), (lid, t, a)
                checked += 1
    assert checked > 100


def test_region_endpoint_and_overview_return_interpretation(sim, client):
    out, truth, samples = sim
    vcf = str(out / "reads" / f"{next(iter(samples))}.vcf.gz")
    assert client.post("/api/vcf/load", json={"vcf_path": vcf}).status_code == 200
    lid = next(t["locus_id"] for t in truth if t["gene"] == "HTT")
    d = client.get(f"/api/vcf/region/{_region_of(vcf, lid)}", params={"vcf_path": vcf}).json()
    assert d["interpretation"]["gene"] == "HTT"
    ov = client.get("/api/vcf/pathogenic-overview", params={"vcf_path": vcf}).json()
    assert ov["success"] and sum(ov["counts"].values()) == len(ov["rows"])
    assert any(r["gene"] == "HTT" and r["verdict"] != "not_genotyped" for r in ov["rows"])


# ------------------------------------------------ real TandemTwister v0.4.0

needs_real = pytest.mark.skipif(not REAL_V040.exists(), reason="real v0.4.0 test VCF not present")


@needs_real
def test_real_v040_htt_and_fmr1():
    htt = parse_record(str(REAL_V040), "chr4:3074876-3074933")
    assert (htt["gt"], htt["CN_H1"], htt["CN_H2"]) == ("1/2", "24", "17")
    assert htt["motifs"] == ["CAG"] and htt["tt_version"] == "v0.4.0"
    assert htt["tr_start"] == 3074877  # POS is the anchor base in v0.4.0
    fmr1 = parse_record(str(REAL_V040), "chrX:147912049-147912111")
    assert fmr1["hemizygous"] is True  # HG002 is male (-s 1)
    assert fmr1["CN_H1"] == "29" and fmr1["dp_combined"] is True
    assert fmr1["methylation"][0]["mean_5mC"] == pytest.approx(0.286)


@needs_real
def test_real_v040_tr_interval_uses_id():
    with pysam.VariantFile(str(REAL_V040)) as v:
        for rec in v.fetch():
            chrom, s0, e = tr_interval(rec)
            assert rec.id == f"{chrom}:{s0}-{e}"
            assert rec.pos == s0  # v0.4.0: POS = anchor base = BED start


@needs_real
def test_real_v040_overview_has_no_pathogenic_calls(client):
    """HG002 is a healthy reference sample: nothing should reach the pathogenic range."""
    assert client.post("/api/vcf/load", json={"vcf_path": str(REAL_V040)}).status_code == 200
    ov = client.get("/api/vcf/pathogenic-overview", params={"vcf_path": str(REAL_V040)}).json()
    assert not any(r["verdict"].startswith("pathogenic_range") for r in ov["rows"])
    htt = next(r for r in ov["rows"] if r["gene"] == "HTT")
    assert sorted(a["units"] for a in htt["alleles"]) == [17, 24] and htt["verdict"] == "normal"
    atxn2 = next(r for r in ov["rows"] if r["gene"] == "ATXN2")
    # (CTG)8 TTG (CTG)4 TTG (CTG)8: the common 22-repeat allele
    assert sorted(a["units"] for a in atxn2["alleles"]) == [22, 30]


# ------------------------------------------------- Phase 3: scan + background

from proletract.backend import background as refbg


def test_scan_motif_tolerates_mismatched_long_motif_copies():
    # PRNP-like octarepeat: one exact copy then three with one mismatch each
    unit = "CCTCATGGAGGTGGCTGGGGGCAG"[:24]
    var = [unit, unit[:5] + "C" + unit[6:], unit[:10] + "A" + unit[11:], unit[:20] + "T" + unit[21:]]
    r = scan_motif("TT" + "".join(var) + "AA", unit)
    assert r["units"] == 4 and r["pure_units"] == 1 and r["imperfect_copies"] == 3


def test_scan_motif_main_tract_skips_degenerate_tail():
    # 20 GCC, then junk with scattered single GCC copies: the tail is not chained in
    seq = "GCC" * 20 + "".join("ATTAGTGCC" for _ in range(8))
    assert scan_motif(seq, "GCC")["units"] == 20


def test_scan_motif_known_interruptions_are_free():
    seq = "CTG" * 8 + "TTG" + "CTG" * 4 + "TTG" + "CTG" * 8
    assert scan_motif(seq, "CTG", ["TTG"])["units"] == 22


def test_background_loaded_and_htt_median():
    bg = refbg.locus_background("HD_HTT")
    assert bg and bg["main_motif"] == "CAG" and bg["n_alleles"] > 30000
    assert refbg.source_info()["license"].startswith("CC0")
    p = refbg.place(17, bg, "CAG")
    assert p["median"] == 17 and 30 < p["percentile"] < 70 and p["rarity"] == "common"
    long = refbg.place(45, bg, "CAG")
    assert long["rarity"] == "very_rare" and long["outlier"] and long["percentile"] > 99.9


def test_background_boundary_offset_from_ref_allele():
    bg = refbg.locus_background("CCD_RUNX2")
    ref_n = bg["reference_units"]
    # REF allele with 3 more GCN codons than gnomAD's region: sample units shift by 3
    ref = "A" + "GCG" * (ref_n + 3)
    alt = "A" + "GCG" * (ref_n + 3)
    p = refbg.place_allele(alt, "CCD_RUNX2", ref_seq=ref)
    assert p["boundary_offset"] == 3 and p["units"] == ref_n and p["sample_units"] == ref_n + 3


def test_frequency_endpoint(client):
    d = client.get("/api/population/frequency",
                   params={"chr": "chr4", "start": 3074877, "end": 3074933, "units": 40}).json()
    assert d["gene"] == "HTT" and "CAG" in d["motifs"] and "afr" in d["motifs"]["CAG"]["populations"]
    assert d["placement"]["rarity"] == "very_rare"
    assert client.get("/api/population/frequency", params={"chr": "chr1", "start": 1, "end": 10}).status_code == 404
    src = client.get("/api/background/sources").json()
    assert src["n_loci"] >= 70 and "gnomad_str" in src["sources"]


@needs_real
def test_real_v040_background_placements(client):
    assert client.post("/api/vcf/load", json={"vcf_path": str(REAL_V040)}).status_code == 200
    ov = client.get("/api/vcf/pathogenic-overview", params={"vcf_path": str(REAL_V040)}).json()
    rows = {r["gene"]: r for r in ov["rows"]}
    runx2 = [a["background"] for a in rows["RUNX2"]["alleles"]]
    assert all(b["boundary_offset"] == 3 and b["rarity"] == "common" for b in runx2)
    aff2 = rows["AFF2"]["alleles"][0]
    assert aff2["units"] == 26 and aff2["category"] == "normal"
    rfc1 = rows["RFC1"]["alleles"][0]["background"]
    assert rfc1["beyond_short_read"] and not rfc1["outlier"]


# ------------------------------------------------------- Phase 3: cohort stats

from proletract.backend import cohort as cohortstats


def test_wilson_interval():
    w = cohortstats.wilson(0, 30)
    assert w["p"] == 0 and w["lo"] == 0 and 0.10 < w["hi"] < 0.12
    w = cohortstats.wilson(5, 10)
    assert w["lo"] < 0.5 < w["hi"] and abs((w["lo"] + w["hi"]) / 2 - 0.5) < 1e-6
    assert cohortstats.wilson(0, 0)["p"] is None


def test_manifest_and_haplotype_names(sim):
    out, truth, samples = sim
    m = cohortstats.load_manifest(str(out / "assembly"))
    assert m["path"].endswith("cohort.tsv") and len(m["samples"]) == len(samples)
    name = next(iter(samples))
    assert cohortstats.sample_of(str(out / "assembly" / f"{name}_h2.vcf.gz"), "X", m) == (name, 2)
    assert m["samples"][name]["superpopulation"] == samples[name]["superpopulation"]
    # without a manifest: header/file-name patterns
    empty = {"samples": {}, "files": {}}
    assert cohortstats.sample_of("/x/NA1_hap1.vcf.gz", "SAMPLE", empty) == ("NA1", 1)


@pytest.mark.parametrize("mode", ["reads", "assembly"])
def test_locus_stats_match_truth(sim, client, monkeypatch, mode):
    out, truth, samples = sim
    monkeypatch.setattr(backend, "_get_browse_roots", lambda: [str(out)])
    d = client.get("/api/population/locus-stats", params={
        "folder_path": str(out / mode), "chr": "chr4", "start": 3074877, "end": 3074933}).json()
    rows = [t for t in truth if t["gene"] == "HTT" and t["reads_nocall"] == "0"]
    assert d["gene"] == "HTT" and d["n_samples"] == len(samples)
    assert d["n_alleles_called"] == len(rows)
    for cat in ("intermediate", "pathogenic"):
        expect = sum(1 for t in rows if t["category"] == cat)
        assert d["carriers"]["all"]["rows"][cat]["alleles"]["k"] == expect, cat
    assert set(d["superpopulations"]) == {s["superpopulation"] for s in samples.values()}
    assert d["waterfall"][0]["units"] == max(int(t["disease_units"]) for t in rows)


def test_outlier_scan_lists_pathogenic_alleles(sim, client, monkeypatch):
    out, truth, samples = sim
    monkeypatch.setattr(backend, "_get_browse_roots", lambda: [str(out)])
    d = client.get("/api/population/outlier-scan", params={"folder_path": str(out / "reads")}).json()
    assert d["success"] and d["mode"] == "cohort-read" and d["n_loci"] > 60
    flagged = {(r["gene"], o["sample"]) for r in d["rows"] for o in r["outliers"] if o["category"] == "pathogenic"}
    expect = {(t["gene"], t["sample"]) for t in truth
              if t["category"] == "pathogenic" and t["reads_nocall"] == "0" and t["gene"] != "GOLGA8A"}
    assert expect <= flagged


# ------------------------------------------------------------ Phase 4: report

from proletract.backend.interpret import run_length


def test_run_length_matches_frontend_notation():
    assert run_length("CTG" * 8 + "TTG" + "CTG" * 4, "CTG") == "(CTG)8 TTG (CTG)4"
    assert run_length("GCAGCGGCC", "GCN") == "(GCN)3"
    assert run_length("A" * 30 + "CAG" * 2, "CAG") == "[30 bp] (CAG)2"


@needs_real
def test_report_html_and_tsv(client):
    assert client.post("/api/vcf/load", json={"vcf_path": str(REAL_V040)}).status_code == 200
    r = client.get("/api/vcf/report", params={"vcf_path": str(REAL_V040)})
    assert r.status_code == 200 and "text/html" in r.headers["content-type"]
    assert "Sample <strong>HG002</strong>" in r.text and "TandemTwister v0.4.0" in r.text
    assert "includes data from gnomAD" in r.text and "Research use only" in r.text
    assert "(CTG)8 TTG (CTG)4 TTG (CTG)8" in r.text  # ATXN2 22 structure
    t = client.get("/api/vcf/report", params={"vcf_path": str(REAL_V040), "format": "tsv"})
    rows = [l.split("\t") for l in t.text.strip().splitlines()]
    head = rows[0]
    htt = [dict(zip(head, x)) for x in rows[1:] if x[1] == "HTT"]
    assert sorted(int(x["units"]) for x in htt) == [17, 24] and all(x["verdict"] == "normal" for x in htt)
    assert all(len(x) == len(head) for x in rows)


# -------------------------------------------------------------- Phase 4: trios

from proletract.backend import trio as triomod


def _a(u, cat="normal"):
    return {"units": u, "category": cat}


def test_trio_transmission_assignment():
    r = triomod.transmissions([_a(17), _a(60, "pathogenic")], [_a(30, "intermediate"), _a(12)], [_a(17), _a(20)])
    t = {x["from"]: x for x in r["transmissions"]}
    assert t["mother"]["kind"] == "stable" and t["father"]["change"] == 30 and t["father"]["category_change"]
    assert r["status"] == "expansion_to_more_severe_category" and not r["origin_ambiguous"]
    # both parents carry the child's normal allele: origin of the expansion is ambiguous
    amb = triomod.transmissions([_a(44, "pathogenic"), _a(17)], [_a(16), _a(17)], [_a(17), _a(20)])
    assert amb["origin_ambiguous"]
    # son's chrX allele comes from the mother only
    x = triomod.transmissions([_a(30)], [_a(30)], [_a(29), _a(40)], son_x=True)
    assert x["transmissions"][0]["from"] == "mother" and x["status"] == "stable"


def test_trio_endpoint_finds_simulated_expansion(sim, client, monkeypatch):
    out, truth, samples = sim
    monkeypatch.setattr(backend, "_get_browse_roots", lambda: [str(out)])
    d = client.get("/api/population/trios", params={"folder_path": str(out / "reads")}).json()
    trios = [s for s in samples.values() if s["father"] and s["mother"]]
    assert d["n_families"] == len(trios) > 0
    for fam in d["families"]:
        # the simulator expands one paternal allele per trio into the full range
        exp = [l for l in fam["loci"] if l["status"] == "expansion_to_more_severe_category"]
        child_full = {t["gene"] for t in truth if t["sample"] == fam["child"] and t["haplotype"] == "1"
                      and t["category"] in ("pathogenic", "reduced_penetrance") and t["reads_nocall"] == "0"}
        assert {l["gene"] for l in exp} & child_full
        assert fam["counts"].get("stable", 0) > 50


# ------------------------------------------------------- Phase 4: run compare

def test_compare_reads_vs_assembly(sim, client):
    out, truth, samples = sim
    name = next(s for s, m in samples.items() if m["sex"] == "male")
    d = client.get("/api/compare", params={
        "vcf_a": str(out / "reads" / f"{name}.vcf.gz"),
        "vcf_b": str(out / "assembly" / f"{name}_h1.vcf.gz"),
        "vcf_b2": str(out / "assembly" / f"{name}_h2.vcf.gz")}).json()
    # same simulated alleles; reads-mode no-calls are the only differences
    nocalls = {t["locus_id"] for t in truth if t["sample"] == name and t["reads_nocall"] == "1"}
    assert d["n_ploidy_differs"] == 0 and d["n_discordant"] == 0
    assert d["n_called_only_b"] == len(nocalls)
    assert d["n_identical_sequence"] == d["n_called_both"]
    assert all(r["verdict_a"] == r["verdict_b"] or r["verdict_a"] == "no_call" for r in d["catalog"])


def test_compare_detects_length_difference(tmp_path, client):
    """Two copies of one simulated sample, one with an edited allele."""
    from proletract.tools import simulate_cohort as sc
    a = tmp_path / "a"
    assert sc.main(["--out", str(a), "--n-samples", "1", "--seed", "3", "--mode", "reads", "--trios", "0"]) == 0
    src = a / "reads" / "SIM0001.vcf.gz"
    dst = tmp_path / "b.vcf.gz"
    with pysam.VariantFile(str(src)) as vin, pysam.VariantFile(str(dst), "wz", header=vin.header) as vout:
        changed = None
        for rec in vin.fetch():
            if changed is None and rec.alts and len(rec.alts[0]) > 10:
                rec.alts = (rec.alts[0] + rec.alts[0][1:7],) + tuple(rec.alts[1:])
                changed = rec.id
            vout.write(rec)
    pysam.tabix_index(str(dst), preset="vcf", force=True)
    d = client.get("/api/compare", params={"vcf_a": str(src), "vcf_b": str(dst)}).json()
    assert d["n_discordant"] == 1 and d["discordant"][0]["id"] == changed and d["discordant"][0]["max_diff_bp"] == 6


# ---------------------------------------------------------- Phase 4: index

import os as _os
from proletract.backend import cohort_index


@pytest.fixture(autouse=True, scope="session")
def _isolated_index(tmp_path_factory):
    """Keep the cohort index out of ~/.cache during tests."""
    d = tmp_path_factory.mktemp("index")
    old = _os.environ.get("PROLETRACT_CACHE_DIR")
    _os.environ["PROLETRACT_CACHE_DIR"] = str(d)
    yield
    if old is None:
        _os.environ.pop("PROLETRACT_CACHE_DIR", None)
    else:
        _os.environ["PROLETRACT_CACHE_DIR"] = old


def test_cohort_index_reused_and_invalidated(sim, monkeypatch, tmp_path):
    import shutil
    out, truth, samples = sim
    folder = tmp_path / "cohort"
    shutil.copytree(out / "reads", folder)
    backend._cohort_scan_cache.clear()
    calls = []
    real = backend._scan_file_catalog
    monkeypatch.setattr(backend, "_scan_file_catalog", lambda a: (calls.append(a[0]), real(a))[1])
    monkeypatch.setattr(backend, "ProcessPoolExecutor", _ThreadPool)
    _, files, _, first = backend._cohort_catalog_records(str(folder), None)
    assert len(calls) == len(files)
    backend._cohort_scan_cache.clear()  # as after a restart
    calls.clear()
    _, _, _, again = backend._cohort_catalog_records(str(folder), None)
    assert calls == [] and {k: len(v) for k, v in again.items()} == {k: len(v) for k, v in first.items()}
    # touching one file re-parses only that file
    f0 = files[0]
    _os.utime(f0, ns=(_os.stat(f0).st_atime_ns, _os.stat(f0).st_mtime_ns + 10**9))
    backend._cohort_scan_cache.clear()
    calls.clear()
    backend._cohort_catalog_records(str(folder), None)
    assert calls == [f0]
    rows = cohort_index.matrix_rows(again, {e["id"]: e for e in backend.load_pathogenic_catalog()})
    path = cohort_index.export_matrix(rows, str(tmp_path / "m.tsv"))
    with open(path) as fh:
        assert fh.readline().split("\t")[0] == "sample" and sum(1 for _ in fh) == len(rows)


class _ThreadPool:
    """In-process stand-in for ProcessPoolExecutor (so monkeypatched workers are seen)."""
    def __init__(self, *a, **k):
        pass

    def __enter__(self):
        return self

    def __exit__(self, *a):
        return False

    def submit(self, fn, arg):
        future = Future()
        try:
            future.set_result(fn(arg))
        except Exception as e:
            future.set_exception(e)
        return future

    def map(self, fn, it):
        return map(fn, it)


def test_region_samples_served_from_index(sim, client, monkeypatch, tmp_path):
    import shutil
    out, truth, samples = sim
    folder = tmp_path / "cohort_idx"
    shutil.copytree(out / "reads", folder)
    vcf = folder / f"{next(iter(samples))}.vcf.gz"
    region = _region_of(vcf, truth[0]["locus_id"])
    params = {"folder_path": str(folder), "sample_names": ",".join(samples), "mode": "cohort-read"}
    client.get(f"/api/population/region/{region}/ids", params={"folder_path": str(folder)})
    parsed = client.get(f"/api/population/region/{region}/samples", params=params).json()["records"]
    assert len(parsed) == len(samples)
    backend._cohort_scan_cache.clear()
    backend._cohort_catalog_records(str(folder), None)  # fills the index
    calls = []

    class _NoParse(_ThreadPool):
        def submit(self, fn, args):
            calls.append(args[0])
            raise AssertionError("parsed a file that is in the index")
    monkeypatch.setattr(backend, "ProcessPoolExecutor", _NoParse)
    indexed = client.get(f"/api/population/region/{region}/samples", params=params).json()["records"]
    assert calls == []
    assert indexed == parsed


# ------------------------------------------- population coverage / locus list

def test_population_coverage_counts_shared_loci(sim, client):
    out, truth, samples = sim
    names = list(samples)
    vcf = out / "reads" / f"{names[0]}.vcf.gz"
    d = client.get("/api/population/coverage",
                   params={"folder_path": str(out / "reads"), "vcf_path": str(vcf)}).json()
    assert d["population_files"] == len(samples)
    assert d["sample_loci"] > 0 and d["shared_count"] == d["sample_loci"]
    assert all({"region", "population_region"} <= set(s) for s in d["shared"])
    # a population with no overlapping loci reports zero shared, not an error
    if REAL_V040.exists():
        d2 = client.get("/api/population/coverage",
                        params={"folder_path": str(out / "reads"), "vcf_path": str(REAL_V040)}).json()
        assert d2["shared_count"] <= d2["sample_loci"]


def test_filter_records_carry_gene_and_verdict(sim, client):
    out, truth, samples = sim
    vcf = str(out / "reads" / f"{next(iter(samples))}.vcf.gz")
    d = client.post("/api/vcf/filter-advanced", json={"vcf_path": vcf, "catalog_only": True}).json()
    assert d["records"], "simulated loci come from the catalog"
    assert all(r.get("gene") for r in d["records"])
    assert all(r.get("clinical_verdict") for r in d["records"])
    nonnormal = client.post("/api/vcf/filter-advanced", json={
        "vcf_path": vcf, "clinical_verdicts": ["pathogenic_range", "pathogenic_range_single_allele"]}).json()
    assert all(r["clinical_verdict"].startswith("pathogenic_range") for r in nonnormal["records"])


def test_search_and_page_find_catalog_loci_by_overlap(client):
    vcf = str(REAL_V040)
    d = client.get("/api/vcf/search", params={"vcf_path": vcf, "q": "fmr1"}).json()
    hit = d["genes"][0]
    assert hit["gene"] == "FMR1" and hit["region"] and hit["region"] != hit["catalog_region"]
    # catalog coordinates differ from POS-END: the page must still be found, under the VCF's own name
    page = client.get("/api/vcf/region-page", params={"vcf_path": vcf, "region": hit["catalog_region"]}).json()
    assert page["success"] and page["region"] == hit["region"]
    by_index = client.get("/api/vcf/region-by-index", params={"vcf_path": vcf, "region_index": page["index"]}).json()
    assert by_index["region"] == hit["region"]
    # in the VCF, but hidden by the genotype filter
    hidden = client.get("/api/vcf/region-page", params={"vcf_path": vcf, "region": hit["region"], "genotype_filter": "9/9"})
    assert hidden.status_code == 200 and hidden.json()["success"] is False and hidden.json()["region"] == hit["region"]
    assert client.get("/api/vcf/region-page", params={"vcf_path": vcf, "region": "chr1:1-2"}).status_code == 404


def test_search_by_disease_and_coordinates(client):
    vcf = str(REAL_V040)
    ask = lambda q: client.get("/api/vcf/search", params={"vcf_path": vcf, "q": q}).json()
    assert any(g["gene"] == "HTT" for g in ask("huntington")["genes"])
    region = ask("HTT")["genes"][0]["region"]
    chrom, span = region.split(":")
    start = int(span.split("-")[0])
    assert ask(f"{chrom}:{start:,}-{start + 5:,}")["regions"] == [region]
    assert region in ask(region[:9])["regions"]
    # a single position inside the locus, in any spelling of the chromosome
    assert ask(f"{chrom}:{start + 5:,}")["regions"][0] == region
    assert ask(f"{chrom[3:]}:{start + 5}")["regions"][0] == region
    assert ask(f"{chrom.upper()}:{start + 5}")["regions"][0] == region
    assert ask("  ") == {"genes": [], "regions": []}


def test_muc1_frameshift_unit_not_called_from_rotations():
    e = _entry("MUC1")
    benign = e["benign_motifs"][0]
    path = e["pathogenic_motifs"][0]
    normal = "A" + benign * 40
    r = interpret_genotype(e, [normal, normal])
    assert [a["units"] for a in r["alleles"]] == [0, 0]
    assert not any("frameshift" in w for w in r["warnings"])
    dup = "A" + benign * 20 + path + benign * 19
    r = interpret_genotype(e, [dup, normal])
    assert r["alleles"][0]["units"] == 1 and r["alleles"][1]["units"] == 0
    assert any("frameshift" in w for w in r["warnings"])
    if REAL_V040.exists():
        rec = parse_record(str(REAL_V040), "chr1:155188505-155192239")
        r = interpret_genotype(e, [rec["alt_allele1"], rec["alt_allele2"]])
        assert [a["units"] for a in r["alleles"]] == [0, 0]


# ------------------------------------------------------------- methylation

from proletract.backend import methylation as methmod

_BASE = {"median": 0.28, "q1": 0.25, "q3": 0.31, "n": 60}


def _m(mf, calls=400, reads=12):
    return {"mean_5mC": mf, "cpg_calls": calls, "reads": reads}


def test_methylation_flags_silenced_and_unmethylated_full_mutations():
    e = _entry("FMR1")
    full = [{"category": "pathogenic", "units": 320}]
    r = methmod.interpret_methylation(e, full, [_m(0.9)], _BASE, chrom="chrX", sex="male", hemizygous=True)
    assert r["alleles"][0]["status"] == "hyper"
    assert any(f["level"] == "warn" and "silencing" in f["text"] for f in r["flags"])
    r = methmod.interpret_methylation(e, full, [_m(0.3)], _BASE, chrom="chrX", sex="male", hemizygous=True)
    assert any("unmethylated or mosaic full mutation" in f["text"] for f in r["flags"])
    # premutations are normally unmethylated: no warning
    r = methmod.interpret_methylation(e, [{"category": "premutation", "units": 80}], [_m(0.3)], _BASE,
                                      chrom="chrX", sex="male", hemizygous=True)
    assert not any(f["level"] == "warn" for f in r["flags"])


def test_methylation_allele_specific_and_coverage():
    e = _entry("XYLT1")
    alleles = [{"category": "pathogenic", "units": 90}, {"category": "normal", "units": 20}]
    r = methmod.interpret_methylation(e, alleles, [_m(0.9), _m(0.3)], _BASE, chrom="chr16")
    assert r["allele_specific"] and r["delta"] == pytest.approx(0.6)
    assert any("expanded allele is the methylated one" in f["text"] for f in r["flags"])
    r = methmod.interpret_methylation(e, alleles, [_m(0.9, calls=5, reads=5), _m(0.3)], _BASE, chrom="chr16")
    assert not r["allele_specific"] and r["alleles"][0]["status"] == "low_coverage"
    # female chrX: unequal alleles read as skewed X inactivation
    r = methmod.interpret_methylation(_entry("AFF2"), [{"category": "normal"}, {"category": "normal"}],
                                      [_m(0.85), _m(0.32)], _BASE, chrom="chrX", sex="female")
    assert any("skewed X inactivation" in f["text"] for f in r["flags"])


def test_methylation_no_cpg_repeat_and_real_baseline():
    r = methmod.interpret_methylation(_entry("HTT"), [{"category": "normal"}] * 2, [None, None], _BASE, chrom="chr4")
    assert any("No CpG in the repeat" in f["text"] for f in r["flags"])
    if REAL_V040.exists():
        b = methmod.sample_baseline(str(REAL_V040))
        assert b and 0.2 < b["median"] < 0.35 and b["n"] > 40


def test_cohort_methylation_endpoint(sim, client):
    out, truth, samples = sim
    d = client.get("/api/population/locus-methylation",
                   params={"folder_path": str(out / "reads"), "chr": "chrX", "start": 147912050, "end": 147912111}).json()
    assert d["gene"] == "FMR1" and d["points"]
    assert all(0 <= p["mean_5mC"] <= 1 for p in d["points"])


# ------------------------------------------------- population view / sample QC

def test_locus_stats_alleles_and_exclude_sample(sim, client, monkeypatch):
    out, truth, samples = sim
    monkeypatch.setattr(backend, "_get_browse_roots", lambda: [str(out)])
    params = {"folder_path": str(out / "reads"), "chr": "chr4", "start": 3074877, "end": 3074933}
    d = client.get("/api/population/locus-stats", params=params).json()
    assert len(d["alleles"]) == d["n_alleles_called"]
    assert {"sample", "units", "category"} <= set(d["alleles"][0])
    me = d["alleles"][0]["sample"]
    e = client.get("/api/population/locus-stats", params={**params, "exclude_sample": me}).json()
    assert e["excluded_sample"] == me and e["n_samples"] == d["n_samples"] - 1
    assert all(a["sample"] != me for a in e["alleles"])


def test_sample_qc_on_real_v040_vcf(client):
    d = client.get("/api/vcf/qc", params={"vcf_path": str(REAL_V040)}).json()
    assert d["run"]["tt_version"] == "v0.4.0" and d["run"]["sex_given"] == "male" and d["run"]["methylation"]
    assert d["loci"] == 73 and d["called"] + d["no_call"] == d["loci"]
    assert sum(d["zygosity"].values()) == d["loci"]
    assert sum(b["n"] for b in d["length_change"]["histogram"]) == d["length_change"]["n_alleles"]
    same = next(b for b in d["length_change"]["histogram"] if b["side"] == "same")["n"]
    assert d["length_change"]["changed"] == d["length_change"]["n_alleles"] - same
    exp = d["length_change"]["expansions"]
    assert exp and all(c["delta_bp"] > 0 for c in exp)
    assert [abs(c["delta_bp"]) for c in exp] == sorted((abs(c["delta_bp"]) for c in exp), reverse=True)
    assert len({c["region"] for c in exp}) == len(exp)
    assert d["depth"]["median"] > 0 and d["methylation"]["baseline"]["n"] > 40
    assert d["sex_check"]["status"] == "too_few_loci"  # 73 pathogenic loci are too few chrX/chrY loci


def test_sample_qc_delta_bins_keep_one_bp_changes():
    from proletract.backend.qc import _delta_hist
    h = _delta_hist([-1, 0, 0, 1, 4, 5, -600])
    get = lambda side, lo: next(b["n"] for b in h if b["side"] == side and b["lo"] == lo)
    assert get("con", 1) == 1 and get("same", 0) == 2 and get("exp", 1) == 2 and get("exp", 5) == 1
    assert get("con", 500) == 1 and sum(b["n"] for b in h) == 7


def test_overview_loads_vcf_on_demand(client):
    backend.vcf_cache.pop(str(REAL_V040), None)  # as after a server restart
    r = client.get("/api/vcf/pathogenic-overview", params={"vcf_path": str(REAL_V040)})
    assert r.status_code == 200 and len(r.json()["rows"]) > 70
    assert client.get("/api/vcf/pathogenic-overview", params={"vcf_path": "/no/such.vcf.gz"}).status_code == 404


def test_package_version_and_cli():
    import subprocess, sys
    from proletract import __version__
    out = subprocess.run([sys.executable, "-m", "proletract.cli.main", "--version"], capture_output=True, text=True, cwd=REPO)
    assert out.returncode == 0 and __version__ in out.stdout


def test_map_files_keeps_order_and_survives_a_bad_file(monkeypatch):
    assert backend.map_files(int, ["3", "x", "1"]) == [3, None, 1]
    monkeypatch.setattr(backend, "SERIAL_SECONDS", 0)          # everything in worker processes
    assert backend.map_files(int, ["3", "x", "1"]) == [3, None, 1]
    assert backend.map_files(int, []) == []


def test_catalog_search_puts_the_exact_gene_first(client):
    genes = [r["gene"] for r in client.get("/api/pathogenic/search", params={"gene": "ATXN1"}).json()["regions"]]
    assert genes[0] == "ATXN1" and "ATXN10" in genes
    assert "ATXN1" in [r["gene"] for r in client.get("/api/pathogenic/search", params={"gene": "spinocerebellar"}).json()["regions"]]


def test_cohort_loaded_again_sees_new_files(sim, client, tmp_path):
    import shutil
    out, _, _ = sim
    files = sorted((out / "reads").glob("*.vcf.gz"))
    folder = tmp_path / "grows"
    folder.mkdir()
    def add(f):
        for g in (f, Path(str(f) + ".tbi")):
            shutil.copy(g, folder)
    def names():
        assert client.post("/api/population/load", json={"folder_path": f"{folder}/"}).status_code == 200
        r = client.get("/api/population/region/chr6:16327633-16327729/ids", params={"folder_path": f"{folder}/"})
        return [x["sample_name"] for x in r.json()["sample_ids"]]
    add(files[0])
    assert len(names()) == 1
    assert client.get("/api/population/regions", params={"folder_path": f"{folder}/"}).json()["cached"] is False
    add(files[1])
    assert names() == sorted(names()) and len(names()) == 2
    assert client.get("/api/population/regions", params={"folder_path": f"{folder}/"}).json()["cached"] is False
