"""
TandemTwister v0.6.0 side tables: somatic table, error model, molecule table, HPM and NOT_SPANNING.

test_vcfs/tt_v0.6.0/real_example: real TandemTwister v0.6.0 output (its test BAM, too few regions for
the error model, so nothing is tested). test_vcfs/tt_v0.6.0/simulated: SIMULATED in the v0.6.0 layout
with mosaic copies, every status and homopolymers.

Run:  pytest -q tests/test_somatic.py
"""
from pathlib import Path

import pytest
from fastapi.testclient import TestClient

from proletract.backend import somatic
from proletract.backend.main import app

REPO = Path(__file__).resolve().parent.parent
REAL = REPO / "test_vcfs" / "tt_v0.6.0" / "real_example"
SIM = REPO / "test_vcfs" / "tt_v0.6.0" / "simulated"
SIM_VCF = SIM / "HG002_sim_v0.6.0.vcf.gz"


@pytest.fixture(scope="module")
def client():
    return TestClient(app)


def test_parse_somatic_row_without_changed_reads():
    # a real v0.6.0 row (test BAM): no changed reads -> '.' columns, p = q = 1
    line = ("chr1:30824-30989\tTC\t2\t4\t161\tfew_reads\t.\t.\t0\t0\t.\t.\t.\t.\t.\t.\t1\t1\t.\t"
            "161:1,171:1,175:1,176:1\tlength\t161:0.1.0.0.0.0,171:0.1.0.0.0.0,175:0.0.0.0.1.0,176:0.1.0.0.0.0\n")
    r = somatic.parse_somatic_row(line)
    assert r["status_group"] == "not_tested" and r["status_label"] == "Few reads"
    assert r["inherited_length"] == 161 and r["changed_reads"] == 0 and r["fraction"] == 0
    assert r["direction"] is None and r["fraction_low"] is None and r["p"] == 1 and r["q"] == 1
    assert r["lengths"] == [[161, 1], [171, 1], [175, 1], [176, 1]]
    assert r["read_kinds"][2] == {"length": 175, "counts": [0, 0, 0, 0, 1, 0]}
    assert r["phasing"] == "length"


def test_parse_somatic_row_with_changed_reads():
    line = ("chr4:3074876-3074933\tCAG\t2\t35\t51\tmosaic\tlonger\t3\t5\t0.143\t0.063\t0.294\t66\t60\t81\t"
            "0.00888\t1.44e-05\t0.000823\tno\t50:2,51:27,60:1,66:3,81:1\tHP\t.\n")
    r = somatic.parse_somatic_row(line)
    assert r["status_group"] == "mosaic" and r["direction"] == "longer"
    assert r["fraction"] == pytest.approx(0.143) and r["fraction_high"] == pytest.approx(0.294)
    assert r["q"] == pytest.approx(0.000823) and r["like_other_haplotype"] is False
    assert r["read_kinds"] == []
    assert somatic.parse_somatic_row("too\tfew\tcolumns") is None


def test_every_documented_status_has_an_explanation():
    documented = {"mosaic", "not_mosaic", "few_reads", "not_phased", "high_depth", "no_model", "no_normal",
                  "in_normal", "like_other_copy", "uneven_copies", "both_copies", "irregular"}
    assert documented <= set(somatic.STATUS_INFO)
    assert {g for g, _, _ in somatic.STATUS_INFO.values()} == set(somatic.GROUP_LABELS)


def test_run_mode_from_command():
    m = somatic.run_mode("tandemtwister somatic -b t.bam -r ref.fa -m r.bed -o t -s 0 -rt CCS -btg 1 "
                         "-nm normal.somatic.tsv.gz -em normal.error_model.tsv -sp 0.0005")
    assert m["subcommand"] == "somatic" and m["tumour_normal"] and m["tagged_bam"]
    assert m["somatic_p"] == "0.0005" and m["error_model_input"] == "normal.error_model.tsv"
    assert m["homopolymer_model"] is False  # default off for CCS
    g = somatic.run_mode("./tandemtwister germline -b x.bam -rt ONT -mol true")
    assert g["subcommand"] == "germline" and g["molecules"] and g["homopolymer_model"] is True
    assert somatic.run_mode(None) == {"subcommand": None}


def test_companions_found_by_output_prefix():
    f = somatic.companion_paths(str(REAL / "ex.vcf.gz"))
    assert f["somatic"] and f["error_model"] and f["molecules"] is None
    g = somatic.companion_paths(str(REAL / "exg.vcf.gz"))
    assert g["molecules"] and g["somatic"] is None


def test_real_v060_tables(client):
    s = client.get("/api/vcf/somatic/summary", params={"vcf_path": str(REAL / "ex.vcf.gz")}).json()
    assert s["copies"] == 11 and s["tested"] == 0 and s["bad_lines"] == 0
    assert s["status_counts"] == {"not_phased": 9, "few_reads": 2}
    m = client.get("/api/vcf/somatic/error-model", params={"vcf_path": str(REAL / "ex.vcf.gz")}).json()
    assert m["rates"] == [] and m["wrong_tags"]["haplotypes"] == 0
    r = client.get("/api/vcf/somatic/region", params={"vcf_path": str(REAL / "exg.vcf.gz"),
                                                      "region": "chr1:16682-16774"}).json()
    assert r["somatic"] is None
    mol = r["molecules"]
    assert mol["total"] == sum(mol["status_counts"].values()) == len(mol["reads"])
    assert mol["status_counts"].get("ends_in_repeat") == 1  # NOT_SPANNING=1 in the VCF
    st = client.get("/api/vcf/region/chr1:16682-16774", params={"vcf_path": str(REAL / "exg.vcf.gz")}).json()
    assert st["record"]["not_spanning"] == 1 and st["record"]["tt_version"] == "v0.6.0"


def test_simulated_summary_and_region(client):
    s = client.get("/api/vcf/somatic/summary", params={"vcf_path": str(SIM_VCF)}).json()
    assert s["status_counts"]["mosaic"] == len(s["mosaic"]) > 0
    genes = {m["gene"] for m in s["mosaic"]}
    assert {"HTT", "DMPK"} <= genes
    qs = [m["q"] for m in s["mosaic"]]
    assert qs == sorted(qs)
    assert all(p["fraction"] is not None and p["p"] is not None for p in s["points"])
    assert s["group_counts"]["probably_not"] > 0 and s["group_counts"]["not_tested"] > 0

    r = client.get("/api/vcf/somatic/region", params={"vcf_path": str(SIM_VCF),
                                                      "region": "chr4:3074876-3074933"}).json()
    assert r["region_id"] == "chr4:3074876-3074933"
    assert [x["haplotype"] for x in r["somatic"]] == [1, 2]
    assert any(x["status"] == "mosaic" for x in r["somatic"])
    used = sum(n for k, n in r["molecules"]["status_counts"].items() if k in ("spanning", "clipped_spanning"))
    assert used == sum(x["reads"] for x in r["somatic"])

    # male chrX outside the PARs: one copy, haplotype 0
    fx = client.get("/api/vcf/somatic/region", params={"vcf_path": str(SIM_VCF),
                                                       "region": "chrX:147912049-147912111"}).json()
    assert [x["haplotype"] for x in fx["somatic"]] == [0] and fx["somatic"][0]["phasing"] == "haploid"


def test_status_endpoint_and_missing_tables(client):
    st = client.get("/api/vcf/somatic/status", params={"vcf_path": str(SIM_VCF)}).json()
    assert st["has_somatic"] and st["has_molecules"] and st["has_error_model"]
    assert st["run"]["subcommand"] == "somatic" and st["tt_version"] == "v0.6.0"
    v040 = REPO / "test_vcfs" / "tt_v0.4.0" / "HG002_pathogenic_v0.4.0_meth.vcf.gz"
    st = client.get("/api/vcf/somatic/status", params={"vcf_path": str(v040)}).json()
    assert not st["has_somatic"] and st["run"]["subcommand"] == "germline"
    assert client.get("/api/vcf/somatic/summary", params={"vcf_path": str(v040)}).status_code == 404


def test_hpm_and_homopolymer_qc(client):
    qc = client.get("/api/vcf/qc", params={"vcf_path": str(SIM_VCF)}).json()
    hp = qc["homopolymer"]
    assert hp["loci"] == hp["called"] == hp["with_hpm"] > 0
    assert sum(b["n"] for b in hp["hpm_histogram"]) == hp["with_hpm"]
    assert qc["not_spanning"]["loci"] >= 1 and qc["run"]["subcommand"] == "somatic"
    # a homopolymer record carries HPM in the locus record
    import pysam
    with pysam.VariantFile(str(SIM_VCF)) as v:
        rec = next(r for r in v if "HPM" in r.info)
        region = rec.id
    r = client.get(f"/api/vcf/region/{region}", params={"vcf_path": str(SIM_VCF)}).json()["record"]
    assert r["is_homopolymer"] and 0 < r["hpm"] <= 1 and r["somatic_run"]
    # older VCFs: no HPM / NOT_SPANNING, no homopolymer section
    v040 = REPO / "test_vcfs" / "tt_v0.4.0" / "HG002_pathogenic_v0.4.0_meth.vcf.gz"
    old = client.get("/api/vcf/qc", params={"vcf_path": str(v040)}).json()
    assert old["not_spanning"] is None
