"""
The reads of ExpansionHunter. The files are made up here in the format of ExpansionHunter (no output of the tool): a locus
(CAG)*CAACAG(CCG)* with 17 + 7 and 80 + 10 copies. The name of each read ends with the allele it is from.
"""

import random

import pysam
import pytest
from fastapi.testclient import TestClient

from proletract.backend import pileup
from proletract.backend.callers import open_vcf
from proletract.backend.main import app

FIRST, SECOND = "chrS:3000-3057", "chrS:3063-3084"
START = {0: 2000, 1: 3000, 2: 3057, 3: 3063, 4: 3084}
LENGTH = 150
client = TestClient(app)


def _write_reads(path):
    """Error-free reads of 150 bases every 10 bases along both alleles. Returns how many of each kind there are."""
    rnd = random.Random(1)
    left, right = ("".join(rnd.choice("ACGT") for _ in range(1000)) for _ in range(2))
    header = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.4"}, "SQ": [{"SN": "chrS", "LN": 6084}]})
    truth = {"17": 0, "80": 0, "inside": 0, "second": {7: 0, 10: 0}}
    with pysam.AlignmentFile(str(path), "wb", header=header) as f:
        for first, second in ((17, 7), (80, 10)):
            nodes = [(0, left), *[(1, "CAG")] * first, (2, "CAACAG"), *[(3, "CCG")] * second, (4, right)]
            allele = "".join(b for _, b in nodes)
            a, b = 1000, 1000 + 3 * first
            c, d = b + 6, b + 6 + 3 * second
            for n, p in enumerate(range(750, d + 100, 10)):
                e = p + LENGTH
                pieces, at = [], 0
                for node, bases in nodes:
                    x, y = max(p, at), min(e, at + len(bases))
                    if x < y:
                        pieces.append((node, x - at, y - x))
                    at += len(bases)
                r = pysam.AlignedSegment(header)
                r.query_name, r.flag, r.reference_id = f"r{n}_{first}", 77 if n % 2 else 189, 0
                r.reference_start = START[pieces[0][0]] + pieces[0][1]
                r.query_sequence = allele[p:e]
                r.query_qualities = pysam.qualitystring_to_array("I" * LENGTH)
                r.set_tag("XG", f"DEMO,{pieces[0][1]}," + "".join(f"{node}[{m}M]" for node, _, m in pieces))
                f.write(r)
                truth[str(first)] += p < a and e > b
                truth["inside"] += a <= p and e <= b
                truth["second"][second] += p < c and e > d
    return truth


@pytest.fixture(scope="module")
def sim(tmp_path_factory):
    folder = tmp_path_factory.mktemp("eh")
    info = "".join(f'##INFO=<ID={k},Number=1,Type={t},Description="x">\n' for k, t in (
        ("END", "Integer"), ("REF", "Integer"), ("REPID", "String"), ("RL", "Integer"), ("RU", "String"), ("VARID", "String")))
    fields = "".join(f'##FORMAT=<ID={k},Number=1,Type=String,Description="x">\n' for k in ("GT", "SO", "REPCN", "REPCI", "ADSP", "ADFL", "ADIR"))
    (folder / "sim.vcf").write_text(
        "##fileformat=VCFv4.1\n" + info + fields + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
        "chrS\t3000\t.\tA\t<STR17>,<STR80>\t.\tPASS\tEND=3057;REF=19;RL=57;RU=CAG;VARID=DEMO;REPID=DEMO\t"
        "GT:SO:REPCN:REPCI:ADSP:ADFL:ADIR\t1/2:SPANNING/INREPEAT:17/80:17-17/66-110:9/0:9/9:0/9\n"
        "chrS\t3063\t.\tG\t<STR10>\t.\tPASS\tEND=3084;REF=7;RL=21;RU=CCG;VARID=DEMO_CCG;REPID=DEMO_CCG\t"
        "GT:SO:REPCN:REPCI:ADSP:ADFL:ADIR\t0/1:SPANNING/SPANNING:7/10:7-7/10-10:9/9:9/9:0/0\n")
    return str(folder / "sim.vcf"), _write_reads(folder / "sim_realigned.bam"), folder


def reads(vcf, region=FIRST):
    r = client.get("/api/vcf/reads", params={"vcf_path": str(vcf), "region": region})
    assert r.status_code == 200, r.text
    return r.json()


def panels(vcf, region=FIRST):
    return {p["key"]: p for p in reads(vcf, region)["pileup"]["panels"]}


@pytest.mark.parametrize("region", [FIRST, SECOND])
def test_no_read_is_at_the_wrong_allele(sim, region):
    p = panels(sim[0], region)
    assert {x["read"].rsplit("_", 1)[1] for x in p["1"]["reads"]} == {"17"}
    assert {x["read"].rsplit("_", 1)[1] for x in p["2"]["reads"]} == {"80"}
    assert "longer" not in p


def test_expansion_that_no_read_crosses(sim):
    p, truth = panels(sim[0]), sim[1]
    assert [p[k]["copies"] for k in ("1", "2")] == [17, 80]
    assert p["1"]["kinds"]["spans"] == truth["17"] > 0
    assert p["2"]["kinds"]["spans"] == truth["80"] == 0
    assert p["2"]["kinds"]["inside"] == truth["inside"] > 0
    assert all(0 <= x["start"] and x["start"] + len(x["bases"]) <= 240 for x in p["2"]["reads"] if x["kind"] == "inside")


def test_second_repeat_has_the_reads_of_its_locus(sim):
    data = reads(sim[0], SECOND)["pileup"]
    assert data["unit"] == "CCG"
    assert data["crossing"] == [{"copies": k, "reads": n} for k, n in sim[1]["second"].items()]


def test_columns_are_those_of_the_repeat(sim):
    for x in panels(sim[0])["1"]["reads"]:
        assert x["bases"][-x["start"]:][:57] == ("CAG" * 17 + "CAACAG")[:len(x["bases"]) + x["start"]]


def test_sorted_and_indexed_file(sim, tmp_path):
    (tmp_path / "s.vcf").write_text(open(sim[0]).read())
    pysam.sort("-o", str(tmp_path / "s_realigned.sorted.bam"), str(sim[2] / "sim_realigned.bam"))
    pysam.index(str(tmp_path / "s_realigned.sorted.bam"))
    a, b = panels(tmp_path / "s.vcf"), panels(sim[0])
    assert {k: v["kinds"] for k, v in a.items()} == {k: v["kinds"] for k, v in b.items()}


def test_without_the_bam(sim, tmp_path):
    (tmp_path / "s.vcf").write_text(open(sim[0]).read())
    assert reads(tmp_path / "s.vcf")["has_sequences"] is False

    def status(path):
        return client.get("/api/vcf/somatic/status", params={"vcf_path": str(path)}).json()["has_reads"]
    assert status(tmp_path / "s.vcf") is False and status(sim[0]) is True


class FakeRead:
    """A read with only what ``pileup`` uses."""
    is_reverse, is_read1, query_qualities = False, True, None

    def __init__(self, name, start, tag, seq):
        self.query_name, self.reference_start, self.tag, self.query_sequence = name, start, tag, seq

    def get_tag(self, _):
        return self.tag


def locus(vcf, monkeypatch, found, copies="2/4"):
    with open_vcf(vcf) as v:
        rec = next(iter(v.fetch()))
    rec.copy_numbers, rec.motif_ids = None, [[0] * int(n) for n in copies.split("/")]
    monkeypatch.setattr(pileup, "_reads", lambda path, r: iter([("DEMO", x) for x in found]))
    return pileup.expansionhunter_reads("x", rec)


def test_other_bases_more_and_fewer_copies(sim, monkeypatch):
    left, right = "ACGTACGTAC", "TTGCATTGCA"
    same = [FakeRead(f"a{i}", 2990, "DEMO,10,0[10M]1[3M]1[1M1X1M]2[10M]", left + "CAGCTG" + right) for i in range(3)]
    three = FakeRead("b", 2990, "DEMO,10,0[10M]1[3M]1[3M]1[3M]2[10M]", left + "CAG" * 3 + right)
    five = FakeRead("c", 2990, "DEMO,10,0[10M]1[3M]1[3M]1[3M]1[3M]1[3M]2[10M]", left + "CAG" * 5 + right)
    data = locus(sim[0], monkeypatch, [*same, three, five])
    p = {x["key"]: x for x in data["panels"]}
    assert p["1"]["allele"]["changed"] == [{"column": 4, "base": "T", "reads": 3, "of": 3, "inside": True}]
    assert p["1"]["allele"]["bases"] == left + "CAGCtG" + right
    assert data["crossing"] == [{"copies": 2, "reads": 3}, {"copies": 3, "reads": 1}, {"copies": 5, "reads": 1}]
    # 3 copies are as near to 2 as to 4: at neither allele for sure
    assert [x["read"] for x in p["both"]["reads"]] == ["b"]
    assert p["both"]["reads"][0]["bases"] == left + "CAGCAGCAG===" + right
    assert p["2"]["reads"][0]["extra"] == [(12, "CAG")]


def test_a_few_wrong_bases_do_not_reach_the_other_side(sim, monkeypatch):
    x = FakeRead("a", 2995, "DEMO,5,0[1X1M1X2M]1[3M]1[3M]2[8M]", "GGGTA" + "CAGCAG" + "TTGCATTG")
    data = locus(sim[0], monkeypatch, [x])
    assert data["crossing"] == []
    assert next(p for p in data["panels"] if p["total"])["reads"][0]["kind"] == "right"
