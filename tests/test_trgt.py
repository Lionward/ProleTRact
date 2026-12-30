"""TRGT files: written here in the format of TRGT 5.1.0 (made-up alleles, no output of TRGT)."""
import pysam
import pytest
from fastapi.testclient import TestClient

from proletract.backend import callers, main
from proletract.backend.vcf_utils import header_info

HEADER = """##fileformat=VCFv4.2
##INFO=<ID=TRID,Number=1,Type=String,Description="Tandem repeat ID">
##INFO=<ID=END,Number=1,Type=Integer,Description="End">
##INFO=<ID=MOTIFS,Number=.,Type=String,Description="Motifs">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=AL,Number=.,Type=Integer,Description="Length of each allele">
##FORMAT=<ID=ALLR,Number=.,Type=String,Description="Length range per allele">
##FORMAT=<ID=SD,Number=.,Type=Integer,Description="Spanning reads">
##FORMAT=<ID=MC,Number=.,Type=String,Description="Motif counts per allele">
##FORMAT=<ID=MS,Number=.,Type=String,Description="Motif spans per allele">
##FORMAT=<ID=AP,Number=.,Type=Float,Description="Allele purity">
##FORMAT=<ID=AM,Number=.,Type=Float,Description="Methylation">
##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">
##trgtVersion=5.1.0-b21c621-dirty
##trgtCommand=trgt genotype -g ref.fa -r s.bam -b loci.bed -o s -k XY
##contig=<ID=chr1,length=100000>
##contig=<ID=chrX,length=156040895>
"""
F = "GT:AL:ALLR:SD:MC:MS:AP:AM"
REF, LONG = "CAG" * 5 + "CCG" * 2, "CAG" * 8 + "TT" + "CCG" * 2
LOCUS = "chr1:1000-1021"


def _line(chrom, start, ref, alts, motifs, fmt, sample, name="x"):
    alt = ",".join("T" + a for a in alts) or "."
    return f"{chrom}\t{start}\t.\tT{ref}\t{alt}\t.\t.\tTRID={name};END={start + len(ref)};MOTIFS={motifs}\t{fmt}\t{sample}\n"


def _write(path, lines, samples="S"):
    text = HEADER + f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{samples}\n" + "".join(lines)
    with pysam.BGZFile(str(path), "w") as f:
        f.write(text.encode())
    return str(path)


@pytest.fixture
def trgt(tmp_path, monkeypatch):
    monkeypatch.setenv("PROLETRACT_CACHE_DIR", str(tmp_path / "cache"))
    phased = _line("chr1", 1000, REF, [LONG], "CAG,CCG", F + ":PS",
                   "1|0:21,32:21-21,31-33:4,3:5_2,8_2:0(0-15)_1(15-21),0(0-24)_1(26-32):1,0.94:0.2,0.8:7", "A")
    return _write(tmp_path / "s.vcf.gz", [      # not sorted, as TRGT writes it
        _line("chrX", 5000000, "AT" * 5, ["AT" * 7], "AT", F, "1:14:14-14:9:7:0(0-14):1:.", "X"),
        _line("chr1", 3000, "ACCT" * 4, [], "ACCT", F, ".:.:.:.:.:.:.:.", "NO"),
        _line("chr1", 2000, "AAG" * 4, ["AAG" * 3 + "AG" + "AAG" * 2, "AAG" * 9], "AAG", F,
              "1/2:17,27:17-17,27-27:5,6:6,9:0(0-17),0(0-27):0.9,1:.,.", "B"),
        phased])


def _write_reads(path):
    """Like the BAM file of TRGT: bases with up to 50 bp of flank, FL = flank on both sides, AL = allele by index."""
    header = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": 100000}]})
    left, right = "GATTACAT", "GGATCCTA"
    reads = [(0, REF, 1)] * 3 + [(0, REF[3:], 1)] + [(1, LONG, 2)] * 2 + [(1, LONG[:6] + LONG[7:], 2)]
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for i, (allele, seq, hp) in enumerate(reads):
            for tr in ("OTHER", "A"):
                r = pysam.AlignedSegment(header)
                r.query_name, r.reference_id, r.reference_start, r.mapping_quality = f"r{i}", 0, 992, 60
                r.query_sequence = left + seq + right
                r.cigartuples = [(0, len(r.query_sequence))]
                r.query_qualities = pysam.qualitystring_to_array("I" * len(r.query_sequence))
                r.set_tags([("TR", tr), ("AL", allele), ("HP", hp), ("FL", [8, 8])])
                out.write(r)


def test_copies_of_a_sequence():
    assert callers.segment("CAG" * 3, ["CAG"]) == [(0, 0, 3), (0, 3, 6), (0, 6, 9)]
    assert callers.segment("CAGCAGTTTTCCGCCG", ["CAG", "CCG"]) == [(0, 0, 3), (0, 3, 6), (1, 10, 13), (1, 13, 16)]
    whole = callers.segment("AAGAAGAGAAG", ["AAG"], gaps=False)     # one base is missing in the third copy
    assert [b - a for _, a, b in whole] == [3, 3, 2, 3] and callers.segment("", ["A"]) == []


def test_header(trgt):
    with callers.open_vcf(trgt) as v:
        h = header_info(v)
    assert h["caller"] == "TRGT 5.1.0" and h["tt_version"] is None and h["sample_sex"] == "male" and not h["alts_per_haplotype"]


def test_phased_genotype_gets_the_values_of_its_alleles(trgt):
    """TRGT lists the values by allele index, also when GT is 1|0."""
    r = main.parse_record(trgt, LOCUS)
    assert r["gt"] == "1/0" and r["phased"] and r["caller"] == "TRGT 5.1.0"
    assert (r["alt_allele1"], r["alt_allele2"]) == ("T" + LONG, "T" + REF)
    assert (r["CN_H1"], r["CN_H2"]) == ("10", "7") and (r["supported_reads_h1"], r["supported_reads_h2"]) == (3, 4)
    assert [m["mean_5mC"] for m in r["methylation"]] == [0.8, 0.2] and r["methylation"][0]["cpg_calls"] == 2 * 3
    assert r["motif_ids_h1"] == ["0"] * 8 + ["1"] * 2 and r["spans"][1].endswith("(23-25)_(28-30)_(31-33)")
    assert r["ref_CN"] == 7 and not r["reference_found_here"] and (r["tr_start"], r["tr_end"]) == (1001, 1021)


def test_reference_that_the_sample_does_not_have(trgt):
    r = main.parse_record(trgt, "chr1:2000-2012")
    assert r["motif_ids_ref"] == ["0"] * 4 and r["reference_found_here"]
    assert len(r["motif_ids_h1"]) == 6 and (r["CN_H1"], r["CN_H2"]) == ("6", "9")


def test_no_call_and_haploid_call(trgt):
    r = main.parse_record(trgt, "chr1:3000-3016")
    assert r["gt"] == "./." and r["missing_h1"] and r["missing_h2"] and r["CN_H1"] is None
    x = main.parse_record(trgt, "chrX:5000000-5000010")
    assert x["ploidy"] == 1 and x["hemizygous"] and x["CN_H1"] == "7" and x["methylation"][0]["mean_5mC"] is None


def test_file_without_index_is_not_changed(trgt, tmp_path):
    before = open(trgt, "rb").read()
    with callers.open_vcf(trgt) as v:
        assert [r.pos for r in v.fetch()] == [1000, 2000, 3000, 5000000]
    assert open(trgt, "rb").read() == before and sorted(p.name for p in tmp_path.iterdir()) == ["cache", "s.vcf.gz"]
    _write(trgt, [_line("chr1", 7000, "AT" * 5, [], "AT", F, "0/0:10,10:.,.:1,1:5,5:0(0-10),0(0-10):1,1:.,.")])
    with callers.open_vcf(trgt) as v:
        assert [r.pos for r in v.fetch()] == [7000]
    assert len(list((tmp_path / "cache" / "sorted").glob("*.vcf.gz"))) == 1


def test_files_that_would_be_shown_wrong_are_refused(tmp_path, monkeypatch):
    monkeypatch.setenv("PROLETRACT_CACHE_DIR", str(tmp_path / "cache"))
    s = "0/0:9,9:9-9,9-9:1,1:3,3:0(0-9),0(0-9):1,1:.,."
    with pytest.raises(ValueError, match="2 samples"):
        callers.open_vcf(_write(tmp_path / "m.vcf.gz", [_line("chr1", 10, "CAG" * 3, [], "CAG", F, f"{s}\t{s}")], "S1\tS2"))
    with pytest.raises(ValueError, match="1.0 or newer"):       # the length is the one of the whole allele
        callers.open_vcf(_write(tmp_path / "o.vcf.gz", [_line("chr1", 10, "CAG" * 3, [], "CAG", F, s.replace("9,9:9-9", "10,10:9-9", 1))]))


def test_reads_of_trgt(trgt, tmp_path):
    client = TestClient(main.app)
    q = {"vcf_path": trgt, "region": LOCUS}
    assert client.get("/api/vcf/reads", params=q).json()["available"] is False
    _write_reads(tmp_path / "s.spanning.bam")
    d = client.get("/api/vcf/reads", params=q).json()
    assert d["has_sequences"] and [(g["key"], g["total"], g["identical"]) for g in d["groups"]] == [("1", 3, 2), ("2", 4, 3)]
    first, second = d["groups"]
    assert {r["haplotype"] for r in first["reads"]} == {2} and first["reads"][0]["sequence"] == "T" + LONG
    assert len(second["reads"][-1]["motif_ids"]) == 6 and second["reads"][-1]["length"] == 18
    assert client.get("/api/vcf/somatic/status", params={"vcf_path": trgt}).json()["has_reads"]


def test_reads_that_end_in_the_repeat(tmp_path, monkeypatch):
    """TRGT 6: the field FD, and reads with a flank on one side only."""
    monkeypatch.setenv("PROLETRACT_CACHE_DIR", str(tmp_path / "cache"))
    monkeypatch.setitem(globals(), "HEADER", HEADER.replace("##trgtVersion=5.1.0", '##FORMAT=<ID=FD,Number=.,Type=Integer,Description="Flanking reads">\n##trgtVersion=6.0.0'))
    vcf = _write(tmp_path / "v6.vcf.gz", [_line("chr1", 1000, REF, [LONG], "CAG,CCG", "GT:AL:ALLR:SD:FD:MC:MS:AP:AM",
                                                "0/1:21,32:.,32-32:0,1:0,2:5_2,8_2:0(0-15)_1(15-21),0(0-24)_1(26-32):1,1:.,.", "A")])
    header = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": 100000}]})
    with pysam.AlignmentFile(str(tmp_path / "v6.spanning.bam"), "wb", header=header) as out:
        for name, seq, flanks in (("a", "GATT" + "CAG" * 6, [4, 0]), ("b", "CAG" * 3 + "TTCCGCCG" + "GGAT", [0, 4]), ("c", "GATT" + LONG + "GGAT", [4, 4])):
            r = pysam.AlignedSegment(header)
            r.query_name, r.query_sequence, r.reference_id, r.reference_start = name, seq, 0, 996
            r.cigartuples = [(0, len(seq))]
            r.set_tags([("TR", "A"), ("AL", 1), ("FL", flanks)])
            out.write(r)
    rec = main.parse_record(vcf, LOCUS)
    assert rec["not_spanning"] == 2 and rec["caller"] == "TRGT 6.0.0"
    groups = {g["key"]: g for g in TestClient(main.app).get("/api/vcf/reads", params={"vcf_path": vcf, "region": LOCUS}).json()["groups"]}
    assert groups["2"]["identical"] == 1 and {(r["read"], r["side"], r["length"], len(r["motif_ids"])) for r in groups["ends"]["reads"]} == {
        ("a", "left", 18, 6), ("b", "right", 17, 5)}


def test_all_pages_open(trgt):
    client = TestClient(main.app)
    assert client.post("/api/vcf/load", json={"vcf_path": trgt}).json()["total_regions"] == 4
    qc = client.get("/api/vcf/qc", params={"vcf_path": trgt}).json()
    assert qc["run"]["caller"] == "TRGT 5.1.0" and qc["run"]["catalog"] == "loci.bed" and qc["no_call"] == 1
    assert qc["length_change"]["expansions"][0]["cn_ref"] == 4
    for path in ("statistics", "report"):
        assert client.get(f"/api/vcf/{path}", params={"vcf_path": trgt}).status_code == 200
    same = client.get("/api/compare", params={"vcf_a": trgt, "vcf_b": trgt}).json()
    assert same["n_identical_length"] == same["n_called_both"] == 3
