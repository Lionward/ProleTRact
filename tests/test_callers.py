"""Files of LongTR, STRdust, ATaRVa, STRkit, TREAT, HipSTR, ExpansionHunter, GangSTR, vamos, Straglr and inquiSTR: made-up calls in the format of each tool, no output of the tools."""
import re

import pysam
import pytest
from fastapi.testclient import TestClient

from proletract.backend import callers, compare, main, qc

CONTIGS = "##contig=<ID=chr1,length=100000>\n##contig=<ID=chr4,length=190214555>\n##contig=<ID=chrX,length=156040895>\n"


def _head(source, *fields):
    """fields: 'INFO:END:1:Integer'"""
    lines = "".join("##{}=<ID={},Number={},Type={},Description=\"x\">\n".format(*f.split(":")) for f in fields)
    return "##fileformat=VCFv4.2\n" + source + lines + CONTIGS


@pytest.fixture
def write(tmp_path, monkeypatch):
    monkeypatch.setenv("PROLETRACT_CACHE_DIR", str(tmp_path / "cache"))

    def _write(name, head, *lines, samples="S"):
        path = tmp_path / name
        text = head + f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{samples}\n" + "".join("\t".join(x) + "\n" for x in lines)
        if name.endswith(".gz"):
            with pysam.BGZFile(str(path), "w") as f:
                f.write(text.encode())
        else:
            path.write_text(text)
        return str(path)
    return _write


def _records(path):
    with callers.open_vcf(path) as v:
        return {r.id: r for r in v.fetch()}


LONGTR = _head("##command=LongTR-v1.2 --bams a.bam --fasta ref.fa --regions tr.bed\n", "INFO:START:1:Integer", "INFO:END:1:Integer",
               "INFO:MOTIF:1:String", "INFO:PERIOD:1:Integer", "FORMAT:GT:1:String", "FORMAT:GB:1:String", "FORMAT:DP:1:Integer", "FORMAT:PDP:1:String")


def test_longtr(write):
    path = write("l.vcf.gz", LONGTR,
                 ("chr1", "1001", "A", "CAG" * 5, "CAG" * 7, ".", ".", "START=1001;END=1015;MOTIF=CAG;PERIOD=3", "GT:GB:DP:PDP", "1|0:6|0:30:18.4|11.6"),
                 # a read differs next to the repeat: two bases before and one base after it are in the alleles
                 ("chr1", "1999", "B", "TT" + "AC" * 6 + "G", "TC" + "AC" * 8 + "G,TC" + "AC" * 6 + "G", ".", ".",
                  "START=2001;END=2012;MOTIF=AC,AT;PERIOD=2", "GT:GB:DP:PDP", "1|2:4|0:20:9|11"),
                 ("chr1", "3001", "C", "AAG" * 4, ".", ".", ".", "START=3001;END=3012;MOTIF=AAG;PERIOD=3", "GT:GB:DP:PDP", "."),
                 ("chr1", "4001", "D", "AAG" * 4, "AAG" * 5, ".", ".", "START=4001;END=4012;MOTIF=AAG;PERIOD=3", "GT:GB:DP:PDP", "1|1:3|3:20:10|10"),
                 ("chrX", "5001", "X", "AT" * 5, "AT" * 7, ".", ".", "START=5001;END=5010;MOTIF=AT;PERIOD=2", "GT:GB:DP", "1:4:14"))
    r = _records(path)
    a = main.parse_record(path, "chr1:1000-1015")
    assert (a["gt"], a["phased"], a["CN_H1"], a["CN_H2"], a["ref_CN"]) == ("1/0", True, "7", "5", 5)
    assert (a["supported_reads_h1"], a["supported_reads_h2"], a["dp_combined"]) == (18, 12, False)
    assert (a["caller"], a["sequences"], a["copies_found_here"], a["tr_start"]) == ("LongTR 1.2", "full", True, 1001)
    b = r["chr1:2000-2012"]
    assert b.ref == "N" + "AC" * 6 and b.samples[0].alleles == ("N" + "AC" * 8, "N" + "AC" * 6)
    assert b.samples[0]["GT"] == (1, 0) and b.motifs == ["AC", "AT"]    # the second ALT differs only next to the repeat
    assert r["chr1:3000-3012"].samples[0]["GT"] == (None, None)
    assert r["chr1:4000-4012"].samples[0]["DP"] == ("20",)              # one count for both alleles
    assert r["chrX:5000-5010"].samples[0]["GT"] == (1,) and r["chrX:5000-5010"].samples[0]["DP"] == ("14",)


STRDUST = _head("##source=STRdust v1.7.1\n##command=STRdust -R tr.bed ref.fa a.bam\n", "INFO:END:1:Integer", "FORMAT:GT:1:String",
                "FORMAT:RB:.:Integer", "FORMAT:FRB:.:Integer", "FORMAT:SUP:.:Integer", "FORMAT:MOT:.:String")


def test_strdust(write):
    fmt = "GT:RB:FRB:SUP:MOT"
    path = write("s.vcf", STRDUST,       # not sorted and not compressed
                 ("chr1", "3001", ".", "TCC" * 4 + "CC", ".", ".", ".", "END=3014", fmt, "0/0:0,0:14,14:47,47:.,."),
                 ("chr1", "1001", "HTT", "CAG" * 5, "CAG" * 7, ".", ".", "END=1015", fmt, "0/1:0,6:15,21:12,9:CAG,GCA/A"),
                 ("chr1", "2001", ".", "AC" * 6, "AC" * 90, ".", ".", "END=2012", fmt, "0|.:0,.:12,.:8,.:AC,."))
    r = _records(path)
    assert list(r) == ["chr1:1000-1015", "chr1:2000-2012", "chr1:3000-3014"]
    a = r["chr1:1000-1015"]
    assert (a.name, a.motifs, a.samples[0]["CN"], a.samples[0]["DP"]) == ("HTT", ["CAG"], ("5", "7"), ("12", "9"))
    assert not a.motifs_found_here
    b = r["chr1:2000-2012"].samples[0]
    assert b["GT"] == (0, None) and b.phased
    c = r["chr1:3000-3014"]
    assert (c.motifs, c.motifs_found_here, c.samples[0]["DP"], c.samples[0]["CN"]) == (["TCC"], True, ("47",), ("4", "4"))


ATARVA = _head("##source=ATaRVa-v0.10.0\n##command=ATaRVa_0.10.0 atarva genotype -f ref.fa -b a.bam -r tr.bed.gz\n", "INFO:MOTIF:1:String",
               "INFO:START:1:Integer", "INFO:END:1:Integer", "INFO:ID:1:String", "FORMAT:GT:1:String", "FORMAT:AL:.:Integer",
               "FORMAT:SD:.:Integer", "FORMAT:MA:.:Float", "FORMAT:MR:.:Integer") + "##ALT=<ID=DEL,Description=\"x\">\n" \
    + "##FILTER=<ID=LESS_READS,Description=\"x\">\n"


def test_atarva(write):
    fmt = "GT:AL:SD:MA:MR"
    path = write("a.vcf", ATARVA,
                 ("chr1", "1001", ".", "CCG" * 5, "CCG" * 7, ".", "PASS", "MOTIF=CCG;START=1000;END=1015;ID=FMR1", fmt, "1|0:21,15:12,9:0.8,0.25:10,8"),
                 ("chr1", "2001", ".", "AC" * 6, ".", ".", "PASS", "MOTIF=AC;START=2000;END=2012;ID=.", fmt, "0/0:12,12:30:.,.:.,."),
                 ("chr1", "3001", ".", "AC" * 6, "<DEL>", ".", "PASS", "MOTIF=AC;START=3000;END=3012;ID=.", fmt, "0/1:12,0:8,7:.,.:.,."),
                 ("chrX", "5001", ".", "AT" * 5, ".", ".", "LESS_READS", "MOTIF=AT;START=5000;END=5010;ID=.", fmt, ".:.:.:.:."))
    r = _records(path)
    a = main.parse_record(path, "chr1:1000-1015")
    assert (a["caller"], a["gt"], a["CN_H1"], a["CN_H2"], a["supported_reads_h1"]) == ("ATaRVa 0.10.0", "1/0", "7", "5", 12)
    assert a["methylation"] == [{"mean_5mC": 0.8, "cpg_calls": 70, "reads": 10}, {"mean_5mC": 0.25, "cpg_calls": 40, "reads": 8}]
    assert r["chr1:1000-1015"].name == "FMR1"
    b = r["chr1:2000-2012"].samples[0]
    assert b["DP"] == ("30",) and b["MF"] == (".", ".")
    assert r["chr1:3000-3012"].samples[0].alleles == ("N" + "AC" * 6, "N") and r["chr1:3000-3012"].samples[0]["CN"] == ("6", "0")
    assert r["chrX:5000-5010"].samples[0]["GT"] == (None,)
    assert qc.sample_qc(path)["loci"] == 4


TREAT = ("INFO:END:1:Integer", "INFO:REF_MOTIF:1:String", "INFO:REF_LEN:1:Integer", "FORMAT:GT:1:String", "FORMAT:QC:1:String", "FORMAT:GT_LEN:2:Float",
         "FORMAT:MOTIF:2:String", "FORMAT:DP:2:Integer")


def test_treat(write):
    fmt = "GT:QC:GT_LEN:MOTIF:DP"
    path = write("t.vcf", _head("##source=TREAT (assembly-based)\n", *TREAT),
                 # the motif is written for the other strand
                 ("chr1", "1000", "x", "G" + "TTC" * 5, "G" + "TTC" * 7, ".", ".", "END=1015;REF_MOTIF=AAG;REF_LEN=15", fmt, "0|1:PASS:15,21:AAG,AAG:12,9"),
                 # another motif in the second allele, as at RFC1
                 ("chr1", "2000", "x", "T" + "AAAAG" * 6, "T" + "AAGGG" * 9, ".", ".", "END=2030;REF_MOTIF=AAAAG;REF_LEN=30", fmt,
                  "0|1:PASS:30,45:AAAAG,AAGGG:12,9"),
                 ("chr1", "3000", "x", "T" + "AC" * 8, ".", ".", ".", "END=3016;REF_MOTIF=.;REF_LEN=16", fmt, "0|0:PASS:16,16:.,.:30,30"),
                 ("chrX", "5000", "x", "T" + "AC" * 5, ".", ".", ".", "END=5010;REF_MOTIF=AC;REF_LEN=10", fmt, ".|.:NO_ASSEMBLY:.,.:.,.:.,."))
    r = _records(path)
    a = r["chr1:1000-1015"]
    assert a.motifs == ["TTC"] and a.samples[0]["CN"] == ("5", "7") and a.samples[0]["DP"] == ("12", "9") and not a.samples[0].phased
    b = r["chr1:2000-2030"]
    assert b.motifs == ["AAAAG", "AAGGG"] and b.samples[0]["MI"][1] == "_".join("1" * 9)
    c = r["chr1:3000-3016"]
    assert c.motifs == ["AC"] and c.motifs_found_here and c.samples[0]["DP"] == ("30",)
    assert r["chrX:5000-5010"].samples[0]["GT"] == (None, None)
    assert main.parse_record(path, "chr1:1000-1015")["caller"] == "TREAT"


def test_treat_reads_has_only_lengths(write):
    path = write("t.vcf", _head("##source=TREAT (read-based)\n", *TREAT),
                 ("chr1", "1000", "x", "G" + "TTC" * 5, ".", ".", ".", "END=1015;REF_MOTIF=AAG;REF_LEN=15", "GT:QC:GT_LEN:MOTIF:DP",
                  ".|.:PASS:15,21:AAG,AAG:12,9"))
    a = _records(path)["chr1:1000-1015"]
    assert a.sequences == "length" and a.samples[0]["CN"] == ("5", "7") and a.samples[0]["GT"] == (0, 1)


def test_hipstr(write):
    path = write("h.vcf", _head("##command=HipSTR-v0.7 --bams a.bam --fasta r.fa --regions r.bed\n", "INFO:START:1:Integer", "INFO:END:1:Integer",
                                "INFO:PERIOD:1:Integer", "FORMAT:GT:1:String", "FORMAT:PQ:1:Float", "FORMAT:DP:1:Integer", "FORMAT:PDP:1:String"),
                 ("chr1", "1000", "L", "T" + "CAG" * 5, "T" + "CAG" * 8, ".", ".", "START=1001;END=1015;PERIOD=3", "GT:PQ:DP:PDP", "0|1:0.50:30:14.00|16.00"))
    a = _records(path)["chr1:1000-1015"]
    assert a.motifs == ["CAG"] and a.motifs_found_here and a.samples[0]["CN"] == ("5", "8")
    assert a.samples[0]["DP"] == ("14", "16") and not a.samples[0].phased         # PQ 0.5: written with | but not phased


EH = ("INFO:END:1:Integer", "INFO:REF:1:Integer", "INFO:REPID:1:String", "INFO:RL:1:Integer", "INFO:RU:1:String", "INFO:VARID:1:String",
      "INFO:SVTYPE:1:String", "FORMAT:GT:1:String", "FORMAT:SO:1:String", "FORMAT:REPCN:1:String", "FORMAT:REPCI:1:String", "FORMAT:ADSP:1:String",
      "FORMAT:ADFL:1:String", "FORMAT:ADIR:1:String")


def test_expansionhunter(write):
    head = re.sub(r"##contig.*\n", "", _head("", *EH)) + "".join(f"##ALT=<ID=STR{n},Description=\"x\">\n" for n in (17, 40, 60))
    fmt = "GT:SO:REPCN:REPCI:ADSP:ADFL:ADIR"
    path = write("e.vcf", head,
                 # HTT: the interval of the second allele goes from the normal to the pathogenic range
                 ("chr4", "3074876", ".", "T", "<STR17>,<STR40>", ".", "PASS", "END=3074933;REF=19;RL=57;RU=CAG;VARID=HTT;REPID=HTT", fmt,
                  "1/2:SPANNING/FLANKING:17/40:17-17/25-60:12/0:3/9:0/2"),
                 ("chr4", "39348424", ".", "T", "<STR60>", ".", "PASS", "END=39348479;REF=11;RL=55;RU=AARRG;VARID=RFC1;REPID=RFC1", fmt,
                  "0/1:SPANNING/INREPEAT:11/60:11-11/50-80:9/0:3/9:0/9"),
                 ("chr5", "100", ".", "T", "C", ".", "PASS", "VARID=SNV", "GT", "0/1"))
    r = _records(path)
    assert len(r) == 2
    a = main.parse_record(path, "chr4:3074876-3074933")
    assert (a["caller"], a["CN_H1"], a["CN_H2"], a["copy_ranges"], a["supported_reads_h2"]) == ("ExpansionHunter", "17", "40", [[17, 17], [25, 60]], 11)
    it = main.interpret_record(a)
    assert it["gene"] == "HTT" and [x["units"] for x in it["alleles"]] == [17, 40] and it["alleles"][1]["purity"] is None
    text = " ".join(it["warnings"])
    assert "25 to 60 units" in text and "can be longer" in text and "one motif" in text
    # AARRG is any of four motifs, so it is not known if they are the pathogenic one
    b = main.parse_record(path, "chr4:39348424-39348479")
    assert b["sequences"] == "length" and b["CN_H2"] == "60" and main.interpret_record(b)["verdict"] == "not_classified"
    assert qc.sample_qc(path)["loci"] == 2


def test_gangstr(write):
    path = write("g.vcf", _head("##command=GangSTR-2.5.0 --bam a.bam --ref r.fa --regions r.bed\n", "INFO:END:1:Integer", "INFO:RU:1:String",
                                "INFO:REF:1:Float", "FORMAT:GT:1:String", "FORMAT:DP:1:Integer", "FORMAT:REPCN:2:Integer", "FORMAT:REPCI:1:String", "FORMAT:RC:1:String"),
                 ("chr1", "1001", ".", "atc" * 4, "atc" * 9, ".", ".", "END=1013;RU=atc;REF=4", "GT:DP:REPCN:REPCI:RC", "0/1:30:4,9:4-4,8-14:20,5,1,2"),
                 ("chr1", "2001", ".", "ac" * 4, "ac", ".", ".", "END=2008;RU=ac;REF=4", "GT:DP:REPCN:REPCI:RC", "."),
                 ("chr1", "3001", ".", "ac" * 4, "ac" * 40, ".", ".", "END=3008;RU=ac;REF=4", "GT:DP:REPCN:REPCI:RC", "1/1:9:40,40:20-70,20-70:0,5,1,2"))
    r = _records(path)
    a = r["chr1:1000-1013"]
    assert a.motifs == ["ATC"] and a.samples[0]["CN"] == ("4", "9") and a.ranges == [(4, 4), (8, 14)] and not a.notes
    assert a.samples[0]["DP"] == ("30",) and a.samples[0]["GT"] == (0, 1)
    assert r["chr1:2000-2008"].samples[0]["GT"] == (None,)
    assert "can be longer" in r["chr1:3000-3008"].notes[0]


STRKIT = _head("##source=strkit\n##strkitVersion=0.25.0\n##strkitCommand=call\n", "INFO:VT:1:String", "INFO:MOTIF:1:String", "INFO:BED_START:1:Integer",
               "INFO:BED_END:1:Integer", "INFO:ANCH:1:Integer", "FORMAT:GT:1:String", "FORMAT:DP:1:Integer", "FORMAT:AD:.:Integer")


def test_strkit(write):
    path = write("k.vcf", STRKIT,
                 # one base before the repeat, and widened by two bases after it
                 ("chr1", "1000", "RFC1", "T" + "AAGGG" * 3 + "AA", "T" + "AAAGG" * 5 + "AA", ".", ".",
                  "VT=str;MOTIF=AARRG;BED_START=1000;BED_END=1015;ANCH=1", "GT:DP:AD", "0/1:21:12,9"),
                 ("chr1", "1500", "rs1", "A", "G", ".", ".", "VT=snv", "GT:DP:AD", "0/1:21:12,9"),
                 ("chr1", "2000", "locus3", "T" + "AC" * 6, ".", ".", ".", "VT=str;MOTIF=AC;BED_START=2000;BED_END=2012;ANCH=1", "GT:DP:AD", "0/0:30:30"),
                 ("chrX", "4998", "locus4", "GGT" + "AT" * 5, "GGT" + "AT" * 7, ".", ".", "VT=str;MOTIF=AT;BED_START=5000;BED_END=5010;ANCH=3",
                  "GT:DP:AD", "1:14:14"))
    r = _records(path)
    assert list(r) == ["chr1:1000-1015", "chr1:2000-2012", "chrX:5000-5010"]       # no SNV
    a = r["chr1:1000-1015"]
    assert (a.name, a.ref, a.samples[0].alleles[1]) == ("RFC1", "N" + "AAGGG" * 3, "N" + "AAAGG" * 5)
    assert a.samples[0]["CN"] == ("3", "5") and a.samples[0]["DP"] == ("12", "9")    # both forms are whole copies of AARRG
    assert r["chr1:2000-2012"].name is None and r["chr1:2000-2012"].samples[0]["DP"] == ("30",)
    x = r["chrX:5000-5010"].samples[0]
    assert x["GT"] == (1,) and x.alleles == ("N" + "AT" * 7,)
    assert main.parse_record(path, "chr1:2000-2012")["caller"] == "STRkit 0.25.0"


VAMOS = ["INFO:END:1:Integer", "INFO:RU:1:String", "INFO:SVTYPE:1:String", "INFO:ALTANNO_H1:1:String", "INFO:ALTANNO_H2:1:String",
         "INFO:LEN_H1:1:Integer", "INFO:LEN_H2:1:Integer", "FORMAT:GT:1:String"]


@pytest.mark.parametrize("version, zero, pos, sep", [("2.1.7", "", 1000, "-"), ("3.1.1", "", 1000, "-"), ("3.1.1", " -Z", 1001, ",")])
def test_vamos(write, version, zero, pos, sep):
    head = _head(f"##source=vamos_{version}\n##vamosCommand=vamos --read -b a.bam -r tr.tsv -s male{zero}\n", *VAMOS)
    path = write("v.vcf", head,
                 ("chr1", str(pos), ".", "N", "<VNTR>", ".", "PASS", f"END=1020;RU=CAG,CCG;SVTYPE=;ALTANNO_H1={sep.join('000011')};LEN_H1=6;"
                  f"ALTANNO_H2={sep.join('0011')};LEN_H2=4;READANNO_m1/2=0,0;", "GT", "1/2"),
                 ("chr1", str(pos + 1000), ".", "N", "<VNTR>", ".", "PASS", f"END=2012;RU=AC;SVTYPE=;ALTANNO_H1={sep.join('000000')};LEN_H1=6;",
                  "GT", "1/1:ACACACACACAC"),       # -S of version 2 does not name the bases in FORMAT
                 ("chr1", str(pos + 2000), ".", "N", "<VNTR>", ".", "PASS", "END=3012;RU=AC;SVTYPE=;ALTANNO_H1=DEL;LEN_H1=0;", "GT", "1/1"))
    r = _records(path)
    a = main.parse_record(path, "chr1:1000-1020")
    assert a["alt_allele1"] == "N" + "CAG" * 4 + "CCG" * 2 and a["alt_allele2"] == "N" + "CAG" * 2 + "CCG" * 2
    assert (a["CN_H1"], a["CN_H2"], a["motif_ids_h2"], a["spans"][2]) == ("6", "4", list("0011"), "(2-4)_(5-7)_(8-10)_(11-13)")
    assert (a["sequences"], a["supported_reads_h1"], a["sample_sex"], a["ref_allele"]) == ("motifs", None, None, "N" * 21)
    assert r["chr1:2000-2012"].samples[0]["GT"] == (1, 1)
    assert r["chr1:3000-3012"].samples[0]["GT"] == (None, None)


STRAGLR = _head("##source=StraglrV1.5.6\n", "INFO:END:1:Integer", "INFO:LOCUS:1:String", "INFO:RUS_REF:1:String", "INFO:RUL_REF:1:String",
                "INFO:RUS:.:String", "INFO:RUC:.:Float", "INFO:RB:.:Integer", "FORMAT:GT:1:String", "FORMAT:DP:1:Integer", "FORMAT:AS:R:Integer")


def test_straglr(write):
    path = write("g.vcf", STRAGLR,
                 ("chr1", "1000", ".", "T", "<CNV:TR>", ".", "PASS", "END=1015;LOCUS=ABC;RUS_REF=CAG;RUS=CAG;RUC=40.3", "GT:DP:AS", "0/1:30:18,12"),
                 ("chr1", "2000", ".", "T", "<CNV:TR>,<CNV:TR>", ".", "PASS", "END=2040;RUL_REF=20;RB=61,99", "GT:DP:AS", "1/2:30:18,12"),
                 ("chr1", "3000", ".", "T", "", ".", "PASS", "END=3015;RUS_REF=CAG", "GT:DP:AS", "0:20:19"))
    r = _records(path)
    a, b, c = (r[k] for k in ("chr1:1000-1015", "chr1:2000-2040", "chr1:3000-3015"))
    assert (a.name, [len(x) - 1 for x in a.samples[0].alleles], a.samples[0]["CN"], a.samples[0]["DP"]) == ("ABC", [15, 121], ("5", "40.3"), ("18", "12"))
    assert [len(x) - 1 for x in b.samples[0].alleles] == [61, 99] and b.motifs == ["N" * 20]
    assert c.samples[0]["GT"] == (0, 0) and c.samples[0]["DP"] == ("19",)
    assert set("".join(a.samples[0].alleles)) == {"N"} and a.samples[0]["SP"] == (".", ".")


INQUISTR = _head("##source=inquiSTR\n", "INFO:END:1:Integer", "INFO:SVTYPE:1:String", "INFO:SVLEN:.:Integer", "FORMAT:GT:1:String",
                 "FORMAT:RB:2:Integer", "FORMAT:FRB:2:Integer", "FORMAT:SUPPORT:2:Integer")


def test_inquistr(write):
    path = write("i.vcf", INQUISTR,
                 ("chr1", "1001", "STR_1", "N", "<STR>", ".", ".", "END=1015;SVTYPE=STR;SVLEN=6", "GT:RB:FRB:SUPPORT", "1|2:0,6:15,21:9,8"),
                 ("chr1", "2001", "STR_2", "N", "<STR>", ".", ".", "END=2012;SVTYPE=STR;SVLEN=0", "GT:RB:FRB:SUPPORT", "1|2:4,NaN:16,NaN:9,0"),
                 ("chrX", "5001", "STR_3", "N", "<STR>", ".", ".", "END=5010;SVTYPE=STR;SVLEN=0", "GT:RB:FRB:SUPPORT", "1:104,.:114,.:10,0"))
    r = _records(path)
    a, b, x = r.values()
    assert (a.id, a.samples[0]["GT"], [len(q) - 1 for q in a.samples[0].alleles], a.samples[0]["DP"]) == ("chr1:1000-1015", (0, 1), [15, 21], ("9", "8"))
    assert b.samples[0]["GT"] == (1, None)
    assert x.samples[0]["GT"] == (1,) and len(x.samples[0].alleles[0]) == 115
    assert main.parse_record(path, "chr1:1000-1015")["CN_H1"] is None


HTT = ("chr4", 3074876, 3074933)      # (CAG)19 in GRCh38


def test_disease_locus(write):
    """The bases decide the category; a length alone must never be called normal or pathogenic."""
    chrom, start, end = HTT
    ref, long = "CAG" * 19, "CAG" * 60
    full = write("l.vcf.gz", LONGTR, (chrom, str(start + 1), ".", ref, long, ".", ".", f"START={start + 1};END={end};MOTIF=CAG;PERIOD=3",
                                     "GT:GB:DP:PDP", "0|1:0|123:30:15|15"))
    order = write("v.vcf", _head("##source=vamos_3.1.1\n", *VAMOS), (chrom, str(start), ".", "N", "<VNTR>", ".", "PASS",
                  f"END={end};RU=CAG;SVTYPE=;ALTANNO_H1={'-'.join('0' * 19)};LEN_H1=19;ALTANNO_H2={'-'.join('0' * 60)};LEN_H2=60;", "GT", "1/2"))
    length = write("i.vcf", INQUISTR, (chrom, str(start + 1), ".", "N", "<STR>", ".", ".", f"END={end};SVTYPE=STR;SVLEN=123",
                                      "GT:RB:FRB:SUPPORT", "1|2:0,123:57,180:15,15"))
    region = f"{chrom}:{start}-{end}"
    for path in (full, order):
        it = main.interpret_record(main.parse_record(path, region))
        assert it["gene"] == "HTT" and it["verdict"] == "pathogenic_range"
        assert [a["units"] for a in it["alleles"]] == [19, 60] and [a["category"] for a in it["alleles"]] == ["normal", "pathogenic"]
    it = main.interpret_record(main.parse_record(length, region))
    assert it["verdict"] == "not_classified" and [a["category"] for a in it["alleles"]] == ["not_classified"] * 2
    assert [a["length_bp"] for a in it["alleles"]] == [57, 180] and "no allele sequences" in it["summary"]
    assert any("only the length" in w for w in it["warnings"])
    client = TestClient(main.app)
    for path in (full, order, length):
        load = client.post("/api/vcf/load", json={"vcf_path": path})
        assert load.status_code == 200, load.text
        assert client.get("/api/vcf/reads", params={"vcf_path": path, "region": region}).json()["available"] is False
        for kind in ("html", "tsv"):
            assert client.get("/api/vcf/report", params={"vcf_path": path, "format": kind}).status_code == 200
        page = client.get("/api/vcf/report", params={"vcf_path": path}).text
        assert ("Not classified: this file has the lengths" in page) == (path == length) and "No locus in the pathogenic" not in page
        q = qc.sample_qc(path)
        assert q["loci"] == 1 and q["run"]["caller"].split()[0] in callers.SEQUENCES
    same = compare.compare([full], [order])
    assert same["n_identical_length"] == 1 and same["n_identical_sequence"] is None      # vamos has no bases to compare


def test_unknown_files(write):
    line = ("chr1", "1001", ".", "CAG", "CAGCAG", ".", ".", "END=1003", "GT", "0/1")
    path = write("u.vcf", _head("##source=SomeCaller v2\n", "INFO:END:1:Integer", "FORMAT:GT:1:String"), line)
    with pytest.raises(ValueError, match="does not know the format.*SomeCaller v2.*LongTR"):
        callers.open_vcf(path)
    r = TestClient(main.app).post("/api/vcf/load", json={"vcf_path": path})
    assert r.status_code >= 400 and "SomeCaller v2" in r.json()["detail"]
    many = write("m.vcf.gz", LONGTR, ("chr1", "1001", "A", "CAG", ".", ".", ".", "START=1001;END=1003;MOTIF=CAG", "GT:DP", "0|0:9", "0|0:9"), samples="A\tB")
    with pytest.raises(ValueError, match="LongTR file has 2 samples"):
        callers.open_vcf(many)
    # without the source line, but with the fields of TandemTwister
    own = write("t.vcf", _head("", "INFO:MOTIFS:.:String", "INFO:END:1:Integer", "FORMAT:GT:1:String", "FORMAT:CN:1:String", "FORMAT:MI:1:String"),
                ("chr1", "1000", "chr1:1000-1003", "TCAG", ".", ".", ".", "END=1003;MOTIFS=CAG", "GT:CN:MI", "0/0:1:0"))
    with callers.open_vcf(own) as v:
        assert callers.caller(v.header) is None and len(list(v)) == 1


@pytest.mark.parametrize("seq, motif", [("CAG" * 10, "CAG"), ("A" * 12, "A"), ("CACACACATACACACACA", "CA"), ("ACGTTGCA", None), ("", None),
                                        ("AAAAG" * 5 + "AAAG" + "AAAAG" * 4, "AAAAG")])
def test_find_motif(seq, motif):
    assert callers.find_motif(seq) == motif
