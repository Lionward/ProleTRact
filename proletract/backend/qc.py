"""
Sample-level quality control of one VCF ("Sample QC" tab).

One pass over the file answers the questions a geneticist asks before trusting
any single locus of the run:

* Did the run genotype the catalog?           call rate, LOWQUAL share
* Is there enough read support?               per-allele DP distribution
* Does the stated sex match the data?         chrX non-PAR heterozygosity vs -s
* What changed against the reference?         zygosity, length-change histogram,
                                               largest expansions / contractions
* Is methylation usable?                      share of alleles with reliable MF
* What was run?                               genotyper, command, catalog
"""
from __future__ import annotations

import os
import re
import statistics
from collections import Counter
from typing import Any, Callable, Dict, List, Optional, Tuple

try:
    from .vcf_utils import (alts_per_haplotype, fmt_get, hap_values, genotype, info_get, model_changes, fetch_record, motif_list, per_hap,
                            sample_seqs, sample_sex, to_number, tr_interval, tt_version, filters, is_hemizygous_locus, methylation as meth_fields)
    from .callers import CallerFile, TrgtFile, caller_label, command_line, open_vcf
    from . import methylation as methmod
except ImportError:  # running main.py from the backend folder
    from vcf_utils import (alts_per_haplotype, fmt_get, hap_values, genotype, info_get, model_changes, fetch_record, motif_list, per_hap,  # type: ignore
                           sample_seqs, sample_sex, to_number, tr_interval, tt_version, filters, is_hemizygous_locus, methylation as meth_fields)
    from callers import CallerFile, TrgtFile, caller_label, command_line, open_vcf  # type: ignore
    import methylation as methmod  # type: ignore

LOW_SUPPORT = 8           # reads per allele below which a call is fragile
TOP_N = 12                # largest expansions / contractions listed
SEX_HET_MALE_MAX = 0.05   # chrX non-PAR het share at or below this looks male
SEX_HET_FEMALE_MIN = 0.15 # at or above this looks female
SEX_MIN_LOCI = 20         # fewer chrX non-PAR calls -> no sex inference
X_RATIO_MALE_MAX = 0.70   # chrX / autosome median read depth: ~0.5 male, ~1.0 female
X_RATIO_FEMALE_MIN = 0.85
Y_MIN_LOCI = 5            # non-PAR chrY catalog loci needed to use chrY calls
Y_SHARE_MALE_MIN = 0.5    # share of those loci with a call
Y_SHARE_FEMALE_MAX = 0.1

_cache: Dict[Tuple[str, int, int], Dict[str, Any]] = {}


_command = command_line


# the options for the catalog and for the reference genome; tools that write no command or take them by position are left out
_INPUT_FLAGS = {
    "TandemTwister": (("-m", "--motif_file"), ("-r", "--ref")), "TRGT": (("-b", "--repeats"), ("-g", "--genome")),
    "LongTR": (("--regions",), ("--fasta",)), "STRdust": (("-R", "--region-file"), ("",)),
    "ATaRVa": (("-r", "--regions"), ("-f", "--fasta")), "vamos": (("-r",), ("",)),
    "HipSTR": (("--regions",), ("--fasta",)), "GangSTR": (("--regions",), ("--ref",)),
}


def _models_of_run(command: Optional[str], version: Optional[str], header) -> Optional[Dict[str, Any]]:
    """The models of TandemTwister >= v0.7.0 that can change an allele, None if neither was used.

    Both are on by default for ONT and CLR. v0.7.0 does not say in the VCF where they changed something."""
    m = re.match(r"v?(\d+)\.(\d+)", version or "")
    if not m or (int(m.group(1)), int(m.group(2))) < (0, 7) or not re.search(r"tandemtwister\S*\s+germline\b", command or "", re.I):
        return None
    default = (_flag(command, "-rt", "--reads_type") or "CCS").upper() in ("ONT", "CLR")

    def on(*names: str) -> bool:
        value = _flag(command, *names)
        return default if value is None else value.lower() in ("1", "true")

    stutter, homopolymer = on("-stm", "--stutter_model"), on("-hpm", "--homopolymer_model")
    if not stutter and not homopolymer:
        return None
    return {"stutter": stutter, "homopolymer": homopolymer, "stutter_loci": 0, "run_loci": 0,
            "recorded": "STM" in header.info or "HPM_RUNS" in header.info, "top": []}


def _flag(command: Optional[str], *names: str) -> Optional[str]:
    if not command:
        return None
    for n in names:
        m = re.search(r"(?:^|\s)" + re.escape(n) + r"\s+(\S+)", command)
        if m:
            return m.group(1)
    return None


def _chrom_key(c: str) -> Tuple[int, str]:
    s = c[3:] if c.lower().startswith("chr") else c
    if s.isdigit():
        return (int(s), "")
    return ({"X": 23, "Y": 24, "M": 25, "MT": 25}.get(s.upper(), 26), s)


def _hist(values: List[float], edges: List[float]) -> List[Dict[str, Any]]:
    """Counts per [edges[i], edges[i+1]); the last bin is open-ended."""
    counts = [0] * len(edges)
    for v in values:
        i = len(edges) - 1
        for j in range(len(edges) - 1):
            if v < edges[j + 1]:
                i = j
                break
        counts[i] += 1
    return [{"from": edges[i], "to": edges[i + 1] if i + 1 < len(edges) else None, "n": counts[i]}
            for i in range(len(edges))]


# symmetric length-change bins by absolute size (bp); 0 = same length as the reference
_DELTA_STEPS = [1, 5, 10, 20, 50, 100, 500]


def _delta_hist(deltas: List[int]) -> List[Dict[str, Any]]:
    """Bins ordered from the largest contraction to the largest expansion. ``lo``/``hi`` are absolute
    sizes in bp (inclusive; ``hi`` None = open-ended), ``side`` is con / same / exp."""
    steps = _DELTA_STEPS
    ranges = [(steps[i], steps[i + 1] - 1 if i + 1 < len(steps) else None) for i in range(len(steps))]

    def count(side: str, lo: int, hi: Optional[int]) -> int:
        sign = -1 if side == "con" else 1
        return sum(1 for d in deltas if d * sign >= lo and (hi is None or d * sign <= hi))

    out = [{"side": "con", "lo": lo, "hi": hi, "n": count("con", lo, hi)} for lo, hi in reversed(ranges)]
    out.append({"side": "same", "lo": 0, "hi": 0, "n": sum(1 for d in deltas if d == 0)})
    out += [{"side": "exp", "lo": lo, "hi": hi, "n": count("exp", lo, hi)} for lo, hi in ranges]
    return out


def sample_qc(vcf_path: str, annotate: Optional[Callable[[str, int, int], Optional[Dict[str, Any]]]] = None
              ) -> Dict[str, Any]:
    """Compute the QC summary (cached per file version). ``annotate(chrom, start0, end)`` may return
    catalog info ({gene, pathogenic_min, ...}) for the expansion list."""
    st = os.stat(vcf_path)
    key = (vcf_path, st.st_mtime_ns, st.st_size)
    if key in _cache:
        return _cache[key]

    with open_vcf(vcf_path) as vcf:
        header = vcf.header
        command = _command(header)
        version = tt_version(header)
        label = caller_label(header)
        trgt = isinstance(vcf, TrgtFile)
        other = isinstance(vcf, CallerFile)
        whole_copies = other and vcf.sequences == "motifs"
        per_haplotype = alts_per_haplotype(header)
        sex = sample_sex(header)
        sample = header.samples[0] if header.samples else None
        has_dp = "DP" in header.formats
        has_meth = "MF" in header.formats
        has_hpm = "HPM" in header.info
        models = _models_of_run(command, version, header)

        n = 0
        no_call = 0
        partial = 0
        lowqual = 0
        zyg = Counter()
        tr_type = Counter()
        motif_len = Counter()
        per_chrom: Dict[str, Dict[str, int]] = {}
        depths: List[float] = []
        low_support_loci = 0
        deltas: List[int] = []
        changes: List[Dict[str, Any]] = []
        x_np_called = 0
        x_np_het = 0
        y_np_called = 0
        y_np_total = 0
        meth_alleles = 0
        mf_seen = 0
        meth_reliable = 0
        mf_values: List[float] = []
        ploidy_seen = Counter()
        auto_depth: List[float] = []
        x_depth: List[float] = []
        hp_loci = 0          # 1 bp motif loci
        hp_called = 0
        hp_het = 0
        hp_hpm: List[float] = []
        hp_delta: List[int] = []
        ns_loci = 0          # NOT_SPANNING > 0 (TandemTwister >= v0.4.1)
        ns_reads = 0
        ns_top: List[Dict[str, Any]] = []
        model_top: List[Dict[str, Any]] = []

        for rec in vcf.fetch():
            n += 1
            chrom, start0, end = tr_interval(rec)
            pc = per_chrom.setdefault(chrom, {"loci": 0, "no_call": 0})
            pc["loci"] += 1
            _c = chrom if chrom.startswith("chr") else f"chr{chrom}"
            if _c == "chrY" and is_hemizygous_locus(_c, start0 + 1, "male"):
                y_np_total += 1
            if "LOWQUAL" in filters(rec):
                lowqual += 1
            t = info_get(rec, "TR_type")
            tr_type[str(t) if t else "unknown"] += 1
            motifs = motif_list(rec)
            ml = max((len(m) for m in motifs), default=0)
            motif_len[ml if ml <= 10 else 11] += 1
            is_hp = ml == 1 and len(motifs) == 1
            if is_hp:
                hp_loci += 1
            ns = to_number(info_get(rec, "NOT_SPANNING"))
            if ns:
                ns_loci += 1
                ns_reads += int(ns)
                ns_top.append({"region": f"{chrom}:{start0}-{end}", "chrom": chrom, "start": start0, "end": end,
                               "not_spanning": int(ns), "motif": motifs[0] if motifs else None})

            if models and models["recorded"]:
                change = model_changes(rec)
                models["stutter_loci"] += change["stutter"] is not None
                models["run_loci"] += change["runs"] is not None
                if change["stutter"] or change["runs"]:
                    model_top.append({"region": f"{chrom}:{start0}-{end}", "chrom": chrom, "start": start0, "end": end,
                                      "motif": motifs[0] if motifs else None, **change})

            if not rec.samples:
                no_call += 1
                pc["no_call"] += 1
                continue
            s = rec.samples[0]
            alleles, _ = genotype(s)
            ploidy_seen[len(alleles)] += 1
            called = [a for a in alleles if a is not None]
            if not called:
                no_call += 1
                pc["no_call"] += 1
                zyg["no_call"] += 1
                continue
            if len(called) < len(alleles):
                partial += 1

            ref = rec.alleles[0] if rec.alleles else ""
            ref_bp = max(0, len(ref) - 1)
            seqs = [q for q in sample_seqs(rec, alleles, per_haplotype) if q is not None]
            lens = [max(0, len(q) - 1) if q is not None else None for q in seqs]
            if whole_copies and ml:     # vamos: less than half a copy cannot be told from the reference
                lens = [ref_bp if abs(x - ref_bp) * 2 < ml else x for x in lens]

            # zygosity by allele length vs reference (allele indices are file-specific)
            known = [x for x in lens if x is not None]
            if len(known) == 1 or (len(known) == 2 and known[0] == known[1]):
                zyg["hom_ref" if known[0] == ref_bp else "hom_alt"] += 1
            elif len(known) == 2:
                zyg["het"] += 1
            if is_hp and known:
                hp_called += 1
                if len(known) == 2 and known[0] != known[1]:
                    hp_het += 1
                hp_delta.extend(x - ref_bp for x in set(known))
                h = to_number(info_get(rec, "HPM"))
                if h is not None:
                    hp_hpm.append(float(h))

            # sex check on non-PAR chrX / chrY
            c = chrom if chrom.startswith("chr") else f"chr{chrom}"
            non_par = is_hemizygous_locus(c, start0 + 1, "male")
            if non_par and c == "chrX" and len(known) == 2:
                x_np_called += 1
                if known[0] != known[1]:
                    x_np_het += 1
            if non_par and c == "chrY":
                y_np_called += 1

            # read support (DP: one value per written allele; homozygous calls carry one value)
            if has_dp:
                dp = [to_number(d) for d in per_hap(fmt_get(s, "DP"), len(alleles))]
                dp = [d for d in dp if d is not None]
                depths.extend(dp)
                if dp and min(dp) < LOW_SUPPORT:
                    low_support_loci += 1
                raw = [to_number(d) for d in hap_values(fmt_get(s, "DP"))]
                raw = [d for d in raw if d is not None]
                if raw:
                    total = sum(raw)
                    if c not in ("chrX", "chrY", "chrM"):
                        auto_depth.append(total)
                    elif non_par and c == "chrX":
                        x_depth.append(total)

            # length change against the reference
            cns = [to_number(x) for x in (s.about_copies() if other else per_hap(fmt_get(s, "CN"), len(alleles)))]
            unit = len(motifs[0]) if motifs else None
            seen_len = set()
            for i, L in enumerate(lens):
                if L is None or L in seen_len:
                    continue
                seen_len.add(L)
                d = L - ref_bp
                deltas.append(d)
                if d != 0:
                    cn = cns[i] if i < len(cns) else None
                    changes.append({"region": f"{chrom}:{start0}-{end}", "chrom": chrom, "start": start0, "pos": rec.pos,
                                    "end": end, "stop": rec.stop, "delta_bp": d, "ref_bp": ref_bp, "allele_bp": L,
                                    "motif": motifs[0] if motifs else None, "unit_len": unit,
                                    "cn": cn, "cn_ref": None,
                                    "fold": round(L / ref_bp, 2) if ref_bp else None})

            # methylation
            if has_meth:
                for m in (meth_fields(s, len(alleles)) or []):
                    meth_alleles += 1
                    if m.get("mean_5mC") is not None:
                        mf_seen += 1
                        if methmod.reliable(m):
                            meth_reliable += 1
                            mf_values.append(float(m["mean_5mC"]))

    called_loci = n - no_call
    # sex inference. Read depth on non-PAR chrX relative to autosomes is independent of the -s flag;
    # chrX heterozygosity is not when the run was told the sample is male (TandemTwister then writes
    # one allele), so it is only used as evidence when -s was not male.
    het_share = (x_np_het / x_np_called) if x_np_called else None
    x_ratio = None
    if len(x_depth) >= SEX_MIN_LOCI and len(auto_depth) >= SEX_MIN_LOCI:
        a_med = statistics.median(auto_depth)
        x_ratio = statistics.median(x_depth) / a_med if a_med else None
    votes: Dict[str, str] = {}
    y_share = (y_np_called / y_np_total) if y_np_total else None
    if y_np_total >= Y_MIN_LOCI and y_share is not None:
        votes["chrY"] = "male" if y_share >= Y_SHARE_MALE_MIN else "female" if y_share <= Y_SHARE_FEMALE_MAX \
            else "unclear"
    if x_ratio is not None:
        votes["depth"] = "male" if x_ratio <= X_RATIO_MALE_MAX else "female" if x_ratio >= X_RATIO_FEMALE_MIN \
            else "unclear"
    if sex != "male" and x_np_called >= SEX_MIN_LOCI and het_share is not None:
        votes["heterozygosity"] = "male" if het_share <= SEX_HET_MALE_MAX else "female" \
            if het_share >= SEX_HET_FEMALE_MIN else "unclear"
    decided = {v for v in votes.values() if v != "unclear"}
    if not votes:
        inferred = None
    elif len(decided) == 1:
        inferred = decided.pop()
    else:
        inferred = "unclear"  # no decisive evidence, or the lines of evidence disagree
    basis = ", ".join(f"{k}: {v}" for k, v in votes.items()) or None
    if sex and inferred in ("male", "female"):
        sex_status = "match" if sex == inferred else "mismatch"
    elif inferred is None:
        sex_status = "too_few_loci"
    elif inferred == "unclear":
        sex_status = "unclear"
    else:
        sex_status = "no_sex_given"

    # largest expansions / contractions by absolute length change (fold change is reported alongside)
    def _score(c: Dict[str, Any]) -> float:
        return abs(c["delta_bp"])

    def _top(items: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
        best: Dict[str, Dict[str, Any]] = {}
        for c in items:  # one row per locus: its most extreme allele
            if c["region"] not in best or _score(c) > _score(best[c["region"]]):
                best[c["region"]] = c
        return sorted(best.values(), key=_score, reverse=True)[:TOP_N]

    exp = _top([c for c in changes if c["delta_bp"] > 0])
    con = _top([c for c in changes if c["delta_bp"] < 0])
    with open_vcf(vcf_path) as vcf:   # only for the loci in the lists: for TRGT the reference has to be cut first
        for c in exp + con:
            rec = fetch_record(vcf, f"{c['chrom']}:{c['pos']}-{c['stop']}")
            if rec is None or (trgt or other and vcf.sequences == "full") and info_get(rec, "REF_FOUND_HERE") and c["ref_bp"] * (c["unit_len"] or 1) > 100_000:
                continue   # cutting a long reference takes up to a second
            c["cn_ref"] = to_number(info_get(rec, "CN_ref"))
            if other and vcf.sequences == "full":    # so far only the length divided by the motif
                s = rec.samples[0]
                c["cn"] = next((to_number(n) for n, q in zip(s["CN"], s.alleles) if q and len(q) - 1 == c["allele_bp"]), c["cn"])
    if annotate:
        for c in exp + con:
            try:
                a = annotate(c["chrom"], c["start"], c["end"])
            except Exception:
                a = None
            if a:
                c["gene"] = a.get("gene")
                c["catalog"] = True

    depth_summary = None
    if depths:
        q = statistics.quantiles(depths, n=4) if len(depths) >= 4 else [min(depths)] * 3
        depth_summary = {
            "median": round(statistics.median(depths), 1), "q1": round(q[0], 1), "q3": round(q[2], 1),
            "n_alleles": len(depths), "low_support_threshold": LOW_SUPPORT,
            "low_support_loci": low_support_loci,
            "histogram": _hist(depths, [0, 2, 4, 6, 8, 10, 15, 20, 25, 30, 40, 50, 75, 100]),
        }

    meth_summary = None
    if has_meth and not ((trgt or other) and not mf_seen):   # TRGT and ATaRVa have the field in every file, also without methylation in the reads
        meth_summary = {
            "alleles": meth_alleles, "reliable": meth_reliable,
            "baseline": methmod.baseline_from_values(mf_values),
            "histogram": _hist(mf_values, [round(i * 0.1, 1) for i in range(10)]),
            "min_cpg_calls": methmod.MIN_CPG_CALLS, "min_reads": methmod.MIN_READS,
        }

    homopolymer = None
    if hp_loci:
        homopolymer = {
            "loci": hp_loci, "called": hp_called, "het": hp_het,
            "het_share": round(hp_het / hp_called, 4) if hp_called else None,
            "with_hpm": len(hp_hpm), "model_in_header": has_hpm,
            "hpm_median": round(statistics.median(hp_hpm), 3) if hp_hpm else None,
            "hpm_histogram": _hist(hp_hpm, [0, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95, 0.99]) if hp_hpm else [],
            "delta_histogram": [{"delta": d, "n": c} for d, c in sorted(Counter(max(-5, min(5, x))
                                                                         for x in hp_delta).items())],
        }
    ns_top.sort(key=lambda r: -r["not_spanning"])
    if annotate:
        for c in ns_top[:TOP_N]:
            try:
                a = annotate(c["chrom"], c["start"], c["end"])
            except Exception:
                a = None
            if a:
                c["gene"] = a.get("gene")
    if models:
        def size(c):
            merged = abs(c["stutter"]["lengths"][0] - c["stutter"]["lengths"][1]) if c["stutter"] else 0
            return max([merged] + [abs(x["to"] - x["from"]) for allele in c["runs"] or [] for x in allele])
        model_top.sort(key=size, reverse=True)
        models["top"] = model_top[:TOP_N]
    not_spanning = {"loci": ns_loci, "reads": ns_reads, "top": ns_top[:TOP_N]} if ns_loci else None
    subcommand = None
    if command:
        m = re.search(r"tandemtwister\S*\s+(germline|somatic|assembly)\b", command, re.I)
        subcommand = m.group(1).lower() if m else None

    catalog_flags, reference_flags = _INPUT_FLAGS.get((label or "TandemTwister").split()[0], (("",), ("",)))
    result = {
        "run": {
            "subcommand": subcommand,
            "sample": sample, "tt_version": version, "caller": label,
            "command": command, "sex_given": sex,
            "read_type": None if trgt or other else _flag(command, "-rt", "--reads_type"),
            "catalog": _flag(command, *catalog_flags),
            "reference": _flag(command, *reference_flags),
            "methylation": meth_summary is not None, "depth_field": has_dp,
            "mode": "assembly" if (ploidy_seen and max(ploidy_seen, key=ploidy_seen.get) == 1 and not has_dp and not other)
                    else "reads",
        },
        "loci": n,
        "called": called_loci,
        "no_call": no_call,
        "partial_call": partial,
        "lowqual": lowqual,
        "zygosity": {k: zyg.get(k, 0) for k in ("hom_ref", "het", "hom_alt", "no_call")},
        "tr_type": dict(tr_type),
        "motif_len": [{"len": k, "n": motif_len[k]} for k in sorted(motif_len)],
        "chromosomes": [{"chrom": c, **v} for c, v in sorted(per_chrom.items(), key=lambda kv: _chrom_key(kv[0]))],
        "depth": depth_summary,
        "length_change": {"histogram": _delta_hist(deltas), "n_alleles": len(deltas),
                          "changed": sum(1 for d in deltas if d != 0),
                          "expansions": exp, "contractions": con},
        "sex_check": {"given": sex, "inferred": inferred, "status": sex_status,
                      "x_nonpar_called": x_np_called, "x_nonpar_het": x_np_het,
                      "x_het_share": round(het_share, 4) if het_share is not None else None,
                      "y_nonpar_called": y_np_called, "y_nonpar_total": y_np_total, "basis": basis,
                      "votes": votes,
                      "x_depth_ratio": round(x_ratio, 3) if x_ratio is not None else None,
                      "x_depth_loci": len(x_depth),
                      "thresholds": {"male_max": SEX_HET_MALE_MAX, "female_min": SEX_HET_FEMALE_MIN,
                                     "min_loci": SEX_MIN_LOCI,
                                     "x_ratio_male_max": X_RATIO_MALE_MAX,
                                     "x_ratio_female_min": X_RATIO_FEMALE_MIN}},
        "methylation": meth_summary,
        "homopolymer": homopolymer,
        "not_spanning": not_spanning,
        "models": models,
    }
    if len(_cache) > 16:
        _cache.pop(next(iter(_cache)))
    _cache[key] = result
    return result
