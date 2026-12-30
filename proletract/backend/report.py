"""
Clinical-style report of one sample's pathogenic repeat loci.

``build_html`` returns a self-contained one-page HTML report (print it to PDF
from the browser; A4 print styles included). ``build_tsv`` returns one row per
locus and allele for LIMS import. Both take the output of
main._pathogenic_overview plus run metadata (``report_meta``).
"""
import datetime as _dt
import html
from typing import Any, Dict, List, Optional

CATEGORY_COLOR = {
    "normal": "#10B981", "intermediate": "#F59E0B", "premutation": "#F97316", "reduced_penetrance": "#F97316",
    "pathogenic": "#EF4444", "indeterminate": "#94A3B8", "unknown": "#64748B", "not_classified": "#64748B", "no_call": "#64748B",
}
CATEGORY_LABEL = {
    "normal": "Normal", "intermediate": "Intermediate", "premutation": "Premutation",
    "reduced_penetrance": "Reduced penetrance", "pathogenic": "Pathogenic range", "indeterminate": "Between ranges",
    "unknown": "No published range", "not_classified": "Not classified", "no_call": "No call",
}
VERDICT_LABEL = {
    "pathogenic_range": "Pathogenic range", "pathogenic_range_single_allele": "Pathogenic allele (one haplotype)",
    "carrier": "Carrier", "premutation": "Premutation", "intermediate": "Intermediate",
    "indeterminate": "Between ranges", "normal": "Normal", "no_call": "No call", "unknown": "No published range", "not_classified": "Not classified",
    "not_genotyped": "Not in VCF",
}
VERDICT_COLOR = {**{k: CATEGORY_COLOR.get(k, "#64748B") for k in VERDICT_LABEL},
                 "pathogenic_range": "#EF4444", "pathogenic_range_single_allele": "#EF4444", "carrier": "#A855F7",
                 "premutation": "#F97316", "intermediate": "#F59E0B", "indeterminate": "#94A3B8",
                 "normal": "#10B981", "not_genotyped": "#475569"}
NOTABLE = ("pathogenic_range", "pathogenic_range_single_allele", "carrier", "premutation", "intermediate")
RARITY_LABEL = {"very_rare": "very rare (≤0.1%)", "rare": "rare (≤1%)", "uncommon": "uncommon (≤5%)", "common": "common"}

DISCLAIMER = ("Research use only. Repeat sizes are computed from TandemTwister allele sequences and published "
              "ranges; they are not a validated clinical test. Confirm clinically relevant findings with an "
              "accredited assay (e.g. repeat-primed PCR, Southern blot) and interpret them with the clinical picture.")


def _e(x: Any) -> str:
    return html.escape("" if x is None else str(x))


def _pct(p: Optional[float]) -> str:
    if p is None:
        return "—"
    return f"p{p:.1f}" if p >= 99 or p <= 1 else f"p{round(p)}"


def _bg_text(b: Optional[Dict[str, Any]]) -> str:
    if not b:
        return "—"
    if b.get("beyond_short_read"):
        return f"{_pct(b.get('percentile'))} (beyond short-read range)"
    return f"{_pct(b.get('percentile'))}, {RARITY_LABEL.get(b.get('rarity'), b.get('rarity'))}"


def _meth_text(m: Optional[Dict[str, Any]]) -> str:
    if not m or m.get("mean_5mC") is None:
        return "—"
    return f"{100 * m['mean_5mC']:.0f}% ({m.get('cpg_calls') or 0} CpG calls)"


def _range(lo, hi) -> Optional[str]:
    if lo is None and hi is None:
        return None
    if lo is not None and hi is not None:
        return f"{lo}–{hi}"
    return f"≥{lo}" if lo is not None else f"≤{hi}"


def _gauge(row: Dict[str, Any], width: int = 520) -> str:
    """Inline SVG threshold gauge: published ranges as bands, alleles as markers."""
    r = row.get("ranges") or {}
    if r.get("pathogenic_min") is None and r.get("pathogenic_max") is None:
        return ""
    units = [a["units"] for a in row.get("alleles", []) if a.get("units") is not None]
    edges = [v for v in (r.get("benign_max"), r.get("intermediate_max"), r.get("pathogenic_min")) if v is not None]
    top = max(edges + units + [1])
    xmax = max(top * 1.15, (r.get("pathogenic_min") or 0) * 1.5, 10)
    h, pad = 34, 6
    x = lambda u: pad + (min(u, xmax) / xmax) * (width - 2 * pad)
    bands = []
    def band(lo, hi, cat):
        if lo is None and hi is None:
            return
        a, b = (lo or 0), (hi if hi is not None else xmax)
        bands.append(f'<rect x="{x(a):.1f}" y="14" width="{max(1.0, x(b + 1) - x(a)):.1f}" height="9" '
                     f'fill="{CATEGORY_COLOR.get(cat, "#94A3B8")}" opacity="0.85"/>')
    band(r.get("benign_min"), r.get("benign_max"), "normal")
    band(r.get("intermediate_min"), r.get("intermediate_max"), "intermediate")
    for sb in row.get("sub_bands") or []:
        band(sb.get("min"), sb.get("max"), sb.get("label"))
    band(r.get("pathogenic_min"), r.get("pathogenic_max"), "pathogenic")
    marks = []
    for i, a in enumerate(row.get("alleles", [])):
        if a.get("units") is None:
            continue
        xm = x(a["units"])
        marks.append(f'<line x1="{xm:.1f}" x2="{xm:.1f}" y1="10" y2="27" stroke="#111827" stroke-width="2"/>'
                     f'<text x="{xm:.1f}" y="8" font-size="9" text-anchor="middle">A{i + 1} {a["units"]}</text>')
    ticks = []
    for v in sorted({0, r.get("benign_max"), r.get("pathogenic_min")} - {None}):
        ticks.append(f'<text x="{x(v):.1f}" y="{h - 1}" font-size="8.5" fill="#6B7280" text-anchor="middle">{v}</text>')
    return (f'<svg class="gauge" viewBox="0 0 {width} {h}" width="{width}" height="{h}">'
            f'<rect x="{pad}" y="14" width="{width - 2 * pad}" height="9" fill="#E5E7EB"/>'
            + "".join(bands) + "".join(marks) + "".join(ticks) + "</svg>")


def report_meta(vcf_path: str, sample: Optional[str], header: Dict[str, Any], catalog: Dict[str, Any],
                background: Dict[str, Any], population: str, version: str) -> Dict[str, Any]:
    return {
        "sample": sample, "vcf_file": vcf_path.rsplit("/", 1)[-1], "tt_version": header.get("tt_version"), "caller": header.get("caller"),
        "sample_sex": header.get("sample_sex"), "command": header.get("command"),
        "catalog": catalog, "background": background, "population": population,
        "proletract_version": version, "generated": _dt.datetime.now().strftime("%Y-%m-%d %H:%M"),
    }


def _allele_rows(row: Dict[str, Any]) -> str:
    out = []
    for i, a in enumerate(row.get("alleles", [])):
        cat = a.get("category")
        dist = a.get("distance_to_threshold")
        units = "—" if a.get("units") is None else str(a["units"])
        if a.get("pure_units") is not None and a.get("units") is not None and a["pure_units"] != a["units"]:
            units += f' <span class="muted">({a["pure_units"]} pure)</span>'
        out.append(
            "<tr>"
            f"<td>A{i + 1}</td><td class='num'>{units}</td>"
            f"<td><span class='chip' style='background:{CATEGORY_COLOR.get(cat, '#64748B')}'>{_e(CATEGORY_LABEL.get(cat, cat))}</span></td>"
            f"<td class='num'>{'—' if dist is None else (f'+{dist}' if dist > 0 else dist)}</td>"
            f"<td><code>{_e(a.get('structure') or '—')}</code></td>"
            f"<td class='num'>{_e(a.get('depth') if a.get('depth') is not None else '—')}</td>"
            f"<td class='num'>{_e(_meth_text(a.get('methylation')))}</td>"
            f"<td class='num'>{_e(_bg_text(a.get('background')))}</td>"
            "</tr>")
        if a.get("note"):
            out.append(f"<tr class='note'><td></td><td colspan='7'>{_e(a['note'])}</td></tr>")
    return "".join(out)


def _finding(row: Dict[str, Any]) -> str:
    v = row.get("verdict")
    r = row.get("ranges") or {}
    ranges = [f"normal {_range(r.get('benign_min'), r.get('benign_max'))}" if _range(r.get('benign_min'), r.get('benign_max')) else None,
              f"intermediate {_range(r.get('intermediate_min'), r.get('intermediate_max'))}" if _range(r.get('intermediate_min'), r.get('intermediate_max')) else None]
    ranges += [f"{CATEGORY_LABEL.get(sb['label'], sb['label']).lower()} {sb['min']}–{sb['max']}" for sb in row.get("sub_bands") or []]
    pr = _range(r.get("pathogenic_min"), r.get("pathogenic_max"))
    if pr:
        ranges.append(f"pathogenic {pr}")
    motif = next((a.get("disease_motif") for a in row.get("alleles", []) if a.get("disease_motif")), None) \
        or ", ".join(row.get("pathogenic_motifs") or [])
    warn = "".join(f"<li>{_e(w)}</li>" for w in row.get("warnings") or [])
    meth = row.get("methylation") or {}
    warn += "".join(f"<li>5mC: {_e(f['text'])}</li>" for f in meth.get("flags") or [] if f.get("level") in ("warn", "notice"))
    return (
        f"<section class='finding' style='border-left-color:{VERDICT_COLOR.get(v, '#64748B')}'>"
        f"<div class='finding-head'><div><h3>{_e(row.get('gene'))} <span class='muted'>· {_e(row.get('disease'))}</span></h3>"
        f"<div class='muted'>{_e(row.get('region') or row.get('catalog_region'))} · {_e(row.get('inheritance'))} · "
        f"motif {_e(motif)} · ranges ({_e(motif)} units): {_e('; '.join(x for x in ranges if x))}</div></div>"
        f"<span class='badge' style='background:{VERDICT_COLOR.get(v, '#64748B')}'>{_e(VERDICT_LABEL.get(v, v))}</span></div>"
        f"<p>{_e(row.get('summary'))}</p>{_gauge(row)}"
        "<table class='alleles'><thead><tr><th>Allele</th><th>Units</th><th>Category</th><th>vs. threshold</th>"
        "<th>Structure</th><th>Reads</th><th>5mC</th><th>gnomAD</th></tr></thead>"
        f"<tbody>{_allele_rows(row)}</tbody></table>"
        + (f"<ul class='warn'>{warn}</ul>" if warn else "") + "</section>")


def build_html(overview: Dict[str, Any], meta: Dict[str, Any]) -> str:
    rows: List[Dict[str, Any]] = overview.get("rows", [])
    genotyped = [r for r in rows if r.get("verdict") not in ("not_genotyped",)]
    findings = [r for r in genotyped if r.get("verdict") in NOTABLE or r.get("background_outlier")]
    counts = overview.get("counts", {})
    cat = meta.get("catalog") or {}
    bg = meta.get("background") or {}
    n_path = counts.get("pathogenic_range", 0) + counts.get("pathogenic_range_single_allele", 0)
    headline = (f"<strong class='bad'>{n_path} locus/loci in the pathogenic range</strong>" if n_path
                else "Not classified: this file has the lengths of the alleles, not their sequences" if counts.get("not_classified")
                else "No locus in the pathogenic range")
    chips = "".join(f"<span class='chip' style='background:{VERDICT_COLOR.get(v, '#64748B')}'>{_e(VERDICT_LABEL.get(v, v))}: {n}</span> "
                    for v, n in sorted(counts.items(), key=lambda kv: -kv[1]))
    table = []
    for r in genotyped:
        units = " / ".join("·" if a.get("units") is None else str(a["units"]) for a in r.get("alleles", []))
        cats = " / ".join(CATEGORY_LABEL.get(a.get("category"), a.get("category") or "") for a in r.get("alleles", []))
        top_bg = max((a["background"] for a in r.get("alleles", []) if a.get("background")),
                     key=lambda b: b.get("percentile") or 0, default=None)
        rr = r.get("ranges") or {}
        table.append(
            f"<tr class='{'hl' if r in findings else ''}'><td><strong>{_e(r.get('gene'))}</strong></td><td>{_e(r.get('disease'))}</td>"
            f"<td>{_e(r.get('inheritance'))}</td><td class='num'>{_e(units)}</td><td>{_e(cats)}</td>"
            f"<td class='num'>{_e(_range(rr.get('pathogenic_min'), rr.get('pathogenic_max')) or '—')}</td>"
            f"<td class='num'>{_e(_bg_text(top_bg))}</td>"
            f"<td><span class='chip' style='background:{VERDICT_COLOR.get(r.get('verdict'), '#64748B')}'>{_e(VERDICT_LABEL.get(r.get('verdict'), r.get('verdict')))}</span></td></tr>")
    not_typed = [r.get("gene") for r in rows if r.get("verdict") == "not_genotyped"]
    sex = {"male": "male (chrX/chrY hemizygous)", "female": "female"}.get(meta.get("sample_sex"), "not given")
    return f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<title>Tandem repeat report · {_e(meta.get('sample'))}</title>
<style>
  @page {{ size: A4; margin: 14mm 12mm; }}
  body {{ font: 12px/1.45 -apple-system, "Segoe UI", Roboto, Helvetica, Arial, sans-serif; color: #111827; max-width: 1000px; margin: 1.5rem auto; padding: 0 1rem; }}
  h1 {{ font-size: 20px; margin: 0 0 2px; }} h2 {{ font-size: 15px; margin: 18px 0 6px; border-bottom: 1px solid #E5E7EB; padding-bottom: 3px; }}
  h3 {{ font-size: 14px; margin: 0; }}
  .muted {{ color: #6B7280; font-weight: 400; }} .bad {{ color: #B91C1C; }}
  .meta {{ display: grid; grid-template-columns: repeat(3, 1fr); gap: 2px 18px; font-size: 11px; margin: 8px 0 4px; }}
  .meta b {{ color: #374151; font-weight: 600; }}
  .summary {{ background: #F9FAFB; border: 1px solid #E5E7EB; border-radius: 6px; padding: 8px 10px; }}
  .chip {{ display: inline-block; color: #fff; border-radius: 999px; padding: 0 7px; font-size: 10.5px; font-weight: 600; white-space: nowrap; }}
  .badge {{ color: #fff; border-radius: 5px; padding: 3px 9px; font-size: 10.5px; font-weight: 700; text-transform: uppercase; white-space: nowrap; }}
  .finding {{ border: 1px solid #E5E7EB; border-left: 5px solid; border-radius: 6px; padding: 8px 10px; margin: 8px 0; break-inside: avoid; }}
  .finding-head {{ display: flex; justify-content: space-between; gap: 10px; align-items: flex-start; }}
  .finding p {{ margin: 5px 0; }}
  .gauge {{ display: block; margin: 4px 0; max-width: 100%; }}
  table {{ border-collapse: collapse; width: 100%; font-size: 11px; }}
  th {{ text-align: left; color: #6B7280; font-weight: 600; border-bottom: 1px solid #D1D5DB; padding: 3px 5px; }}
  td {{ border-bottom: 1px solid #F3F4F6; padding: 3px 5px; vertical-align: top; }}
  td.num {{ font-variant-numeric: tabular-nums; white-space: nowrap; }}
  code {{ font: 10.5px/1.3 SFMono-Regular, Menlo, monospace; word-break: break-all; }}
  tr.note td {{ color: #4B5563; font-size: 10.5px; border-bottom: none; }}
  tr.hl td {{ background: #FFFBEB; }}
  .warn {{ margin: 4px 0 0; padding-left: 16px; color: #92400E; font-size: 10.5px; }}
  .foot {{ font-size: 10px; color: #4B5563; margin-top: 14px; }}
  .print {{ float: right; }}
  @media print {{ .print {{ display: none; }} body {{ margin: 0; max-width: none; }} tr.hl td {{ -webkit-print-color-adjust: exact; print-color-adjust: exact; }} .chip, .badge, .finding {{ -webkit-print-color-adjust: exact; print-color-adjust: exact; }} }}
</style></head><body>
<button class="print" onclick="window.print()">Print / save as PDF</button>
<h1>Tandem repeat report: pathogenic loci</h1>
<div class="muted">Sample <strong>{_e(meta.get('sample'))}</strong> · generated {_e(meta.get('generated'))} by ProleTRact {_e(meta.get('proletract_version'))}</div>
<div class="meta">
  <div><b>VCF</b> {_e(meta.get('vcf_file'))}</div>
  <div><b>Caller</b> {_e(meta.get('caller') or 'unknown')}</div>
  <div><b>Sex</b> {_e(sex)}</div>
  <div><b>Catalog</b> {_e(cat.get('source') or 'catalog')} {_e(cat.get('source_version') or '')}</div>
  <div><b>Reference population</b> {_e(bg.get('name') or '—')} ({_e(meta.get('population'))})</div>
  <div><b>Loci</b> {len(genotyped)} genotyped of {len(rows)}</div>
</div>
<div class="summary">{headline}. {len(findings)} finding(s) listed below. {chips}</div>

<h2>Findings</h2>
{''.join(_finding(r) for r in findings) or '<p class="muted">No locus outside the normal range and none rare in the reference population.</p>'}

<h2>All genotyped loci</h2>
<table><thead><tr><th>Gene</th><th>Disease</th><th>Inh.</th><th>Units</th><th>Category</th><th>Pathogenic</th><th>gnomAD (max)</th><th>Verdict</th></tr></thead>
<tbody>{''.join(table)}</tbody></table>
{f'<p class="muted">Not in the VCF: {_e(", ".join(g for g in not_typed if g))}.</p>' if not_typed else ''}

<div class="foot">
<p><b>Methods.</b> Repeat sizes are counted from each allele sequence in units of the disease motif (any phase; IUPAC N = any base); interruptions inside the tract count as units, as in clinical repeat sizing, and exact copies are shown as "pure". Categories use the published ranges of {_e(cat.get('source') or 'the catalog')} {_e(cat.get('source_version') or '')} ({_e(cat.get('source_license') or '')}); genotype verdicts take the inheritance mode into account.
Population percentiles: {_e(bg.get('name') or 'gnomAD STR')}, {_e(bg.get('n_genomes') or '')} genomes, {_e(bg.get('technology') or '')}; measured in the motif and interval the reference was typed in. This report includes data from gnomAD (CC0). {_e(bg.get('caveat') or '')}</p>
<p><b>Disclaimer.</b> {_e(DISCLAIMER)}</p>
</div>
</body></html>"""


TSV_COLUMNS = ["sample", "gene", "catalog_id", "disease", "inheritance", "region", "verdict", "allele",
               "units", "pure_units", "category", "distance_to_threshold", "disease_motif", "structure",
               "reads", "mean_5mC", "gnomad_percentile", "gnomad_rarity", "pathogenic_min", "pathogenic_max",
               "warnings", "tt_version", "catalog_version", "caller"]


def build_tsv(overview: Dict[str, Any], meta: Dict[str, Any]) -> str:
    lines = ["\t".join(TSV_COLUMNS)]
    clean = lambda v: "" if v is None else str(v).replace("\t", " ").replace("\n", " ")
    for r in overview.get("rows", []):
        if r.get("verdict") == "not_genotyped":
            continue
        rr = r.get("ranges") or {}
        for i, a in enumerate(r.get("alleles") or [{}]):
            b = a.get("background") or {}
            m = a.get("methylation") or {}
            vals = [meta.get("sample"), r.get("gene"), r.get("catalog_id"), r.get("disease"), r.get("inheritance"),
                    r.get("region"), r.get("verdict"), f"A{i + 1}", a.get("units"), a.get("pure_units"),
                    a.get("category"), a.get("distance_to_threshold"), a.get("disease_motif"), a.get("structure"),
                    a.get("depth"), m.get("mean_5mC"), b.get("percentile"),
                    ("beyond_short_read" if b.get("beyond_short_read") else b.get("rarity")) if b else None,
                    rr.get("pathogenic_min"), rr.get("pathogenic_max"), "; ".join(r.get("warnings") or []),
                    meta.get("tt_version"), (meta.get("catalog") or {}).get("source_version"), meta.get("caller")]
            lines.append("\t".join(clean(v) for v in vals))
    return "\n".join(lines) + "\n"
