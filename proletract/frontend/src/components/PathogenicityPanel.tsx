import React, { useState } from 'react';
import ThresholdGauge from './ThresholdGauge';
import {
  Interpretation, AlleleInterpretation, CATEGORY_COLOR, CATEGORY_LABEL, VERDICT_COLOR, VERDICT_LABEL,
  runLengthString, inheritanceList, shortMotif, RARITY_COLOR, RARITY_LABEL, fmtPercentile, BackgroundPlacement,
} from '../lib/interpretation';
import ReferenceBackground from './ReferenceBackground';
import './PathogenicityPanel.css';

interface PathogenicityPanelProps {
  interpretation: Interpretation | null | undefined;
  /** Allele sequences in the same order as interpretation.alleles (incl. anchor base). */
  sequences?: Array<string | null | undefined>;
  alleleLabels?: string[];
  chr: string;
  trStart?: number;
  trEnd?: number;
  region: string;
  /** Gene/disease title and verdict badge (off when a locus header shows them). */
  showTitle?: boolean;
  /** 'summary' = verdict, gauge and allele table; 'details' = structure, background, facts, links. */
  part?: 'all' | 'summary' | 'details';
}

const fmtRange = (lo?: number | null, hi?: number | null): string | null => {
  if (lo == null && hi == null) return null;
  if (lo != null && hi != null) return lo === hi ? `${lo}` : `${lo}–${hi}`;
  return lo != null ? `≥${lo}` : `≤${hi}`;
};

const fmtAge = (lo?: number | null, hi?: number | null): string | null => {
  const r = fmtRange(lo, hi);
  return r ? `${r} years` : null;
};

const CategoryChip: React.FC<{ category: string }> = ({ category }) => (
  <span className="category-chip" style={{ background: CATEGORY_COLOR[category] || '#64748B' }}>
    {CATEGORY_LABEL[category] || category}
  </span>
);

const BackgroundCell: React.FC<{ b?: BackgroundPlacement | null }> = ({ b }) => {
  if (!b) return <>—</>;
  const tip = [`${b.units} ${b.motif} units in gnomAD's frame` + (b.boundary_offset ? ` (offset ${b.boundary_offset})` : ''),
    `${b.n_at_or_above.toLocaleString()} of ${b.n_alleles.toLocaleString()} alleles at least this long`,
    `median ${b.median}, 99th percentile ${b.p99}, max ${b.max}`].join('\n');
  return (
    <span title={tip}>
      {fmtPercentile(b.percentile)}{' '}
      {b.beyond_short_read
        ? <span className="interruption-list">(beyond short reads)</span>
        : b.rarity !== 'common' && <span className="rarity-chip" style={{ background: RARITY_COLOR[b.rarity] }}>{RARITY_LABEL[b.rarity]}</span>}
    </span>
  );
};

const AlleleStructure: React.FC<{ a: AlleleInterpretation; seq?: string | null; label: string }> = ({ a, seq, label }) => {
  const [expanded, setExpanded] = useState(false);
  if (!seq || a.units == null) return null;
  const s = seq.slice(1); // drop the anchor base
  const m = a.tract_motif || a.disease_motif || '';
  let rl = runLengthString(s, m, 24);
  // long VNTR units are written as U so the structure stays readable
  const abbreviated = m.length > 12 && !m.includes('N');
  if (abbreviated) rl = rl.split(m).join('U');
  const long = rl.length > 160;
  return (
    <div className="allele-structure">
      <span className="allele-structure-label">{label}</span>
      <code className={`allele-structure-seq ${long && !expanded ? 'clamped' : ''}`} title="Run-length notation of the allele (anchor base removed)">
        {rl || '—'}
      </code>
      {long && (
        <button className="link-button" onClick={() => setExpanded(e => !e)}>{expanded ? 'less' : 'more'}</button>
      )}
    </div>
  );
};

const PathogenicityPanel: React.FC<PathogenicityPanelProps> = ({
  interpretation, sequences = [], alleleLabels, chr, trStart, trEnd, region, showTitle = true, part = 'all',
}) => {
  const [copied, setCopied] = useState(false);
  if (!interpretation) return null;
  const it = interpretation;
  const cat = it.catalog || {};
  const verdictColor = VERDICT_COLOR[it.verdict] || '#64748B';
  const labels = alleleLabels || (it.alleles.length === 1 ? ['Allele'] : it.alleles.map((_, i) => `A${i + 1}`));
  const motif = it.alleles.find(a => a.disease_motif)?.disease_motif || it.pathogenic_motifs[0];
  const contraction = it.alleles.some(a => a.contraction_locus);
  const inh = inheritanceList(it.inheritance.length ? it.inheritance : cat.inheritance);
  const r = it.ranges;
  const hasRanges = r.pathogenic_min != null || r.pathogenic_max != null;

  const copySummary = () => {
    const lines = [
      `${it.gene || region}${it.disease ? ` (${it.disease})` : ''}${inh.length ? `, ${inh.join('/')}` : ''}`,
      `Locus ${region}${trStart != null && trEnd != null ? ` (repeat ${chr}:${trStart}-${trEnd})` : ''}`,
      `Verdict: ${VERDICT_LABEL[it.verdict] || it.verdict}`,
      ...it.alleles.map((a, i) => {
        const parts = [a.variant_unit ? `${labels[i]}: ${a.units ?? '?'} pathogenic (frameshift) unit(s) among ~${a.benign_units ?? '?'} repeat units` : `${labels[i]}: ${a.units ?? '?'} ${shortMotif(a.disease_motif || motif)} units`.trim(),
          CATEGORY_LABEL[a.category] || a.category];
        if (a.n_interruptions) parts.push(`${a.n_interruptions} interruption(s)`);
        if (a.background) parts.push(`gnomAD ${fmtPercentile(a.background.percentile)}`);
        return parts.join(', ');
      }),
      hasRanges ? `Pathogenic ${fmtRange(r.pathogenic_min, r.pathogenic_max)} units (${cat.catalog_source || 'catalog'})` : '',
      it.summary,
    ].filter(Boolean);
    navigator.clipboard?.writeText(lines.join('\n')).then(() => {
      setCopied(true);
      window.setTimeout(() => setCopied(false), 1500);
    }).catch(() => undefined);
  };

  const facts: Array<[string, React.ReactNode, boolean?]> = [];
  const motifList = (ms: string[]) => <span className="pp-motifs">{ms.map(x => <code key={x}>{x}</code>)}</span>;
  const longMotifs = [...it.pathogenic_motifs, ...it.benign_motifs].some(x => x.length > 12);
  const variantUnit = it.alleles.some(a => a.variant_unit);
  const structMotif = it.alleles.find(a => a.tract_motif)?.tract_motif || '';
  if (inh.length) facts.push(['Inheritance', inh.join(' / ')]);
  const normal = fmtRange(r.benign_min, r.benign_max);
  if (normal) facts.push(['Normal', `${normal} units`]);
  const inter = fmtRange(r.intermediate_min, r.intermediate_max);
  if (inter) facts.push(['Intermediate', `${inter} units`]);
  it.sub_bands.forEach(sb => facts.push([CATEGORY_LABEL[sb.label] || sb.label, `${sb.min}–${sb.max} units`]));
  const path = contraction ? fmtRange(null, r.pathogenic_max) : fmtRange(r.pathogenic_min, r.pathogenic_max);
  if (path) facts.push(['Pathogenic', `${path} units${contraction ? ' (contraction)' : ''}`]);
  if (it.pathogenic_motifs.length) facts.push(['Pathogenic motif', <>
    {motifList(it.pathogenic_motifs)}
    {cat.pathogenic_motifs_gene_orientation?.length && cat.gene_strand === '-' ? <span className="pp-motif-strand">gene strand: {motifList(cat.pathogenic_motifs_gene_orientation)}</span> : null}
  </>, longMotifs]);
  if (it.benign_motifs.length) facts.push(['Benign motif', motifList(it.benign_motifs), longMotifs]);
  const onset = fmtAge(cat.typ_age_onset_min, cat.typ_age_onset_max) || fmtAge(cat.age_onset_min, cat.age_onset_max);
  if (onset) facts.push(['Typical onset', onset]);
  if (cat.mechanism) facts.push(['Mechanism', cat.mechanism]);
  if (cat.location_in_gene) facts.push(['Location', cat.location_in_gene]);

  return (
    <div className={`pathogenicity-panel ${part !== 'all' ? `pp-part-${part}` : ''}`} style={{ borderColor: verdictColor }}>
      {part !== 'details' && (<>
      <div className="pathogenicity-header">
        <div>
          {showTitle ? (
            <h3>
              {it.gene}{it.disease ? <span className="pathogenicity-disease"> · {it.disease}</span> : null}
            </h3>
          ) : <h3 className="pathogenicity-section-title">Interpretation</h3>}
          <div className="pathogenicity-summary">{it.summary}</div>
        </div>
        <div className="pathogenicity-header-actions">
          <button type="button" className="pathogenicity-copy" onClick={copySummary}
            title="Copy a plain-text summary of this locus (for notes or a report)">
            {copied ? 'Copied ✓' : 'Copy summary'}
          </button>
          {showTitle && (
            <span className="pathogenicity-badge" style={{ background: verdictColor }}>
              {VERDICT_LABEL[it.verdict] || it.verdict}
            </span>
          )}
        </div>
      </div>

      {it.warnings.length > 0 && (
        <ul className="pathogenicity-warnings">
          {it.warnings.map((w, i) => <li key={i}>⚠ {w}</li>)}
        </ul>
      )}

      {hasRanges && (
        <ThresholdGauge
          ranges={r}
          subBands={it.sub_bands}
          contraction={contraction}
          motif={motif}
          markers={it.alleles.map((a, i) => ({ label: labels[i] || `A${i + 1}`, units: a.units, category: a.category }))}
        />
      )}

      <table className="allele-interp-table">
        <thead>
          <tr>
            <th>Allele</th>
            {variantUnit
              ? <th title="Copies of the pathogenic (frameshift) unit found in the repeat">Pathogenic units</th>
              : <th title={`Size of the main repeat tract in disease-motif units, interruptions included (the convention of clinical repeat sizes), counted from the sequence${motif ? `\nMotif: ${motif}` : ''}`}>{shortMotif(motif) || 'Motif'} units</th>}
            <th>Category</th>
            <th title={contraction ? 'Units above the pathogenic maximum (contraction locus)' : 'Units relative to the pathogenic minimum (negative = below)'}>vs. threshold</th>
            <th title="Longest uninterrupted run of the disease motif">Longest pure run</th>
            <th title="Non-motif stretches inside the tract (up to 4 motif lengths)">Interruptions</th>
            <th title="Fraction of the tract made of the disease motif">Purity</th>
            <th>Length</th>
            {it.background && <th title="Percentile among gnomAD genomes (all ancestry groups); rarity = share of population alleles at least this long">Population</th>}
          </tr>
        </thead>
        <tbody>
          {it.alleles.map((a, i) => (
            <React.Fragment key={i}>
              <tr>
                <td>{labels[i]}</td>
                <td className="num">
                  {a.units ?? '—'}
                  {a.pure_units != null && a.units != null && a.pure_units !== a.units && (
                    <span className="interruption-list" title="Exact copies of the motif, interruptions excluded"> ({a.pure_units} pure)</span>
                  )}
                </td>
                <td><CategoryChip category={a.category} /></td>
                <td className="num">{a.distance_to_threshold == null ? '—' : (a.distance_to_threshold > 0 ? `+${a.distance_to_threshold}` : a.distance_to_threshold)}</td>
                <td className="num">{a.longest_pure ?? '—'}</td>
                <td className="num" title={(a.interruptions || []).map(x => `${x.sequence} after unit ${x.after_unit}`).join('\n')}>
                  {a.n_interruptions ?? '—'}
                  {a.interruptions && a.interruptions.length > 0 && (
                    <span className="interruption-list">
                      {' '}({Array.from(new Set(a.interruptions.map(x => x.sequence))).slice(0, 3).join(', ')}{new Set(a.interruptions.map(x => x.sequence)).size > 3 ? ', …' : ''})
                    </span>
                  )}
                </td>
                <td className="num">{a.purity != null ? `${Math.round(a.purity * 100)}%` : '—'}</td>
                <td className="num">{a.length_bp != null ? `${a.length_bp} bp` : '—'}</td>
                {it.background && <td className="num"><BackgroundCell b={a.background} /></td>}
              </tr>
              {a.note && (
                <tr className="allele-note-row"><td></td><td colSpan={it.background ? 8 : 7}>ℹ {a.note}</td></tr>
              )}
            </React.Fragment>
          ))}
        </tbody>
      </table>
      </>)}
      {part !== 'summary' && (<>


      <div className="allele-structures">
        <div className="pathogenicity-subtitle">Allele structure</div>
        {structMotif.length > 12 && !structMotif.includes('N') && (
          <div className="allele-structure-legend">U = <code>{structMotif}</code> ({structMotif.length} bp); [n bp] = stretches that are not an exact copy{variantUnit ? ' (VNTR units vary)' : ''}</div>
        )}
        {it.alleles.map((a, i) => <AlleleStructure key={i} a={a} seq={sequences[i]} label={labels[i]} />)}
      </div>

      {facts.length > 0 && (
        <div className="pathogenicity-facts">
          {facts.map(([k, v, wide]) => (
            <div key={k} className={`pathogenicity-item ${wide ? 'pp-item-wide' : ''}`}>
              <span className="pathogenicity-label">{k}</span>
              <span className="pathogenicity-value">{v}</span>
            </div>
          ))}
        </div>
      )}

      {it.background && trStart != null && trEnd != null && (
        <ReferenceBackground
          chr={chr} start={trStart} end={trEnd}
          ranges={r} subBands={it.sub_bands}
          markers={it.alleles.map((a, i) => ({ label: labels[i] || `A${i + 1}`, placement: a.background, category: a.category }))}
        />
      )}

      <div className="pathogenicity-actions">
        {cat.id && cat.catalog_source?.toLowerCase().includes('strchive') && (
          <a href={`https://strchive.org/loci/${encodeURIComponent(cat.id)}.html`} target="_blank" rel="noopener noreferrer" className="pathogenicity-link">STRchive →</a>
        )}
        {(cat.omim && cat.omim.length ? cat.omim : []).slice(0, 3).map(o => (
          <a key={o} href={`https://www.omim.org/entry/${encodeURIComponent(o)}`} target="_blank" rel="noopener noreferrer" className="pathogenicity-link">OMIM {o} →</a>
        ))}
        {(!cat.omim || cat.omim.length === 0) && (
          <a href={`https://www.omim.org/search/?search=${encodeURIComponent(it.gene || region)}`} target="_blank" rel="noopener noreferrer" className="pathogenicity-link">OMIM →</a>
        )}
        {(cat.genereviews || []).slice(0, 2).map(g => (
          <a key={g} href={`https://www.ncbi.nlm.nih.gov/books/${encodeURIComponent(g)}/`} target="_blank" rel="noopener noreferrer" className="pathogenicity-link">GeneReviews →</a>
        ))}
        {trStart != null && trEnd != null && (
          <a href={`https://www.ncbi.nlm.nih.gov/clinvar/?term=${encodeURIComponent(`${chr.replace(/^chr/, '')}[chr] AND ${trStart}:${trEnd}[chrpos38]`)}`} target="_blank" rel="noopener noreferrer" className="pathogenicity-link">ClinVar →</a>
        )}
      </div>
      <div className="pathogenicity-footnote">
        Units are counted from the allele sequence for the disease motif ({it.pathogenic_motifs.join(', ') || '—'}); interruptions inside the tract count as units, as in clinical repeat sizing.
        Ranges: {cat.catalog_source || 'catalog'}{cat.catalog_version ? ` ${cat.catalog_version}` : ''}. Research use; confirm clinically relevant findings with a validated assay.
      </div>
      </>)}
    </div>
  );
};

export default PathogenicityPanel;
