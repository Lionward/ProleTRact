import React, { useEffect, useLayoutEffect, useRef, useState } from 'react';
import { Segment, segmentAt } from '../lib/trackLayout';

interface AlleleBarCanvasProps {
  segments: Segment[];
  sequenceLength: number;
  motifColors: { [key: number]: string };
  motifNames: string[];
  height?: number;
}

const INTERRUPTION_COLOR = '#ef4444';

/**
 * Bar view of one allele drawn on a single <canvas>: one rect per segment
 * instead of one DOM node per motif copy, for alleles of several kb.
 * Hovering shows the segment under the pointer.
 */
const AlleleBarCanvas: React.FC<AlleleBarCanvasProps> = ({
  segments, sequenceLength, motifColors, motifNames, height = 58,
}) => {
  const wrapRef = useRef<HTMLDivElement>(null);
  const canvasRef = useRef<HTMLCanvasElement>(null);
  const [width, setWidth] = useState(0);
  const [hover, setHover] = useState<{ x: number; text: string } | null>(null);

  useLayoutEffect(() => {
    const el = wrapRef.current;
    if (!el) return;
    setWidth(el.clientWidth);
    if (typeof ResizeObserver === 'undefined') return;
    const ro = new ResizeObserver(() => setWidth(el.clientWidth));
    ro.observe(el);
    return () => ro.disconnect();
  }, []);

  useEffect(() => {
    const canvas = canvasRef.current;
    if (!canvas || width <= 0 || sequenceLength <= 0) return;
    const dpr = window.devicePixelRatio || 1;
    canvas.width = Math.round(width * dpr);
    canvas.height = Math.round(height * dpr);
    const ctx = canvas.getContext('2d');
    if (!ctx) return;
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.clearRect(0, 0, width, height);
    const scale = width / sequenceLength;
    // Separate adjacent fills with a thin gap only when copies are wide enough to show it
    for (const seg of segments) {
      const x = seg.start * scale;
      const w = (seg.end - seg.start + 1) * scale;
      ctx.fillStyle = seg.type === 'interruption'
        ? INTERRUPTION_COLOR
        : (seg.motifId !== undefined ? motifColors[seg.motifId] : undefined) || '#cccccc';
      const gap = w > 6 ? 1 : 0;
      ctx.fillRect(x + gap, 0, Math.max(w - 2 * gap, 0.6), height);
    }
  }, [segments, sequenceLength, motifColors, width, height]);

  const onMove = (e: React.MouseEvent<HTMLCanvasElement>) => {
    if (width <= 0) return;
    const rect = e.currentTarget.getBoundingClientRect();
    const x = e.clientX - rect.left;
    const pos = Math.min(sequenceLength - 1, Math.max(0, Math.floor((x / rect.width) * sequenceLength)));
    const i = segmentAt(segments, pos);
    if (i < 0) { setHover(null); return; }
    const s = segments[i];
    const name = s.type === 'interruption'
      ? 'Interruption'
      : (s.motifId !== undefined && motifNames[s.motifId]) || `Motif ${s.motifId}`;
    setHover({ x, text: `${name} · ${s.start + 1}-${s.end + 1} (${s.end - s.start + 1} bp)` });
  };

  return (
    <div ref={wrapRef} className="allele-bar-canvas" style={{ position: 'relative', width: '100%', height }}>
      <canvas
        ref={canvasRef}
        style={{ width: '100%', height, display: 'block', borderRadius: 4 }}
        onMouseMove={onMove}
        onMouseLeave={() => setHover(null)}
        role="img"
        aria-label={`Allele of ${sequenceLength} bp with ${segments.length} segments`}
      />
      {hover && (
        <div className="allele-bar-tooltip" style={{ left: Math.min(Math.max(hover.x, 80), Math.max(width - 80, 80)) }}>
          {hover.text}
        </div>
      )}
    </div>
  );
};

export default AlleleBarCanvas;
