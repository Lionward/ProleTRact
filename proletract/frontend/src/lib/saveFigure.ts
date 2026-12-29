import { withDpi } from './trackFigure';

export const SIZES = [
  { id: 'column', label: 'One column', widthMm: 85, textPt: 7 },
  { id: 'page', label: 'Full page width', widthMm: 174, textPt: 8 },
  { id: 'slide', label: 'Slide', widthMm: 300, textPt: 16 },
];
export const DPI = 300;
/** Largest side of an image that every browser can draw */
const MAX_PX = 16000;

let context: CanvasRenderingContext2D | null = null;
export const measure = (text: string, size: number, mono: boolean, bold: boolean): number => {
  context = context || document.createElement('canvas').getContext('2d');
  if (!context) return text.length * size * 0.6;
  context.font = `${bold ? 600 : 400} ${size}px ${mono ? 'Menlo, Consolas, "Courier New", monospace' : 'Helvetica, Arial, sans-serif'}`;
  return context.measureText(text).width;
};

export const save = (blob: Blob, filename: string) => {
  const url = URL.createObjectURL(blob);
  const link = document.createElement('a');
  link.href = url;
  link.download = filename;
  link.click();
  window.setTimeout(() => URL.revokeObjectURL(url), 10000);
};

export const toPng = async (figure: { svg: string; width: number; height: number }): Promise<{ blob: Blob; dpi: number }> => {
  const scale = Math.min(DPI / 96, MAX_PX / figure.width, MAX_PX / figure.height);
  const url = URL.createObjectURL(new Blob([figure.svg], { type: 'image/svg+xml;charset=utf-8' }));
  try {
    const img = new Image();
    img.src = url;
    await img.decode();
    const canvas = document.createElement('canvas');
    canvas.width = Math.round(figure.width * scale);
    canvas.height = Math.round(figure.height * scale);
    canvas.getContext('2d')!.drawImage(img, 0, 0, canvas.width, canvas.height);
    const blob = await new Promise<Blob | null>(resolve => canvas.toBlob(resolve, 'image/png'));
    if (!blob) throw new Error('empty image');
    const dpi = 96 * scale;
    return { blob: new Blob([withDpi(new Uint8Array(await blob.arrayBuffer()), dpi)], { type: 'image/png' }), dpi };
  } finally {
    URL.revokeObjectURL(url);
  }
};
