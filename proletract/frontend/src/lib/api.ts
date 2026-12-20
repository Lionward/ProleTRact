/**
 * Backend base URL.
 * - REACT_APP_API_URL at build time wins.
 * - When the backend serves the built app itself (single-port mode,
 *   `proletract --single-port`), it sets window.PROLETRACT_API_BASE = '' so
 *   requests go to the same origin.
 * - Otherwise the development default, the backend on port 8502.
 */
declare global {
  interface Window { PROLETRACT_API_BASE?: string; }
}

const fromPage = typeof window !== 'undefined' ? window.PROLETRACT_API_BASE : undefined;

export const API_BASE: string = process.env.REACT_APP_API_URL || (fromPage !== undefined ? fromPage : 'http://localhost:8502');
