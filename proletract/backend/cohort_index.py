"""
Persistent cohort index: interpreted catalog loci of every scanned VCF.

Scanning a VCF means parsing and interpreting all ~80 catalog loci; for a
cohort of hundreds of files that is the slow part of the outlier scan, trio
analysis and locus statistics. Results are stored per file in SQLite
($PROLETRACT_CACHE_DIR, default ~/.cache/proletract/cohort_index.sqlite),
keyed by path, modification time and size, plus an engine fingerprint (the
catalog, the reference background and the interpretation code). After a
restart only new or changed files are parsed again.

``export_matrix`` writes the long locus x haplotype table (TSV, or Parquet
when pyarrow is installed) for analysis outside ProleTRact.
"""
import csv
import hashlib
import json
import os
import sqlite3
import threading
import zlib
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Tuple

SCHEMA = 2
_lock = threading.Lock()
_fingerprint: Optional[str] = None


def cache_path() -> Path:
    base = os.environ.get("PROLETRACT_CACHE_DIR") or os.path.join(os.path.expanduser("~"), ".cache", "proletract")
    return Path(base) / "cohort_index.sqlite"


def engine_fingerprint(catalog_path: Optional[str], background_path: Optional[str]) -> str:
    """Changes whenever the catalog, the background or the parsing/interpretation code changes."""
    global _fingerprint
    if _fingerprint is None:
        here = Path(__file__).resolve().parent
        h = hashlib.sha1(f"schema{SCHEMA}".encode())
        for p in [catalog_path, background_path, here / "interpret.py", here / "background.py",
                  here / "vcf_utils.py", here / "main.py"]:
            if p and Path(p).is_file():
                h.update(Path(p).read_bytes())
        _fingerprint = h.hexdigest()[:16]
    return _fingerprint


def _connect() -> sqlite3.Connection:
    p = cache_path()
    p.parent.mkdir(parents=True, exist_ok=True)
    con = sqlite3.connect(str(p), timeout=30)
    con.execute("PRAGMA journal_mode=WAL")
    con.execute("""CREATE TABLE IF NOT EXISTS scan (
        path TEXT NOT NULL, mode TEXT NOT NULL, engine TEXT NOT NULL,
        mtime_ns INTEGER NOT NULL, size INTEGER NOT NULL, header_name TEXT,
        PRIMARY KEY (path, mode, engine))""")
    # one row per file and catalog locus, so one locus can be read on its own
    con.execute("""CREATE TABLE IF NOT EXISTS locus (
        path TEXT NOT NULL, mode TEXT NOT NULL, engine TEXT NOT NULL,
        catalog_id TEXT NOT NULL, payload BLOB NOT NULL,
        PRIMARY KEY (path, mode, engine, catalog_id))""")
    con.execute("DROP TABLE IF EXISTS file_scan")  # schema 1
    return con


def _pack(rec: Dict[str, Any]) -> bytes:
    return zlib.compress(json.dumps(rec, separators=(",", ":"), default=str).encode(), 6)


def _unpack(blob: bytes) -> Dict[str, Any]:
    return json.loads(zlib.decompress(blob))


def _valid(con, paths: List[str], mode: str, engine: str) -> Dict[str, str]:
    """path -> header_name for files whose stored scan matches the file on disk."""
    out = {}
    for p in paths:
        row = con.execute("SELECT mtime_ns, size, header_name FROM scan WHERE path=? AND mode=? AND engine=?",
                          (p, mode, engine)).fetchone()
        if row is None:
            continue
        try:
            if (row[0], row[1]) == _stat(p):
                out[p] = row[2]
        except OSError:
            continue
    return out


def _stat(path: str) -> Tuple[int, int]:
    st = os.stat(path)
    return st.st_mtime_ns, st.st_size


def get_many(paths: Iterable[str], mode: str, engine: str) -> Dict[str, Tuple[str, Dict[str, Any]]]:
    """path -> (header_name, {catalog_id: record}) for files whose cached scan is still valid."""
    out: Dict[str, Tuple[str, Dict[str, Any]]] = {}
    paths = list(paths)
    if not paths:
        return out
    try:
        with _lock, _connect() as con:
            for p, header_name in _valid(con, paths, mode, engine).items():
                recs = {cid: _unpack(blob) for cid, blob in con.execute(
                    "SELECT catalog_id, payload FROM locus WHERE path=? AND mode=? AND engine=?", (p, mode, engine))}
                out[p] = (header_name, recs)
    except sqlite3.Error as e:  # the index is an optimisation; never fail a request on it
        print(f"Cohort index unavailable: {e}")
    return out


def put_many(entries: Iterable[Tuple[str, str, Dict[str, Any]]], mode: str, engine: str) -> int:
    """Store (path, header_name, records) scans. Returns the number written."""
    n = 0
    try:
        with _lock, _connect() as con:
            for path, header_name, recs in entries:
                try:
                    mt, sz = _stat(path)
                except OSError:
                    continue
                con.execute("DELETE FROM locus WHERE path=? AND mode=? AND engine=?", (path, mode, engine))
                con.executemany("INSERT INTO locus VALUES (?,?,?,?,?)",
                                [(path, mode, engine, cid, _pack(r)) for cid, r in recs.items()])
                con.execute("INSERT OR REPLACE INTO scan VALUES (?,?,?,?,?,?)",
                            (path, mode, engine, mt, sz, header_name))
                n += 1
    except sqlite3.Error as e:
        print(f"Cohort index not written: {e}")
    return n


def get_locus(paths: Iterable[str], mode: str, engine: str, catalog_id: str) -> Dict[str, Tuple[str, Dict[str, Any]]]:
    """path -> (header_name, record) of one catalog locus, for files with a valid stored scan."""
    out: Dict[str, Tuple[str, Dict[str, Any]]] = {}
    paths = list(paths)
    if not paths:
        return out
    try:
        with _lock, _connect() as con:
            for p, header_name in _valid(con, paths, mode, engine).items():
                row = con.execute("SELECT payload FROM locus WHERE path=? AND mode=? AND engine=? AND catalog_id=?",
                                  (p, mode, engine, catalog_id)).fetchone()
                if row is not None:
                    out[p] = (header_name, _unpack(row[0]))
    except sqlite3.Error as e:
        print(f"Cohort index unavailable: {e}")
    return out


def stats() -> Dict[str, Any]:
    p = cache_path()
    if not p.exists():
        return {"path": str(p), "files": 0, "bytes": 0}
    try:
        with _lock, _connect() as con:
            n = con.execute("SELECT COUNT(*) FROM scan").fetchone()[0]
    except sqlite3.Error:
        n = None
    return {"path": str(p), "files": n, "bytes": p.stat().st_size}


def clear(engine_keep: Optional[str] = None) -> int:
    """Delete cached scans (all, or all of other engine versions). Returns rows deleted."""
    try:
        with _lock, _connect() as con:
            if engine_keep:
                con.execute("DELETE FROM locus WHERE engine != ?", (engine_keep,))
                cur = con.execute("DELETE FROM scan WHERE engine != ?", (engine_keep,))
            else:
                con.execute("DELETE FROM locus")
                cur = con.execute("DELETE FROM scan")
            return cur.rowcount
    except sqlite3.Error:
        return 0


MATRIX_COLUMNS = ["sample", "haplotype", "file", "catalog_id", "gene", "chrom", "start", "end", "superpopulation",
                  "sex", "units", "pure_units", "category", "verdict", "disease_motif", "longest_pure",
                  "n_interruptions", "purity", "length_bp", "depth", "mean_5mC", "gnomad_percentile", "structure"]


def matrix_rows(per_locus: Dict[str, List[Dict[str, Any]]], catalog: Dict[str, Dict[str, Any]]) -> List[Dict[str, Any]]:
    rows = []
    for cid, items in per_locus.items():
        e = catalog.get(cid) or {}
        for it in items:
            interp = it["record"].get("interpretation") or {}
            for i, a in enumerate(interp.get("alleles") or []):
                rows.append({
                    "sample": it["sample"], "haplotype": it.get("hap") or (i + 1),
                    "file": it["record"].get("source_file"), "catalog_id": cid, "gene": e.get("gene"),
                    "chrom": e.get("chrom"), "start": e.get("start"), "end": e.get("end"),
                    "superpopulation": it["meta"].get("superpopulation"), "sex": it["meta"].get("sex"),
                    "units": a.get("units"), "pure_units": a.get("pure_units"), "category": a.get("category"),
                    "verdict": interp.get("verdict"), "disease_motif": a.get("disease_motif"),
                    "longest_pure": a.get("longest_pure"), "n_interruptions": a.get("n_interruptions"),
                    "purity": a.get("purity"), "length_bp": a.get("length_bp"), "depth": a.get("depth"),
                    "mean_5mC": (a.get("methylation") or {}).get("mean_5mC"),
                    "gnomad_percentile": (a.get("background") or {}).get("percentile"),
                    "structure": a.get("structure"),
                })
    rows.sort(key=lambda r: (r["catalog_id"], str(r["sample"]), r["haplotype"]))
    return rows


def export_matrix(rows: List[Dict[str, Any]], out: str) -> str:
    """Write the matrix as .parquet (needs pyarrow) or tab-separated text."""
    if out.endswith(".parquet"):
        try:
            import pyarrow as pa
            import pyarrow.parquet as pq
        except ImportError as e:
            raise SystemExit("Parquet export needs pyarrow (pip install pyarrow), or use a .tsv path") from e
        pq.write_table(pa.Table.from_pylist(rows, schema=None), out)
        return out
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=MATRIX_COLUMNS, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: ("" if v is None else v) for k, v in r.items()})
    return out
