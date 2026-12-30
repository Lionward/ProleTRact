"""
FastAPI backend for ProleTRact React application
"""
from fastapi import FastAPI, HTTPException
from fastapi.middleware.cors import CORSMiddleware
from pydantic import BaseModel
from typing import List, Optional, Dict, Any, Tuple
from pathlib import Path
import uvicorn
import json
import os
import statistics
import re
import time
from concurrent.futures import ProcessPoolExecutor
from concurrent.futures.process import BrokenProcessPool
import multiprocessing
from collections import Counter as Counter_

try:
    from .interpret import classify_units, interpret_genotype, SUB_BANDS, CATEGORY_ORDER, run_length
    from . import background as refbg
    from . import cohort as cohortstats
    from . import report as reportgen
    from . import trio as triomod
    from . import compare as comparemod
    from . import cohort_index as cohortidx
    from . import methylation as methmod
    from . import qc as qcmod
    from . import somatic as somaticmod
    from . import callers
    from . import pileup
    from .callers import open_vcf
except ImportError:  # running as a plain script (python main.py)
    from interpret import classify_units, interpret_genotype, SUB_BANDS, CATEGORY_ORDER, run_length
    import background as refbg
    import cohort as cohortstats
    import report as reportgen
    import trio as triomod
    import compare as comparemod
    import cohort_index as cohortidx
    import methylation as methmod
    import qc as qcmod
    import somatic as somaticmod
    import callers
    import pileup
    from callers import open_vcf

try:
    from .vcf_utils import (fetch_record, genotype, gt_string, sample_seqs, alts_per_haplotype, per_hap,
                            split_ids, motif_list, to_number, sample_cn_max, parse_region,
                            hap_values, tr_interval, methylation, filters, header_info, fmt_get, info_get,
                            is_hemizygous_locus, tt_version, model_changes)
except ImportError:  # running as a plain script (python main.py)
    from vcf_utils import (fetch_record, genotype, gt_string, sample_seqs, alts_per_haplotype, per_hap,
                           split_ids, motif_list, to_number, sample_cn_max, parse_region,
                           hap_values, tr_interval, methylation, filters, header_info, fmt_get, info_get,
                           is_hemizygous_locus, tt_version, model_changes)

# how many workers to use for processing cohorts
# using all CPU cores since parsing VCF records is CPU intensive
COHORT_WORKERS = multiprocessing.cpu_count()

# seconds of reading files one after the other before starting worker processes
SERIAL_SECONDS = 1.0


def map_files(func, args: List[Any]) -> List[Any]:
    """
    ``[func(a) for a in args]`` for the files of a cohort, in order; None where
    it failed. Starting worker processes takes longer than reading one locus
    from some hundred files, so they are used only when the work is large.
    """
    out, start = [], time.monotonic()

    def result(get, a):
        try:
            return get()
        except BrokenProcessPool:
            raise
        except Exception as e:
            print(f"Error processing {a}: {e}")
            return None

    while len(out) < len(args) and time.monotonic() - start < SERIAL_SECONDS:
        a = args[len(out)]
        out.append(result(lambda: func(a), a))
    rest = args[len(out):]
    if rest:
        with ProcessPoolExecutor(max_workers=max(1, min(COHORT_WORKERS, len(rest)))) as executor:
            futures = [executor.submit(func, a) for a in rest]
            out.extend(result(future.result, a) for a, future in zip(rest, futures))
    return out


# header sample names that do not identify a sample (fall back to file name)
GENERIC_SAMPLE_NAMES = {"SAMPLE", "SAMPLE1", "UNKNOWN", "NA", "DEFAULT"}


def _sample_name(samples, vcf_file) -> str:
    """Header sample name, or the file name if it is missing/generic (TandemTwister default 'SAMPLE')."""
    vcf_file = Path(vcf_file)
    stem = vcf_file.name.replace('.vcf.gz', '').replace('.vcf', '')
    if samples and str(samples[0]).strip() and str(samples[0]).strip().upper() not in GENERIC_SAMPLE_NAMES:
        return str(samples[0])
    return stem


def _unique_key(records: dict, name: str, record: dict) -> str:
    """Avoid silently overwriting two files whose VCF header has the same sample name."""
    if name not in records:
        return name
    alt = f"{name}@{record.get('source_file', len(records))}"
    i = 2
    while alt in records:
        alt = f"{name}@{record.get('source_file', '')}#{i}"
        i += 1
    return alt

app = FastAPI(title="ProleTRact API")

# CORS: the React dev server may run on any local port (proletract --port, run.sh FRONTEND_PORT).
# Other origins (e.g. a frontend on another host) can be added with PROLETRACT_CORS_ORIGINS=url1,url2.
app.add_middleware(
    CORSMiddleware,
    allow_origins=[o.strip() for o in os.environ.get("PROLETRACT_CORS_ORIGINS", "").split(",") if o.strip()],
    allow_origin_regex=r"https?://(localhost|127\.0\.0\.1|\[::1\])(:\d+)?",
    allow_credentials=True,
    allow_methods=["*"],
    allow_headers=["*"],
)

# in-memory cache (should probably use redis or a db in production but this works for now)
vcf_cache = {}
# cache for cohort sample names
cohort_sample_cache = {}
# cache for cohort regions
cohort_regions_cache = {}

def _open_vcf(vcf_file: str):
    return open_vcf(str(vcf_file))


def _common_fields(vcf, rec, ploidy: int) -> Dict[str, Any]:
    """Fields shared by the reads and assembly parsers (TandemTwister >= v0.4.0 aware)."""
    info = header_info(vcf)
    chrom, tr_start0, tr_end = tr_interval(rec)
    return {
        # repeat interval from ID (BED: 0-based start, end exclusive); POS is the
        # anchor base since TandemTwister v0.4.0
        'tr_start': tr_start0 + 1,
        'tr_end': tr_end,
        'filter': filters(rec),
        'methylation': methylation(rec.samples[0], ploidy),
        'tt_version': info['tt_version'],
        'sample_sex': info['sample_sex'],
        'hemizygous': is_hemizygous_locus(chrom, tr_start0 + 1, info['sample_sex']),
        # TandemTwister >= v0.5.0: homopolymer model posterior (ranks calls, not calibrated)
        'hpm': to_number(info_get(rec, 'HPM')),
        # TandemTwister >= v0.8.1: alleles changed by the stutter model or the homopolymer model
        'model_changes': model_changes(rec),
        'is_homopolymer': [len(m) for m in motif_list(rec)] == [1],
        # TandemTwister >= v0.4.1: reads cut off inside the repeat (allele may be longer)
        'not_spanning': int(to_number(info_get(rec, 'NOT_SPANNING')) or 0),
        'somatic_run': info['somatic_run'],
        'caller': info['caller'],
        'reference_found_here': bool(info_get(rec, 'REF_FOUND_HERE')),
        # other callers: "full", "motifs" (only their order is in the file), "counts" (only copy numbers) or "length" (only the length, the bases are N)
        'sequences': getattr(rec, 'sequences', 'full'),
        # the sample alleles were cut into motifs by ProleTRact; the motif itself is not in the file
        'copies_found_here': isinstance(rec, callers.CallerRecord) and rec.sequences == 'full',
        'motifs_found_here': getattr(rec, 'motifs_found_here', False),
        # ExpansionHunter, GangSTR: confidence interval of the copy number, [low, high] or None for each allele
        'copy_ranges': [None if x is None else list(x) for x in getattr(rec, 'ranges', None) or []] or None,
        'notes': getattr(rec, 'notes', []),
    }


def parse_record_assembly(vcf_file: str, region: str) -> Optional[Dict[str, Any]]:
    """
    Parse an assembly VCF record (single haplotype per file).
    Used for population VCF files (h1/h2 files).
    """
    try:
        with _open_vcf(vcf_file) as vcf:
            rec = fetch_record(vcf, region)
            if rec is None:
                return None
            sample = rec.samples[0]
            alleles, _phased = genotype(sample)
            gt_idx = alleles[0]
            missing = gt_idx is None

            ids_h_list = [] if missing else split_ids(per_hap(fmt_get(sample, 'MI'), 1)[0])
            cn_h = None if missing else to_number(per_hap(fmt_get(sample, 'CN'), 1)[0])
            spans = "" if missing else (per_hap(fmt_get(sample, 'SP'), 1)[0] or "")
            if spans == ".":
                spans = ""

            # A haplotype that equals REF is still a real observation and must
            # not be dropped by the population views: it comes back as REF.
            hap_seq = sample_seqs(rec, alleles, alts_per_haplotype(vcf.header))[0]

            return {
                'chr': rec.chrom,
                'pos': rec.pos,
                'stop': rec.stop,
                'motifs': motif_list(rec),
                'motif_ids_h': ids_h_list,
                'motif_ids_ref': split_ids(info_get(rec, 'MOTIF_IDs_REF')),
                'ref_CN': to_number(info_get(rec, 'CN_ref')),
                'CN_H': cn_h,
                'spans': str(spans),
                'ref_allele': rec.ref,
                'alt_allele': hap_seq or '',
                'gt': '.' if missing else str(gt_idx),
                'missing': missing,
                'ploidy': 1,
                'id': rec.id,
                **_common_fields(vcf, rec, 1),
            }
    except Exception as e:
        print(f"Error parsing assembly record {region} in {vcf_file}: {e}")
        return None


def parse_record(vcf_file: str, region: str) -> Optional[Dict[str, Any]]:
    """
    Parse a single (reads-based, usually diploid) VCF record for a region.

    Handles no-calls (./.), haploid calls (chrX/chrY in males) and multi-ALT
    records. Allele 2 fields are None/empty when the call is haploid.
    """
    try:
        with _open_vcf(vcf_file) as vcf:
            rec = fetch_record(vcf, region)
            if rec is None:
                return None
            sample = rec.samples[0]
            alleles, phased = genotype(sample)
            ploidy = 1 if len(alleles) == 1 else 2
            gt_h1 = alleles[0]
            gt_h2 = alleles[1] if ploidy == 2 else None
            missing_h1 = gt_h1 is None
            missing_h2 = ploidy == 2 and gt_h2 is None

            mi = per_hap(fmt_get(sample, 'MI'), ploidy)
            cn = per_hap(fmt_get(sample, 'CN'), ploidy)
            sp = per_hap(fmt_get(sample, 'SP'), ploidy)
            dp = per_hap(fmt_get(sample, 'DP'), ploidy)

            def _clean_span(s):
                return "" if s in (None, ".") else str(s)

            def _cn_str(v, missing):
                n = None if missing else to_number(v)
                return None if n is None else str(n)

            ids_h1 = [] if missing_h1 else split_ids(mi[0])
            ids_h2 = [] if (ploidy == 1 or missing_h2) else split_ids(mi[1])
            spans_h1 = "" if missing_h1 else _clean_span(sp[0])
            spans_h2 = "" if (ploidy == 1 or missing_h2) else _clean_span(sp[1])

            seqs = sample_seqs(rec, alleles, alts_per_haplotype(vcf.header))
            seq1 = seqs[0]
            seq2 = seqs[1] if ploidy == 2 else None

            ref_span = info_get(rec, 'REF_SPAN')

            # None: the caller does not write the reads of an allele
            no_reads = None if isinstance(rec, callers.CallerRecord) and rec.reads is None else 0

            def _dp(v):
                n = to_number(v)
                return int(n) if n is not None else no_reads

            return {
                'chr': rec.chrom,
                'pos': rec.pos,
                'stop': rec.stop,
                'motifs': motif_list(rec),
                'motif_ids_h1': ids_h1,
                'motif_ids_h2': ids_h2,
                'motif_ids_ref': split_ids(info_get(rec, 'MOTIF_IDs_REF')),
                'ref_CN': to_number(info_get(rec, 'CN_ref')),
                'CN_H1': _cn_str(cn[0], missing_h1),
                'CN_H2': _cn_str(cn[1], missing_h2) if ploidy == 2 else None,
                'spans': [str(ref_span) if ref_span is not None else "", spans_h1, spans_h2],
                'ref_allele': rec.ref,
                'alt_allele1': seq1 or '',
                'alt_allele2': (seq2 or '') if ploidy == 2 else '',
                'gt': gt_string(alleles),
                'phased': phased,
                'ploidy': ploidy,
                'missing_h1': missing_h1,
                'missing_h2': missing_h2,
                'supported_reads_h1': 0 if missing_h1 else _dp(dp[0]),
                'supported_reads_h2': (0 if missing_h2 else _dp(dp[1])) if ploidy == 2 else 0,
                # TandemTwister writes a single DP for homozygous calls: it is the
                # read count of the whole locus, not of each allele.
                'dp_combined': (ploidy == 2 and not (missing_h1 or missing_h2)
                                and len(hap_values(fmt_get(sample, 'DP'))) == 1),
                'id': rec.id,
                **_common_fields(vcf, rec, ploidy),
            }
    except Exception as e:
        print(f"Error parsing record {region} in {vcf_file}: {e}")
        return None

class VCFLoadRequest(BaseModel):
    vcf_path: str

class FilterRequest(BaseModel):
    vcf_path: str
    genotype_filter: Optional[List[str]] = None
    page: int = 0
    page_size: int = 50

class FilterAdvancedRequest(BaseModel):
    vcf_path: str
    motif_size_min: Optional[int] = None
    motif_size_max: Optional[int] = None
    cn_min: Optional[float] = None
    cn_max: Optional[float] = None
    chromosomes: Optional[List[str]] = None
    genotypes: Optional[List[str]] = None
    pathogenic_only: bool = False
    # genotype verdicts at catalog loci, e.g. ["pathogenic_range", "carrier", "premutation"]
    clinical_verdicts: Optional[List[str]] = None
    catalog_only: bool = False
    has_annotations: bool = False
    annotation_tags: Optional[List[str]] = None
    annotated_regions: Optional[List[str]] = None
    page: int = 0
    page_size: int = 50

class RegionInfo(BaseModel):
    id: str
    region: str
    genotype: str
    gene: Optional[str] = None             # catalog gene, if the region is a catalog locus
    clinical_verdict: Optional[str] = None


def _region_info(r: Dict[str, Any], gt: str) -> 'RegionInfo':
    gene = None
    cid = r.get('catalog_id')
    if cid:
        gene = next((e.get('gene') for e in load_pathogenic_catalog() if e.get('id') == cid), None)
    return RegionInfo(id=r['id'], region=r['region'], genotype=gt, gene=gene,
                      clinical_verdict=r.get('clinical_verdict'))

class FilterResponse(BaseModel):
    records: List[RegionInfo]
    total_matching: int
    total_regions: int
    current_page: int
    total_pages: int
    available_genotypes: Optional[List[str]] = None

def _frontend_dir() -> Optional[Path]:
    """
    Built frontend to serve from this server (single-port mode), from
    $PROLETRACT_SERVE_FRONTEND: a build directory, or '1' for the packaged
    proletract/frontend/build. None when not serving the frontend.
    """
    v = os.environ.get("PROLETRACT_SERVE_FRONTEND", "")
    if not v or v.lower() in ("0", "false", "no"):
        return None
    d = Path(__file__).resolve().parent.parent / "frontend" / "build" if v.lower() in ("1", "true", "yes") else Path(v)
    return d.resolve() if (d / "index.html").is_file() else None


def _index_html(d: Path):
    from fastapi.responses import HTMLResponse
    text = (d / "index.html").read_text()
    # tell the app that the API is on this origin (see frontend src/lib/api.ts)
    return HTMLResponse(text.replace("<head>", '<head><script>window.PROLETRACT_API_BASE="";</script>', 1))


@app.get("/")
async def root():
    from proletract import __version__
    d = _frontend_dir()
    if d is not None:
        return _index_html(d)
    return {"message": "ProleTRact API", "version": __version__}


@app.get("/api/health")
def health():
    from proletract import __version__
    return {"ok": True, "version": __version__, "frontend": str(_frontend_dir() or "") or None}


# --- File browser API (for modern file/folder selection) ---
import os

def _get_browse_roots() -> List[str]:
    """Return allowed root directories for browsing. Uses env var or defaults."""
    env_root = os.environ.get("PROLETRACT_BROWSE_ROOT")
    if env_root:
        return [str(Path(env_root).resolve())]
    roots = []
    if os.name != "nt":
        roots.append("/")
    home = os.path.expanduser("~")
    if home and home not in roots:
        roots.append(str(Path(home).resolve()))
    return roots or [str(Path.cwd())]


def _path_is_allowed(requested: Path) -> bool:
    """Check if path is within allowed browse roots (prevents path traversal)."""
    try:
        resolved = requested.resolve()
        for root in _get_browse_roots():
            root_path = Path(root).resolve()
            try:
                resolved.relative_to(root_path)
                return True
            except ValueError:
                continue
        return False
    except (OSError, RuntimeError):
        return False


def _require_allowed_folder(folder_path: str) -> None:
    if not folder_path or not _path_is_allowed(Path(folder_path)):
        raise HTTPException(status_code=403, detail="Folder is outside the allowed browse roots")


@app.get("/api/files/roots")
async def get_file_browse_roots():
    """Return root directories available for file browsing."""
    return {"roots": [{"path": r, "name": Path(r).name or r} for r in _get_browse_roots()]}


@app.get("/api/files/browse")
async def browse_files(path: str = "", mode: str = "file"):
    """
    List directory contents for file browser.
    mode: 'file' = show VCF files + dirs (for selecting a VCF file)
          'folder' = show dirs only (for selecting a folder)
    """
    try:
        roots = _get_browse_roots()
        if not path:
            # Return roots as "directories" when no path specified
            dir_entries = []
            for r in roots:
                rp = Path(r)
                name = rp.name if rp.name else ("Home" if "home" in r.lower() else "Root")
                dir_entries.append({"name": name, "path": r})
            return {
                "path": "",
                "parent": None,
                "directories": dir_entries,
                "files": [],
            }
        p = Path(path)
        if not p.is_absolute():
            p = Path(roots[0]) / path if roots else Path.cwd() / path
        p = p.resolve()
        if not _path_is_allowed(p):
            raise HTTPException(status_code=403, detail="Path not allowed")
        if not p.exists():
            raise HTTPException(status_code=404, detail="Path not found")
        if not p.is_dir():
            raise HTTPException(status_code=400, detail="Not a directory")
        dirs = []
        files = []
        for item in sorted(p.iterdir(), key=lambda x: (not x.is_dir(), x.name.lower())):
            try:
                if item.is_dir() and not item.name.startswith("."):
                    dirs.append({"name": item.name, "path": str(item)})
                elif item.is_file():
                    if mode == "file" and (item.name.endswith(".vcf") or item.name.endswith(".vcf.gz")):
                        files.append({"name": item.name, "path": str(item)})
                    elif mode == "folder":
                        files.append({"name": item.name, "path": str(item)})
            except (OSError, PermissionError):
                continue
        parent = str(p.parent) if str(p.parent) != str(p) else None
        if parent and not _path_is_allowed(Path(parent)):
            parent = None
        return {
            "path": str(p),
            "parent": parent,
            "directories": dirs,
            "files": files,
        }
    except HTTPException:
        raise
    except Exception as e:
        raise HTTPException(status_code=500, detail=str(e))


@app.post("/api/vcf/clear-cache")
async def clear_vcf_cache(vcf_path: Optional[str] = None):
    """Clear VCF cache for a specific file or all files"""
    try:
        if vcf_path:
            if vcf_path in vcf_cache:
                del vcf_cache[vcf_path]
                return {"success": True, "message": f"Cache cleared for {vcf_path}"}
            else:
                return {"success": False, "message": "VCF not found in cache"}
        else:
            vcf_cache.clear()
            _cohort_scan_cache.clear()
            return {"success": True, "message": "All VCF caches cleared"}
    except Exception as e:
        raise HTTPException(status_code=500, detail=str(e))

def _index_clinical(rec, tr_start: int, tr_end: int, hinfo: Dict[str, Any]) -> Dict[str, Any]:
    """Catalog locus id and genotype verdict for the region index (catalog loci only)."""
    entry = match_catalog(rec.chrom, tr_start, tr_end)
    if entry is None:
        return {}
    try:
        sample = rec.samples[0]
        alleles_idx, _ = genotype(sample)
        seqs = sample_seqs(rec, alleles_idx, bool(hinfo.get('alts_per_haplotype')))
        hemi = is_hemizygous_locus(rec.chrom, tr_start, hinfo.get('sample_sex'))
        res = interpret_genotype(entry, seqs, hemizygous=hemi, sex=hinfo.get('sample_sex'))
        units = [a.get('units') for a in res['alleles']]
        return {'catalog_id': entry.get('id'), 'clinical_verdict': res['verdict'],
                'disease_units_max': max([u for u in units if u is not None], default=None)}
    except Exception as e:
        print(f"Warning: could not interpret {rec.id}: {e}")
        return {'catalog_id': entry.get('id')}


@app.post("/api/vcf/load")
async def load_vcf(request: VCFLoadRequest):
    """Load and parse VCF file - uses same approach as statistics to ensure consistency"""
    try:
        if not Path(request.vcf_path).exists():
            raise HTTPException(status_code=404, detail="VCF file not found")
        
        # clear cache for this vcf to make sure we get fresh data
        if request.vcf_path in vcf_cache:
            del vcf_cache[request.vcf_path]
        
        print(f"Loading VCF file: {request.vcf_path}")
        vcf = open_vcf(request.vcf_path)
        records = []
        region_genotypes = {}
        
        # use the same approach as the stats endpoint - fetch() without args
        # this way we get ALL records, same as what stats shows
        # stats can read 1.2M+ regions like this so we should be fine
        print("Reading all records from VCF file...")
        record_count = 0
        chromosomes_seen = set()
        load_pathogenic_catalog()
        hinfo = header_info(vcf)
        for rec in vcf.fetch():
            record_count += 1
            region_str = f"{rec.chrom}:{rec.pos}-{rec.stop}"
            chromosomes_seen.add(rec.chrom)
            
            # motif size (max length of motifs in INFO)
            motifs = motif_list(rec)
            motif_sizes = [len(str(m)) for m in motifs if m]
            motif_size = max(motif_sizes) if motif_sizes else 0
            
            # copy number: max over the *sample's* haplotypes, without the
            # reference (CN_ref) - including it made every sample
            # look "expanded" at loci whose reference allele exceeds the
            # pathogenic threshold (e.g. MUC1, VWA1).
            cn_max_val = sample_cn_max(rec)
            _, tr_start0, tr_end = tr_interval(rec)

            records.append({
                'id': rec.id,
                'region': region_str,
                'chrom': rec.chrom,
                'pos': rec.pos,
                'stop': rec.stop,
                'motif_size': motif_size,
                'cn_max': cn_max_val,
                'tr_start': tr_start0 + 1,
                'tr_end': tr_end,
                **_index_clinical(rec, tr_start0 + 1, tr_end, hinfo),
            })

            # extract the genotype ('./.' for no-calls, '1' for haploid calls)
            try:
                alleles, _ = genotype(rec.samples[0])
                region_genotypes[region_str] = gt_string(alleles)
            except (KeyError, IndexError, AttributeError):
                region_genotypes[region_str] = './.'

            # print progress every 100k records
            if record_count % 100000 == 0:
                print(f"  Loaded {record_count:,} regions...")
        
        vcf.close()
        
        print(f"Total regions loaded: {len(records):,}")
        
        # cache the results
        vcf_cache[request.vcf_path] = {
            'records': records,
            'region_genotypes': region_genotypes
        }
        
        available_genotypes = sorted(set(region_genotypes.values()))
        # Natural sort: chr1, chr2, ..., chr22, chrX, chrY, chrM
        def chrom_sort_key(c):
            s = str(c).replace('chr', '').replace('Chr', '')
            if s == 'X': return (23, 'X')
            if s == 'Y': return (24, 'Y')
            if s in ('M', 'MT'): return (25, s)
            try: return (int(s), s)
            except ValueError: return (999, s)
        available_chromosomes = sorted(chromosomes_seen, key=chrom_sort_key)
        
        return {
            "success": True,
            "total_regions": len(records),
            "available_genotypes": available_genotypes,
            "available_chromosomes": available_chromosomes,
            "message": f"Loaded {len(records):,} regions"
        }
    except Exception as e:
        print(f"Error loading VCF: {e}")
        import traceback
        traceback.print_exc()
        raise HTTPException(status_code=500, detail=str(e))

@app.post("/api/vcf/filter", response_model=FilterResponse)
async def filter_regions(request: FilterRequest):
    """Filter regions with server-side pagination"""
    try:
        if request.vcf_path not in vcf_cache:
            raise HTTPException(status_code=404, detail="VCF not loaded. Load VCF first.")
        
        cache = vcf_cache[request.vcf_path]
        records = cache['records']
        region_genotypes = cache['region_genotypes']
        
        # apply genotype filter if specified
        if request.genotype_filter:
            filtered = [
                r for r in records
                if region_genotypes.get(r['region'], './.') in request.genotype_filter
            ]
        else:
            filtered = records
        
        total_matching = len(filtered)
        
        # pagination
        start_idx = request.page * request.page_size
        end_idx = start_idx + request.page_size
        page_records = filtered[start_idx:end_idx]
        
        # format the response
        result_records = [
            _region_info(r, region_genotypes.get(r['region'], './.'))
            for r in page_records
        ]
        
        total_pages = (total_matching // request.page_size) + (1 if total_matching % request.page_size > 0 else 0)
        available_genotypes = sorted(set(region_genotypes.values()))
        
        return FilterResponse(
            records=result_records,
            total_matching=total_matching,
            total_regions=len(records),
            current_page=request.page,
            total_pages=total_pages,
            available_genotypes=available_genotypes
        )
    except Exception as e:
        raise HTTPException(status_code=500, detail=str(e))

@app.post("/api/vcf/filter-advanced", response_model=FilterResponse)
async def filter_regions_advanced(request: FilterAdvancedRequest):
    """Filter regions with advanced criteria (motif size, CN, chromosomes, genotypes, pathogenic)."""
    try:
        if request.vcf_path not in vcf_cache:
            raise HTTPException(status_code=404, detail="VCF not loaded. Load VCF first.")
        
        cache = vcf_cache[request.vcf_path]
        records = cache['records']
        region_genotypes = cache['region_genotypes']
        
        # Build filtered list
        filtered = []
        pathogenic_catalog = load_pathogenic_catalog() if request.pathogenic_only else None
        annotated = set(request.annotated_regions) if request.annotated_regions is not None else None
        
        for r in records:
            region_str = r['region']
            gt = region_genotypes.get(region_str, './.')
            
            # genotype filter
            if request.genotypes and len(request.genotypes) > 0:
                if gt not in request.genotypes:
                    continue
            
            # chromosome filter
            if request.chromosomes and len(request.chromosomes) > 0:
                chrom = r.get('chrom', '')
                if chrom not in request.chromosomes:
                    continue
            
            # motif size filter
            motif_size = r.get('motif_size', 0)
            if request.motif_size_min is not None and motif_size < request.motif_size_min:
                continue
            if request.motif_size_max is not None and motif_size > request.motif_size_max:
                continue
            
            # copy number filter
            cn_max = r.get('cn_max', 0)
            if request.cn_min is not None and cn_max < request.cn_min:
                continue
            if request.cn_max is not None and cn_max > request.cn_max:
                continue
            
            # pathogenic filter (genotype in the pathogenic range, motif-aware)
            if request.pathogenic_only:
                if not _is_pathogenic(r, pathogenic_catalog):
                    continue
            if request.catalog_only and not r.get('catalog_id'):
                continue
            if request.clinical_verdicts and r.get('clinical_verdict') not in request.clinical_verdicts:
                continue
            
            # annotated_regions filter (frontend sends the client-side list).
            # None = no annotation filter; [] = filter active but nothing annotated.
            if annotated is not None and region_str not in annotated:
                continue
            
            filtered.append(r)
        
        total_matching = len(filtered)
        start_idx = request.page * request.page_size
        end_idx = start_idx + request.page_size
        page_records = filtered[start_idx:end_idx]
        
        result_records = [
            _region_info(r, region_genotypes.get(r['region'], './.'))
            for r in page_records
        ]
        
        total_pages = (total_matching // request.page_size) + (1 if total_matching % request.page_size > 0 else 0)
        available_genotypes = sorted(set(region_genotypes.values()))
        
        return FilterResponse(
            records=result_records,
            total_matching=total_matching,
            total_regions=len(records),
            current_page=request.page,
            total_pages=total_pages,
            available_genotypes=available_genotypes
        )
    except HTTPException:
        raise
    except Exception as e:
        import traceback
        traceback.print_exc()
        raise HTTPException(status_code=500, detail=str(e))

@app.get("/api/vcf/regions")
async def get_all_regions(vcf_path: str):
    """Get all available regions for autocomplete"""
    try:
        if not Path(vcf_path).exists():
            raise HTTPException(status_code=404, detail="VCF file not found")
        
        if vcf_path not in vcf_cache:
            raise HTTPException(status_code=404, detail="VCF not loaded. Load VCF first.")
        
        cache = vcf_cache[vcf_path]
        regions = [r['region'] for r in cache['records']]
        
        return {
            "success": True,
            "regions": regions
        }
    except HTTPException:
        raise
    except Exception as e:
        raise HTTPException(status_code=500, detail=str(e))

def _locate_record(records: List[Dict[str, Any]], region: str) -> Optional[Dict[str, Any]]:
    """
    Indexed record for ``region``: the exact 'chr:pos-stop', else the one that
    overlaps it most. Catalog and typed coordinates rarely equal POS-END.
    """
    parsed = parse_region(region)
    if parsed is None:
        return next((r for r in records if r['region'] == region), None)
    chrom, start, end = parsed
    best, best_ov = None, 0
    for r in records:
        if r['region'] == region:
            return r
        if r['chrom'] != chrom:
            continue
        ov = min(r['stop'], end) - max(r['pos'], start) + 1
        if ov > best_ov:
            best, best_ov = r, ov
    return best


def _search_catalog(query: str) -> List[Tuple[int, Dict[str, Any]]]:
    """Catalog loci for a gene or disease name, best match first: (rank, entry)."""
    query = query.strip().lower()
    found = []
    for e in load_pathogenic_catalog():
        gene, disease = (e.get('gene') or "").lower(), (e.get('disease') or "").lower()
        rank = 0 if gene == query else 1 if gene.startswith(query) else 2 if query in gene else 3 if query in disease else None
        if rank is not None:
            found.append((rank, e))
    return sorted(found, key=lambda x: (x[0], (x[1].get('gene') or "").lower()))


@app.get("/api/vcf/search")
def search_loci(vcf_path: str, q: str, limit: int = 12):
    """
    Quick search in the loaded VCF: catalog loci by gene or disease (region is
    None when the VCF has no record there), and loci by coordinates.
    """
    _ensure_loaded(vcf_path)
    records = vcf_cache[vcf_path]['records']
    query = q.strip().lower().replace(",", "")
    if not query:
        return {"genes": [], "regions": []}
    limit = max(1, min(limit, 100))
    by_id = {r['catalog_id']: r for r in records if r.get('catalog_id')}
    ranked = []
    for rank, e in _search_catalog(query):
        r = by_id.get(e.get('id'))
        ranked.append((rank, r is None, (e.get('gene') or "").lower(), {
            "gene": e.get('gene'), "disease": e.get('disease'), "catalog_region": e['region'],
            "region": r['region'] if r else None, "clinical_verdict": r.get('clinical_verdict') if r else None}))
    ranked.sort(key=lambda x: x[:3])

    # 'chr1:100-200', or one position; the rest of a half-typed one may follow
    typed = re.match(r'(?:chr)?(\w+):(\d+)(?:-(\d+))?$', query)
    if typed:
        chrom, start, end = typed.group(1), int(typed.group(2)), int(typed.group(3) or typed.group(2))
        covering = [r['region'] for r in records
                    if re.sub('^chr', '', r['chrom'].lower()) == chrom and r['pos'] <= end and r['stop'] >= start]
        begins = (r['region'] for r in records if re.sub('^chr', '', r['region'].lower()).startswith(f"{chrom}:{typed.group(2)}")) if not typed.group(3) else ()
        hits = iter(dict.fromkeys([*covering, *begins]))
    elif any(c.isdigit() for c in query):
        hits = (r['region'] for r in records if query in r['region'].lower())
    else:
        hits = iter(())
    return {"genes": [x[3] for x in ranked[:limit]], "regions": [h for h, _ in zip(hits, range(limit))]}


@app.get("/api/vcf/region-page")
async def get_region_page(vcf_path: str, region: str, genotype_filter: Optional[str] = None, page_size: int = 50):
    """
    Page of the locus at ``region`` (see _locate_record). ``region`` in the
    answer is the name of that locus in the VCF; success is False when the
    locus is in the VCF but not among the filtered ones.
    """
    try:
        if not Path(vcf_path).exists():
            raise HTTPException(status_code=404, detail="VCF file not found")
        
        if vcf_path not in vcf_cache:
            raise HTTPException(status_code=404, detail="VCF not loaded. Load VCF first.")
        
        cache = vcf_cache[vcf_path]
        records = cache['records']
        region_genotypes = cache['region_genotypes']
        
        # Apply genotype filter
        genotype_list = None
        if genotype_filter:
            genotype_list = genotype_filter.split(',')
            filtered = [
                r for r in records
                if region_genotypes.get(r['region'], './.') in genotype_list
            ]
        else:
            filtered = records
        
        located = _locate_record(records, region)
        if located is None:
            raise HTTPException(status_code=404, detail=f"No locus of this VCF overlaps {region}")
        region_index = next((i for i, r in enumerate(filtered) if r is located), None)
        if region_index is None:
            return {"success": False, "region": located['region'], "total_matching": len(filtered)}
        
        # Calculate page number (0-indexed)
        page_number = region_index // page_size
        
        return {
            "success": True,
            "region": located['region'],
            "page": page_number,
            "index": region_index,
            "total_matching": len(filtered)
        }
    except HTTPException:
        raise
    except Exception as e:
        raise HTTPException(status_code=500, detail=str(e))

@app.get("/api/vcf/region-by-index")
async def get_region_by_index(vcf_path: str, region_index: int, genotype_filter: Optional[str] = None, page_size: int = 50):
    """Get a region by its index in the filtered list"""
    try:
        if not Path(vcf_path).exists():
            raise HTTPException(status_code=404, detail="VCF file not found")
        
        if vcf_path not in vcf_cache:
            raise HTTPException(status_code=404, detail="VCF not loaded. Load VCF first.")
        
        cache = vcf_cache[vcf_path]
        records = cache['records']
        region_genotypes = cache['region_genotypes']
        
        # Apply genotype filter
        if genotype_filter:
            genotype_list = genotype_filter.split(',')
            filtered = [
                r for r in records
                if region_genotypes.get(r['region'], './.') in genotype_list
            ]
        else:
            filtered = records
        
        # Validate index
        if region_index < 0 or region_index >= len(filtered):
            raise HTTPException(status_code=404, detail=f"Region index {region_index} out of range (0-{len(filtered)-1})")
        
        # Get the region at this index
        target_region = filtered[region_index]
        
        # Calculate page number (0-indexed)
        page_number = region_index // page_size
        
        return {
            "success": True,
            "region": target_region['region'],
            "page": page_number,
            "index": region_index,
            "total_matching": len(filtered)
        }
    except HTTPException:
        raise
    except Exception as e:
        raise HTTPException(status_code=500, detail=str(e))

@app.get("/api/vcf/region/{region_str}")
async def get_region_data(region_str: str, vcf_path: str, population: str = "all"):
    """Get detailed data for a specific region"""
    try:
        if not Path(vcf_path).exists():
            raise HTTPException(status_code=404, detail="VCF file not found")
        
        record = parse_record(vcf_path, region_str)
        if record is None:
            raise HTTPException(status_code=404, detail="Region not found")
        
        return {
            "success": True,
            "record": record,
            # allele classification at catalog loci (None elsewhere), see interpret.py
            "interpretation": interpret_record(record, population=population,
                                               meth_baseline=methmod.sample_baseline(vcf_path)
                                               if record.get('methylation') is not None else None),
        }
    except HTTPException:
        raise
    except Exception as e:
        raise HTTPException(status_code=500, detail=str(e))

SEVERITY = ["pathogenic_range", "pathogenic_range_single_allele", "carrier", "premutation",
            "intermediate", "indeterminate", "not_classified", "unknown", "no_call", "normal", "not_genotyped"]


def _ensure_loaded(vcf_path: str) -> None:
    """Load the VCF into the cache if it is not there yet. The Overview and the report can be
    requested before (or without) POST /api/vcf/load, e.g. right after a server restart or when the
    report link is opened in a new tab."""
    if vcf_path in vcf_cache:
        return
    if not Path(vcf_path).exists():
        raise HTTPException(status_code=404, detail="VCF file not found")
    import asyncio
    asyncio.run(load_vcf(VCFLoadRequest(vcf_path=vcf_path)))  # sync endpoints run in a worker thread
    if vcf_path not in vcf_cache:
        raise HTTPException(status_code=500, detail="Could not load the VCF")


@app.get("/api/vcf/pathogenic-overview")
def get_pathogenic_overview(vcf_path: str, population: str = "all"):
    """
    One row per catalog locus for the loaded sample: allele units, category,
    genotype verdict and distance to the pathogenic threshold. Catalog loci
    that are not in the VCF are listed as 'not_genotyped'.
    """
    _ensure_loaded(vcf_path)
    return _pathogenic_overview(vcf_path, population)


@app.get("/api/vcf/report")
def get_sample_report(vcf_path: str, population: str = "all", format: str = "html"):
    """
    Report of the loaded sample's pathogenic loci: a self-contained HTML page
    (print to PDF from the browser) or, with format=tsv, one row per locus and
    allele for LIMS import.
    """
    from fastapi.responses import HTMLResponse, PlainTextResponse
    _ensure_loaded(vcf_path)
    overview = _pathogenic_overview(vcf_path, population)
    with open_vcf(vcf_path) as v:
        sample = _sample_name(list(v.header.samples), Path(vcf_path))
        hinfo = header_info(v)
        hinfo["command"] = callers.command_line(v.header)
    try:
        from proletract import __version__ as version
    except Exception:  # pragma: no cover
        version = ""
    bg = refbg.source_info()
    meta = reportgen.report_meta(vcf_path, sample, hinfo, overview.get("catalog") or {}, bg, population, version)
    stem = re.sub(r"[^A-Za-z0-9_.-]+", "_", sample or "sample")
    if format == "tsv":
        return PlainTextResponse(reportgen.build_tsv(overview, meta), media_type="text/tab-separated-values",
                                 headers={"Content-Disposition": f'attachment; filename="{stem}_tr_report.tsv"'})
    return HTMLResponse(reportgen.build_html(overview, meta))


OVERVIEW_ALLELE_KEYS = ("units", "pure_units", "category", "disease_motif", "longest_pure", "n_interruptions",
                        "distance_to_threshold", "note", "background", "structure", "depth", "methylation",
                        "length_bp", "purity")


def _pathogenic_overview(vcf_path: str, population: str = "all") -> Dict[str, Any]:
    catalog = load_pathogenic_catalog()
    by_id: Dict[str, Dict[str, Any]] = {}
    for r in vcf_cache[vcf_path]['records']:
        cid = r.get('catalog_id')
        if cid and cid not in by_id:
            by_id[cid] = r
    rows = []
    meth_baseline = methmod.sample_baseline(vcf_path)
    for e in catalog:
        r = by_id.get(e.get('id'))
        base = {"catalog_id": e.get('id'), "gene": e.get('gene'), "disease": e.get('disease'),
                "inheritance": "/".join(e.get('inheritance') or []), "chrom": e['chrom'],
                "catalog_region": e['region'], "pathogenic_motifs": e.get('pathogenic_motifs'),
                "pathogenic_min": e.get('pathogenic_min')}
        if r is None:
            rows.append({**base, "region": None, "verdict": "not_genotyped", "alleles": []})
            continue
        record = parse_record(vcf_path, r['region'])
        interp = interpret_record(record, e, population, meth_baseline) if record else None
        if interp is None:
            rows.append({**base, "region": r['region'], "verdict": "no_call", "alleles": []})
            continue
        dist = [a.get('distance_to_threshold') for a in interp['alleles'] if a.get('distance_to_threshold') is not None]
        rows.append({
            **base, "region": r['region'], "verdict": interp['verdict'],
            "alleles": [{k: a.get(k) for k in OVERVIEW_ALLELE_KEYS} for a in interp['alleles']],
            "max_distance_to_threshold": max(dist) if dist else None,
            "max_percentile": max((a['background']['percentile'] for a in interp['alleles']
                                   if a.get('background')), default=None),
            "background_outlier": any(a.get('background') and a['background']['outlier'] for a in interp['alleles']),
            "ranges": interp['ranges'], "sub_bands": interp['sub_bands'],
            "warnings": interp['warnings'], "summary": interp['summary'],
            "hemizygous": record.get('hemizygous'),
            "methylation": interp.get('methylation'),
        })
    rows.sort(key=lambda x: (SEVERITY.index(x['verdict']) if x['verdict'] in SEVERITY else 99,
                             -(x.get('max_distance_to_threshold') if x.get('max_distance_to_threshold') is not None else -1e9)))
    counts: Dict[str, int] = {}
    for x in rows:
        counts[x['verdict']] = counts.get(x['verdict'], 0) + 1
    return {"success": True, "rows": rows, "counts": counts, "catalog": dict(_pathogenic_catalog_meta),
            "methylation_baseline": meth_baseline,
            "has_methylation": any(x.get('methylation') is not None for x in rows)}


@app.get("/api/population/frequency")
def get_population_frequency(chr: str, start: int, end: int, population: str = "all",
                             units: Optional[int] = None):
    """
    Reference population background for the catalog locus at chr:start-end
    (repeat interval, 1-based): allele-size histograms per motif, ancestry
    group and sex from gnomAD STR, and optionally the position of ``units``.
    """
    entry = match_catalog(chr, start, end)
    if entry is None:
        raise HTTPException(status_code=404, detail="Not a catalog locus")
    summary = refbg.locus_summary(entry["id"], population)
    if summary is None:
        raise HTTPException(status_code=404, detail="No reference background for this locus")
    summary["gene"] = entry.get("gene")
    if units is not None:
        summary["placement"] = refbg.place(units, refbg.locus_background(entry["id"]), None, population)
    return summary


@app.get("/api/background/sources")
def get_background_sources():
    bg = refbg.load_background()
    return {"sources": bg.get("sources", {}), "built": bg.get("built"),
            "n_loci": len(bg.get("loci", {})), "unmatched_catalog_loci": bg.get("unmatched_catalog_loci", [])}


@app.get("/api/vcf/qc")
def get_sample_qc(vcf_path: str):
    """Sample-level QC of one VCF: call rate, read support, sex check, zygosity, length change
    against the reference, methylation coverage and run metadata (see backend/qc.py)."""
    if not Path(vcf_path).exists():
        raise HTTPException(status_code=404, detail="VCF file not found")

    def _annotate(chrom: str, start0: int, end: int):
        e = match_catalog(chrom, start0 + 1, end)
        return {"gene": e.get("gene")} if e else None

    try:
        return qcmod.sample_qc(vcf_path, annotate=_annotate)
    except Exception as e:
        raise HTTPException(status_code=500, detail=f"QC failed: {e}")


def _somatic_files(vcf_path: str, somatic_path: Optional[str] = None,
                   molecules_path: Optional[str] = None, error_model_path: Optional[str] = None) -> Dict[str, Optional[str]]:
    if not Path(vcf_path).exists():
        raise HTTPException(status_code=404, detail="VCF file not found")
    return somaticmod.companion_paths(vcf_path, {"somatic": somatic_path, "molecules": molecules_path,
                                                 "error_model": error_model_path})


def _catalog_gene(chrom: str, start0: int, end: int) -> Optional[Dict[str, Any]]:
    e = match_catalog(chrom, start0 + 1, end)
    return {"gene": e.get("gene"), "catalog_id": e.get("id")} if e else None


@app.get("/api/vcf/somatic/status")
def get_somatic_status(vcf_path: str, somatic_path: Optional[str] = None, molecules_path: Optional[str] = None,
                       error_model_path: Optional[str] = None):
    """Which TandemTwister v0.6.0 side tables exist next to the VCF, and how the run was made."""
    files = _somatic_files(vcf_path, somatic_path, molecules_path, error_model_path)
    with open_vcf(vcf_path) as v:
        command = re.sub(r"\s+", " ", qcmod._command(v.header) or "") or None
        version = tt_version(v.header)
        label = callers.caller_label(v.header)
        name = (callers.caller(v.header) or {}).get("name")
    reads = (callers.spanning_bam(vcf_path) if name == "TRGT" else pileup.realigned_bam(vcf_path) if name == "ExpansionHunter"
             else files["molecules"])
    return {"files": files, "run": somaticmod.run_mode(command), "tt_version": version,
            "has_somatic": files["somatic"] is not None, "has_molecules": files["molecules"] is not None,
            "has_error_model": files["error_model"] is not None, "caller": label,
            "has_reads": reads is not None}


@app.get("/api/vcf/somatic/summary")
def get_somatic_summary(vcf_path: str, somatic_path: Optional[str] = None):
    """Genome-wide summary of the somatic table: statuses, mosaic copies, fraction / q points."""
    files = _somatic_files(vcf_path, somatic_path)
    if not files["somatic"]:
        raise HTTPException(status_code=404, detail="No somatic table (<output>.somatic.tsv.gz) found")
    try:
        return {"file": files["somatic"], **somaticmod.somatic_summary(files["somatic"], annotate=_catalog_gene)}
    except Exception as e:
        raise HTTPException(status_code=500, detail=f"Could not read the somatic table: {e}")


@app.get("/api/vcf/somatic/region")
def get_somatic_region(vcf_path: str, region: str, somatic_path: Optional[str] = None,
                       molecules_path: Optional[str] = None, max_reads: int = 2000):
    """Somatic rows (one per copy) and the reads of one locus. ``region`` is the locus as used by
    /api/vcf/region (chr:pos-stop); the side tables are matched by the VCF ID."""
    files = _somatic_files(vcf_path, somatic_path, molecules_path)
    with open_vcf(vcf_path) as v:
        rec = fetch_record(v, region)
        if rec is None:
            raise HTTPException(status_code=404, detail="Region not found")
        chrom, start0, end = tr_interval(rec)
        region_id = rec.id or f"{chrom}:{start0}-{end}"
        cn = {"motifs": motif_list(rec)}
    out: Dict[str, Any] = {"region_id": region_id, "somatic": None, "molecules": None, **cn}
    try:
        if files["somatic"]:
            out["somatic"] = somaticmod.region_rows(files["somatic"], region_id, chrom, start0, end)
        if files["molecules"]:
            out["molecules"] = somaticmod.region_molecules(files["molecules"], region_id, limit=max(1, max_reads))
    except Exception as e:
        raise HTTPException(status_code=500, detail=f"Could not read the side tables: {e}")
    return out


@app.get("/api/vcf/reads")
def get_region_reads(vcf_path: str, region: str, molecules_path: Optional[str] = None, per_group: int = 100):
    """The reads of one locus with their bases and motifs, for the read view. Needs the read table that
    TandemTwister >= 0.8.1 writes with ``-rs true``; ``available`` / ``has_sequences`` say what is missing."""
    path = _somatic_files(vcf_path, molecules_path=molecules_path)["molecules"]
    with open_vcf(vcf_path) as v:
        rec = fetch_record(v, region)
        if rec is None:
            raise HTTPException(status_code=404, detail="Region not found")
        if isinstance(rec, callers.TrgtRecord):
            bam = callers.spanning_bam(vcf_path)
            if not bam:
                return {"available": False, "has_sequences": False, "motifs": [], "groups": []}
            try:
                return {"available": True, **callers.trgt_reads(bam, rec, max(1, min(per_group, 1000)))}
            except Exception as e:
                raise HTTPException(status_code=500, detail=f"Could not read the reads of TRGT: {e}")
        if (callers.caller(v.header) or {}).get("name") == "ExpansionHunter":
            bam = pileup.realigned_bam(vcf_path)
            if not bam:
                return {"available": False, "has_sequences": False, "motifs": [], "groups": []}
            try:
                return {"available": True, "has_sequences": True, "motifs": rec.motifs, "groups": [],
                        "pileup": pileup.expansionhunter_reads(bam, rec)}
            except Exception as e:
                raise HTTPException(status_code=500, detail=f"Could not read the reads of ExpansionHunter: {e}")
        chrom, start0, end = tr_interval(rec)
        region_id = rec.id or f"{chrom}:{start0}-{end}"
        alleles = list(rec.samples[0].alleles or ()) if len(rec.samples) else []
    if not path:
        return {"available": False, "has_sequences": False, "motifs": [], "groups": []}
    try:
        return {"available": True, **somaticmod.region_reads(path, region_id, alleles, max(1, min(per_group, 1000)))}
    except Exception as e:
        raise HTTPException(status_code=500, detail=f"Could not read the table of the reads: {e}")


@app.get("/api/vcf/somatic/error-model")
def get_somatic_error_model(vcf_path: str, error_model_path: Optional[str] = None):
    files = _somatic_files(vcf_path, error_model_path=error_model_path)
    if not files["error_model"]:
        raise HTTPException(status_code=404, detail="No error model (<output>.error_model.tsv) found")
    try:
        return {"file": files["error_model"], **somaticmod.read_error_model(files["error_model"])}
    except Exception as e:
        raise HTTPException(status_code=500, detail=f"Could not read the error model: {e}")


@app.get("/api/vcf/statistics")
async def get_vcf_statistics(vcf_path: str):
    """Get comprehensive statistics about the VCF file"""
    try:
        if not Path(vcf_path).exists():
            raise HTTPException(status_code=404, detail="VCF file not found")
        
        vcf = open_vcf(vcf_path)
        
        # Collect statistics
        total_regions = 0
        motif_size_counts = {}  # max_motif_size -> count
        motif_lengths = []  # all motif lengths for distribution
        regions_by_chromosome = {}
        genotype_counts = {}  # genotype -> count
        
        # Get all chromosomes from the VCF header to ensure we read all records
        # This is important for large indexed VCF files where fetch() without args might miss records
        chromosomes = list(vcf.header.contigs.keys())
        
        # If we have chromosomes, iterate through each one explicitly
        # This ensures we read ALL records, even in very large indexed VCF files
        if chromosomes:
            for chrom in chromosomes:
                try:
                    for rec in vcf.fetch(chrom):
                        total_regions += 1
                        
                        # Get motifs from INFO field
                        motifs = motif_list(rec)
                        
                        # Calculate max motif size for this region
                        max_motif_size = 0
                        if motifs:
                            motif_lengths_in_region = [len(str(m)) for m in motifs if m]
                            if motif_lengths_in_region:
                                max_motif_size = max(motif_lengths_in_region)
                                motif_lengths.extend(motif_lengths_in_region)
                        
                        # Categorize motif size
                        if max_motif_size == 0:
                            category = "Unknown"
                        elif max_motif_size <= 10:
                            category = str(max_motif_size)
                        else:
                            category = ">10"
                        motif_size_counts[category] = motif_size_counts.get(category, 0) + 1
                        
                        # Count by chromosome
                        chrom_name = rec.chrom
                        regions_by_chromosome[chrom_name] = regions_by_chromosome.get(chrom_name, 0) + 1
                        
                        # Extract genotype information
                        if len(rec.samples) > 0 and 'GT' in rec.samples[0]:
                            gt = rec.samples[0]['GT']
                            if gt is not None:
                                if isinstance(gt, tuple):
                                    gt_str = '/'.join([str(g) if g is not None else '.' for g in gt])
                                elif isinstance(gt, list):
                                    gt_str = '/'.join([str(g) if g is not None else '.' for g in gt])
                                else:
                                    gt_str = str(gt)
                                genotype_counts[gt_str] = genotype_counts.get(gt_str, 0) + 1
                except (ValueError, KeyError):
                    # Skip chromosomes that don't exist or can't be fetched
                    continue
        else:
            # Fallback: if no chromosomes in header, use fetch() without arguments
            for rec in vcf.fetch():
                total_regions += 1
                
                # Get motifs from INFO field
                motifs = motif_list(rec)
                
                # Calculate max motif size for this region
                max_motif_size = 0
                if motifs:
                    motif_lengths_in_region = [len(str(m)) for m in motifs if m]
                    if motif_lengths_in_region:
                        max_motif_size = max(motif_lengths_in_region)
                        motif_lengths.extend(motif_lengths_in_region)
                
                # Categorize motif size
                if max_motif_size == 0:
                    category = "Unknown"
                elif max_motif_size <= 10:
                    category = str(max_motif_size)
                else:
                    category = ">10"
                motif_size_counts[category] = motif_size_counts.get(category, 0) + 1
                
                # Count by chromosome
                chrom = rec.chrom
                regions_by_chromosome[chrom] = regions_by_chromosome.get(chrom, 0) + 1
                
                # Extract genotype information
                if len(rec.samples) > 0 and 'GT' in rec.samples[0]:
                    gt = rec.samples[0]['GT']
                    if gt is not None:
                        if isinstance(gt, tuple):
                            gt_str = '/'.join([str(g) if g is not None else '.' for g in gt])
                        elif isinstance(gt, list):
                            gt_str = '/'.join([str(g) if g is not None else '.' for g in gt])
                        else:
                            gt_str = str(gt)
                        genotype_counts[gt_str] = genotype_counts.get(gt_str, 0) + 1
        
        vcf.close()
        
        # Calculate average and max motif sizes
        avg_motif_size = sum(motif_lengths) / len(motif_lengths) if motif_lengths else 0
        max_overall_motif_size = max(motif_lengths) if motif_lengths else 0
        
        # Bin motif lengths for histogram (to avoid sending huge arrays to frontend)
        motif_length_histogram = {}
        if motif_lengths:
            min_len = min(motif_lengths)
            max_len = max(motif_lengths)
            
            if min_len == max_len:
                # All values are the same
                motif_length_histogram = {str(int(min_len)): len(motif_lengths)}
            else:
                # Determine number of bins (between 15 and 30 for good histogram visualization)
                num_bins = min(30, max(15, int(len(motif_lengths) ** 0.5)))
                
                # Round min/max to nice numbers for cleaner bins
                # Use floor for min, ceiling for max to ensure all data is included
                min_rounded = int(min_len)
                max_rounded = int(max_len) + 1
                range_size = max_rounded - min_rounded
                
                # Calculate bin width (ensure it's at least 1)
                bin_width = max(1.0, range_size / num_bins)
                # Round bin width to a nice number
                if bin_width < 5:
                    bin_width = round(bin_width)
                else:
                    bin_width = round(bin_width / 5) * 5
                
                # Create bins and count values
                bins_dict = {}
                for length in motif_lengths:
                    # Calculate which bin this value belongs to
                    bin_idx = int((length - min_rounded) / bin_width)
                    bin_idx = min(bin_idx, num_bins - 1)  # Ensure it's within range
                    
                    # Calculate actual bin boundaries
                    bin_start = min_rounded + (bin_idx * bin_width)
                    bin_end = bin_start + bin_width
                    
                    # For the last bin, extend to include max value
                    if bin_idx == num_bins - 1:
                        bin_end = max_rounded
                    
                    # Create clean label
                    bin_start_int = int(bin_start)
                    bin_end_int = int(bin_end)
                    
                    if bin_end_int - bin_start_int <= 1:
                        bin_label = str(bin_start_int)
                    else:
                        bin_label = f"{bin_start_int}-{bin_end_int-1}"
                    
                    bins_dict[bin_label] = bins_dict.get(bin_label, 0) + 1
                
                # Only include bins with data (for cleaner visualization)
                motif_length_histogram = {k: v for k, v in bins_dict.items() if v > 0}
        
        return {
            "success": True,
            "total_regions": total_regions,
            "num_chromosomes": len(regions_by_chromosome),
            "avg_motif_size": round(avg_motif_size, 1),
            "max_motif_size": max_overall_motif_size,
            "motif_size_counts": motif_size_counts,
            "motif_length_histogram": motif_length_histogram,  # Changed from motif_lengths array to binned histogram
            "regions_by_chromosome": regions_by_chromosome,
            "genotype_counts": genotype_counts
        }
    except HTTPException:
        raise
    except Exception as e:
        raise HTTPException(status_code=500, detail=str(e))

class PopulationLoadRequest(BaseModel):
    folder_path: str

def process_vcf_file_for_loading(args):
    """Helper function to process a single VCF file for loading - used for parallel processing"""
    file_path_str = args
    try:
        file_path = Path(file_path_str)
        # Open VCF to extract sample name from header
        vcf = open_vcf(str(file_path))
        samples = list(vcf.header.samples)
        vcf.close()
        
        sample_name = _sample_name(samples, file_path)
        
        # Check if this is a haplotype-specific file
        is_haplotype, base_name, hap_suffix = is_haplotype_specific_name(sample_name)
        
        return {
            'filename': file_path.name,
            'sample_name': sample_name,
            'base_sample_name': base_name if is_haplotype else sample_name,
            'is_haplotype': is_haplotype,
            'haplotype_suffix': hap_suffix if is_haplotype else '',
            'path': str(file_path)
        }
    except Exception as e:
        # Skip files that can't be opened
        print(f"Warning: Could not read VCF header from {file_path_str}: {e}")
        return None

@app.post("/api/population/load")
def load_population_vcf_files(request: PopulationLoadRequest):
    """Load population/cohort VCF files from a folder with parallel processing"""
    _require_allowed_folder(request.folder_path)
    try:
        folder_path = Path(request.folder_path)
        if not folder_path.exists() or not folder_path.is_dir():
            raise HTTPException(status_code=404, detail="Folder not found or is not a directory")
        
        # Find all VCF files (.vcf.gz or .vcf)
        all_vcf_files = [f for f in folder_path.iterdir() 
                        if f.is_file() and (f.name.endswith('.vcf.gz') or f.name.endswith('.vcf'))]
        
        if not all_vcf_files:
            raise HTTPException(status_code=404, detail="No VCF files found in the folder")
        
        sample_info = [r for r in map_files(process_vcf_file_for_loading, sorted(str(f) for f in all_vcf_files)) if r is not None]
        vcf_files = [r['filename'] for r in sample_info]

        # Cache sample info for fast access later
        cohort_sample_cache[str(folder_path)] = sample_info
        # loaded again: files may have been added or replaced
        cohort_regions_cache.pop(str(folder_path), None)
        
        return {
            "success": True,
            "file_count": len(vcf_files),
            "files": vcf_files,
            "sample_info": sample_info,
            "folder_path": str(folder_path)
        }
    except HTTPException:
        raise
    except Exception as e:
        raise HTTPException(status_code=500, detail=str(e))

def extract_regions_from_vcf_file(args):
    """Helper function to extract regions from a single VCF file - used for parallel processing"""
    vcf_file_path = args
    try:
        regions = set()
        vcf = open_vcf(str(vcf_file_path))
        for rec in vcf.fetch():
            region_str = f"{rec.chrom}:{rec.pos}-{rec.stop}"
            regions.add(region_str)
        vcf.close()
        return list(regions)
    except Exception as e:
        print(f"Warning: Could not read regions from {vcf_file_path}: {e}")
        return []

@app.get("/api/population/regions")
def get_population_regions(folder_path: str):
    """Get all available regions from all VCF files in a cohort folder for autocomplete"""
    _require_allowed_folder(folder_path)
    try:
        folder = Path(folder_path)
        if not folder.exists():
            raise HTTPException(status_code=404, detail="Population folder not found")
        
        # Check cache first
        cache_key = str(folder)
        if cache_key in cohort_regions_cache:
            cached_regions = cohort_regions_cache[cache_key]
            return {
                "success": True,
                "regions": cached_regions,
                "count": len(cached_regions),
                "cached": True
            }
        
        # Find all VCF files in the folder (.vcf.gz or .vcf)
        vcf_files = list(folder.glob("*.vcf.gz")) + list(folder.glob("*.vcf"))
        
        if not vcf_files:
            raise HTTPException(status_code=404, detail="No VCF files found in the folder")
        
        all_regions = set()
        for regions in map_files(extract_regions_from_vcf_file, [str(f) for f in vcf_files]):
            all_regions.update(regions or ())

        # Sort regions properly by chromosome and position
        def sort_region(region_str):
            """Parse region string and return sortable tuple"""
            match = re.match(r'^([^:]+):(\d+)-(\d+)$', region_str)
            if not match:
                return (999, '', 0, 0)
            chr_name = match.group(1)
            start = int(match.group(2))
            end = int(match.group(3))
            # Extract numeric part of chromosome for proper sorting
            chr_num_str = chr_name.replace('chr', '').replace('Chr', '').replace('CHR', '')
            try:
                chr_num = int(chr_num_str)
            except ValueError:
                # Handle X, Y, M, etc.
                chr_map = {'X': 23, 'Y': 24, 'M': 25, 'MT': 25}
                chr_num = chr_map.get(chr_num_str.upper(), 999)
            return (chr_num, chr_name, start, end)
        
        sorted_regions = sorted(list(all_regions), key=sort_region)
        
        # Cache the results
        cohort_regions_cache[cache_key] = sorted_regions
        
        return {
            "success": True,
            "regions": sorted_regions,
            "count": len(sorted_regions),
            "cached": False
        }
    except HTTPException:
        raise
    except Exception as e:
        raise HTTPException(status_code=500, detail=str(e))

def get_sample_id_only(args):
    """Helper function to get just sample ID and basic metadata - used for fast initial loading"""
    vcf_file_path, region_str = args
    # REMOVED: Debug logging was causing significant performance issues
    try:
        vcf_file = Path(vcf_file_path)
        # Extract sample name from VCF header
        vcf = open_vcf(str(vcf_file))
        samples = list(vcf.header.samples)
        
        # Check if region exists (quick check without full parsing)
        rec = fetch_record(vcf, region_str)
        vcf.close()
        
        if rec is None:
            return None
        
        # Use sample name from VCF header; fall back to the file name when the
        # header has none or TandemTwister's generic default (e.g. 'SAMPLE').
        sample_name = _sample_name(samples, vcf_file)
        
        # Return minimal metadata
        result = {
            'sample_name': sample_name,
            'file_path': str(vcf_file),
            'has_data': True
        }
        return result
    except Exception as e:
        # Skip files that can't be parsed or don't have the region
        return None

def is_haplotype_specific_name(name: str):
    """
    Check if a sample name indicates a haplotype-specific file.
    Returns: (is_haplotype_specific, base_name, haplotype_suffix)
    Examples:
    - 'sample_h1' -> (True, 'sample', '_h1')
    - 'sample_hap1' -> (True, 'sample', '_hap1')
    - 'sample_haplotype_1' -> (True, 'sample', '_haplotype_1')
    - 'sample' -> (False, 'sample', '')
    """
    import re
    # Patterns for haplotype-specific naming
    patterns = [
        (r'^(.+?)_h([12])$', r'_h\2'),  # sample_h1, sample_h2
        (r'^(.+?)_hap([12])$', r'_hap\2'),  # sample_hap1, sample_hap2
        (r'^(.+?)_haplotype[_-]?([12])$', r'_haplotype_\2'),  # sample_haplotype_1, sample_haplotype-1
    ]
    
    for pattern, suffix_pattern in patterns:
        match = re.match(pattern, name, re.IGNORECASE)
        if match:
            base_name = match.group(1)
            hap_num = match.group(2)
            suffix = suffix_pattern.replace(r'\2', hap_num)
            return (True, base_name, suffix)
    
    return (False, name, '')

def process_single_vcf_file(args):
    """Helper function to process a single VCF file - used for parallel processing"""
    vcf_file_path, region_str, cohort_mode = args
    try:
        vcf_file = Path(vcf_file_path)
        # Extract sample name from VCF header
        vcf = open_vcf(str(vcf_file))
        samples = list(vcf.header.samples)
        vcf.close()
        
        # Use sample name from VCF header; fall back to the file name when the
        # header has none or TandemTwister's generic default (e.g. 'SAMPLE').
        sample_name = _sample_name(samples, vcf_file)
        
        # cohort_mode: 'cohort-read' (diploid, one VCF per sample) or
        # 'cohort-assembly' (one haploid VCF per haplotype). Anything else:
        # auto-detect from the ploidy of the GT at this locus. (chrX/chrY used
        # to be forced to the assembly parser, which broke female reads VCFs.)
        if cohort_mode == 'cohort-read':
            record = parse_record(str(vcf_file), region_str)
        elif cohort_mode == 'cohort-assembly':
            record = parse_record_assembly(str(vcf_file), region_str)
        else:
            record = None
            with open_vcf(str(vcf_file)) as vcf_check:
                rec_check = fetch_record(vcf_check, region_str)
                ploidy = len(genotype(rec_check.samples[0])[0]) if rec_check is not None else 0
            if ploidy == 1:
                record = parse_record_assembly(str(vcf_file), region_str)
            elif ploidy == 2:
                record = parse_record(str(vcf_file), region_str)

        if record:
            record['source_file'] = vcf_file.name
            record['interpretation'] = interpret_record(record)
            return (sample_name, record)
        return None
    except Exception as e:
        # Skip files that can't be parsed or don't have the region
        print(f"Warning: Could not parse {vcf_file_path} for region {region_str}: {e}")
        return None

def get_sample_names_from_one_file(folder_path: str):
    """Get all sample names from one VCF file in the folder (fast - just reads headers)"""
    try:
        folder = Path(folder_path)
        vcf_files = list(folder.glob("*.vcf.gz")) + list(folder.glob("*.vcf"))
        
        if not vcf_files:
            return []
        
        # Just read the first file to get sample names
        first_file = vcf_files[0]
        vcf = open_vcf(str(first_file))
        samples = list(vcf.header.samples)
        vcf.close()
        
        # If no samples in header, use filename
        if not samples:
            samples = [first_file.stem.replace('.vcf', '')]
        
        # Get all file paths for mapping
        sample_to_file = {}
        for vcf_file in vcf_files:
            try:
                vcf = open_vcf(str(vcf_file))
                file_samples = list(vcf.header.samples)
                vcf.close()
                
                sample_name = _sample_name(file_samples, vcf_file)
                sample_to_file[sample_name] = str(vcf_file)
            except:
                continue
        
        # Return sample names with their file paths
        return [{'sample_name': name, 'file_path': sample_to_file.get(name, '')} 
                for name in samples if name in sample_to_file]
    except Exception as e:
        print(f"Error getting sample names: {e}")
        return []

def get_sample_name_from_file(vcf_file_path: str):
    """Helper to get sample name from a single VCF file header (for parallel processing)"""
    try:
        vcf_file = Path(vcf_file_path)
        vcf = open_vcf(str(vcf_file))
        samples = list(vcf.header.samples)
        vcf.close()
        
        sample_name = _sample_name(samples, vcf_file)
        return {
            'sample_name': sample_name,
            'file_path': str(vcf_file)
        }
    except Exception as e:
        print(f"Warning: Could not read header from {vcf_file_path}: {e}")
        return None

@app.get("/api/population/region/{region_str}/ids")
def get_population_region_ids(region_str: str, folder_path: str, mode: str = 'cohort-read'):
    """Get sample IDs by loading one sample first, then return all sample names from folder"""
    _require_allowed_folder(folder_path)
    start_time = time.time()
    
    try:
        folder = Path(folder_path)
        if not folder.exists():
            raise HTTPException(status_code=404, detail="Population folder not found")
        
        # Try to use cached sample info first (from /api/population/load)
        sample_ids = []
        if str(folder) in cohort_sample_cache:
            # Use cached sample info (much faster!)
            cached_info = cohort_sample_cache[str(folder)]
            sample_ids = [{'sample_name': info['sample_name'], 'file_path': info['path']} 
                         for info in cached_info]
            print(f"Using cached sample info: {len(sample_ids)} samples")
        else:
            # Fallback: find all VCF files and read headers in parallel
            vcf_files = list(folder.glob("*.vcf.gz")) + list(folder.glob("*.vcf"))
            
            if not vcf_files:
                raise HTTPException(status_code=404, detail="No VCF files found in the folder")
            
            sample_ids = [r for r in map_files(get_sample_name_from_file, sorted(str(f) for f in vcf_files)) if r is not None]

        if not sample_ids:
            raise HTTPException(status_code=404, detail="No samples found")
        
        # Load one sample first to get region data
        first_file_path = sample_ids[0]['file_path']
        first_record = None
        first_sample_name = sample_ids[0]['sample_name']
        
        first_sample_start = time.time()
        try:
            # Use the mode parameter to determine parsing
            if mode == 'cohort-read':
                record = parse_record(first_file_path, region_str)
            elif mode == 'cohort-assembly':
                record = parse_record_assembly(first_file_path, region_str)
            else:
                # Fallback: try both
                record = parse_record_assembly(first_file_path, region_str)
                if not record:
                    record = parse_record(first_file_path, region_str)
            
            if record:
                record['interpretation'] = interpret_record(record)
                first_record = record
        except Exception as e:
            print(f"Warning: Could not load first sample from {first_file_path}: {e}")
        first_sample_time = time.time() - first_sample_start
        
        total_time = time.time() - start_time
        print(f"Timing - First sample: {first_sample_time:.2f}s, Total: {total_time:.2f}s, Samples: {len(sample_ids)}")
        
        return {
            "success": True,
            "sample_ids": sample_ids,
            "total": len(sample_ids),
            "first_sample": first_sample_name,
            "first_record": first_record  # Include first sample's data if available
        }
    except HTTPException:
        raise
    except Exception as e:
        raise HTTPException(status_code=500, detail=str(e))

_coverage_cache: Dict[tuple, Dict[str, Any]] = {}


def _intervals_by_chrom(vcf_file: str) -> Dict[str, List[tuple]]:
    """chrom -> sorted [(start, end, id)] repeat intervals (BED) of one VCF."""
    out: Dict[str, List[tuple]] = {}
    with open_vcf(vcf_file) as v:
        for rec in v.fetch():
            c, s, e = tr_interval(rec)
            out.setdefault(_norm_chrom(c), []).append((s, e, rec.id or f"{c}:{s}-{e}"))
    for lst in out.values():
        lst.sort()
    return out


def _population_coverage(folder_path: str, vcf_path: str) -> Dict[str, Any]:
    """
    How many loci of the sample VCF the population folder also genotypes
    (repeat intervals overlapping), judged from one population file.
    """
    import bisect
    folder = Path(folder_path)
    files = sorted(str(f) for f in folder.iterdir()
                   if f.is_file() and (f.name.endswith('.vcf.gz') or f.name.endswith('.vcf')))
    if not files:
        raise HTTPException(status_code=404, detail="No VCF files found in the population folder")
    key = (folder_path, vcf_path, files[0], os.stat(files[0]).st_mtime_ns, os.stat(vcf_path).st_mtime_ns)
    if key in _coverage_cache:
        return _coverage_cache[key]
    pop = _intervals_by_chrom(files[0])
    sample = _intervals_by_chrom(vcf_path)
    pop_starts = {c: [iv[0] for iv in lst] for c, lst in pop.items()}
    shared: List[Dict[str, Any]] = []
    n_sample = 0
    near_miss = 0          # no overlap, but a population locus within NEAR_BP: a coordinate offset?
    nearest: Optional[int] = None
    NEAR_BP = 10
    for c, lst in sample.items():
        n_sample += len(lst)
        plist, pst = pop.get(c), pop_starts.get(c)
        if not plist:
            continue
        for s, e, rid in lst:
            i = bisect.bisect_left(pst, s)
            hit = False
            gap = None
            for j in (i - 1, i, i + 1):
                if 0 <= j < len(plist):
                    if plist[j][0] < e and plist[j][1] > s:
                        shared.append({"region": rid, "population_region": plist[j][2]})
                        hit = True
                        break
                    g = max(plist[j][0] - e, s - plist[j][1], 0)
                    gap = g if gap is None else min(gap, g)
            if not hit and gap is not None:
                nearest = gap if nearest is None else min(nearest, gap)
                if gap <= NEAR_BP:
                    near_miss += 1
    for item in shared:
        m = parse_region(item["region"])
        entry = match_catalog(*m) if m else None
        item["gene"] = entry.get("gene") if entry else None
    with open_vcf(files[0]) as v:
        pop_version = callers.caller_label(v.header)
    with open_vcf(vcf_path) as v:
        sample_version = callers.caller_label(v.header)
    pop_chroms = sorted(pop.keys(), key=lambda c: (len(c), c))
    out = {
        "population_files": len(files),
        "population_loci": sum(len(v) for v in pop.values()),
        "population_chromosomes": pop_chroms,
        "population_caller": pop_version,
        "sample_loci": n_sample,
        "sample_caller": sample_version,
        "shared_count": len(shared),
        "near_miss_count": near_miss, "near_miss_bp": NEAR_BP,
        "nearest_gap_bp": nearest if not shared else None,
        "population_span": {c: [lst[0][0] + 1, max(iv[1] for iv in lst)] for c, lst in pop.items()},
        # catalog genes first so the useful jumps are on top
        "shared": sorted(shared, key=lambda x: (x["gene"] is None, x["gene"] or "", x["region"]))[:500],
    }
    if len(_coverage_cache) > 32:
        _coverage_cache.pop(next(iter(_coverage_cache)))
    _coverage_cache[key] = out
    return out


@app.get("/api/population/coverage")
def population_coverage(folder_path: str, vcf_path: str):
    """Which loci of the loaded sample the population folder covers."""
    _require_allowed_folder(folder_path)
    if not Path(vcf_path).is_file():
        raise HTTPException(status_code=404, detail="VCF file not found")
    try:
        return _population_coverage(folder_path, vcf_path)
    except HTTPException:
        raise
    except Exception as e:
        raise HTTPException(status_code=500, detail=str(e))


@app.get("/api/population/region/{region_str}/samples")
def get_population_region_samples(region_str: str, folder_path: str, sample_names: str = "", mode: str = 'cohort-read'):
    """Get full records for specific sample names (lazy loading) using multiprocessing"""
    _require_allowed_folder(folder_path)
    start_time = time.time()
    
    try:
        folder = Path(folder_path)
        if not folder.exists():
            raise HTTPException(status_code=404, detail="Population folder not found")
        
        # Parse sample names from query parameter (comma-separated)
        requested_samples = [s.strip() for s in sample_names.split(',') if s.strip()] if sample_names else []
        
        if not requested_samples:
            raise HTTPException(status_code=400, detail="No sample names provided")
        
        # Use cached sample info if available (much faster!)
        sample_to_file = {}
        if str(folder) in cohort_sample_cache:
            cached_info = cohort_sample_cache[str(folder)]
            for info in cached_info:
                if info['sample_name'] in requested_samples:
                    sample_to_file[info['sample_name']] = info['path']
        else:
            # Fallback: scan files (slow)
            vcf_files = list(folder.glob("*.vcf.gz")) + list(folder.glob("*.vcf"))
            for vcf_file in vcf_files:
                try:
                    vcf = open_vcf(str(vcf_file))
                    samples = list(vcf.header.samples)
                    vcf.close()
                    
                    sample_name = _sample_name(samples, vcf_file)
                    if sample_name in requested_samples:
                        sample_to_file[sample_name] = str(vcf_file)
                except Exception:
                    continue
        
        if not sample_to_file:
            return {
                "success": True,
                "records": {}
            }
        
        population_records = {}
        
        # Catalog loci already in the cohort index need no parsing
        wanted = [sample_to_file[s] for s in requested_samples if s in sample_to_file]
        indexed = _indexed_region_records(wanted, region_str)
        for f, (sample_name, record) in indexed.items():
            population_records[_unique_key(population_records, sample_name, record)] = record

        # Parse the other requested samples
        file_args = [(sample_to_file[sample], region_str, mode) for sample in requested_samples
                     if sample in sample_to_file and sample_to_file[sample] not in indexed]
        
        for result in map_files(process_single_vcf_file, file_args):
            if result is not None:
                sample_name, record = result
                population_records[_unique_key(population_records, sample_name, record)] = record

        elapsed = time.time() - start_time
        print(f"Loaded {len(population_records)} samples in {elapsed:.2f}s")
        
        return {
            "success": True,
            "records": population_records
        }
    except HTTPException:
        raise
    except Exception as e:
        raise HTTPException(status_code=500, detail=str(e))

@app.get("/api/population/region/{region_str}")
def get_population_region_data(region_str: str, folder_path: str):
    """Get population/cohort data for a specific region using parallel processing (legacy - loads all at once)"""
    _require_allowed_folder(folder_path)
    try:
        folder = Path(folder_path)
        if not folder.exists():
            raise HTTPException(status_code=404, detail="Population folder not found")
        
        # Find all VCF files in the folder (.vcf.gz or .vcf)
        vcf_files = list(folder.glob("*.vcf.gz")) + list(folder.glob("*.vcf"))
        
        if not vcf_files:
            raise HTTPException(status_code=404, detail="No VCF files found in the folder")
        
        population_records = {}
        
        # Prepare arguments for parallel processing (3 args: file_path, region_str, cohort_mode)
        # Use None for cohort_mode to auto-detect format (individual mode has no explicit mode)
        file_args = [(str(vcf_file), region_str, None) for vcf_file in sorted(vcf_files)]
        
        for result in map_files(process_single_vcf_file, file_args):
            if result is not None:
                sample_name, record = result
                population_records[_unique_key(population_records, sample_name, record)] = record

        # Return after processing all files
        return {
            "success": True,
            "records": population_records
        }
    except HTTPException:
        raise
    except Exception as e:
        raise HTTPException(status_code=500, detail=str(e))

# ------------------------------------------------------------ cohort statistics

def _cohort_files(folder_path: str, manifest: Dict[str, Any]) -> List[str]:
    """VCFs of the cohort: those listed in the manifest, else every VCF in the folder."""
    if manifest["files"]:
        return [f for f in manifest["files"] if Path(f).exists()]
    folder = Path(folder_path)
    return sorted(str(f) for f in list(folder.glob("*.vcf.gz")) + list(folder.glob("*.vcf")))


def _scan_file_catalog(args):
    """Worker: every catalog locus of one VCF -> {catalog_id: record with interpretation}."""
    vcf_file, mode, only_ids = args
    out = {}
    try:
        catalog = [e for e in load_pathogenic_catalog() if only_ids is None or e['id'] in only_ids]
        with open_vcf(vcf_file) as vcf:
            header_name = _sample_name(list(vcf.header.samples), Path(vcf_file))
            contigs = set(vcf.header.contigs)
            regions = []
            for e in catalog:
                chrom = e['chrom'] if e['chrom'] in contigs else (
                    e['chrom'][3:] if e['chrom'].startswith('chr') else 'chr' + e['chrom'])
                if chrom not in contigs:
                    continue
                for rec in vcf.fetch(chrom, max(0, e['start'] - 1), e['end'] + 1):
                    c, s0, end = tr_interval(rec)
                    if match_catalog(c, s0 + 1, end) is e:
                        regions.append((e, f"{c}:{s0 + 1}-{end}"))
                        break
        for e, region in regions:
            if mode == 'cohort-assembly':
                record = parse_record_assembly(vcf_file, region)
            else:
                record = parse_record(vcf_file, region)
            if record:
                record['source_file'] = Path(vcf_file).name
                record['interpretation'] = interpret_record(record, e)
                out[e['id']] = record
    except Exception as ex:
        print(f"Warning: could not scan {vcf_file}: {ex}")
        return vcf_file, None, out
    return vcf_file, header_name, out


def _vcf_mode(vcf_file: str) -> str:
    """'cohort-assembly' for haploid VCFs, else 'cohort-read' (first called record decides)."""
    try:
        with open_vcf(vcf_file) as v:
            for rec in v.fetch():
                gt = rec.samples[0].get('GT') if rec.samples else None
                if gt:
                    return 'cohort-assembly' if len(gt) == 1 else 'cohort-read'
    except Exception:
        pass
    return 'cohort-read'


_cohort_scan_cache: Dict[Any, Any] = {}  # (folder, mode, ids, file stamps) -> per-locus records
_COHORT_SCAN_CACHE_MAX = 64


def _indexed_region_records(files: List[str], region_str: str) -> Dict[str, Any]:
    """
    path -> (sample name, record) from the cohort index when ``region_str`` is
    a catalog locus whose record is stored for that file (same interval), so
    per-region cohort views skip VCF parsing. Files not indexed are left out.
    """
    parsed = parse_region(region_str)
    if not parsed or not files:
        return {}
    chrom, start, end = parsed
    entry = match_catalog(chrom, start, end)
    if entry is None:
        return {}
    out: Dict[str, Any] = {}
    try:
        engine = _index_engine()
        mode = _vcf_mode(files[0])  # the index is keyed by the detected mode
        for f, (header_name, rec) in cohortidx.get_locus(files, mode, engine, entry['id']).items():
            if rec and _norm_chrom(rec.get('chr', '')) == _norm_chrom(chrom) \
                    and rec.get('pos') == start and rec.get('stop') == end:
                out[f] = (header_name, rec)
    except Exception as e:  # the index is an optimisation only
        print(f"Cohort index lookup skipped: {e}")
    return out


def _index_engine() -> str:
    load_pathogenic_catalog()
    bg_path = os.environ.get("PROLETRACT_REFERENCE_BACKGROUND") or str(refbg.DEFAULT_PATH)
    return cohortidx.engine_fingerprint(_pathogenic_catalog_meta.get('path'), bg_path)


def _cohort_catalog_records(folder_path: str, mode: Optional[str], only_ids: Optional[List[str]] = None):
    """
    Interpreted catalog-locus records of every cohort VCF, grouped per catalog
    locus (``only_ids``: just those loci). Cached until a VCF or the manifest changes.
    """
    manifest = cohortstats.load_manifest(folder_path)
    files = _cohort_files(folder_path, manifest)
    if not files:
        raise HTTPException(status_code=404, detail="No VCF files found in the folder")
    # the files decide (haploid -> assembly); the requested mode is only a hint
    mode = _vcf_mode(files[0])
    stamps = []
    for f in files + ([manifest["path"]] if manifest["path"] else []):
        try:
            st = os.stat(f)
            stamps.append((f, st.st_mtime_ns, st.st_size))
        except OSError:
            stamps.append((f, None, None))
    key = (str(folder_path), mode, tuple(sorted(only_ids)) if only_ids else None, tuple(stamps))
    full_key = (key[0], key[1], None, key[3])
    for k in (key, full_key):
        if k in _cohort_scan_cache:
            per_locus = _cohort_scan_cache[k]
            if only_ids:
                per_locus = {i: per_locus[i] for i in only_ids if i in per_locus}
            return manifest, files, mode, per_locus
    ids = set(only_ids) if only_ids else None
    # persistent per-file index (full scans only); parse just what is missing
    engine = _index_engine()
    scans = cohortidx.get_many(files, mode, engine)
    todo = [f for f in files if f not in scans]
    if todo:
        fresh = []
        for scan in map_files(_scan_file_catalog, [(f, mode, ids) for f in todo]):
            if scan is None or scan[1] is None:
                continue
            vcf_file, header_name, recs = scan
            scans[vcf_file] = (header_name, recs)
            if ids is None:
                fresh.append((vcf_file, header_name, recs))
        if fresh:
            cohortidx.put_many(fresh, mode, engine)
    per_locus: Dict[str, List[Dict[str, Any]]] = {}
    for vcf_file in files:
        if vcf_file not in scans:
            continue
        header_name, recs = scans[vcf_file]
        if ids is not None:
            recs = {k: v for k, v in recs.items() if k in ids}
        sample, hap = cohortstats.sample_of(vcf_file, header_name, manifest)
        meta = dict(manifest["samples"].get(sample) or {})
        for cid, rec in recs.items():
            if meta.get("sex") is None and rec.get('sample_sex'):
                meta["sex"] = rec['sample_sex']
            per_locus.setdefault(cid, []).append({"sample": sample, "hap": hap, "record": rec, "meta": meta})
    if len(_cohort_scan_cache) >= _COHORT_SCAN_CACHE_MAX:
        _cohort_scan_cache.pop(next(iter(_cohort_scan_cache)))
    _cohort_scan_cache[key] = per_locus
    return manifest, files, mode, per_locus


@app.get("/api/population/manifest")
def get_cohort_manifest(folder_path: str):
    """The cohort manifest (cohort.tsv / samples.tsv) found for a folder, if any."""
    _require_allowed_folder(folder_path)
    m = cohortstats.load_manifest(folder_path)
    groups = Counter_(s.get("superpopulation") or "unknown" for s in m["samples"].values())
    sexes = Counter_(s.get("sex") or "unknown" for s in m["samples"].values())
    return {"path": m["path"], "n_samples": len(m["samples"]), "samples": list(m["samples"].values()),
            "n_files": len(m["files"]), "superpopulations": dict(groups), "sex": dict(sexes)}


@app.get("/api/population/locus-stats")
def get_cohort_locus_stats(folder_path: str, chr: str, start: int, end: int, mode: Optional[str] = None,
                           exclude_sample: Optional[str] = None):
    """
    Cohort statistics at the catalog locus overlapping chr:start-end (1-based):
    unit distributions per superpopulation, carrier table with Wilson CIs,
    verdicts, interruptions, outliers and waterfall data (see cohort.py).
    """
    _require_allowed_folder(folder_path)
    entry = match_catalog(chr, start, end)
    if entry is None:
        raise HTTPException(status_code=404, detail="Not a catalog locus")
    manifest, files, mode, per_locus = _cohort_catalog_records(folder_path, mode, [entry['id']])
    samples = cohortstats.group_samples(per_locus.get(entry['id'], []))
    excluded = None
    if exclude_sample:  # the sample being viewed, when it is in the population folder itself
        keep = [s_ for s_ in samples if s_["sample"] != exclude_sample]
        excluded = exclude_sample if len(keep) < len(samples) else None
        samples = keep
    stats = cohortstats.locus_stats(samples, entry)
    stats["excluded_sample"] = excluded
    stats.update({"catalog": _catalog_response(entry), "mode": mode, "n_files": len(files),
                  "manifest": manifest["path"]})
    return stats


@app.get("/api/population/locus-methylation")
def get_cohort_locus_methylation(folder_path: str, chr: str, start: int, end: int, mode: Optional[str] = None):
    """
    Repeat size vs CpG methylation of every cohort allele at the catalog locus
    overlapping chr:start-end (TandemTwister -meth), with per-category medians.
    """
    _require_allowed_folder(folder_path)
    entry = match_catalog(chr, start, end)
    if entry is None:
        raise HTTPException(status_code=404, detail="Not a catalog locus")
    manifest, files, mode, per_locus = _cohort_catalog_records(folder_path, mode, [entry['id']])
    samples = cohortstats.group_samples(per_locus.get(entry['id'], []))
    pts = methmod.cohort_points(samples)
    by_cat: Dict[str, List[float]] = {}
    for p_ in pts:
        if (p_.get('cpg_calls') or 0) >= methmod.MIN_CPG_CALLS:
            by_cat.setdefault(p_['category'] or 'unknown', []).append(p_['mean_5mC'])
    summary = {k: {"n": len(v), "median": round(statistics.median(v), 3)} for k, v in by_cat.items()}
    return {"success": True, "gene": entry.get('gene'), "points": pts, "by_category": summary,
            "n_samples": len(samples), "pathogenic_min": entry.get('pathogenic_min'),
            "gene_note": (methmod.GENE_NOTES.get(entry.get('gene') or '') or {}).get('text')}


@app.get("/api/population/trios")
def get_cohort_trios(folder_path: str, mode: Optional[str] = None):
    """
    Parent -> child transmission at every catalog locus for each trio of the
    cohort manifest (samples with father and mother): parent of origin, size
    change, and expansions into a more severe category (see trio.py).
    """
    _require_allowed_folder(folder_path)
    manifest, files, mode, per_locus = _cohort_catalog_records(folder_path, mode)
    catalog = {e['id']: e for e in load_pathogenic_catalog()}
    by_locus = {cid: {s["sample"]: s for s in cohortstats.group_samples(items)} for cid, items in per_locus.items()}
    present = {s for d in by_locus.values() for s in d}
    families = []
    for name, meta in manifest["samples"].items():
        f, m = meta.get("father"), meta.get("mother")
        if not (f and m) or name not in present:
            continue
        sex = meta.get("sex")
        if sex is None:  # from the child's VCF header
            sex = next((s["meta"].get("sex") for d in by_locus.values() for k, s in d.items() if k == name), None)
        fam = triomod.family_report(
            name, f, m, by_locus, catalog, sex,
            lambda e, sx: is_hemizygous_locus(e.get('chrom', ''), (e.get('start') or 0) + 1, sx))
        fam["family"] = meta.get("family")
        fam["parents_found"] = {"father": f in present, "mother": m in present}
        families.append(fam)
    return {"success": True, "mode": mode, "manifest": manifest["path"], "n_families": len(families),
            "families": families, "tolerance_units": triomod.TOLERANCE}


_compare_cache: Dict[Any, Any] = {}


def _catalog_side(paths: List[str], label: str) -> Dict[str, Dict[str, Any]]:
    """Interpreted catalog loci of one side (one VCF or a haploid pair) -> catalog_id -> grouped sample."""
    items = []
    for i, f in enumerate(paths):
        mode = _vcf_mode(f)
        _, _, recs = _scan_file_catalog((f, mode, None))
        for cid, rec in recs.items():
            items.append({"sample": label, "hap": (i + 1) if len(paths) > 1 else None, "record": rec, "meta": {},
                          "cid": cid})
    out = {}
    for cid in {it["cid"] for it in items}:
        out[cid] = cohortstats.group_samples([it for it in items if it["cid"] == cid])[0]
    return out


@app.get("/api/compare")
def compare_runs(vcf_a: str, vcf_b: str, vcf_a2: Optional[str] = None, vcf_b2: Optional[str] = None,
                 limit: int = 200):
    """
    Compare two TandemTwister runs of the same sample (e.g. default vs mst, or
    reads vs assembly with vcf_b + vcf_b2 as haplotype VCFs): locus overlap,
    identical calls, allele-length differences, the most discordant loci and
    the interpretation of every catalog locus on both sides.
    """
    pa = [p for p in (vcf_a, vcf_a2) if p]
    pb = [p for p in (vcf_b, vcf_b2) if p]
    for p in pa + pb:
        if not _path_is_allowed(Path(p)) or not Path(p).is_file():
            raise HTTPException(status_code=404, detail=f"VCF not found or not allowed: {p}")
    key = tuple((p, os.stat(p).st_mtime_ns) for p in pa + pb) + (len(pa), limit)
    if key in _compare_cache:
        return _compare_cache[key]
    res = comparemod.compare(pa, pb, limit=limit)
    A, B = _catalog_side(pa, "A"), _catalog_side(pb, "B")
    rows = []
    for e in load_pathogenic_catalog():
        a, b = A.get(e['id']), B.get(e['id'])
        if a is None and b is None:
            continue
        ua = sorted(x.get('units') for x in (a or {}).get('alleles', []) if x.get('units') is not None)
        ub = sorted(x.get('units') for x in (b or {}).get('alleles', []) if x.get('units') is not None)
        diff = max((abs(x - y) for x, y in zip(ua, ub)), default=None) if ua and ub else None
        brief = lambda s: [{"units": x.get('units'), "category": x.get('category')} for x in (s or {}).get('alleles', [])]
        rows.append({"catalog_id": e['id'], "gene": e.get('gene'), "region": e.get('region'),
                     "a": brief(a), "b": brief(b),
                     "verdict_a": (a or {}).get('verdict', 'not_genotyped'),
                     "verdict_b": (b or {}).get('verdict', 'not_genotyped'),
                     "max_unit_diff": diff})
    rows.sort(key=lambda r: (r["verdict_a"] == r["verdict_b"], -(r["max_unit_diff"] or 0), r["gene"] or ""))
    res["catalog"] = rows
    res["n_catalog_verdict_differs"] = sum(r["verdict_a"] != r["verdict_b"] for r in rows)
    if len(_compare_cache) > 16:
        _compare_cache.pop(next(iter(_compare_cache)))
    _compare_cache[key] = res
    return res


@app.get("/api/population/outlier-scan")
def get_cohort_outlier_scan(folder_path: str, mode: Optional[str] = None):
    """
    Every catalog locus across the cohort: carriers, median and the alleles
    flagged as outliers (cohort robust z, reference rarity, or a category
    outside the normal range). Rows with outliers come first.
    """
    _require_allowed_folder(folder_path)
    manifest, files, mode, per_locus = _cohort_catalog_records(folder_path, mode)
    catalog = {e['id']: e for e in load_pathogenic_catalog()}
    rows = []
    for cid, items in per_locus.items():
        e = catalog.get(cid)
        st = cohortstats.locus_stats(cohortstats.group_samples(items), e)
        rows.append({
            "catalog_id": cid, "gene": e.get('gene') if e else None, "disease": e.get('disease') if e else None,
            "inheritance": "/".join(e.get('inheritance') or []) if e else None,
            "region": e.get('region') if e else None,
            "n_samples": st["n_samples"], "n_alleles_called": st["n_alleles_called"],
            "summary": st["summary"]["all"], "verdicts": st["verdicts"],
            "carriers": st["carriers"]["all"], "outliers": st["outliers"],
            "pathogenic_min": e.get('pathogenic_min') if e else None,
        })
    rows.sort(key=lambda r: (-len(r["outliers"]), r["gene"] or ""))
    return {"success": True, "mode": mode, "n_files": len(files), "manifest": manifest["path"],
            "n_loci": len(rows), "rows": rows}


# Pathogenic catalog cache
_pathogenic_catalog = None
_pathogenic_catalog_meta: Dict[str, Any] = {}
_catalog_by_chrom: Dict[str, List[Dict[str, Any]]] = {}


def _catalog_file() -> Optional[Path]:
    """$PROLETRACT_PATHOGENIC_CATALOG (JSON or legacy BED), else the packaged STRchive JSON."""
    env = os.environ.get("PROLETRACT_PATHOGENIC_CATALOG")
    data = Path(__file__).parent / "data"
    candidates = ([Path(env)] if env else []) + [data / "pathogenic_catalog.json", data / "pathogenic_TRs.bed"]
    for c in candidates:
        if c.exists():
            return c
    return None


def _num(v: str) -> Optional[float]:
    v = (v or "").strip()
    if v in ("", "."):
        return None
    try:
        f = float(v)
    except ValueError:
        return None
    return int(f) if f.is_integer() else f


def _load_json_catalog(path: Path) -> List[Dict[str, Any]]:
    with open(path) as f:
        data = json.load(f)
    _pathogenic_catalog_meta.update({k: data.get(k) for k in ("source", "source_version", "source_url", "source_license", "built")})
    entries = []
    for x in data.get("loci", []):
        pm = x.get("pathogenic_motif_reference_orientation") or []
        entries.append({
            **{k: x.get(k) for k in ("id", "gene", "disease_id", "disease", "gene_strand", "motif_len",
                                     "benign_min", "benign_max", "intermediate_min", "intermediate_max",
                                     "pathogenic_min", "pathogenic_max", "age_onset_min", "age_onset_max",
                                     "typ_age_onset_min", "typ_age_onset_max", "location_in_gene", "mechanism",
                                     "omim", "genereviews", "evidence")},
            "chrom": x["chrom"],
            "start": int(x["start"]),
            "end": int(x["end"]),
            "inheritance": list(x.get("inheritance") or []),
            "pathogenic_motifs": list(pm),
            "benign_motifs": list(x.get("benign_motif_reference_orientation") or []),
            "reference_motifs": list(x.get("reference_motif_reference_orientation") or []),
            "pathogenic_motifs_gene_orientation": list(x.get("pathogenic_motif_gene_orientation") or []),
            "interruptions_known": list(x.get("interruption_reference_orientation") or []),
            "motif": pm[0] if pm else None,
            "region": f"{x['chrom']}:{int(x['start']) + 1}-{int(x['end'])}",
        })
    return entries


def _load_bed_catalog(path: Path) -> List[Dict[str, Any]]:
    """Legacy 8-column BED: chrom start end motif pathogenic_min inheritance disease gene."""
    _pathogenic_catalog_meta.update({"source": path.name, "source_version": None})
    entries = []
    with open(path) as f:
        for line in f:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 8:
                continue
            try:
                start, end = int(parts[1]), int(parts[2])
            except ValueError:
                continue
            motif = parts[3] or None
            entries.append({
                'id': f"{parts[7]}_{parts[0]}_{start}", 'chrom': parts[0], 'start': start, 'end': end,
                'motif': motif, 'pathogenic_motifs': [motif] if motif else [], 'benign_motifs': [],
                'reference_motifs': [motif] if motif else [],
                'pathogenic_min': _num(parts[4]),
                'inheritance': [p.strip() for p in (parts[5] or '').replace('/', ',').split(',') if p.strip()],
                'disease': parts[6] or None, 'gene': parts[7] or None,
                'region': f"{parts[0]}:{start + 1}-{end}",
            })
    return entries


def load_pathogenic_catalog() -> List[Dict[str, Any]]:
    """
    Load the pathogenic TR catalog as a list of dicts (BED coordinates:
    'start' 0-based, 'end' exclusive; 'region' is the 1-based string).
    Default: STRchive-derived JSON with benign/intermediate/pathogenic ranges.
    """
    global _pathogenic_catalog, _catalog_by_chrom
    if _pathogenic_catalog is not None:
        return _pathogenic_catalog
    path = _catalog_file()
    entries: List[Dict[str, Any]] = []
    if path is None:
        print("Warning: pathogenic TR catalog not found")
    else:
        try:
            entries = _load_json_catalog(path) if path.suffix == ".json" else _load_bed_catalog(path)
            _pathogenic_catalog_meta["path"] = str(path)
            print(f"Loaded pathogenic catalog: {len(entries)} loci from {path}")
        except Exception as e:
            print(f"Error loading pathogenic catalog {path}: {e}")
    _pathogenic_catalog = entries
    _catalog_by_chrom = {}
    for e in entries:
        _catalog_by_chrom.setdefault(_norm_chrom(e['chrom']), []).append(e)
    return entries


def _norm_chrom(c: str) -> str:
    return c if c.startswith("chr") else f"chr{c}"


def match_catalog(chrom: str, start1: int, end1: int,
                  catalog: Optional[List[Dict[str, Any]]] = None,
                  min_overlap: float = 0.5) -> Optional[Dict[str, Any]]:
    """
    Best catalog locus for a 1-based inclusive interval.

    A locus matches only if the overlap covers at least ``min_overlap`` of the
    shorter of the two intervals (the old rule, any overlap or +-10 bp, gave a
    neighbouring TR the disease label of the catalog locus next to it).
    """
    if catalog is None:
        load_pathogenic_catalog()
        candidates = _catalog_by_chrom.get(_norm_chrom(chrom), [])
    else:
        candidates = [e for e in catalog if _norm_chrom(e['chrom']) == _norm_chrom(chrom)]
    q0, q1 = start1 - 1, end1  # to half-open 0-based
    best, best_score = None, 0.0
    for e in candidates:
        ov = min(q1, e['end']) - max(q0, e['start'])
        if ov <= 0:
            continue
        shorter = max(1, min(q1 - q0, e['end'] - e['start']))
        score = ov / shorter
        if score >= min_overlap and score > best_score:
            best, best_score = e, score
    return best


def _range_warnings(entry, alleles, record):
    """The confidence interval of each allele in the units of the disease motif, and a warning if its ends are in two categories."""
    out = []
    several = len(alleles) > 1
    for i, a in enumerate(alleles):
        r = (record.get('copy_ranges') or [])[i:i + 1]
        cn = to_number(record.get(f'CN_H{i + 1}'))
        if not r or r[0] is None or a.get('units') is None or cn is None or a['units'] != cn:
            continue
        low, high = r[0]
        first, last = (classify_units(entry, n) for n in (low, high))
        text = None
        if low != high and first != last:
            text = (f"{f'allele {i + 1}' if several else 'the allele'} has {low} to {high} units (confidence interval), from "
                    f"{first.replace('_', ' ')} to {last.replace('_', ' ')}: confirm its size with another method")
        out.append((a, ([low, high], text)))
    return out


def interpret_record(record: Dict[str, Any], entry: Optional[Dict[str, Any]] = None,
                     population: str = "all", meth_baseline: Optional[Dict[str, Any]] = None) -> Optional[Dict[str, Any]]:
    """Interpretation of a parsed record (reads or assembly) at its catalog locus, or None."""
    if record is None:
        return None
    if entry is None:
        entry = match_catalog(record['chr'], record.get('tr_start', record['pos']), record.get('tr_end', record['stop']))
    if entry is None:
        return None
    if 'alt_allele' in record:  # assembly: one haplotype
        alleles = [None if record.get('missing') else (record.get('alt_allele') or record.get('ref_allele'))]
        depths = None
    else:
        alleles = [None if record.get('missing_h1') else record.get('alt_allele1') or None]
        if (record.get('ploidy') or 2) == 2:
            alleles.append(None if record.get('missing_h2') else record.get('alt_allele2') or None)
        depths = [record.get('supported_reads_h1'), record.get('supported_reads_h2')]
    result = interpret_genotype(entry, alleles, hemizygous=bool(record.get('hemizygous')),
                                sex=record.get('sample_sex'), depths=depths,
                                filters=record.get('filter'), tr_motifs=record.get('motifs'))
    if record.get('sequences') == 'motifs':
        result['warnings'].append(f"{record.get('caller') or 'The caller'} gives only the order of the motifs: interruptions "
                                  "and other motifs in the repeat may be missing")
    if record.get('sequences') == 'counts':
        result['warnings'].append(f"{record.get('caller') or 'The caller'} counts the copies of one motif: interruptions and "
                                  "other motifs in the repeat are not in the file")
        for a in result['alleles']:         # not seen, so not "none"
            a.update({k: None for k in ('purity', 'n_interruptions', 'longest_pure', 'pure_units') if k in a})
        for a, text in _range_warnings(entry, result["alleles"], record):
            a['units_range'] = text[0]
            if text[1]:
                result['warnings'].append(text[1])
    result['warnings'].extend(record.get('notes') or [])
    if record.get('sequences') == 'length':
        result['warnings'].append(f"{record.get('caller') or 'The caller'} gives only the length of the alleles: "
                                  "the repeat units cannot be counted")
    result['catalog'] = _catalog_response(entry)
    # Allele structure, read support and methylation for reports
    meth = record.get('methylation') or []
    for i, (a, seq) in enumerate(zip(result['alleles'], alleles)):
        if seq and a.get('units') is not None:
            a['structure'] = run_length(seq[1:], a.get('tract_motif') or a.get('disease_motif'))
        if depths and i < len(depths):
            a['depth'] = depths[i]
        if i < len(meth) and meth[i]:
            a['methylation'] = meth[i]
    # CpG methylation (TandemTwister -meth): baseline, allele-specific methylation, gene notes
    if record.get('methylation') is not None:
        result['methylation'] = methmod.interpret_methylation(
            entry, result['alleles'], meth[:len(result['alleles'])], meth_baseline, chrom=record.get('chr', ''),
            sex=record.get('sample_sex'), hemizygous=bool(record.get('hemizygous')))
    # Reference population background (gnomAD STR): percentile of each allele
    seqs = alleles[:1] if record.get('hemizygous') and len(alleles) == 2 else alleles
    bg = refbg.locus_background(entry.get('id'))
    if bg:
        for a, seq in zip(result['alleles'], seqs):
            a['background'] = (refbg.place_allele(seq, entry.get('id'), population, ref_seq=record.get('ref_allele'),
                                                   known=entry.get('interruptions_known')) if seq and a.get('units') is not None else None)
        info = refbg.source_info()
        result['background'] = {
            "source": refbg.SOURCE, "name": info.get("name"), "license": info.get("license"),
            "n_genomes": info.get("n_genomes"), "technology": info.get("technology"),
            "caveat": info.get("caveat"), "notes": bg.get("notes", []), "population": population,
            "main_motif": bg.get("main_motif"), "units_mode": bg.get("units_mode"),
            "disease_motif_typed": bg.get("disease_motif_typed"),
        }
    return result


def _is_pathogenic(record: Dict[str, Any], catalog) -> bool:
    """Index-level flag: the sample's genotype is in the pathogenic range (see interpret.py)."""
    return record.get('clinical_verdict') in ('pathogenic_range', 'pathogenic_range_single_allele')


def _catalog_response(entry: Dict[str, Any]) -> Dict[str, Any]:
    keys = ("id", "gene", "disease", "disease_id", "inheritance", "motif", "pathogenic_motifs", "benign_motifs",
            "reference_motifs", "pathogenic_motifs_gene_orientation", "interruptions_known", "gene_strand",
            "benign_min", "benign_max", "intermediate_min", "intermediate_max", "pathogenic_min", "pathogenic_max",
            "age_onset_min", "age_onset_max", "typ_age_onset_min", "typ_age_onset_max", "location_in_gene",
            "mechanism", "omim", "genereviews")
    out = {k: entry.get(k) for k in keys}
    inh = entry.get("inheritance")
    out.update({
        # kept for backwards compatibility: means "locus is in the catalog",
        # not "this sample is pathogenic"
        "pathogenic": True,
        "in_catalog": True,
        "chr": entry["chrom"],
        "start": entry["start"],          # BED (0-based)
        "end": entry["end"],
        "region": entry["region"],        # 1-based inclusive
        "inheritance": "/".join(inh) if isinstance(inh, list) else inh,
        "inheritance_modes": inh if isinstance(inh, list) else ([inh] if inh else []),
        "pathogenic_threshold": entry.get("pathogenic_min"),
        "sub_bands": [{"label": l, "min": lo, "max": hi} for l, lo, hi in SUB_BANDS.get(entry.get("gene") or "", [])],
        "catalog_source": _pathogenic_catalog_meta.get("source"),
        "catalog_version": _pathogenic_catalog_meta.get("source_version"),
    })
    return out


@app.get("/api/pathogenic/check")
def check_pathogenicity(chr: str, start: int, end: int):
    """Catalog locus for a 1-based inclusive interval (send the repeat interval tr_start/tr_end)."""
    try:
        entry = match_catalog(chr, start, end)
        if entry is None:
            return {"pathogenic": False, "in_catalog": False}
        return _catalog_response(entry)
    except Exception as e:
        print(f"Error checking pathogenicity: {e}")
        return {"pathogenic": False, "in_catalog": False}


@app.get("/api/pathogenic/search")
def search_by_gene(gene: str):
    """Search the pathogenic catalog by gene or disease name, best match first; an empty name lists the whole catalog."""
    catalog = load_pathogenic_catalog()
    if not catalog:
        return {"success": False, "regions": [], "message": "Pathogenic catalog not available"}
    regions = [_catalog_response(e) for _, e in _search_catalog(gene)]
    return {"success": True, "regions": regions, "count": len(regions)}


# Single-port mode: static files of the built app; registered last so that
# no /api route is shadowed. Unknown paths get index.html (client routing).
if _frontend_dir() is not None:
    from fastapi.responses import FileResponse

    @app.get("/{path:path}", include_in_schema=False)
    def serve_frontend(path: str):
        d = _frontend_dir()
        if d is None or path.startswith("api/"):
            raise HTTPException(status_code=404, detail="Not found")
        f = (d / path).resolve()
        try:
            f.relative_to(d)
        except ValueError:
            raise HTTPException(status_code=404, detail="Not found")
        if f.is_file():
            return FileResponse(str(f))
        return _index_html(d)


if __name__ == "__main__":
    uvicorn.run(app, host="0.0.0.0", port=8502)
