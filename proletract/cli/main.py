#!/usr/bin/env python3
"""
ProleTRact CLI - Command-line interface for starting the application
"""
import sys
import os
import subprocess
import signal
import time
import webbrowser
from pathlib import Path
from typing import Optional

# Get the package directory
# When installed, __file__ points to site-packages/proletract/cli/main.py
# When in development, it points to the source directory
_package_root = Path(__file__).parent.parent
if (_package_root / "backend").exists():
    # Development mode - backend is at proletract/backend
    BACKEND_DIR = _package_root / "backend"
    FRONTEND_DIR = _package_root / "frontend"
    PACKAGE_DIR = _package_root.parent
else:
    # Installed mode - find the package data
    import proletract
    _package_path = Path(proletract.__file__).parent
    BACKEND_DIR = _package_path / "backend"
    FRONTEND_DIR = _package_path / "frontend"
    PACKAGE_DIR = _package_path.parent


def _version() -> str:
    try:
        from proletract import __version__
        return __version__
    except Exception:
        return "unknown"


def find_node():
    """Find Node.js executable"""
    try:
        result = subprocess.run(["which", "node"], capture_output=True, text=True)
        if result.returncode == 0:
            return result.stdout.strip()
    except:
        pass
    
    # Try common locations
    for path in ["/usr/bin/node", "/usr/local/bin/node", "node"]:
        if os.path.exists(path) or path == "node":
            try:
                subprocess.run([path, "--version"], capture_output=True, check=True)
                return path
            except:
                continue
    return None


def is_port_in_use(port: int, host: str = "127.0.0.1") -> bool:
    """Check if a port is already in use"""
    import socket
    try:
        with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as s:
            s.settimeout(1)
            result = s.connect_ex((host, port))
            return result == 0
    except:
        return False


def get_port_process(port: int) -> Optional[str]:
    """Get the process using a port (if any)"""
    try:
        # Try lsof first (Linux/macOS)
        result = subprocess.run(
            ["lsof", "-ti", f":{port}"],
            capture_output=True,
            text=True
        )
        if result.returncode == 0:
            pid = result.stdout.strip()
            if pid:
                # Get process name
                try:
                    ps_result = subprocess.run(
                        ["ps", "-p", pid, "-o", "comm="],
                        capture_output=True,
                        text=True
                    )
                    if ps_result.returncode == 0:
                        return f"{ps_result.stdout.strip()} (PID: {pid})"
                    return f"PID: {pid}"
                except:
                    return f"PID: {pid}"
    except FileNotFoundError:
        pass
    
    try:
        # Try netstat (alternative)
        result = subprocess.run(
            ["netstat", "-tuln"],
            capture_output=True,
            text=True
        )
        if f":{port}" in result.stdout:
            return "Unknown process"
    except:
        pass
    
    return None


def check_dependencies():
    """Check if all dependencies are installed"""
    issues = []
    
    # Check Python dependencies
    try:
        import fastapi
        import uvicorn
        import pysam
    except ImportError as e:
        issues.append(f"Missing Python dependency: {e.name}")
    
    # Check Node.js
    node_path = find_node()
    if not node_path:
        issues.append("Node.js not found. Please install Node.js 16+")
    
    # Check npm
    try:
        subprocess.run(["npm", "--version"], capture_output=True, check=True)
    except:
        issues.append("npm not found. Please install npm")
    
    # Check if frontend dependencies are installed
    if FRONTEND_DIR.exists():
        node_modules = FRONTEND_DIR / "node_modules"
        if not node_modules.exists():
            issues.append("Frontend dependencies not installed. Run 'npm install' in frontend directory")
    
    return issues


def install_frontend_deps():
    """Install frontend dependencies"""
    if not FRONTEND_DIR.exists():
        print("❌ Frontend directory not found!")
        return False
    
    print("📦 Installing frontend dependencies...")
    try:
        result = subprocess.run(
            ["npm", "install", "--legacy-peer-deps"],
            cwd=FRONTEND_DIR,
            check=True
        )
        print("✅ Frontend dependencies installed successfully")
        return True
    except subprocess.CalledProcessError as e:
        print(f"❌ Failed to install frontend dependencies: {e}")
        return False
    except FileNotFoundError:
        print("❌ npm not found. Please install Node.js and npm")
        return False


def start_backend(port: int = 8502, host: str = "127.0.0.1", reload: bool = True, kill_existing: bool = False, workers: Optional[int] = None):
    """Start the FastAPI backend server"""
    if not BACKEND_DIR.exists():
        print("❌ Backend directory not found!")
        return None
    
    # Check if port is in use
    if is_port_in_use(port, host):
        process_info = get_port_process(port)
        if kill_existing:
            print(f"⚠️  Port {port} is in use by {process_info or 'unknown process'}")
            print(f"   Attempting to free port {port}...")
            try:
                subprocess.run(["lsof", "-ti", f":{port}", "|", "xargs", "kill", "-9"], 
                             shell=True, check=False)
                time.sleep(1)
            except:
                pass
        else:
            print(f"❌ Port {port} is already in use!")
            if process_info:
                print(f"   Process: {process_info}")
            print(f"   Use --backend-port to specify a different port")
            print(f"   Or kill the process: lsof -ti:{port} | xargs kill -9")
            return None
    
    # Import here to avoid issues if not installed
    try:
        import uvicorn
        from proletract.backend import main
    except ImportError as e:
        print(f"❌ Failed to import backend: {e}")
        print("   Make sure all Python dependencies are installed:")
        print("   pip install -r requirements.txt")
        return None
    
    print(f"🚀 Starting backend server on http://{host}:{port}")
    
    # Set environment variable for workers (default is 4)
    env = os.environ.copy()
    env["PROLETRACT_WORKERS"] = str(workers)
    import multiprocessing
    max_cpus = multiprocessing.cpu_count()
    if workers > max_cpus:
        print(f"Warning: {workers} workers specified, but only {max_cpus} CPUs available. Using {max_cpus} workers.")
        env["PROLETRACT_WORKERS"] = str(max_cpus)
    elif workers <= 0:
        print(f"Warning: Invalid workers value {workers}, using 4 workers (default)")
        env["PROLETRACT_WORKERS"] = "4"
    else:
        print(f"Using {workers} CPU worker(s) for parallel processing")
    
    # Start uvicorn in a subprocess
    cmd = [
        sys.executable, "-m", "uvicorn",
        "proletract.backend.main:app",
        "--host", host,
        "--port", str(port),
    ]
    
    if reload:
        cmd.append("--reload")
    
    process = subprocess.Popen(
        cmd,
        cwd=PACKAGE_DIR,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        env=env
    )
    
    # Wait a moment to check if it started successfully
    time.sleep(2)
    if process.poll() is not None:
        stdout, stderr = process.communicate()
        error_msg = stderr.decode() if stderr else stdout.decode() if stdout else "Unknown error"
        print(f"❌ Backend failed to start:")
        # Show relevant error message
        if "Address already in use" in error_msg or "Errno 98" in error_msg:
            print(f"   Port {port} is already in use")
            process_info = get_port_process(port)
            if process_info:
                print(f"   Process using port: {process_info}")
            print(f"   Use --backend-port to specify a different port")
        else:
            print(error_msg[:500])  # Print first 500 chars
        return None
    
    return process


def start_frontend(port: int = 3000, install_deps: bool = False, use_build: bool = True, kill_existing: bool = False):
    """Start the React frontend development server or serve built app"""
    if not FRONTEND_DIR.exists():
        print("❌ Frontend directory not found!")
        return None
    
    original_port = port
    
    # Check if port is in use
    if is_port_in_use(port):
        process_info = get_port_process(port)
        if kill_existing:
            print(f"⚠️  Port {port} is in use by {process_info or 'unknown process'}")
            print(f"   Attempting to free port {port}...")
            try:
                subprocess.run(["lsof", "-ti", f":{port}", "|", "xargs", "kill", "-9"], 
                             shell=True, check=False)
                time.sleep(1)
                # Check again after killing
                if is_port_in_use(port):
                    print(f"   Port {port} still in use, trying alternative...")
                    kill_existing = False  # Fall through to find alternative
                else:
                    print(f"   Port {port} is now free")
            except:
                pass
        
        if is_port_in_use(port) and not kill_existing:
            print(f"⚠️  Port {port} is already in use!")
            if process_info:
                print(f"   Process: {process_info}")
            print(f"   Use --port to specify a different port")
            print(f"   Or kill the process: lsof -ti:{port} | xargs kill -9")
            # Try to find an available port
            for test_port in range(port + 1, port + 10):
                if not is_port_in_use(test_port):
                    print(f"   Trying alternative port {test_port}...")
                    port = test_port
                    break
            else:
                print("   No available ports found. Please free port 3000 or specify --port")
                return None
    
    # Check if built version exists
    build_dir = FRONTEND_DIR / "build"
    if use_build and build_dir.exists() and (build_dir / "index.html").exists():
        # Serve the built React app using a simple HTTP server
        print(f"🚀 Serving built frontend on http://localhost:{port}")
        try:
            import http.server
            import socketserver
            
            class Handler(http.server.SimpleHTTPRequestHandler):
                def __init__(self, *args, **kwargs):
                    super().__init__(*args, directory=str(build_dir), **kwargs)
            
            httpd = socketserver.TCPServer(("", port), Handler)
            # Run in a thread
            import threading
            thread = threading.Thread(target=httpd.serve_forever, daemon=True)
            thread.start()
            print(f"✅ Frontend served from build directory")
            return httpd  # Return the server object
        except OSError as e:
            if "Address already in use" in str(e) or "Errno 98" in str(e):
                print(f"⚠️  Port {port} is still in use, falling back to development server...")
            else:
                print(f"⚠️  Failed to serve built app: {e}")
                print("   Falling back to development server...")
            use_build = False
        except Exception as e:
            print(f"⚠️  Failed to serve built app: {e}")
            print("   Falling back to development server...")
            use_build = False
    
    # Fall back to development server
    node_path = find_node()
    if not node_path:
        print("❌ Node.js not found!")
        return None
    
    # Check if dependencies are installed
    node_modules = FRONTEND_DIR / "node_modules"
    if not node_modules.exists():
        if install_deps:
            if not install_frontend_deps():
                return None
        else:
            print("❌ Frontend dependencies not installed!")
            print("   Run with --install-deps flag to install automatically")
            return None
    
    print(f"🚀 Starting frontend development server on http://localhost:{port}")
    
    # Set environment variables for React
    env = os.environ.copy()
    env["HOST"] = "localhost"
    env["PORT"] = str(port)
    env["DANGEROUSLY_DISABLE_HOST_CHECK"] = "true"
    
    process = subprocess.Popen(
        ["npm", "start"],
        cwd=FRONTEND_DIR,
        env=env,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE
    )
    
    return process


def ensure_frontend_build(install_deps: bool = False) -> Optional[Path]:
    """The built frontend (frontend/build); runs `npm run build` once if it is missing."""
    build = FRONTEND_DIR / "build"
    if (build / "index.html").is_file():
        return build
    print("📦 No frontend build found; building it once (npm run build)...")
    if not (FRONTEND_DIR / "node_modules").exists():
        if not install_deps:
            print("❌ Frontend dependencies missing: run with --install-deps (needs Node.js/npm)")
            return None
        if not install_frontend_deps():
            return None
    env = os.environ.copy()
    env.setdefault("CI", "false")  # eslint warnings must not fail the build
    try:
        subprocess.run(["npm", "run", "build"], cwd=str(FRONTEND_DIR), env=env, check=True)
    except (subprocess.CalledProcessError, FileNotFoundError) as e:
        print(f"❌ Frontend build failed: {e}")
        return None
    return build if (build / "index.html").is_file() else None


def index_cohort(folder: str, matrix: Optional[str], workers: int) -> int:
    """Build the persistent cohort index for a folder (and optionally export the matrix)."""
    import time
    os.environ.setdefault("PROLETRACT_COHORT_WORKERS", str(workers))
    from proletract.backend import main as backend
    from proletract.backend import cohort_index
    if workers:
        backend.COHORT_WORKERS = workers
    t = time.time()
    manifest, files, mode, per_locus = backend._cohort_catalog_records(str(Path(folder).resolve()), None)
    n_rec = sum(len(v) for v in per_locus.values())
    print(f"Indexed {len(files)} VCFs ({mode}), {len(per_locus)} catalog loci, {n_rec} records "
          f"in {time.time() - t:.1f}s; manifest: {manifest['path'] or 'none'}")
    print(f"Index: {cohort_index.stats()}")
    if matrix:
        catalog = {e['id']: e for e in backend.load_pathogenic_catalog()}
        rows = cohort_index.matrix_rows(per_locus, catalog)
        cohort_index.export_matrix(rows, matrix)
        print(f"Wrote {len(rows)} rows to {matrix}")
    return 0


def main():
    """Main CLI entry point"""
    import argparse
    
    parser = argparse.ArgumentParser(
        description="ProleTRact - Tandem Repeat Visualization Tool",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  proletract                    # Start ProleTRact (uses the bundled web app when Node.js is not set up)
  proletract --backend-only     # Start only the backend server
  proletract --frontend-only    # Start only the frontend server
  proletract --port 8080        # Use custom port for frontend
  proletract --backend-port 9000 # Use custom port for backend
  proletract --workers 4        # Use 4 CPU workers for parallel processing
  proletract --install-deps     # Install frontend dependencies automatically
  proletract --no-browser        # Don't open browser automatically
  proletract --single-port      # One process on one port (backend serves the built app)
  proletract --index-cohort DIR  # Pre-build the cohort index (interpreted catalog loci of every VCF)
  proletract --index-cohort DIR --export-matrix m.tsv   # ...and write the locus x haplotype matrix
        """
    )
    
    parser.add_argument("--version", action="version", version=f"ProleTRact {_version()}")
    parser.add_argument(
        "--backend-only",
        action="store_true",
        help="Start only the backend server"
    )
    parser.add_argument(
        "--frontend-only",
        action="store_true",
        help="Start only the frontend server"
    )
    parser.add_argument(
        "--port",
        type=int,
        default=3000,
        help="Frontend server port (default: 3000)"
    )
    parser.add_argument(
        "--backend-port",
        type=int,
        default=8502,
        help="Backend server port (default: 8502)"
    )
    parser.add_argument(
        "--host",
        type=str,
        default="127.0.0.1",
        help="Backend server host (default: 127.0.0.1)"
    )
    parser.add_argument(
        "--install-deps",
        action="store_true",
        help="Install frontend dependencies if missing"
    )
    parser.add_argument(
        "--no-browser",
        action="store_true",
        help="Don't open browser automatically"
    )
    parser.add_argument(
        "--no-reload",
        action="store_true",
        help="Disable auto-reload for backend (production mode)"
    )
    parser.add_argument(
        "--check-deps",
        action="store_true",
        help="Check dependencies and exit"
    )
    parser.add_argument(
        "--kill-existing",
        action="store_true",
        help="Kill processes using the required ports if they're in use"
    )
    parser.add_argument(
        "--workers",
        type=int,
        default=4,
        help="Number of CPU workers for parallel processing (default: 4)"
    )
    
    parser.add_argument(
        "--single-port",
        action="store_true",
        help="Serve the built frontend from the backend: one process, one port (--backend-port); "
             "builds the frontend first if needed (requires Node.js only then)"
    )
    parser.add_argument(
        "--index-cohort",
        metavar="FOLDER",
        help="Interpret the catalog loci of every VCF in FOLDER, store them in the cohort index and exit"
    )
    parser.add_argument(
        "--export-matrix",
        metavar="PATH",
        help="With --index-cohort: write the locus x haplotype matrix (.tsv, or .parquet with pyarrow)"
    )

    args = parser.parse_args()

    if args.index_cohort:
        sys.exit(index_cohort(args.index_cohort, args.export_matrix, args.workers))
    
    # Check dependencies
    if args.check_deps:
        print("🔍 Checking dependencies...")
        issues = check_dependencies()
        if issues:
            print("\n❌ Issues found:")
            for issue in issues:
                print(f"   - {issue}")
            sys.exit(1)
        else:
            print("✅ All dependencies are installed")
            sys.exit(0)
    
    # pip installs ship the built web app: without a frontend development setup (node_modules),
    # serve it from the backend on one port instead of asking for Node.js.
    if (not args.single_port and not args.backend_only and not args.frontend_only and not args.install_deps
            and not (FRONTEND_DIR / "node_modules").exists() and (FRONTEND_DIR / "build" / "index.html").is_file()):
        print("ℹ️  Using the bundled web app (single port). For frontend development run: proletract --install-deps")
        args.single_port = True
        args.no_reload = True

    if args.single_port:
        build = ensure_frontend_build(args.install_deps)
        if build is None:
            sys.exit(1)
        os.environ["PROLETRACT_SERVE_FRONTEND"] = str(build)
        args.backend_only = True

    # Check dependencies before starting
    issues = [] if args.single_port else check_dependencies()
    if issues and not args.install_deps:
        print("⚠️  Some dependencies are missing:")
        for issue in issues:
            print(f"   - {issue}")
        print("\n💡 Tip: Use --install-deps to install frontend dependencies automatically")
        print("   Or run: proletract --check-deps for details")
        if "Frontend dependencies" not in str(issues):
            # Only exit if critical dependencies are missing
            pass
    
    processes = []
    
    def cleanup(signum=None, frame=None):
        """Cleanup function to stop all processes"""
        print("\n\n🛑 Shutting down servers...")
        for process in processes:
            if process:
                # Check if it's a subprocess
                if hasattr(process, 'poll'):
                    if process.poll() is None:
                        process.terminate()
                        try:
                            process.wait(timeout=5)
                        except subprocess.TimeoutExpired:
                            process.kill()
                # Check if it's an HTTP server
                elif hasattr(process, 'shutdown'):
                    try:
                        process.shutdown()
                    except:
                        pass
        sys.exit(0)
    
    # Register signal handlers
    signal.signal(signal.SIGINT, cleanup)
    signal.signal(signal.SIGTERM, cleanup)
    
    try:
        # Start backend
        if not args.frontend_only:
            backend_process = start_backend(
                port=args.backend_port,
                host=args.host,
                reload=not args.no_reload,
                kill_existing=args.kill_existing,
                workers=args.workers
            )
            if backend_process:
                processes.append(backend_process)
                print(f"✅ Backend running at http://{args.host}:{args.backend_port}")
                print(f"   API docs: http://{args.host}:{args.backend_port}/docs")
            else:
                if not args.backend_only:
                    print("⚠️  Backend failed to start, continuing with frontend only...")
        
        # Start frontend
        if not args.backend_only:
            time.sleep(2)  # Give backend time to start
            frontend_process = start_frontend(
                port=args.port,
                install_deps=args.install_deps,
                kill_existing=args.kill_existing
            )
            if frontend_process:
                processes.append(frontend_process)
                print(f"✅ Frontend running at http://localhost:{args.port}")
            else:
                print("⚠️  Frontend failed to start")
        
        if args.single_port and processes:
            url = f"http://{'localhost' if args.host in ('127.0.0.1', '0.0.0.0') else args.host}:{args.backend_port}"
            print(f"✅ ProleTRact (single port) at {url}")
            if not args.no_browser:
                time.sleep(3)
                webbrowser.open(url)

        # Open browser
        if not args.no_browser and not args.backend_only:
            time.sleep(3)  # Wait for servers to be ready
            url = f"http://localhost:{args.port}"
            print(f"\n🌐 Opening browser at {url}")
            webbrowser.open(url)
        
        print("\n" + "="*50)
        print("ProleTRact is running!")
        if not args.backend_only:
            print(f"   Frontend: http://localhost:{args.port}")
        if not args.frontend_only:
            print(f"   Backend:  http://{args.host}:{args.backend_port}")
            print(f"   API Docs: http://{args.host}:{args.backend_port}/docs")
        print("="*50)
        print("\nPress Ctrl+C to stop\n")
        
        # Wait for processes
        for process in processes:
            if process:
                process.wait()
    
    except KeyboardInterrupt:
        cleanup()
    except Exception as e:
        print(f"\n❌ Error: {e}")
        cleanup()
        sys.exit(1)


if __name__ == "__main__":
    main()

