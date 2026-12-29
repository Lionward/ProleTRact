#!/usr/bin/env bash
# Start the ProleTRact backend (FastAPI, auto-reload) and frontend (React dev server, hot reload).
# Ctrl+C stops both.
#
#   ./run.sh                      backend on 8502, frontend on 3000
#   BACKEND_PORT=9000 FRONTEND_PORT=4000 ./run.sh
#   ./run.sh --no-reload          backend without auto-reload
#   ./run.sh --open               also open the browser
#   PYTHON=/path/to/python ./run.sh   use a specific Python (default: python3 on PATH)
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
FRONTEND="$ROOT/proletract/frontend"
BACKEND_PORT="${BACKEND_PORT:-8502}"
FRONTEND_PORT="${FRONTEND_PORT:-3000}"
HOST="${HOST:-127.0.0.1}"
PYTHON="${PYTHON:-python3}"
RELOAD="--reload"
OPEN_BROWSER=0

for arg in "$@"; do
  case "$arg" in
    --no-reload) RELOAD="" ;;
    --open) OPEN_BROWSER=1 ;;
    -h|--help) sed -n '2,9p' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
    *) echo "Unknown option: $arg (see ./run.sh --help)" >&2; exit 2 ;;
  esac
done

die() { echo "❌ $*" >&2; exit 1; }

port_in_use() {
  if command -v ss >/dev/null 2>&1; then ss -ltn "sport = :$1" | grep -q LISTEN
  elif command -v lsof >/dev/null 2>&1; then lsof -iTCP:"$1" -sTCP:LISTEN >/dev/null 2>&1
  else (exec 3<>"/dev/tcp/127.0.0.1/$1") 2>/dev/null
  fi
}

# ---- checks
command -v "$PYTHON" >/dev/null 2>&1 || die "$PYTHON not found (set PYTHON=/path/to/python)"
"$PYTHON" -c "import fastapi, uvicorn, pysam" 2>/dev/null \
  || die "Python dependencies missing for $PYTHON. Run: $PYTHON -m pip install -r $ROOT/requirements.txt"
command -v npm >/dev/null 2>&1 || die "npm not found. Install Node.js 16+ (https://nodejs.org)"
port_in_use "$BACKEND_PORT" && die "Port $BACKEND_PORT is in use (another backend?). Stop it or set BACKEND_PORT=…"
port_in_use "$FRONTEND_PORT" && die "Port $FRONTEND_PORT is in use. Stop it or set FRONTEND_PORT=…"

if [ ! -d "$FRONTEND/node_modules" ]; then
  echo "📦 Installing frontend dependencies (first run only)…"
  (cd "$FRONTEND" && npm install --legacy-peer-deps)
fi

# ---- start both, stop both on exit
PIDS=()
stop_tree() {   # a process and all its descendants (uvicorn worker, npx → react-scripts → webpack)
  local child
  for child in $(pgrep -P "$1" 2>/dev/null); do stop_tree "$child"; done
  kill -TERM "$1" 2>/dev/null || true
}
cleanup() {
  trap - INT TERM EXIT
  echo
  echo "🛑 Stopping ProleTRact…"
  for pid in "${PIDS[@]}"; do
    stop_tree "$pid"
  done
  wait 2>/dev/null || true
}
trap cleanup EXIT
trap 'exit 130' INT
trap 'exit 143' TERM

echo "🚀 Backend  → http://$HOST:$BACKEND_PORT  (API docs: /docs)"
(cd "$ROOT" && exec "$PYTHON" -m uvicorn proletract.backend.main:app \
   --host "$HOST" --port "$BACKEND_PORT" $RELOAD --reload-dir "$ROOT/proletract/backend") &
PIDS+=($!)

echo "🎨 Frontend → http://localhost:$FRONTEND_PORT"
(cd "$FRONTEND" && \
   BROWSER=$([ "$OPEN_BROWSER" = 1 ] && echo default || echo none) \
   PORT="$FRONTEND_PORT" HOST=localhost DANGEROUSLY_DISABLE_HOST_CHECK=true \
   REACT_APP_API_URL="http://localhost:$BACKEND_PORT" \
   exec npx react-scripts start) &
PIDS+=($!)

echo "Press Ctrl+C to stop both."
# exit (and stop the other one) as soon as either server stops
# (polling: `wait -n` needs bash 4.3, macOS ships 3.2)
while kill -0 "${PIDS[0]}" 2>/dev/null && kill -0 "${PIDS[1]}" 2>/dev/null; do
  sleep 1
done
echo "⚠️  One of the servers exited."
