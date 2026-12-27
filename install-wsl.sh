#!/usr/bin/env bash
# Fresh isolated install for Ubuntu 24.04/WSL2 (Python 3.12).
set -euo pipefail
cd "$(dirname "$(realpath "$0")")"
AD4=false
case "${1:-}" in
  "") ;;
  --with-ad4) AD4=true ;;
  *) echo "Usage: bash install-wsl.sh [--with-ad4]"; exit 2 ;;
esac
if ! command -v python3 >/dev/null; then echo "Install python3 and python3-venv first."; exit 1; fi
if ! python3 -c 'import sys; assert sys.version_info[:2] == (3,12)' 2>/dev/null; then
  echo "This alpha installer targets Ubuntu 24.04 and Python 3.12. Use that WSL/Linux environment rather than changing an existing MD environment."
  exit 1
fi
if [[ ! -x .venv/bin/python ]]; then python3 -m venv .venv; fi
.venv/bin/python -m pip install --upgrade pip
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -m pip check
if "$AD4"; then
  if command -v autodock4 >/dev/null && command -v autogrid4 >/dev/null; then
    echo "AutoDock4 and AutoGrid4 are already available on PATH."
  elif [[ -x tools/ad4/usr/bin/autodock4 && -x tools/ad4/usr/bin/autogrid4 ]]; then
    echo "Portable AutoDock4 and AutoGrid4 already exist."
  else
    if ! command -v apt >/dev/null || ! command -v dpkg-deb >/dev/null; then
      echo "Portable AD4 setup requires Ubuntu apt and dpkg-deb. Install from the official AutoDock release manually."; exit 1
    fi
    mkdir -p tools/ad4
    tmp=$(mktemp -d)
    trap 'rm -rf "$tmp"' EXIT
    (
      cd "$tmp"
      apt download autodock autogrid
      for f in autodock_*.deb autogrid_*.deb; do dpkg-deb -x "$f" "$OLDPWD/tools/ad4"; done
    )
    test -x tools/ad4/usr/bin/autodock4
    test -x tools/ad4/usr/bin/autogrid4
    # Portable extract does not change installed system packages.
    if command -v ldd >/dev/null; then
      for f in tools/ad4/usr/bin/autodock4 tools/ad4/usr/bin/autogrid4; do
        if ldd "$f" 2>/dev/null | grep -q 'not found'; then ldd "$f"; echo "Missing system libraries; ask your administrator or see docs/INSTALLATION.md."; exit 1; fi
      done
    fi
  fi
fi
echo "Setup complete. Run: bash ./start-local.sh"
echo "Open http://127.0.0.1:8765 in your browser."
echo "For optional P2Rank, see docs/INSTALLATION.md."
