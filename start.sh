#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
if [[ ! -f .venv/bin/activate ]]; then
  echo "Run ./install-wsl.sh first."
  exit 1
fi
source .venv/bin/activate
echo 'Open http://127.0.0.1:8765 in your browser. Ctrl+C stops the web server.'
python -m dockstudio.server
