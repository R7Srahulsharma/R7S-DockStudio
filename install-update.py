#!/usr/bin/env python3
"""Install this release over an existing local DockStudio source tree. No network/venv changes."""
from pathlib import Path
from datetime import datetime
import json, shutil, socket, sys

def main():
    if len(sys.argv)!=2: raise SystemExit("Usage: python3 install-update.py ~/R7S-DockStudio")
    source=Path(__file__).resolve().parent
    target=Path(sys.argv[1]).expanduser().resolve()
    if target==source: raise SystemExit("This is the release folder; specify your existing installation.")
    if not (target/"dockstudio"/"server.py").is_file() or not (target/"start.sh").is_file():
        raise SystemExit("Existing DockStudio app not found at: "+str(target))
    try:
        with socket.create_connection(("127.0.0.1",8765),timeout=.5):
            raise SystemExit("Port 8765 is active. Finish docking, stop the DockStudio server, then retry.")
    except OSError:
        pass
    files=[]
    for folder in ("dockstudio","static","tests","docs"):
        for f in sorted((source/folder).rglob("*")):
            if f.is_file() and "__pycache__" not in f.parts and f.suffix not in (".pyc",".pyo") and "screenshots" not in f.parts:
                files.append(f.relative_to(source))
    files.extend(Path(x) for x in ("README.md","requirements.txt","CITATION.cff","RELEASE-NOTES.md","LICENSING.md","install-wsl.sh","install-update.py"))
    if not (target/"LICENSE").exists(): files.append(Path("LICENSE"))
    if not (target/"start-local.sh").exists(): files.append(Path("start-local.sh"))
    for rel in files:
        sf=source/rel; dst=target/rel
        if not sf.is_file() or not dst.resolve().is_relative_to(target): raise SystemExit("Invalid update path: "+str(rel))
        if rel.suffix==".py": compile(sf.read_text(),str(rel),"exec")
    backup=target/"backups"/("upgrade-0.3.2-"+datetime.now().strftime("%Y%m%d-%H%M%S-%f"))
    backup.mkdir(parents=True)
    previous=[]; created=[]
    for rel in files:
        dst=target/rel
        if dst.exists():
            b=backup/rel;b.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(dst,b);previous.append(rel)
        else: created.append(rel)
    (backup/"manifest.json").write_text(json.dumps({"version":"0.3.2-alpha","backed_up":[str(x) for x in previous],"new_files":[str(x) for x in created]},indent=2))
    changed=[]
    try:
        for rel in files:
            dst=target/rel;dst.parent.mkdir(parents=True,exist_ok=True)
            shutil.copy2(source/rel,dst);changed.append(rel)
    except BaseException:
        for rel in changed:
            if rel in previous: shutil.copy2(backup/rel,target/rel)
            else: (target/rel).unlink(missing_ok=True)
        raise
    print("R7S DockStudio v0.3.2-alpha installed.")
    print("Backup:",backup)
    print("Existing .venv, tools, launchers and project data were not replaced.")
    print("Check dependencies with .venv/bin/python -m pip check; then run ./start-local.sh.")

if __name__=="__main__":main()
