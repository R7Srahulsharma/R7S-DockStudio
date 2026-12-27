"""Opt-in native engine smoke test. Set DOCKSTUDIO_SMOKE_PROTEIN to a reviewed single-model PDB."""
import os, json, subprocess, sys, shutil
from pathlib import Path
import pytest
from dockstudio.server import Settings
from dockstudio.science import write_json

@pytest.mark.skipif(not os.getenv("DOCKSTUDIO_SMOKE_PROTEIN"),reason="Native smoke test requires user-supplied protein PDB")
def test_native_two_engines(tmp_path):
    source=Path(os.environ["DOCKSTUDIO_SMOKE_PROTEIN"])
    (tmp_path/"inputs").mkdir()
    shutil.copyfile(source,tmp_path/"inputs"/"protein.pdb")
    (tmp_path/"inputs"/"ligand.smi").write_text("NC(=O)c1ccccc1")
    engine="both" if shutil.which("autodock4") and shutil.which("autogrid4") else "vina"
    config=Settings(name="Smoke test; not a binding benchmark",engine=engine,strategy="auto",pockets=2,poses=3,exhaustiveness=1,ad4_runs=3,ad4_evals=10000,refine=False,cpu=1)
    write_json(tmp_path/"settings.json",config.model_dump())
    subprocess.run([sys.executable,"-m","dockstudio.worker",str(tmp_path)],check=True,timeout=300)
    state=json.loads((tmp_path/"status.json").read_text());assert state["status"]=="complete"
    result=json.loads((tmp_path/"results"/"summary.json").read_text())
    assert "vina" in result["engines"]
    assert list(tmp_path.glob("vina/*/vina_out.pdbqt"))
    if engine=="both":
        assert "ad4" in result["engines"]
        for pattern in ["*.dlg","*.gpf","*.glg","*.dpf","*.map","*.fld","*.xyz","cluster_histogram.csv"]:
            assert list(tmp_path.glob("ad4/*/"+pattern)),pattern
