from pathlib import Path
import zipfile, io, json, math
import pytest
from dockstudio.science import grid_npts, extract_vina, extract_ad4, atoms, coords, nearby_residues
from dockstudio.engines import ad4_params
from dockstudio.server import Settings
def atom(x=1,y=2,z=3,t="C"):
    return f"ATOM      1  C1  LIG A   1    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00     0.000 {t}\n"
def test_grid():
    assert grid_npts([22,24,20])==[60,64,54]
    with pytest.raises(ValueError): grid_npts([50,20,20])
def test_gpf_dpf(tmp_path):
    (tmp_path/"receptor.pdbqt").write_text(atom(t="OA"))
    (tmp_path/"ligand.pdbqt").write_text(atom(t="C")+atom(t="HD"))
    box=ad4_params(tmp_path,{"center":[1,2,3],"size":[20,20,20]},42,10,2500000)
    assert box["size"]==[20.25]*3
    g=(tmp_path/"receptor.gpf").read_text();d=(tmp_path/"ligand.dpf").read_text()
    assert "map receptor.C.map" in g and "map receptor.HD.map" in g and "map receptor.OA.map" not in g
    assert "elecmap receptor.e.map" in g and "dsolvmap receptor.d.map" in g and "ga_run 10" in d
    assert "desolvmap receptor.d.map" in d
def test_vina_parser(tmp_path):
    f=tmp_path/"out.pdbqt";f.write_text("MODEL 1\nREMARK VINA RESULT: -8.12 0.0 0.0\n"+atom()+"ENDMDL\nMODEL 2\nREMARK VINA RESULT: -7.23 1.2 2.0\n"+atom()+"ENDMDL\n")
    p=extract_vina(f);assert [r["score"] for r in p]==[-8.12,-7.23];assert p[1]["rmsd_ub"]==2
def test_dlg_parser(tmp_path):
    f=tmp_path/"out.dlg";f.write_text("DOCKED: MODEL 1\nDOCKED: USER    Estimated Free Energy of Binding = -7.1 kcal/mol\nDOCKED: USER    Estimated Inhibition Constant, Ki = 6.20 uM\nDOCKED: "+atom()+"DOCKED: ENDMDL\n")
    p=extract_ad4(f)[0];assert p["score"]==-7.1;assert p["ki_reported"]=="6.20 uM"
def test_no_scores(tmp_path):
    p=tmp_path/"bad.pdbqt";p.write_text(atom())
    with pytest.raises(ValueError): extract_vina(p)
def test_coordinates(tmp_path):
    p=tmp_path/"rec.pdbqt";p.write_text(atom(1,2,3));assert atoms(p)[0]["xyz"]==[1,2,3]
    assert nearby_residues(p,[[1,2,4]])[0]["distance_A"]==1
def test_settings():
    with pytest.raises(ValueError): Settings(name="test",engine="unknown")
    with pytest.raises(ValueError): Settings(name="test",size=[0,3,4])
def test_http_security_and_archive(tmp_path,monkeypatch):
    from dockstudio import server
    from fastapi.testclient import TestClient
    monkeypatch.setattr(server,"DATA",tmp_path)
    pid="a"*32;p=tmp_path/pid;p.mkdir();(p/"settings.json").write_text('{"name":"test","engine":"vina"}');(p/"status.json").write_text('{"status":"complete","stage":"Complete","progress":100}')
    (p/"test.txt").write_text("test")
    c=TestClient(server.app)
    assert c.get("/api/system",headers={"host":"remote.example"}).status_code==403
    assert c.get("/api/system",headers={"origin":"https://remote.example"}).status_code==403
    assert c.get("/api/projects/"+pid+"/files/test.txt").text=="test"
    r=c.get("/api/projects/"+pid+"/archive");assert r.status_code==200
    assert "test.txt" in zipfile.ZipFile(io.BytesIO(r.content)).namelist()

def test_cluster_parser(tmp_path):
    from dockstudio.science import ad4_clusters
    p=tmp_path/"data.dlg"
    p.write_text("   1 |     -3.38 |   1 |     -3.38 |   1 |#\n   1      1      1       -3.38      0.00     50.34           RANKING\n")
    c,r=ad4_clusters(p);assert c[0]["population"]==1;assert r[0]["cluster_rmsd"]==0
