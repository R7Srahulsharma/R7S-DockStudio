import tempfile, unittest, json
from pathlib import Path
from unittest.mock import patch
from fastapi.testclient import TestClient
from dockstudio import server
from dockstudio.protocol import resolve
from dockstudio.viewer import secondary_structure

class ManagementTests(unittest.TestCase):
    def test_delete_restore_purge(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d); pid="a"*32; p=root/pid;p.mkdir()
            (p/"settings.json").write_text('{"name":"test","engine":"vina"}')
            (p/"status.json").write_text('{"status":"complete","stage":"Complete","progress":100}')
            (p/"keep.txt").write_text("data")
            with patch.object(server,"DATA",root), patch.object(server,"processes",{}):
                client=TestClient(server.app)
                self.assertEqual(client.delete("/api/projects/"+pid).status_code,200)
                self.assertFalse(p.exists())
                self.assertTrue((root/".trash"/pid/"keep.txt").exists())
                self.assertEqual(len(client.get("/api/trash").json()),1)
                self.assertEqual(client.post("/api/trash/"+pid+"/restore").status_code,200)
                self.assertTrue((p/"keep.txt").exists())
                self.assertEqual(client.delete("/api/projects/"+pid).status_code,200)
                self.assertEqual(client.delete("/api/trash/"+pid).status_code,200)
                self.assertFalse((root/".trash"/pid).exists())
    def test_protect_uncertain_worker(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);pid="b"*32;p=root/pid;p.mkdir()
            (p/"settings.json").write_text('{"name":"test","engine":"vina"}')
            (p/"status.json").write_text('{"status":"running","stage":"Docking","progress":50}')
            with patch.object(server,"DATA",root),patch.object(server,"processes",{}):
                self.assertEqual(TestClient(server.app).delete("/api/projects/"+pid).status_code,409)
                self.assertTrue(p.exists())
    def test_old_project_structure_interactions(self):
        def atom(n,name,res,xyz,t):
            x,y,z=xyz
            return f"ATOM  {n:5d} {name:>4} {res:>3} A   1    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00     0.000 {t}\n"
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);pid="c"*32;p=root/pid;prep=p/"prepared";prep.mkdir(parents=True)
            (p/"settings.json").write_text("{}")
            (prep/"receptor.pdbqt").write_text(atom(1,"N","SER",(0,0,0),"N")+atom(2,"H","SER",(1,0,0),"HD"))
            (p/"pose_1.pdbqt").write_text(atom(1,"O","LIG",(2.8,0,0),"OA"))
            (prep/"native_01.pdb").write_text(atom(1,"C","OLD",(5,0,0),"C")[:66].ljust(76)+" C\n")
            with patch.object(server,"DATA",root):
                result=TestClient(server.app).get("/api/projects/"+pid+"/structure",params={"pose":"pose_1.pdbqt"})
                self.assertEqual(result.status_code,200)
                data=result.json()
                self.assertEqual(data["hydrogen_bonds"]["count"],1)
                self.assertEqual(len(data["native_ligand"]),1)
    def test_protocol_from_settings(self):
        s=resolve(server.Settings(name="test",mode="research").model_dump())
        self.assertEqual(s["seed_count"],3);self.assertEqual(s["pockets"],10)
    def test_helix_metadata(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/"x.pdb"
            line=list(" "*80);line[0:6]="HELIX ";line[19]="A";line[21:25]="   3";line[31]="A";line[33:37]="  12"
            p.write_text("".join(line)+"\nEND\n")
            self.assertEqual(secondary_structure(p),[{"chain":"A","start":3,"end":12,"kind":"helix"}])
if __name__=="__main__":unittest.main()
