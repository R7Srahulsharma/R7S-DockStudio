import tempfile,unittest,json
from pathlib import Path
from unittest.mock import patch
from dockstudio import worker

def atom(x):
    return f"ATOM      1  C1  ALA A   1    {x:8.3f}{0:8.3f}{0:8.3f}  1.00  0.00     0.000 C\n"

class WorkerProtocol(unittest.TestCase):
    def test_standard_worker_plan_and_output(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);(root/"inputs").mkdir();(root/"inputs"/"protein.pdb").write_text("fixture");(root/"inputs"/"ligand.pdb").write_text("fixture")
            cfg={"name":"fixture","mode":"standard","engine":"ad4","strategy":"auto","seed":42,"poses":10,"cpu":2,"ad4_evals":2500000}
            (root/"settings.json").write_text(json.dumps(cfg))
            def receptor(src,dest,settings,run):
                dest.mkdir();p=dest/"receptor.pdbqt";p.write_text(atom(0));(dest/"protein_preparation.json").write_text('{"warnings":[]}');return p
            def ligand(src,dest,settings):
                p=dest/"ligand_01.pdbqt";p.write_text(atom(4));(dest/"ligand_preparation.json").write_text('{"warnings":[]}');return [p]
            def discover(rec,lig,dest,settings,run):
                dest.mkdir();return [dict(id=f"P0{i}",center=[4*i,0,0],size=[18]*3,source="test fixture") for i in (1,2)]
            def dock(eng,dest,rec,lig,box,s,run):
                dest.mkdir(parents=True);return box,[{"score":-7.1,"text":atom(box["center"][0])}]
            with patch.object(worker,"capabilities",return_value={"autodock4":"test","autogrid4":"test"}),patch.object(worker,"prepare_receptor",side_effect=receptor),patch.object(worker,"prepare_ligand",side_effect=ligand),patch.object(worker,"discover",side_effect=discover),patch.object(worker,"dock",side_effect=dock):
                worker.main(root)
            data=json.loads((root/"results"/"summary.json").read_text());eng=data["engines"]["ad4"]
            self.assertEqual(eng["total_poses"],6)
            self.assertEqual(len({r["seed"] for r in eng["poses"] if r["stage"]=="screen"}),2)
            self.assertEqual(eng["repeatability"][0]["successful_seeds"],2)
            self.assertTrue((root/"results"/"scientific_assessment.json").exists())
            self.assertIsNotNone(eng["repeatability_candidate"])
            self.assertEqual(json.loads((root/"results"/"ad4"/"hydrogen_bonds.json").read_text())["count"],0)
            self.assertIn("DA_A",(root/"results"/"ad4"/"hydrogen_bonds.csv").read_text())
if __name__=="__main__":unittest.main()
