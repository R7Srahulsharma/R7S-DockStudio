import io,json,tempfile,unittest,zipfile
from pathlib import Path
from unittest.mock import patch
from fastapi.testclient import TestClient
from dockstudio import server
from dockstudio.native_output import audit
from dockstudio.engines import ad4_params
from dockstudio.quality import inspect_pdb, inspect_pdbqt
from dockstudio.reference_validation import rmsd,validate
from dockstudio.plip_analysis import parse

def atom(x=0, name="C1", res="LIG", typ="C"):
    return f"ATOM      1 {name:>4} {res:>3} A   1    {x:8.3f}{0:8.3f}{0:8.3f}  1.00  0.00     0.000 {typ}\n"

def setup_native(d):
    d.mkdir(parents=True,exist_ok=True)
    (d/"receptor.pdbqt").write_text(atom(0,"CA","ALA"))
    (d/"ligand.pdbqt").write_text(atom(3))
    ad4_params(d,{"center":[0,0,0],"size":[18,18,18]},42,1,10000)
    for f in ("receptor.maps.fld","receptor.maps.xyz","receptor.e.map","receptor.d.map","receptor.C.map"):
        (d/f).write_text("Synthetic parser test fixture, not a real map.")
    (d/"receptor.glg").write_text("autogrid4: Successful Completion\n")
    (d/"ligand.dlg").write_text("Run: 1 Seed: 1 2 [ Run 1 of 1 GA/GALS ]\nDOCKED: MODEL 1\nDOCKED: USER Run = 1\nDOCKED: USER Estimated Free Energy of Binding = -7.1 kcal/mol\nDOCKED: USER Estimated Inhibition Constant, Ki = 6.20 uM [Temperature = 298.15 K]\nDOCKED: USER (1) Final Intermolecular Energy = -7.4 kcal/mol\nDOCKED: USER vdW + Hbond + desolv Energy = -7.1 kcal/mol\nDOCKED: USER Electrostatic Energy = -0.3 kcal/mol\nDOCKED: USER (2) Final Total Internal Energy = -0.06 kcal/mol\nDOCKED: USER (3) Torsional Free Energy = 0.3 kcal/mol\nDOCKED: USER (4) Unbound System's Energy [=(2)] = -0.06 kcal/mol\nDOCKED: "+atom(3)+"DOCKED: ENDMDL\n   1 | -7.1 | 1 | -7.1 | 1 |#\n  1  1  1  -7.1  0.0  2.0  RANKING\nautodock4: Successful Completion\n")
    (d/"pose_001.pdbqt").write_text(atom(3))

class ScientificTests(unittest.TestCase):
    def test_native_audit_and_missing_map(self):
        with tempfile.TemporaryDirectory() as t:
            d=Path(t);setup_native(d);r=audit(d,hashes=True)
            self.assertEqual(r["status"],"verified_complete")
            self.assertEqual(r["runs"][0]["unbound"],-.06)
            self.assertEqual(r["runs"][0]["temperature_K"],298.15)
            self.assertEqual(r["runs"][0]["run_seed"],[1,2])
            self.assertTrue(r["write_all"])
            (d/"receptor.C.map").unlink()
            r=audit(d)
            self.assertEqual(r["status"],"review_required")
            self.assertIn("receptor.C.map",r["missing"])
    def test_dlg_completion_and_run_mismatch(self):
        with tempfile.TemporaryDirectory() as t:
            d=Path(t);setup_native(d)
            p=d/"ligand.dlg";p.write_text(p.read_text().replace("Successful Completion","Error"))
            dpf=d/"ligand.dpf";dpf.write_text(dpf.read_text().replace("ga_run 1","ga_run 2"))
            r=audit(d);self.assertFalse(r["completion_marker"]);self.assertEqual(r["status"],"review_required");self.assertEqual(r["requested_runs"],2)
    def test_native_selected_bundle_byte_identical(self):
        with tempfile.TemporaryDirectory() as t:
            root=Path(t);pid="d"*32;p=root/pid;d=p/"ad4"/"P01";setup_native(d)
            (p/"settings.json").write_text("{}");(p/"status.json").write_text('{"status":"complete"}')
            (p/"results").mkdir();pose={"file":"ad4/P01/pose_001.pdbqt","rank":1}
            (p/"results"/"summary.json").write_text(json.dumps({"engines":{"ad4":{"best":pose,"poses":[pose]}}}))
            with patch.object(server,"DATA",root):
                client=TestClient(server.app);url="/api/projects/"+pid+"/native-ad4"
                self.assertEqual(client.get(url).json()["status"],"verified_complete")
                self.assertEqual(client.get(url,params={"pose":"../test"}).status_code,404)
                response=client.get(url+"/archive");self.assertEqual(response.status_code,200)
                with zipfile.ZipFile(io.BytesIO(response.content)) as z:
                    self.assertEqual(z.read("ligand.dlg"),(d/"ligand.dlg").read_bytes())
                    self.assertEqual(z.read("receptor.C.map"),(d/"receptor.C.map").read_bytes())
                    self.assertIn("native_output_audit.json",z.namelist())
    def test_quality_missing_heavy(self):
        with tempfile.TemporaryDirectory() as t:
            p=Path(t)/"protein.pdb";p.write_text(atom(0,"CA","ALA"))
            r=inspect_pdb(p);self.assertEqual(r["standard_residues_with_missing_heavy_atoms"][0]["missing_atoms"],["C","CB","N","O"])
            self.assertEqual(inspect_pdbqt(p)["charge_sum_e"],0.0)
    def test_fixed_frame_rmsd(self):
        with tempfile.TemporaryDirectory() as t:
            a=Path(t)/"a.pdbqt";b=Path(t)/"b.pdbqt";a.write_text(atom(0));b.write_text(atom(3))
            value,method=rmsd(a,b);self.assertEqual(value,3.0);self.assertIn("fixed frame",method)
    def test_reference_control_isolated(self):
        with tempfile.TemporaryDirectory() as t:
            p=Path(t);(p/"inputs").mkdir();(p/"prepared").mkdir()
            ref=p/"inputs"/"reference.pdbqt";ref.write_text("ROOT\n"+atom(3)+"ENDROOT\nTORSDOF 0\n")
            rec=p/"prepared"/"receptor.pdbqt";rec.write_text(atom(0,"CA","ALA"))
            def dock(eng,dest,rec,lig,box,settings,run):
                dest.mkdir();return box,[{"score":-5,"text":atom(4)},{"score":-4,"text":atom(3.2)}]
            result=validate(p,rec,{"reference_confirmed":True},["vina"],dock,None)
            self.assertEqual(result["status"],"evaluated")
            self.assertEqual(result["engines"]["vina"]["rank1"]["reference_rmsd_A"],1)
            self.assertEqual(result["engines"]["vina"]["closest_sampled"]["reference_rmsd_A"],.2)
            self.assertFalse((p/"vina").exists())
    def test_reference_requires_confirmation(self):
        with tempfile.TemporaryDirectory() as t:
            p=Path(t);(p/"inputs").mkdir();(p/"inputs"/"reference.pdbqt").write_text(atom())
            r=validate(p,p/"no_receptor",{},["vina"],None,None)
            self.assertEqual(r["status"],"review_required");self.assertIn("confirmed",r["reason"])
    def test_optional_plip_parsing_target_only(self):
        with tempfile.TemporaryDirectory() as t:
            p=Path(t)/"report.xml";p.write_text('<report><bindingsite><identifiers><hetid>ZN</hetid><chain>A</chain><position>7</position></identifiers></bindingsite><bindingsite><identifiers><hetid>LIG</hetid><chain>Z</chain><position>1</position></identifiers><interactions><hydrogen_bonds><hydrogen_bond id="1"><resnr>54</resnr><restype>ARG</restype><dist_d-a>3.1</dist_d-a></hydrogen_bond></hydrogen_bonds></interactions></bindingsite></report>')
            r=parse(p);self.assertEqual(r["counts"]["hydrogen_bonds"],1);self.assertEqual(r["interactions"][0]["resnr"],"54")
            with self.assertRaises(ValueError): parse(p,"Y")
