"""PDB ligand acceptance tests. Chemistry tests require real RDKit/Meeko."""
import tempfile,unittest,importlib.util, json
from pathlib import Path
from unittest.mock import patch
from fastapi.testclient import TestClient
from dockstudio import server
from dockstudio.pdb_ligand import validate_block,load
HAVE_RDKIT=bool(importlib.util.find_spec("rdkit"))
HAVE_MEEKO=bool(importlib.util.find_spec("meeko"))
def atom(serial=1,alt=" "):
    return f"HETATM{serial:5d} {'C1':>4}{alt}LIG A   1    {1:8.3f}{2:8.3f}{3:8.3f}  1.00  0.00           C"
class PDBChecks(unittest.TestCase):
    def test_single_input(self):
        r=validate_block(atom()+"\nCONECT    1    2\nEND\n")
        self.assertEqual(r["atoms_in_pdb"],1)
        self.assertEqual(r["conect_records"],1)
    def test_bad_models_and_duplicate_and_alt(self):
        for v in ["MODEL 1\n"+atom()+"\nMODEL 2\n"+atom(2),atom()+"\n"+atom(),atom(1,"A")]:
            with self.subTest(v=v),self.assertRaises(ValueError): validate_block(v)
    def test_reject_unconfirmed_before_job(self):
        c=TestClient(server.app)
        r=c.post("/api/projects",data={"settings":json.dumps({"name":"fixture"})},files={"protein":("protein.pdb",atom().encode()),"ligand":("ligand.PDB",atom().encode())})
        self.assertEqual(r.status_code,400);self.assertIn("chemistry panel",r.json()["detail"])
    def test_preview_route_is_local(self):
        c=TestClient(server.app)
        with patch("dockstudio.pdb_ligand.load",return_value=(None,{"smiles":"CCO","formal_charge":0,"method":"test"})):
            res=c.post("/api/ligand/inspect",files={"ligand":("ligand.pdb",atom().encode())})
            self.assertEqual(res.status_code,200);self.assertEqual(res.json()["smiles"],"CCO")
        self.assertEqual(c.post("/api/ligand/inspect",files={"ligand":("ligand.sdf",b"x")}).status_code,400)
@unittest.skipUnless(HAVE_RDKIT,"RDKit unavailable in test environment")
class ChemistryChecks(unittest.TestCase):
    def make_pdb(self,smiles,dir,heavy=False,conect=True):
        from rdkit import Chem
        from rdkit.Chem import AllChem
        m=Chem.AddHs(Chem.MolFromSmiles(smiles))
        self.assertEqual(AllChem.EmbedMolecule(m,randomSeed=42),0)
        if heavy:m=Chem.RemoveHs(m)
        b=Chem.MolToPDBBlock(m)
        if not conect:b="\n".join(l for l in b.splitlines() if not l.startswith("CONECT"))+"\n"
        f=Path(dir)/"ligand.pdb";f.write_text(b);return f
    def test_heavy_only_aromatic_with_template(self):
        with tempfile.TemporaryDirectory() as t:
            f=self.make_pdb("c1ccccc1O",t,True,False)
            m,r=load(f,"c1ccccc1O")
            self.assertEqual(r["smiles"],"Oc1ccccc1")
            self.assertEqual(r["heavy_atoms"],7)
            with self.assertRaises(ValueError): load(f,"CCO")
    def test_all_atom_inference(self):
        with tempfile.TemporaryDirectory() as t:
            f=self.make_pdb("CCO",t,False,False)
            m,r=load(f,charge=0,confirmed=True)
            self.assertEqual(r["smiles"],"CCO")
            self.assertEqual(r["formal_charge"],0)
    def test_untemplated_heavy_only_rejected(self):
        with tempfile.TemporaryDirectory() as t:
            f=self.make_pdb("CCO",t,True,False)
            with self.assertRaisesRegex(ValueError,"no explicit hydrogen"): load(f,confirmed=True)
    @unittest.skipUnless(HAVE_MEEKO,"Meeko unavailable")
    def test_actual_meeko_pdb_to_pdbqt(self):
        from dockstudio.prepare import prepare_ligand
        with tempfile.TemporaryDirectory() as t:
            f=self.make_pdb("c1ccccc1O",t,True,False)
            dest=Path(t)/"prepared";dest.mkdir()
            result=prepare_ligand(f,dest,{"bond_smiles":"c1ccccc1O","preserve_geometry":True,"seed":42,"cpu":1,"conformers":1})
            self.assertIn("TORSDOF",result[0].read_text())
            self.assertTrue((dest/"pdb_ligand_chemistry.json").is_file())
