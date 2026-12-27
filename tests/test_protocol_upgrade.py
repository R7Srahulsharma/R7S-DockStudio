"""Offline tests for the 0.2.0 upgrade (standard library unittest + NumPy/SciPy)."""
import tempfile, unittest
from pathlib import Path
from dockstudio.protocol import resolve,seed_for,convergence
from dockstudio.chemistry import classify

def line(record,serial,name,res,chain,num,x,y,z,element,alt=" ",occ=1):
    return f"{record:<6}{serial:5d} {name:>4s}{alt}{res:>3s} {chain}{num:4d}    {x:8.3f}{y:8.3f}{z:8.3f}{occ:6.2f}{0:6.2f}          {element:>2s}"

class ProtocolTests(unittest.TestCase):
    def test_presets(self):
        for mode,expected in [("quick",(3,8,1,1)),("standard",(5,32,1,2)),("advanced",(10,64,2,2)),("research",(10,64,3,3))]:
            d=resolve({"mode":mode,"pockets":1})
            self.assertEqual(tuple(d[k] for k in ("pockets","exhaustiveness","conformers","seed_count")),expected)
        self.assertEqual(resolve({"mode":"custom","pockets":4})["pockets"],4)
    def test_seeds(self):
        self.assertEqual(seed_for(42,0),42)
        self.assertEqual(len({seed_for(42,i,r) for i in range(5) for r in (False,True)}),10)
    def test_classification(self):
        raw=[line("ATOM",1,"CA","ALA","A",1,0,0,0,"C"),line("ATOM",2,"CA","GLY","B",1,1,0,0,"C"),
             line("ATOM",3,"P","DA","C",1,9,0,0,"P"),line("HETATM",4,"C1","5IU","C",2,10,0,0,"C"),
             line("HETATM",5,"ZN","ZN","A",3,0,2,0,"ZN"),line("HETATM",6,"O","HOH","A",4,0,5,0,"O")]
        raw+= [line("HETATM",10+i,f"C{i}","LIG","A",5,4,0.15*i,0,"C") for i in range(8)]
        out,native,r=classify(raw,{"protein_only":True,"auto_hetero":True})
        self.assertEqual(r["detected_nucleic_acid_chains"],["C"])
        self.assertEqual(r["retained_chains"],["A","B"])
        self.assertEqual(len(native),1)
        self.assertTrue(any(" ZN " in x for x in out))
        self.assertFalse(any("HOH" in x or "5IU" in x or "LIG" in x for x in out))
    def test_ambiguity_retained(self):
        raw=[line("ATOM",1,"CA","ALA","A",1,0,0,0,"C")]
        raw += [line("HETATM",10+i,f"C{i}","LIG","A",2,4,i*.1,0,"C") for i in range(8)]
        raw += [line("HETATM",20+i,f"C{i}","UNK","A",3,0,4,i*.1,"C") for i in range(8)]
        out,native,r=classify(raw,{})
        self.assertFalse(native)
        self.assertEqual(len(out),17)
        self.assertTrue(any("Ambiguous" in s for s in r["warnings"]))
    def test_seed_statistics(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)
            for i,x in enumerate((0,1)):
                l=line("ATOM",1,"C1","LIG","A",1,x,0,0,"C")
                (p/f"pose{i}.pdbqt").write_text(l[:66]+"     0.000 C\n")
            rows=[dict(stage="screen",pocket="P01",conformer="l1",seed=i+1,score=-8+i,file=f"pose{i}.pdbqt") for i in range(2)]
            r=convergence(rows,p,2)[0]
            self.assertEqual(r["score_range"],1)
            self.assertEqual(r["median_score"],-7.5)
            self.assertEqual(r["max_ordered_pose_rmsd_A"],1)
if __name__=="__main__": unittest.main()
