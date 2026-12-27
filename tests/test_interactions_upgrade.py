import unittest
from dockstudio.interactions import calculate, csv_rows

def atom(t,xyz,name="O",chain="A",res="SER",resnum="1"):
    return dict(element=t,xyz=xyz,atom=name,chain=chain,res=res,resnum=resnum)

class HydrogenBondTests(unittest.TestCase):
    def test_geometry(self):
        r=calculate([atom("N",[0,0,0],"N"),atom("HD",[1,0,0],"H")],[atom("OA",[2.8,0,0],"O1",res="LIG")])
        self.assertEqual(r["count"],1)
        b=r["bonds"][0]
        self.assertEqual((b["DA_A"],b["HA_A"],b["DHA_deg"]),(2.8,1.8,180))
        self.assertEqual(list(csv_rows(r))[0]["protein_atom"],"N")
    def test_reverse(self):
        r=calculate([atom("OA",[2.8,0,0])],[atom("N",[0,0,0]),atom("HD",[1,0,0])])
        self.assertEqual(r["count"],1)
        self.assertEqual(r["bonds"][0]["direction"],"ligand → protein")
    def test_angle_and_range(self):
        rec=[atom("N",[0,0,0]),atom("HD",[1,0,0])]
        for xyz in ([0,2,0],[4,0,0],[3.51,0,0]):
            self.assertEqual(calculate(rec,[atom("OA",xyz)])["count"],0)
    def test_no_h_and_sodium(self):
        self.assertEqual(calculate([atom("N",[0,0,0])],[atom("OA",[2.8,0,0])])["count"],0)
        r=calculate([atom("N",[0,0,0]),atom("HD",[1,0,0])],[atom("Na",[2.8,0,0])])
        self.assertEqual(r["count"],0)
        self.assertEqual(r["coverage"]["ligand_acceptors"],0)
    def test_unique_pair(self):
        r=calculate([atom("N",[0,0,0]),atom("HD",[1,0,0],"H1"),atom("HD",[.98,.1,0],"H2")],[atom("OA",[2.8,0,0])])
        self.assertEqual(r["count"],1)
    def test_assign_same_residue(self):
        r=calculate([atom("N",[0,0,0],resnum="1"),atom("HD",[1,0,0],resnum="2")],[atom("OA",[2.8,0,0])])
        self.assertEqual(r["count"],0)
        self.assertEqual(r["coverage"]["receptor_assigned_h"],0)
