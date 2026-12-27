"""Check actual Vina parser and inputs once before search."""
from pathlib import Path
import sys
from vina import Vina
v=Vina(sf_name="vina",cpu=int(sys.argv[3]),seed=42)
v.set_receptor(sys.argv[1])
v.set_ligand_from_file(sys.argv[2])
print("Vina accepted receptor and ligand.")
