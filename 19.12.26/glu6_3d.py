from pathlib import Path 
from Bio.PDB.MMCIFParser import MMCIFParser 
from Bio.PDB.Polypeptide import is_aa


project_root = Path(__file__).resolve().parent.parent
cif_file = project_root / "data" / "2HHB.cif"

parser = MMCIFParser(QUIET=True)
structure = parser.get_structure("2HHB", str(cif_file))

print("Struktura została wczytana.")

model = structure[0]

atoms_list = []
atoms_x = []
atoms_y = []
atoms_z = []
for chain in model:
    for residue in chain:
        if is_aa(residue, standard=True):
            for atom in residue:
                x, y, z = atom.get_coord() 
                #pobiera współrzędne atomu w przestrzeni 3D (x, y, z)
                atoms_list.append((x, y, z)) #dodaje współrzędne atomu do listy atomów
                atoms_x.append(x) #dodaje współrzędną x do listy współrzędnych x
                atoms_y.append(y) #dodaje współrzędną y do listy współrzędnych y
                atoms_z.append(z) #dodaje współrzędną z do listy współrz


ave_x = sum(atoms_x)/len(atoms_x)
ave_y = sum(atoms_y)/len(atoms_y)
ave_z = sum(atoms_z)/len(atoms_z)

print(ave_x)
print(ave_y)
print(ave_z)

