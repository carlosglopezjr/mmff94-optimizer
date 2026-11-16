
'''
python script used to extract a subset of molecules ranging from 
simple to complex

Simple - no rings, Up to 14 atoms and bonds
Intermediate - rings, heteroatoms, conjugated systems. Up to 24 atoms and bonds
Complex - bonded and nonbonded interactions. Up to 59 atoms and 61 bonds

'''

from pathlib import Path

# Molecules organized by increasing complexity
groups = {
    "01_simple": [
        "CYANAM01",
        "DESYOP",
        "DMEOXA01",
    ],
    "02_intermediate": [
        "FADMIG",
        "BIHKEI01",
        "BIPDEJ02",
    ],
    "03_complex": [
        "BEWKUJ04",
        "CEWVIJ10",
        "BEWCUB",
    ],
}

# read the complete MOL2 dataset
source = Path("MMFF94_hypervalent.mol2").read_text()

# each molecule begins with this marker
blocks = source.split("@<TRIPOS>MOLECULE")


# extract selected molecules
for group, names in groups.items():
    folder = Path("test_molecules") / group
    folder.mkdir(parents=True, exist_ok=True)

    for block in blocks[1: ]:
        lines = block.strip().splitlines()
        name = lines[0]

        if name in names:
            output = folder / f"{name}.mol2"
            output.write_text("@<TRIPOS>MOLECULE" + block)
            print(f"Saved {name}")
