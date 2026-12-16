

import sys
from pathlib import Path
from rdkit import Chem
from rdkit.Chem import AllChem


def calculate_energy(file_path):

    mol = Chem.MolFromMol2File(
        str(file_path),
        sanitize=True,
        removeHs=False
    )

    if mol is None:
        raise ValueError(f"Unable to read: {file_path}")

    if not AllChem.MMFFHasAllMoleculeParams(mol):
        raise ValueError(f"Missing MMFF94 parameters: {file_path}")

    properties = AllChem.MMFFGetMoleculeProperties(
        mol,
        mmffVariant="MMFF94"
    )

    force_field = AllChem.MMFFGetMoleculeForceField(
        mol,
        properties
    )

    return force_field.CalcEnergy()


if __name__ == "__main__":

    if len(sys.argv) != 2:
        sys.exit("Usage: rdkit_energy.py <mol2_file>")

    file_path = Path(sys.argv[1])
    molecule = file_path.stem

    # Determine which geometry was provided
    if molecule.endswith("_SD_GSS"):

        original_molecule = molecule[:-7]
        method = "SD + GSS"

    elif molecule.endswith("_SD"):

        original_molecule = molecule[:-3]
        method = "SD"

    else:

        original_molecule = molecule
        method = "Unoptimized"

    print(f"Molecule: {original_molecule}")
    print(f"Geometry: {method}")

    # Unoptimized molecule
    if method == "Unoptimized":

        energy = calculate_energy(file_path)

        print("\nEnergy calculation:")
        print(f"Unoptimized: {energy:.8f} kcal/mol")

    # Preoptimized molecule
    else:

        original_path = (
            Path("../molecules") /
            f"{original_molecule}.mol2"
        )

        unoptimized_energy = calculate_energy(original_path)
        optimized_energy = calculate_energy(file_path)

        energy_reduction = (
            unoptimized_energy - optimized_energy
        )

        print("\nEnergy comparison:")
        print(f"Unoptimized: {unoptimized_energy:.8f} kcal/mol")
        print(f"{method}: {optimized_energy:.8f} kcal/mol")

        print("\nEnergy reduction:")
        print(f"{method}: {energy_reduction:.8f} kcal/mol")

