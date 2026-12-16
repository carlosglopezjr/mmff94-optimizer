
from pathlib import Path
import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem

results_directory = Path("../tests/benchmark_results_original")
output_file = Path("../tests/combined_benchmark_original.csv")

results = []
def LoadMol2(file_path):

    content = Path(file_path).read_text()
    lines = content.splitlines()

    corrections = {
        "CL": "Cl",
        "BR": "Br",
        "SI": "Si"
    }

    in_atom_section = False

    for i, line in enumerate(lines):

        if line.strip() == "@<TRIPOS>ATOM":
            in_atom_section = True
            continue

        if line.startswith("@<TRIPOS>"):
            in_atom_section = False

        if in_atom_section:

            fields = line.split()

            if len(fields) >= 6:

                atom_type = fields[5]

                element, separator, subtype = atom_type.partition(".")

                if element in corrections:

                    fields[5] = (
                        corrections[element] + separator + subtype
                    )

                    lines[i] = " ".join(fields)

    corrected_content = "\n".join(lines) + "\n"

    return Chem.MolFromMol2Block(
        corrected_content,
        removeHs=False
    )

# Iterate through all C++ benchmark CSV files
for csv_file in sorted(results_directory.glob("*.csv")):

    df = pd.read_csv(csv_file)

    for _, row in df.iterrows():

        molecule = row["Molecule"]
        file_path = row["FilePath"]
        cpp_energy = row["CPP_Energy"]

        # Load the original molecular geometry
        mol = LoadMol2(file_path)

        if mol is None:
            print(f"Failed to load: {file_path}")
            continue

        # Obtain MMFF94 parameters
        properties = AllChem.MMFFGetMoleculeProperties(
            mol,
            mmffVariant="MMFF94"
        )

        if properties is None:
            print(f"Missing MMFF94 parameters: {molecule}")
            continue

        # Construct the MMFF94 force field
        forcefield = AllChem.MMFFGetMoleculeForceField(
            mol,
            properties,
            nonBondedThresh=100.0
        )

        if forcefield is None:
            print(f"Failed to construct force field: {molecule}")
            continue

        # Calculate energy without optimizing the geometry
        rdkit_energy = forcefield.CalcEnergy()

        # Calculate errors
        error = cpp_energy - rdkit_energy
        absolute_error = abs(error)

        results.append({
            "Molecule": molecule,
            "FilePath": file_path,
            "CPP_Energy": cpp_energy,
            "RDKit_Energy": rdkit_energy,
            "Error": error,
            "Absolute_Error": absolute_error
        })

        print(f"Completed: {molecule}")

# Combine all results into a single CSV
combined_df = pd.DataFrame(results)
combined_df.to_csv(output_file, index=False)

print(f"\nResults saved to: {output_file}")
print(f"Total structures evaluated: {len(combined_df)}")
