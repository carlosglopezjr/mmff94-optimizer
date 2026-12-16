#!/bin/bash

set -e

if [ "$#" -ne 1 ]; then
    echo "Usage: mmff94-energy <mol2_file>"
    exit 1
fi

molecule="$1"

if [ ! -f "$molecule" ]; then
    echo "Error: File not found: $molecule"
    exit 1
fi

echo "========================================"
echo "MMFF94 Energy Comparison"
echo "Molecule: $(basename "$molecule")"
echo "========================================"

# Run both implementations
cpp_output=$(./mmff94 "$molecule")
rdkit_output=$(/usr/bin/python3 rdkit_energy.py "$molecule")

echo ""
echo "CUSTOM C++ IMPLEMENTATION"
echo "----------------------------------------"
echo "$cpp_output"

echo ""
echo "RDKIT IMPLEMENTATION"
echo "----------------------------------------"
echo "$rdkit_output"

echo ""
echo "ERROR ANALYSIS"
echo "----------------------------------------"

# Pass outputs to Python for error analysis
/usr/bin/python3 - "$molecule" "$cpp_output" "$rdkit_output" <<'PYTHON'

import sys
from pathlib import Path

molecule = Path(sys.argv[1]).stem
cpp_output = sys.argv[2]
rdkit_output = sys.argv[3]


def extract_energy(output, label):

    for line in output.splitlines():

        if line.startswith(label + ":"):

            return float(line.split(":")[1].split()[0])

    raise ValueError(f"Could not extract {label} energy")


def print_error(label, cpp_energy, rdkit_energy):

    signed_error = cpp_energy - rdkit_energy
    absolute_error = abs(signed_error)

    print(f"\n{label}:")
    print(f"Signed error:     {signed_error:+.8f} kcal/mol")
    print(f"Absolute error:   {absolute_error:.8f} kcal/mol")

    if rdkit_energy != 0:

        percentage_error = (
            absolute_error / abs(rdkit_energy) * 100
        )

        print(f"Percentage error: {percentage_error:.6f}%")

    else:

        print("Percentage error: Undefined")


# Compare original geometries
cpp_original = extract_energy(cpp_output, "Unoptimized")
rdkit_original = extract_energy(rdkit_output, "Unoptimized")

print_error(
    "Unoptimized geometry",
    cpp_original,
    rdkit_original
)

# Determine optimization method
if molecule.endswith("_SD_GSS"):
    method = "SD + GSS"

elif molecule.endswith("_SD"):
    method = "SD"

else:
    method = None

# Additional calculations for optimized molecules
if method is not None:

    cpp_optimized = extract_energy(cpp_output, method)
    rdkit_optimized = extract_energy(rdkit_output, method)

    print_error(
        f"Optimized geometry ({method})",
        cpp_optimized,
        rdkit_optimized
    )

    cpp_reduction = cpp_original - cpp_optimized
    rdkit_reduction = rdkit_original - rdkit_optimized

    reduction_error = abs(cpp_reduction - rdkit_reduction)

    print("\nEnergy reduction comparison:")
    print(f"C++ reduction:   {cpp_reduction:.8f} kcal/mol")
    print(f"RDKit reduction: {rdkit_reduction:.8f} kcal/mol")
    print(f"Absolute error:  {reduction_error:.8f} kcal/mol")

PYTHON

echo ""
echo "========================================"

