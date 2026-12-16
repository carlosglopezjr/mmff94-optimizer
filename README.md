# MMFF94 Molecular Potential Energy Calculator

## Overview

This project implements the Merck Molecular Force Field 1994 (MMFF94) in C++ to calculate the total potential energy of organic and drug-like molecules using atomic coordinates and bonding information provided through MOL2 files. The program also supports energy comparisons between initial and precomputed optimized molecular geometries.

## 1. Build the Program

From the root directory of the repository, run:

```bash
./build.sh
```

## 2. Calculate Molecular Potential Energy

To calculate the total MMFF94 potential energy of a molecule, run:

```bash
./run.sh ../molecules/DESYOP.mol2
```

Replace `DESYOP.mol2` with any MOL2 file available in the `molecules/` directory.

Additional examples:

```bash
./run.sh ../molecules/CYANAM01.mol2
./run.sh ../molecules/BIHKEI01.mol2
./run.sh ../molecules/FADMIG.mol2
```

All molecules provided in the `molecules/` directory are supported for standard potential energy calculations. Energies are reported in kcal/mol.

## 3. Evaluate Optimized Molecular Geometries

Precomputed molecular geometries optimized using Steepest Descent (SD) are provided in the `src/optimized_molecules/` directory.

To evaluate an optimized molecular structure, use the `_SD.mol2` file name:

```bash
./run.sh optimized_molecules/DESYOP_SD.mol2
```

The `_SD` option is currently supported for the following molecules:

| Molecule | Optimized structure |
|---|---|
| AN11A | AN11A_SD.mol2 |
| AN12A | AN12A_SD.mol2 |
| AR14A | AR14A_SD.mol2 |
| BEWCUB | BEWCUB_SD.mol2 |
| BIHKEI01 | BIHKEI01_SD.mol2 |
| BIPEDEJ02 | BIPDEJ02_SD.mol2 |
| CYANAM01 | CYANAM01_SD.mol2 |
| DESYOP | DESYOP_SD.mol2 |
| DMEOXA01 | DMEOXA01_SD.mol2 |
| FADMIG | FADMIG_SD.mol2 |

These structures have been optimized in advance to avoid repeating the computationally expensive geometry optimization process.

## 4. Repository Structure

```text
.
├── molecules/              # Original molecular structures
├── src/
│   ├── optimized_molecules/ # Precomputed optimized geometries
│   ├── fconstant_lookup.txt # MMFF94 parameters
│   ├── optimizer.cpp       # Geometry optimization algorithms
│   ├── rdkit_benchmark.py   # RDKit benchmarking
│   ├── main.cpp            # Program entry point
│   └── mmff94.hpp          # Structures and function declarations
├── tests/                  # Testing and validation
├── Containerfile           # Container configuration
├── build.sh                # Build script
└── run.sh                  # Execution script
```

## 5. Current Limitations

The current implementation relies on molecule-specific force field parameters stored in `fconstant_lookup.txt`. Consequently, energy calculations are limited to molecules with available parameters, and optimized energy evaluations are limited to the precomputed structures listed above.

## Authors

Carlos Lopez, Ethan Chan, and Sidney Brooks

University of California, Berkeley — CHEM 279
