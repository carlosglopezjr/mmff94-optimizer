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
├── figures/                # Benchmarking and optimization plots
├── tests/                  # Testing and validation
├── Containerfile           # Container configuration
├── build.sh                # Build script
└── run.sh                  # Execution script
```

## 5. Results and Benchmarking

The custom C++ implementation was evaluated against RDKit's MMFF94 implementation to assess energy calculation accuracy, molecular geometry optimization, and computational performance.

### 5.1. Potential Energy Validation

Potential energies were calculated for 100 molecules and compared against RDKit. The figure below displays the first 50 molecules from this benchmark. The two implementations generally produced comparable energies, although larger discrepancies were observed for some molecules.

![MMFF94 potential energies calculated using C++ and RDKit](figures/100molecules.png)

To evaluate the sensitivity of the implementation to changes in molecular geometry, six molecules were subjected to random atomic displacements of increasing magnitude. The mean absolute energy difference between the custom implementation and RDKit was calculated for each perturbation magnitude.

![Mean absolute energy error for perturbed molecular geometries](figures/perturbed.png)

The largest absolute energy differences were also examined to identify molecules for which the two implementations disagreed most. These discrepancies highlight areas for further investigation, including force field parameter assignment and individual energy contributions.

![Fifteen molecules with the largest absolute energy errors](figures/15_largesterrors.png)

### 5.2. Molecular Geometry Optimization

Geometry optimization was performed using Steepest Descent (SD), with and without Golden Section Search (GSS) for step-size selection. Forces were estimated using central finite differences of the MMFF94 potential energy.

The optimization reduced potential energy for the selected molecules, with larger reductions observed for DMEOXA01 and FADMIG than for CYANAM01 and DESYOP. The extent of improvement depends on the initial molecular geometry and the optimization procedure.

![Potential energy improvement following geometry optimization](figures/optimization_improvement.png)

### 5.3. Computational Performance

The execution times of Steepest Descent and Steepest Descent with Golden Section Search were compared across six molecules. Steepest Descent alone was faster in the benchmark, reflecting the additional energy evaluations required by the line search.

![Runtime comparison of Steepest Descent and Golden Section Search](figures/runtimecomparison.png)

Runtime was also examined as a function of the number of atoms in each molecule. Larger molecular systems are expected to require more computational work, particularly because of repeated energy evaluations for numerical force calculations and pairwise nonbonded interactions. Analytical gradients and more efficient nonbonded interaction calculations are potential directions for future work.

![Computational runtime as a function of molecular atom count](figures/atomnumber_burden.png)

For additional methodology and discussion, see the [full implementation report](MMFF94ImplementationReport.pdf).

## 6. Current Limitations

The current implementation relies on molecule-specific force field parameters stored in `fconstant_lookup.txt`. Consequently, energy calculations are limited to molecules with available parameters, and optimized energy evaluations are limited to the precomputed structures listed above.

## Authors

Carlos Lopez, Ethan Chan, and Sidney Brooks

University of California, Berkeley — CHEM 279
