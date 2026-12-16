#include "mmff94.hpp"
#include <iostream>
#include <iomanip>
#include <fstream>
#include <sstream>
#include <vector>
#include <map>
#include <chrono>
#include <filesystem>



#include "mmff94.hpp"
#include <iostream>
#include <filesystem>
#include <iomanip>
#include <string>

int main(int argc, char* argv[]) {

    if (argc != 2) {
        std::cerr << "Usage: ./mmff94 <mol2_file>\n";
        return 1;
    }

    std::string atoms_file_path = argv[1];
    std::string force_const = "fconstant_lookup.txt";

    if (!std::filesystem::is_regular_file(atoms_file_path)) {
        std::cerr << "Error: MOL2 file not found.\n";
        return 1;
    }

    std::string molecule =
        std::filesystem::path(atoms_file_path).stem().string();

    std::string original_molecule = molecule;
    std::string method = "Unoptimized";

    bool optimized = false;

    // Determine which type of geometry was provided
    if (molecule.size() >= 7 &&
        molecule.substr(molecule.size() - 7) == "_SD_GSS") {

        optimized = true;
        method = "SD + GSS";

        original_molecule = molecule.substr(
            0, molecule.size() - 7
        );

    } else if (molecule.size() >= 3 &&
               molecule.substr(molecule.size() - 3) == "_SD") {

        optimized = true;
        method = "SD";

        original_molecule = molecule.substr(
            0, molecule.size() - 3
        );
    }

    // Determine original molecule path
    std::string original_path = atoms_file_path;

    if (optimized) {
        original_path =
            "../molecules/" + original_molecule + ".mol2";
    }

    if (!std::filesystem::is_regular_file(original_path)) {
        std::cerr << "Error: Original molecule not found: "
                  << original_path << "\n";
        return 1;
    }

    // Extract original molecular structure
    std::vector<Atom> atoms = ExtractCoordinates(original_path);
    std::vector<Bond> bonds = ExtractBondInfo(original_path);

    // Calculate original energy
    double unoptimized_energy = MMFF94_ENERGY(
        bonds,
        atoms,
        original_path,
        force_const
    );

    // Display general information
    std::cout << std::fixed << std::setprecision(8);

    std::cout << "\nMolecule: " << original_molecule << "\n";
    std::cout << "Geometry: " << method << "\n";

    // Decision 1: User provided an unoptimized molecule
    if (!optimized) {

        std::cout << "\nEnergy calculation:\n";

        std::cout << "Unoptimized: "
                  << unoptimized_energy << " kcal/mol\n";

    }

    // Decision 2: User provided an optimized molecule
    else {

        std::vector<Atom> optimized_atoms =
            ExtractCoordinates(atoms_file_path);

        std::vector<Bond> optimized_bonds =
            ExtractBondInfo(atoms_file_path);

        double optimized_energy = MMFF94_ENERGY(
            optimized_bonds,
            optimized_atoms,
            original_path,
            force_const
        );

        double energy_reduction =
            unoptimized_energy - optimized_energy;

        // Display energy comparison
        std::cout << "\nEnergy comparison:\n";

        std::cout << "Unoptimized: "
                  << unoptimized_energy << " kcal/mol\n";

        std::cout << method << ": "
                  << optimized_energy << " kcal/mol\n";

        std::cout << "\nEnergy reduction:\n";

        std::cout << method << ": "
                  << energy_reduction << " kcal/mol\n";
    }

    return 0;
}

