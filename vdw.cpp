#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <map>
#include <unordered_map>
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <filesystem>
#include <stdexcept>

struct Atom {
    int id;
    std::string name;
    std::string atom_type;
    double x, y, z;
    double charge;
};

struct Bond {
    int atom_id;
    int atom1;
    int atom2;
    std::string bond_type;
};

struct VdwPair {
    double r_star;
    double epsilon;
};

struct EnergyResults {
    double energy = 0.0;
    int pairs_used = 0;
    int pairs_missing = 0;
};


// Extract atom coordinates from the MOL2 file
std::vector<Atom> ExtractCoordinates(std::string file_path) {

    std::ifstream file(file_path);

    if (!file.is_open()) {
        throw std::runtime_error("Error: Could not open MOL2 file.");
    }

    std::vector<Atom> atoms;
    std::string line;
    bool reading_atoms = false;

    while (std::getline(file, line)) {

        if (line == "@<TRIPOS>ATOM") {
            reading_atoms = true;
            continue;
        }

        if (line == "@<TRIPOS>BOND") {
            break;
        }

        if (!reading_atoms) {
            continue;
        }

        std::istringstream lineStream(line);

        Atom current_atom;

        if (lineStream >> current_atom.id
                       >> current_atom.name
                       >> current_atom.x
                       >> current_atom.y
                       >> current_atom.z
                       >> current_atom.atom_type) {

            atoms.push_back(current_atom);
        }
    }

    return atoms;
}


// Extract bond information from the MOL2 file
std::vector<Bond> ExtractBondInfo(std::string file_path) {

    std::ifstream file(file_path);

    if (!file.is_open()) {
        throw std::runtime_error("Error: Could not open MOL2 file.");
    }

    std::vector<Bond> bonds;
    std::string line;
    bool reading_bonds = false;

    while (std::getline(file, line)) {

        if (line == "@<TRIPOS>BOND") {
            reading_bonds = true;
            continue;
        }

        if (line == "@<TRIPOS>SUBSTRUCTURE") {
            break;
        }

        if (!reading_bonds) {
            continue;
        }

        std::istringstream lineStream(line);

        Bond current_bond;

        if (lineStream >> current_bond.atom_id
                       >> current_bond.atom1
                       >> current_bond.atom2
                       >> current_bond.bond_type) {

            bonds.push_back(current_bond);
        }
    }

    return bonds;
}


// Build a map of neighboring atoms
std::unordered_map<int, std::vector<int>>
BuildAdjacencyList(const std::vector<Bond>& bonds) {

    std::unordered_map<int, std::vector<int>> adjacency;

    for (const auto& bond : bonds) {
        adjacency[bond.atom1].push_back(bond.atom2);
        adjacency[bond.atom2].push_back(bond.atom1);
    }

    return adjacency;
}


// Determine whether two atoms are separated by one or two bonds
bool IsOneTwoOrOneThree(
    int atom1,
    int atom2,
    const std::unordered_map<int, std::vector<int>>& adjacency) {

    auto first = adjacency.find(atom1);

    if (first == adjacency.end()) {
        return false;
    }

    for (int neighbor : first->second) {

        // Directly bonded atoms (1-2)
        if (neighbor == atom2) {
            return true;
        }

        // Atoms separated by two bonds (1-3)
        auto second = adjacency.find(neighbor);

        if (second != adjacency.end()) {

            if (std::find(second->second.begin(),
                          second->second.end(),
                          atom2) != second->second.end()) {

                return true;
            }
        }
    }

    return false;
}


// Calculate the distance between two atoms
double Distance(const Atom& a, const Atom& b) {

    double dx = a.x - b.x;
    double dy = a.y - b.y;
    double dz = a.z - b.z;

    return std::sqrt(dx * dx + dy * dy + dz * dz);
}


// Store atom pairs in a consistent order
std::pair<int, int> MakePairKey(int atom1, int atom2) {

    if (atom1 > atom2) {
        std::swap(atom1, atom2);
    }

    return {atom1, atom2};
}


// Extract van der Waals parameters from the OPTIMOL report
std::map<std::pair<int, int>, VdwPair>
ExtractVdwParameters(std::string molecule,
                     std::string report_path) {

    std::ifstream file(report_path);

    if (!file.is_open()) {
        throw std::runtime_error("Error: Could not open force field report.");
    }

    std::cout << "Molecule name: " << molecule << std::endl;

    std::string line;

    bool found_molecule = false;
    bool reading_vdw = false;

    std::map<std::pair<int, int>, VdwPair> parameters;

    while (std::getline(file, line)) {

        // Find the correct molecule section
        if (line.find("New Structure Name/Conformational Index:")
            != std::string::npos) {

            std::size_t position = line.find(":");
            std::string name = line.substr(position + 1);

            // Remove leading/trailing spaces
            name.erase(0, name.find_first_not_of(" \t"));
            name.erase(name.find_last_not_of(" \t") + 1);

            if (found_molecule) {
                break;
            }

            if (name == molecule) {
                found_molecule = true;
            }

            continue;
        }

        if (!found_molecule) {
            continue;
        }

        // Find the significant nonbonded interaction table
        if (line.find("SIGNIFICANT NONBONDED INTERACTIONS")
            != std::string::npos) {

            reading_vdw = true;
            continue;
        }

        if (!reading_vdw) {
            continue;
        }

        // Stop reading when the interaction table ends
        if (line.find("OPTIMOL-ANALYZE>") != std::string::npos) {
            break;
        }

        std::istringstream iss(line);

        std::string name1, id1_text;
        std::string name2, id2_text;

        double r, vdw, erep, eattr, eq;
        double r_star, epsilon;

        if (iss >> name1 >> id1_text
                >> name2 >> id2_text
                >> r >> vdw >> erep >> eattr >> eq
                >> r_star >> epsilon) {

            // Atom IDs are written in the report as #1, #2, etc.
            if (id1_text.size() > 1 &&
                id2_text.size() > 1 &&
                id1_text[0] == '#' &&
                id2_text[0] == '#') {

                int id1 = std::stoi(id1_text.substr(1));
                int id2 = std::stoi(id2_text.substr(1));

                parameters[MakePairKey(id1, id2)] = {
                    r_star,
                    epsilon
                };
            }
        }
    }

    if (!found_molecule) {
        throw std::runtime_error(
            "Could not find molecule in the OPTIMOL report: " + molecule
        );
    }

    if (parameters.empty()) {
        throw std::runtime_error(
            "No van der Waals parameters found for molecule: " + molecule
        );
    }

    return parameters;
}


// MMFF94 buffered 14-7 van der Waals energy equation
double VdwEnergy(double r, double r_star, double epsilon) {

    double ratio =
        (1.07 * r_star) / (r + 0.07 * r_star);

    double r7 = std::pow(r, 7);
    double rstar7 = std::pow(r_star, 7);

    double energy =
        epsilon * std::pow(ratio, 7) *
        ((1.12 * rstar7) / (r7 + 0.12 * rstar7) - 2.0);

    return energy;
}


// Calculate the total van der Waals energy of the molecule
EnergyResults CalculateVdwEnergy(
    const std::vector<Atom>& atoms,
    const std::vector<Bond>& bonds,
    const std::map<std::pair<int, int>, VdwPair>& parameters) {

    EnergyResults results;

    auto adjacency = BuildAdjacencyList(bonds);

    for (std::size_t i = 0; i < atoms.size(); i++) {

        for (std::size_t j = i + 1; j < atoms.size(); j++) {

            const Atom& a = atoms[i];
            const Atom& b = atoms[j];

            // Skip 1-2 and 1-3 bonded interactions
            if (IsOneTwoOrOneThree(a.id, b.id, adjacency)) {
                continue;
            }

            double r = Distance(a, b);

            if (r <= 0.0) {
                throw std::runtime_error(
                    "Two atoms have zero separation."
                );
            }

            auto key = MakePairKey(a.id, b.id);

            // Look up the pair-specific MMFF94 parameters
            auto parameter = parameters.find(key);

            if (parameter == parameters.end()) {
                results.pairs_missing++;
                continue;
            }

            double r_star = parameter->second.r_star;
            double epsilon = parameter->second.epsilon;

            results.energy += VdwEnergy(r, r_star, epsilon);
            results.pairs_used++;
        }
    }

    return results;
}


// ------------------------------------------------------------
// HARD-CODED TEST MOLECULES
// ------------------------------------------------------------

// Build a simple chain of atoms for testing
std::vector<Atom> BuildTestAtoms(int number_of_atoms) {

    std::vector<Atom> atoms;

    for (int i = 0; i < number_of_atoms; i++) {

        Atom atom;

        atom.id = i + 1;
        atom.name = "C" + std::to_string(i + 1);
        atom.atom_type = "C";
        atom.x = 4.0 * i / (number_of_atoms - 1);
        atom.y = 0.0;
        atom.z = 0.0;
        atom.charge = 0.0;

        atoms.push_back(atom);
    }

    return atoms;
}


// Build a chain of connected atoms
std::vector<Bond> BuildTestBonds(int number_of_atoms) {

    std::vector<Bond> bonds;

    for (int i = 1; i < number_of_atoms; i++) {

        Bond bond;

        bond.atom_id = i;
        bond.atom1 = i;
        bond.atom2 = i + 1;
        bond.bond_type = "1";

        bonds.push_back(bond);
    }

    return bonds;
}


// Create test parameters for all eligible nonbonded pairs
std::map<std::pair<int, int>, VdwPair>
BuildTestParameters(const std::vector<Atom>& atoms,
                    const std::vector<Bond>& bonds) {

    std::map<std::pair<int, int>, VdwPair> parameters;

    auto adjacency = BuildAdjacencyList(bonds);

    for (std::size_t i = 0; i < atoms.size(); i++) {

        for (std::size_t j = i + 1; j < atoms.size(); j++) {

            int id1 = atoms[i].id;
            int id2 = atoms[j].id;

            if (IsOneTwoOrOneThree(id1, id2, adjacency)) {
                continue;
            }

            // All test pairs have R* = 4.0 and epsilon = 0 initially
            parameters[MakePairKey(id1, id2)] = {4.0, 0.0};
        }
    }

    // Give the terminal atom pair a nonzero epsilon value
    // Their distance is exactly 4.0, equal to R*
    int last_atom = static_cast<int>(atoms.size());

    parameters[MakePairKey(1, last_atom)] = {4.0, 0.25};

    return parameters;
}


// Run a hard-coded test and compare against the expected energy
void RunVdwTest(std::string test_name, int number_of_atoms) {

    std::cout << "\n------------------------------------\n";
    std::cout << test_name << std::endl;
    std::cout << "------------------------------------\n";

    std::vector<Atom> atoms =
        BuildTestAtoms(number_of_atoms);

    std::vector<Bond> bonds =
        BuildTestBonds(number_of_atoms);

    auto parameters =
        BuildTestParameters(atoms, bonds);

    EnergyResults result =
        CalculateVdwEnergy(atoms, bonds, parameters);

    // At r = R*, the buffered 14-7 energy is -epsilon
    const double expected_energy = -0.25;
    const double tolerance = 1e-10;

    std::cout << std::fixed << std::setprecision(8);

    std::cout << "Number of atoms: "
              << number_of_atoms << std::endl;

    std::cout << "Calculated energy: "
              << result.energy << " kcal/mol" << std::endl;

    std::cout << "Expected energy:   "
              << expected_energy << " kcal/mol" << std::endl;

    std::cout << "Pairs used: "
              << result.pairs_used << std::endl;

    if (std::abs(result.energy - expected_energy) < tolerance) {
        std::cout << "TEST PASSED" << std::endl;
    }
    else {
        std::cout << "TEST FAILED" << std::endl;
    }
}

int main(int argc, char* argv[]) {

    try {

        if (argc < 3) {
            std::cout << "Usage:\n";
            std::cout << "./vdw <molecule_name> <mol2_file> "
                         "[lookup_file]\n";
            return 1;
        }

        std::string molecule_name = argv[1];
        std::string atoms_file_path = argv[2];

        std::string report_path = "fconstant_lookup.txt";

        if (argc >= 4) {
            report_path = argv[3];
        }

        std::cout << std::fixed << std::setprecision(6);

        std::cout << "Molecule: "
                  << molecule_name << std::endl;

        // Read atom coordinates
        std::vector<Atom> atoms =
            ExtractCoordinates(atoms_file_path);

        // Read bond connectivity
        std::vector<Bond> bonds =
            ExtractBondInfo(atoms_file_path);

        // Extract molecule-specific VDW parameters
        auto parameters =
            ExtractVdwParameters(molecule_name, report_path);

        // Calculate VDW energy
        EnergyResults result =
            CalculateVdwEnergy(atoms, bonds, parameters);

        std::cout << "\n====================================\n";
        std::cout << "MOLECULE VAN DER WAALS ENERGY\n";
        std::cout << "====================================\n";

        std::cout << "Molecule: "
                  << molecule_name << std::endl;

        std::cout << "Number of atoms: "
                  << atoms.size() << std::endl;

        std::cout << "Number of parameter pairs loaded: "
                  << parameters.size() << std::endl;

        std::cout << "Van der Waals Energy: "
                  << result.energy << " kcal/mol\n";

        std::cout << "Pairs used: "
                  << result.pairs_used << std::endl;

        std::cout << "Pairs without parameters: "
                  << result.pairs_missing << std::endl;

        if (result.pairs_missing > 0) {
            std::cout << "\nWARNING: Some eligible atom pairs "
                         "were not included.\n";

            std::cout << "The OPTIMOL report only lists significant "
                         "nonbonded interactions.\n";
        }

    }
    catch (const std::exception& error) {

        std::cerr << "Error: "
                  << error.what() << std::endl;

        return 1;
    }

    return 0;
}
