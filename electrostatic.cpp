
#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <map>
#include <unordered_map>
#include <unordered_set>
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <stdexcept>
#include <string>
#include <queue>
#include <unordered_map>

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

struct LookupCharge {
    std::string atom_name;
    double charge;
};

struct EnergyResults {
    double energy = 0.0;
    int pair_count = 0;
};

// Read atom coordinates and partial charges from a MOL2 file.
std::vector<Atom> ExtractCoordinates(const std::string& filename) {
    std::ifstream file(filename);

    if (!file.is_open()) {
        throw std::runtime_error("Could not open MOL2 file: " + filename);
    }

    std::vector<Atom> atoms;
    std::string line;
    bool reading_atoms = false;

    while (std::getline(file, line)) {
        if (line.find("@<TRIPOS>ATOM") != std::string::npos) {
            reading_atoms = true;
            continue;
        }

        if (line.find("@<TRIPOS>") != std::string::npos) {
            if (reading_atoms) {
                break;
            }
        }

        if (!reading_atoms || line.empty()) {
            continue;
        }

        std::stringstream ss(line);

        std::vector<std::string> fields;
        std::string field;

        while (ss >> field) {
            fields.push_back(field);
        }

        if (fields.size() < 6) {
            continue;
        }

        Atom atom;

        atom.id = std::stoi(fields[0]);
        atom.name = fields[1];
        atom.x = std::stod(fields[2]);
        atom.y = std::stod(fields[3]);
        atom.z = std::stod(fields[4]);
        atom.atom_type = fields[5];

        // The charge will be loaded from fconstant_lookup.txt later.
        atom.charge = 0.0;

        atom.charge = std::stod(fields.back());

        atoms.push_back(atom);
    }

    if (atoms.empty()) {
        throw std::runtime_error("No atoms found in MOL2 file.");
    }

    return atoms;
}

// Read bond information from a MOL2 file.
std::vector<Bond> ExtractBondInfo(const std::string& filename) {
    std::ifstream file(filename);

    if (!file.is_open()) {
        throw std::runtime_error("Could not open MOL2 file: " + filename);
    }

    std::vector<Bond> bonds;
    std::string line;
    bool reading_bonds = false;

    while (std::getline(file, line)) {
        if (line.find("@<TRIPOS>BOND") != std::string::npos) {
            reading_bonds = true;
            continue;
        }

        if (line.find("@<TRIPOS>") != std::string::npos) {
            if (reading_bonds) {
                break;
            }
        }

        if (!reading_bonds || line.empty()) {
            continue;
        }

        std::stringstream ss(line);

        Bond bond;

        if (ss >> bond.atom_id >> bond.atom1 >> bond.atom2 >> bond.bond_type) {
            bonds.push_back(bond);
        }
    }

    return bonds;
}

std::unordered_map<int, LookupCharge> ExtractLookupCharges(
    const std::string& filename,
    const std::string& molecule_name
) {
    std::ifstream file(filename);

    if (!file.is_open()) {
        throw std::runtime_error(
            "Could not open lookup file: " + filename
        );
    }

    std::unordered_map<int, LookupCharge> charges;

    std::string line;
    std::string current_molecule;

    bool reading_charges = false;
    bool found_molecule = false;

    while (std::getline(file, line)) {

        // Identify the beginning of a new molecule section.
        size_t position = line.find(
            "New Structure Name/Conformational Index:"
        );

        if (position != std::string::npos) {
            current_molecule = line.substr(position +
                std::string("New Structure Name/Conformational Index:").length());

            current_molecule.erase(
                0, current_molecule.find_first_not_of(" \t")
            );

            reading_charges = false;
            found_molecule = (current_molecule == molecule_name);
            continue;
        }

        // Handle the first molecule in the lookup file.
        position = line.find("Structure Name:");

        if (position != std::string::npos &&
            line.find("New Structure Name") == std::string::npos) {

            current_molecule = line.substr(
                position + std::string("Structure Name:").length()
            );

            current_molecule.erase(
                0, current_molecule.find_first_not_of(" \t")
            );

            reading_charges = false;
            found_molecule = (current_molecule == molecule_name);
            continue;
        }

        if (!found_molecule) {
            continue;
        }

        // Find the partial charge section.
        if (line.find("OPTIMOL-LIST>") != std::string::npos) {

            if (line.find("# char") != std::string::npos &&
                line.find("# fchar") == std::string::npos) {

                reading_charges = true;
            } else {
                reading_charges = false;
            }

            continue;
        }

        if (!reading_charges) {
            continue;
        }

        // Each atom is listed as:
        // atom_name  #atom_id  charge
        std::stringstream ss(line);

        std::vector<std::string> fields;
        std::string field;

        while (ss >> field) {
            fields.push_back(field);
        }

        for (size_t i = 0; i + 2 < fields.size(); i++) {

            if (!fields[i + 1].empty() &&
                fields[i + 1][0] == '#') {

                LookupCharge entry;

                entry.atom_name = fields[i];
                entry.charge = std::stod(fields[i + 2]);

                int atom_id = std::stoi(fields[i + 1].substr(1));

                charges[atom_id] = entry;
            }
        }
    }

    if (charges.empty()) {
        throw std::runtime_error(
            "Could not find partial charges for molecule: " +
            molecule_name
        );
    }

    return charges;
}

void ApplyLookupCharges(
    std::vector<Atom>& atoms,
    const std::unordered_map<int, LookupCharge>& charges
) {
    for (auto& atom : atoms) {

        auto it = charges.find(atom.id);

        if (it == charges.end()) {
            throw std::runtime_error(
                "No lookup charge found for atom ID: " +
                std::to_string(atom.id)
            );
        }

        // Make sure the atom names match.
        if (atom.name != it->second.atom_name) {
            throw std::runtime_error(
                "Atom name mismatch for atom ID " +
                std::to_string(atom.id) +
                ". MOL2: " + atom.name +
                ", Lookup: " + it->second.atom_name
            );
        }

        atom.charge = it->second.charge;
    }
}

// Build an adjacency list using atom IDs.
std::unordered_map<int, std::vector<int>> BuildAdjacencyList(
    const std::vector<Bond>& bonds
) {
    std::unordered_map<int, std::vector<int>> adjacency;

    for (const auto& bond : bonds) {
        adjacency[bond.atom1].push_back(bond.atom2);
        adjacency[bond.atom2].push_back(bond.atom1);
    }

    return adjacency;
}

// Exclude atoms separated by one or two bonds.
// This means 1-2 and 1-3 interactions are not included.
bool IsOneTwoOrOneThree(
    int atom1,
    int atom2,
    const std::unordered_map<int, std::vector<int>>& adjacency
) {
    auto it = adjacency.find(atom1);

    if (it == adjacency.end()) {
        return false;
    }

    // Check whether the atoms are directly bonded (1-2).
    for (int neighbor : it->second) {
        if (neighbor == atom2) {
            return true;
        }
    }

    // Check whether the atoms are separated by two bonds (1-3).
    for (int neighbor : it->second) {
        auto second_it = adjacency.find(neighbor);

        if (second_it == adjacency.end()) {
            continue;
        }

        for (int second_neighbor : second_it->second) {
            if (second_neighbor == atom2) {
                return true;
            }
        }
    }

    return false;
}

bool IsOneFour(int atom1, int atom2,
               const std::unordered_map<int, std::vector<int>>& adjacency) {
    std::unordered_map<int, int> distance;
    std::queue<int> q;

    distance[atom1] = 0;
    q.push(atom1);

    while (!q.empty()) {
        int current = q.front();
        q.pop();

        if (distance[current] == 3) {
            continue;
        }

        for (int neighbor : adjacency.at(current)) {
            if (distance.find(neighbor) == distance.end()) {
                distance[neighbor] = distance[current] + 1;
                q.push(neighbor);
            }
        }
    }

    return distance.find(atom2) != distance.end() &&
           distance[atom2] == 3;
}

// Calculate the distance between two atoms.
double Distance(const Atom& a, const Atom& b) {
    double dx = a.x - b.x;
    double dy = a.y - b.y;
    double dz = a.z - b.z;

    return std::sqrt(dx * dx + dy * dy + dz * dz);
}

// MMFF94 buffered Coulomb electrostatic energy.
double ElectrostaticEnergy(
    double charge1,
    double charge2,
    double distance,
    double dielectric = 1.0
) {
    const double COULOMB_CONSTANT = 332.0716;
    const double BUFFER = 0.05;

    if (distance <= 0.0) {
        throw std::runtime_error("Invalid distance between atoms.");
    }

    if (dielectric <= 0.0) {
        throw std::runtime_error("Dielectric constant must be positive.");
    }

    return (COULOMB_CONSTANT * charge1 * charge2) /
           (dielectric * (distance + BUFFER));
}

// Calculate the total electrostatic energy for a molecule.
EnergyResults CalculateElectrostaticEnergy(
    const std::vector<Atom>& atoms,
    const std::vector<Bond>& bonds,
    double dielectric = 1.0
) {
    auto adjacency = BuildAdjacencyList(bonds);

    EnergyResults results;

    for (size_t i = 0; i < atoms.size(); i++) {
        for (size_t j = i + 1; j < atoms.size(); j++) {

            const Atom& atom1 = atoms[i];
            const Atom& atom2 = atoms[j];

            // Skip 1-2 and 1-3 atom pairs.
            if (IsOneTwoOrOneThree(
                atom1.id,
                atom2.id,
                adjacency
            )) {
                continue;
            }

            double distance = Distance(atom1, atom2);

            double energy = ElectrostaticEnergy(
                atom1.charge,
                atom2.charge,
                distance,
                dielectric
            );

            double scale = 1.0;

            // MMFF94 scales 1-4 electrostatic interactions by 0.75
            if (IsOneFour(atom1.id, atom2.id, adjacency)) {
                scale = 0.75;
            }

            results.energy += scale * ElectrostaticEnergy(
                atom1.charge,
                atom2.charge,
                distance,
                dielectric
            );
        }
    }

    return results;
}

// Create a hard-coded test molecule with a linear chain of atoms.
std::vector<Atom> BuildTestAtoms(int number_of_atoms) {
    std::vector<Atom> atoms;

    for (int i = 0; i < number_of_atoms; i++) {
        Atom atom;

        atom.id = i + 1;
        atom.name = "C" + std::to_string(i + 1);
        atom.atom_type = "C.3";

        atom.x = 4.0 * i / (number_of_atoms - 1);
        atom.y = 0.0;
        atom.z = 0.0;

        // All atoms are neutral except the two terminal atoms.
        atom.charge = 0.0;

        if (i == 0) {
            atom.charge = 1.0;
        }

        if (i == number_of_atoms - 1) {
            atom.charge = -1.0;
        }

        atoms.push_back(atom);
    }

    return atoms;
}

// Connect the test atoms into a linear chain.
std::vector<Bond> BuildTestBonds(int number_of_atoms) {
    std::vector<Bond> bonds;

    for (int i = 0; i < number_of_atoms - 1; i++) {
        Bond bond;

        bond.atom_id = i + 1;
        bond.atom1 = i + 1;
        bond.atom2 = i + 2;
        bond.bond_type = "1";

        bonds.push_back(bond);
    }

    return bonds;
}

// Run a hard-coded test and compare against the expected result.
void RunElectrostaticTest(
    const std::string& test_name,
    int number_of_atoms
) {
    auto atoms = BuildTestAtoms(number_of_atoms);
    auto bonds = BuildTestBonds(number_of_atoms);

    const double dielectric = 1.0;

    EnergyResults results = CalculateElectrostaticEnergy(
        atoms,
        bonds,
        dielectric
    );

    // Only the two terminal atoms have nonzero charges.
    // Their distance is 4.0 Angstroms.
    const double expected_energy =
        (332.0716 * 1.0 * -1.0) /
        (dielectric * (4.0 + 0.05));

    const double tolerance = 1e-8;

    std::cout << "\n" << test_name << "\n";
    std::cout << "Number of atoms: " << number_of_atoms << "\n";
    std::cout << "Calculated energy: "
              << results.energy << " kcal/mol\n";
    std::cout << "Expected energy:   "
              << expected_energy << " kcal/mol\n";

    if (std::abs(results.energy - expected_energy) < tolerance) {
        std::cout << "TEST PASSED\n";
    } else {
        std::cout << "TEST FAILED\n";
    }
}

int main(int argc, char* argv[]) {
    try {
        std::cout << std::fixed << std::setprecision(8);

        // Require a molecule name and its MOL2 file.
        if (argc < 3) {
            std::cout << "Usage:\n";
            std::cout << "./electrostatic <molecule_name> <mol2_file> "
                      << "[lookup_file] [dielectric]\n";
            return 1;
        }

        std::string molecule_name = argv[1];
        std::string mol2_file = argv[2];

        // Default lookup filename.
        std::string lookup_file = "fconstant_lookup.txt";

        if (argc >= 4) {
            lookup_file = argv[3];
        }

        // Default dielectric constant.
        double dielectric = 1.0;

        if (argc >= 5) {
            dielectric = std::stod(argv[4]);
        }

        std::cout << "Molecule: " << molecule_name << "\n";

        // Read coordinates and atom information from MOL2.
        auto atoms = ExtractCoordinates(mol2_file);

        // Read molecular connectivity from MOL2.
        auto bonds = ExtractBondInfo(mol2_file);

        // Extract the partial charges for the requested molecule.
        auto charges = ExtractLookupCharges(
            lookup_file,
            molecule_name
        );

        // Assign lookup charges to the corresponding MOL2 atoms.
        ApplyLookupCharges(atoms, charges);

        std::cout << "Successfully loaded "
                  << charges.size()
                  << " partial charges.\n";

        // Calculate total electrostatic energy.
        EnergyResults results = CalculateElectrostaticEnergy(
            atoms,
            bonds,
            dielectric
        );

        std::cout << "\nElectrostatic Energy Results\n";
        std::cout << "----------------------------\n";
        std::cout << "Molecule: " << molecule_name << "\n";
        std::cout << "Number of atoms: " << atoms.size() << "\n";
        std::cout << "Number of atom pairs included: "
                  << results.pair_count << "\n";
        std::cout << "Dielectric constant: " << dielectric << "\n";
        std::cout << "Total electrostatic energy: "
                  << results.energy << " kcal/mol\n";
    }
    catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }

    return 0;
}