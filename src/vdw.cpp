
#include "mmff94.hpp"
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


std::map<std::pair<int, int>, VdwPair>
ExtractVdwParameters(std::string file_path,
                     std::string report_path) {

    // Extract molecular information using existing functions
    std::vector<Atom> atoms = ExtractCoordinates(file_path);
    std::vector<Bond> bonds = ExtractBondInfo(file_path);

    auto adjacency = BuildAdjacencyList(bonds);

    // Extract MMFF94 atom types using existing stretch function
    BendStretchingData data = Stretch_ExtractConstantsData(
        file_path, report_path, "bondstretching"
    );

    // Map atom names to numerical MMFF94 atom types
    std::map<std::string, int> atom_types;

    for (const auto& [names, types] : data.atom_types) {

        if (names.size() != types.size()) {
            throw std::runtime_error("Atom type count mismatch");
        }

        for (size_t i = 0; i < names.size(); i++) {

            auto [it, inserted] =
                atom_types.emplace(names[i], types[i]);

            if (!inserted && it->second != types[i]) {
                throw std::runtime_error(
                    "Inconsistent atom type: " + names[i]
                );
            }
        }
    }

    // Local struct for atomic VDW parameters
    struct VdwAtomicParameters {
        double alpha;
        double N;
        double A;
        double G;
        char DA;
    };

    // Extract atomic VDW parameters
    std::ifstream file("mmffvdw.par");

    if (!file.is_open()) {
        throw std::runtime_error(
            "Could not open mmffvdw.par"
        );
    }

    std::map<int, VdwAtomicParameters> atomic_parameters;

    std::string line;

    while (std::getline(file, line)) {

        std::istringstream iss(line);

        int type;
        VdwAtomicParameters p{};

        if (iss >> type
                >> p.alpha
                >> p.N
                >> p.A
                >> p.G
                >> p.DA) {

            atomic_parameters[type] = p;
        }
    }

    // Initialize pair-specific parameter map
    std::map<std::pair<int, int>, VdwPair> parameters;

    for (size_t i = 0; i < atoms.size(); i++) {

        for (size_t j = i + 1; j < atoms.size(); j++) {

            const Atom& a = atoms[i];
            const Atom& b = atoms[j];

            // Reuse existing nonbonded exclusion function
            if (IsOneTwoOrOneThree(a.id, b.id, adjacency)) {
                continue;
            }

            // Retrieve numerical MMFF94 atom types
            int type1 = atom_types.at(a.name);
            int type2 = atom_types.at(b.name);

            // Retrieve atomic VDW parameters
            const auto& p1 = atomic_parameters.at(type1);
            const auto& p2 = atomic_parameters.at(type2);

            // Calculate individual atomic radii
            double Ri = p1.A * std::pow(p1.alpha, 0.25);
            double Rj = p2.A * std::pow(p2.alpha, 0.25);

            // Calculate combined radius
            double gamma = (Ri - Rj) / (Ri + Rj);

            double r_star = 0.5 * (Ri + Rj);

            if (p1.DA != 'D' && p2.DA != 'D') {

                r_star *= 1.0 + 0.2 *
                    (1.0 - std::exp(-12.0 * gamma * gamma));
            }

            // Calculate epsilon
            double epsilon =
                (181.16 * p1.G * p2.G *
                 p1.alpha * p2.alpha) /
                (
                    (std::sqrt(p1.alpha / p1.N) +
                     std::sqrt(p2.alpha / p2.N)) *
                    std::pow(r_star, 6)
                );

            // Hydrogen bond donor-acceptor scaling
            if ((p1.DA == 'D' && p2.DA == 'A') ||
                (p1.DA == 'A' && p2.DA == 'D')) {

                r_star *= 0.8;
                epsilon *= 0.5;
            }

            // Store calculated parameters
            parameters[MakePairKey(a.id, b.id)] = {
                r_star,
                epsilon
            };
        }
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
                std::cout << "Missing VDW pair: "
              << a.name << " #" << a.id << " - "
              << b.name << " #" << b.id
              << " | Distance: " << r << "\n";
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
