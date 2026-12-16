#pragma once

#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <map>
#include <unordered_map>
#include <armadillo> 


//Included structs for files
struct Meta{
    std::string mol_id;
    int num_atoms;
    int num_bonds;
};

struct Atom{
    int id;
    std::string name;
    std::string atom_type;
    double x, y, z;
    double charge;
};

//two bonds because we only deal with one PAIR bond interaction at a time
struct Bond {
    int atom_id;
    int atom1;
    int atom2;
    std::string bond_type;
};

//Vector3D struct for displacement functions
struct Vector3D {
    double x, y, z;
};

struct LookupCharge {
    std::string atom_name;
    double charge;
};


//struct used to assemble atom types -> parameter/force constant mappings
struct ForceFieldData {
    std::map<std::vector<std::string>, std::vector<int>> atom_types;
    std::map<std::vector<int>, std::vector<double>> force_constants;
};


//struct for BendStretching Data
struct BendStretchingData {
    std::map<std::vector<std::string>, std::vector<int>> atom_types;
    std::map<std::vector<std::string>, std::vector<double>> parameters;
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

struct Elec_EnergyResults {
    double energy = 0.0;
    int pair_count = 0;
};

//Golden section search to look for optimal stepsize
struct Bracket{
    double xleft;
    double xright;
};

//-------------------------------------------------------------------------
/* functions used to represent atoms as displacement vectors and obtain norm vectors for calculations */
Vector3D Displacement(const Atom&a, const Atom& b);
Vector3D CrossProduct(const Vector3D&a, const Vector3D& b);
double DotProduct(const Vector3D& a, Vector3D& b);
double Magnitude( const Vector3D& v);

/* functions used to extract atomic coordinate, molecule metadata, and bond config info */
std::vector<Atom> ExtractCoordinates(std::string file_path);
std::vector<Meta> ExtractMetaInfo(std::string file_path);
std::vector<Bond> ExtractBondInfo(std::string file_path);

/* function that represents atoms as a graph in adjacency list style format */
std::unordered_map<int, std::vector<int>> BuildAdjacencyList(const std::vector<Bond>& bonds);

/*function that uses fconstant_lookup.txt to create atomtype to parameter/forceconstant mapping dictionary */
ForceFieldData ExtractConstantsData(std::string file_path,std::string force_const, std::string energyfunction);

/* 
function that uses ForceFieldData mapping to check whether an atom 
sequence (or its reverse) exist and returns forceconstants  as a vector of doubles
*/
std::vector<double> ForceConstants(ForceFieldData data, std::vector<std::string> input);


// STRETCH ENERGY -----------------------------------------------------------------------------------------
double Euclidean(const Vector3D& v1, const Vector3D& v2);
double StretchEnergy(double k, double i, Vector3D v1, Vector3D v2);
BendStretchingData Stretch_ExtractConstantsData(std::string file_path,std::string force_const, std::string energyfunction);
double CalculateStretchEnergy(std::vector<Bond> bonds, std::vector<Atom> atoms, std::string file_path, std::string force_const);


// BEND ENERGY -----------------------------------------------------------------------------------------
Vector3D BondVector(const Atom& a1, const Atom& a2);
double BondAngle(Atom i, Atom j, Atom k);
double BendEnergy(double k, double theta);
double CubicBendEnergy(double k, double ideal, double theta);
double LinearBendEnergy(double k, double theta);
std::vector<std::array<int,3>> BuildBends(std::unordered_map<int, std::vector<int>> adjacency);
double CalculateBendEnergy(std::vector<std::array<int,3>> bends, std::vector<Atom> atoms, std::string file_path, std::string force_const);
BendStretchingData BendExtractConstantsData(std::string file_path, std::string force_const, std::string energyfunction);


// OUT-OF-PLANE ENERGY -----------------------------------------------------------------------------------------
/* Calculates the out-of-plane angle of a given set of atoms*/
double CalculateOutOfPlaneAngle(const Atom& i, const Atom& j, const Atom& k, const Atom& l);

/* OutofPlane energy formula*/
double OutOfPlaneEnergyFormula(double chi_degrees, double koop);

/* Function that calculates the Out of Plane energy */
double OutofPlaneEnergy (std::vector<Atom> atoms,
                       std::unordered_map<int, 
                       std::vector<int>> adjacency, 
                       std::string file_path, 
                       std::string force_const);

// TORSION ENERGY -----------------------------------------------------------------------------------------

//function that builds valid torsion sequence about a central bond
std::vector<std::array<int,4>> BuildTorsions (std::vector<Bond> bonds, std::unordered_map<int, std::vector<int>> adjacency);

//calculates the dihedral angle bewteen two norm vectors
double CalculateDihedralAngle(Vector3D n1, Vector3D n2);

//formula to calculate Torsion Energy
double TorsionEnergyFormula(double phi, double V1, double V2, double V3);

//Calculates Torsion Energy
double CalculateTorsionalEnergy(std::vector<std::array<int,4>> torsions,
                                std::vector<Atom> atoms,
                                std::string file_path,
                                std::string force_const);


// STRETCH BENDING ENERGY -----------------------------------------------------------------------------------------
double StretchBendFormula(double delta_r_ij, double delta_r_kj, double delta_theta, double k_ijk, double k_kji);
std::vector<std::array<int,3>> StretchBendInteractions(std::unordered_map<int, std::vector<int>> adjacency);
double CalculateAngle(Vector3D b1, Vector3D b2);
BendStretchingData ExtractParamters(std::string file_path, std::string force_const, std::string energyfunction);
double StretchBendEnergyCalc(std::vector<Atom> atoms, std::vector<std::array<int,3>> stretchbends, std::string file_path, std::string force_const);

// VAN DER WAALS ENERGY -----------------------------------------------------------------------------------------
bool IsOneTwoOrOneThree(int atom1, int atom2, const std::unordered_map<int, std::vector<int>>& adjacency);
double Distance(const Atom& a, const Atom& b);
std::pair<int, int> MakePairKey(int atom1, int atom2);
std::map<std::pair<int, int>, VdwPair> ExtractVdwParameters(std::string file_path,std::string report_path);
double VdwEnergy(double r, double r_star, double epsilon);
EnergyResults CalculateVdwEnergy(const std::vector<Atom>& atoms, const std::vector<Bond>& bonds, const std::map<std::pair<int, int>, VdwPair>& parameters);

// ELECTROSTATIC INTERACTIONS ENERGY -----------------------------------------------------------------------------------------
std::vector<Atom> Elec_ExtractCoordinates(const std::string& filename);
std::unordered_map<int, std::vector<int>> Elec_BuildAdjacencyList(const std::vector<Bond>& bonds);
double ElectrostaticEnergy(double charge1,double charge2,double distance,double dielectric);
Elec_EnergyResults CalculateElectrostaticEnergy(const std::vector<Atom>& atoms,const std::vector<Bond>& bonds,double dielectric);
std::unordered_map<int, LookupCharge> ExtractLookupCharges(
    const std::string& filename,
    const std::string& molecule_name
);
void ApplyLookupCharges(
    std::vector<Atom>& atoms,
    const std::unordered_map<int, LookupCharge>& charges
);
bool E_IsOneTwoOrOneThree(
    int atom1,
    int atom2,
    const std::unordered_map<int, std::vector<int>>& adjacency
);





//Optimizer

double MMFF94_ENERGY(std::vector<Bond> bonds,
    std::vector<Atom> atoms,
    std::string atoms_file_path,
    std::string force_const);
arma::mat ExtractCoordinateMatrix(const std::vector<Atom>& atoms);
arma::mat CentralDifferenceForceMatrix(std::vector<Bond> bonds, std::vector<Atom> atoms,std::string file_path, std::string force_const);
double GoldenSectionSearch(Bracket bracket,
    std::vector<Bond> bonds,
    std::vector<Atom> atoms,
    arma::mat coordinates,
    arma::mat direction,
    std::string file_path,
    std::string force_const);

std::vector<Atom> SteepestDescent(bool goldensectionsearch,
    double stepsize, double threshold,
    std::vector<Bond> bonds,
    std::vector<Atom> atoms,
    arma::mat coordinates,
    std::string file_path,
    std::string force_const);

void SaveOptimizedGeometry(
const std::vector<Atom>& optimized_atoms,
const std::string& input_path,
const std::string& output_path);