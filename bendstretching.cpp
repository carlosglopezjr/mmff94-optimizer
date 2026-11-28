//#include "mmff94.hpp"
#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <map>
#include <unordered_map>
#include <unordered_set>




// Imports to delete once done with this function --------------------------------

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

std::vector<Atom> ExtractCoordinates(std::string file_path){
    /*
    This function extracts atomoic coordinates from mol2 file
    */
    std::ifstream file(file_path);

    if (!file.is_open()){
        throw std:: runtime_error("Error: Could not open the file.");
    }

    std::string line;

    //skips the first line
    for (int i = 0; i < 1; i++){
        if(!std::getline(file,line)){
            throw std::runtime_error("File is too short");
        }
    }

    std::map<int, std::string> element_map = {
    {1, "H"},
    {6, "C"},
    {7, "N"},
    {8, "O"},
    {9,"F"}
    };

    std::vector<Atom> atoms;
    bool reading_atoms = false;
  

    while (std::getline(file, line)) {

        //start reading when we reach ATOM 
        if (line == "@<TRIPOS>ATOM"){
            reading_atoms = true;
            continue;
        }

        //stop reading when we reach the BOND section
        if (line == "@<TRIPOS>BOND"){
            break;
        }

        if (!reading_atoms){
            continue;
        }

        //separate based on whitespace
        std::istringstream lineStream(line);

        Atom current_atom;
        if(lineStream >> current_atom.id
                      >> current_atom.name
                      >> current_atom.x
                      >> current_atom.y
                      >> current_atom.z
                      >> current_atom.atom_type){

        atoms.push_back(current_atom);
        }

    }
    file.close();

    return atoms;
}

std::vector<Meta> ExtractMetaInfo(std::string file_path){
    /*
    This function general information about your molecule from mol2 file
    */
    std::ifstream file(file_path);

    if (!file.is_open()){
        throw std:: runtime_error("Error: Could not open the file.");
    }


    std::vector<Meta> metas;
    std::string line;
  

    while (std::getline(file, line)) {

        //start reading when we reach ATOM 
        if (line == "@<TRIPOS>MOLECULE"){
            Meta current_meta;

            //next line contains the molecule ID
            std::getline(file, current_meta.mol_id);

            //following line contains atom/bond counts
            std::getline(file, line);

            std::istringstream lineStream(line);

            if(lineStream >> current_meta.num_atoms
                      >> current_meta.num_bonds){
            metas.push_back(current_meta);
            }

            break;
        }

    }
    file.close();

    return metas;
}

std::vector<Bond> ExtractBondInfo(std::string file_path){
    /*
    This function extracts specific bond information from mol2 file
    */
    std::ifstream file(file_path);

    if (!file.is_open()){
        throw std:: runtime_error("Error: Could not open the file.");
    }


    std::vector<Bond> bonds;
    std::string line;
    bool reading_atoms = false;
  

    while (std::getline(file, line)) {

        //start reading when we reach ATOM 
        if (line == "@<TRIPOS>BOND"){
            reading_atoms = true;
            continue;
        }

        //stop reading when we reach the BOND section
        if (line == "@<TRIPOS>SUBSTRUCTURE"){
            break;
        }

        if (!reading_atoms){
            continue;
        }


        std::istringstream lineStream(line);

        Bond current_bond;
        if(lineStream >> current_bond.atom_id
                    >> current_bond.atom1
                    >> current_bond.atom2
                    >> current_bond.bond_type){
        bonds.push_back(current_bond);
        }

    }
    file.close();

    return bonds;
}


//--------------------------------------------------------------------------
/*
In order to determint the Stretch Bending energy we have to do a few things beforehand
- 
*/

//Build adjacency list to determinine number of valid sequences of four bonded atoms to later calculate dihedral angles for each
std::unordered_map<int, std::vector<int>> BuildAdjacencyList(const std::vector<Bond>& bonds){
    std::unordered_map <int, std::vector<int>> adjacency;

    for (const auto& bond: bonds){
        adjacency[bond.atom1].push_back(bond.atom2);
        adjacency[bond.atom2].push_back(bond.atom1);
    }

    return adjacency;
}

//Determining dihedral angle from atomic coordinates ------------------
struct Vector3D {
    double x, y, z;
};

// function to build vectors between two atoms
Vector3D Displacement(const Atom&a, const Atom& b){
    return {
        b.x - a.x,
        b.y - a.y, 
        b.z - a.z
    };
}

//function to obtain perpendicular vector between two displacement vectors
Vector3D CrossProduct(const Vector3D&a, const Vector3D& b){
    return {
        a.y * b.z - a.z * b.y,
        a.z * b.x - a.x * b.z,
        a.x * b.y - a.y * b.x
    };
}

double DotProduct(const Vector3D& a, Vector3D& b){
    return a.x * b.x + a.y * b.y + a.z * b.z;
}

double Magnitude( const Vector3D& v){
    return std::sqrt(v.x * v.x + v.y * v.y + v.z * v.z);

}



// StretchBending equation from Merck paper

double StretchBendFormula(double delta_r_ij, double delta_r_kj, double delta_theta, double k_ijk, double k_kji){
    return 2.51210 * (k_ijk * delta_r_ij + k_kji * delta_r_kj) * delta_theta;
}


//Build vector of stetchbend interactions

std::vector<std::array<int,3>> StretchBendInteractions(std::unordered_map<int, std::vector<int>> adjacency){

    std::vector<std::array<int,3>> stretchbends;
    for(const auto& [central_atom, neighbors]: adjacency){
        if(neighbors.size() < 2) continue;

        for(size_t i = 0; i <neighbors.size(); i++){
            for(size_t j = i + 1; j < neighbors.size(); j++){
                int A = neighbors[i];
                int C = neighbors[j];

                stretchbends.push_back({A, central_atom, C});
            }

        }
    }
    //visualize whats in input
    std::cout << "This is whats in input: " << std::endl;
    for(auto& seq: stretchbends){
        for(auto& s: seq){
            std::cout << s << " ";
        }
        std::cout << "\n";
    }
    std::cout << "\n";
    std::cout << "\n";

    return stretchbends;
}

double CalculateAngle(Vector3D b1, Vector3D b2){
    double cos_theta = DotProduct(b1,b2) / (Magnitude(b1) * Magnitude(b2));
    cos_theta = std::clamp(cos_theta, -1.0, 1.0);

    double PI = 3.14159265358979323846;

    double theta = std::acos(cos_theta) * 180 /PI;

    return theta;

}

//Below is a function to lookup force constants based on atom_type 
struct BendStretchingData {
    std::map<std::vector<std::string>, std::vector<int>> atom_types;
    std::map<std::vector<std::string>, std::vector<double>> parameters;
};

BendStretchingData ExtractParamters(std::string file_path, std::string force_const, std::string energyfunction){
    /*
    This function constants based on atom type
    */

    // example file name test_molecules/01_simple/DMEOXA01.mol2
    std::ifstream file(force_const);
    if (!file.is_open()){
        throw std:: runtime_error("Error: Could not open the file.");
    }

    std::string line;

    //extract the molecule from the file_path
    std::string molecule = std::filesystem::path(file_path).stem().string();
    std::cout << "This is the molecule name: " << molecule << std::endl;


  
    //use while loops to get closer to target data table
    while (std::getline(file, line)) {

        //find molecule subsection
        if (line == " New Structure Name/Conformational Index: " + molecule){
            break;
        }
    }
    if (!file) {
    throw std::runtime_error("Molecule not found: " + molecule);
    }
    
    while (std::getline(file, line)){
        line.erase(std::remove(line.begin(), line.end(), ' '), line.end());
        std::transform(line.begin(), line.end(), line.begin(), [] (unsigned char c) {return std::tolower(c);});
        if(line == energyfunction){
            std::cout << line << " " << energyfunction << std::endl;
            break;
        }
    }

    //skip 4 lines, data starts at line 5
    for(int i = 0; i < 4; i ++){
        std::getline(file, line);
    }

    //initialize atom_type map

    std::map<std::vector<std::string>, std::vector<int>> atom_types;
    std::map <std::vector<std::string>, std::vector<double>> parameters;


    while(std::getline(file, line)){
        if (line.empty()){
            break;
        }
        std:: istringstream iss(line);

        std::vector<std::string> atoms;
        std::vector<int> types;
        std::string token;

        while (atoms.size() < 3&& iss >> token){
            if (token[0] == '#'){
                continue;
            }

            atoms.push_back(token);
        }
        for(auto& val: atoms){
            std::cout << val << " ";
        }
        std::cout << "\n";

        //Extract atom types, ignoring # annotations
        while (types.size() < 3 && iss >> token){
            if(token[0] == '#'){
                continue;
            }
            types.push_back(std::stoi(token));
            std::cout << line << std::endl;
            // std::cout <<"\n";
        }
        for(auto& type: types){
            std::cout << type << " ";
        }
        std::cout << "\n";

        std::vector<double> values;
        double value;
        while(iss >> value){
            values.push_back(value);
        }
        // for(auto& val: values){
        //     //std::cout << val << " ";
        // }
        // std::cout << "\n";

        atom_types[atoms] = types;
        //parameters[types] = Valence angle, Delta angle, DeltaR(i, j), Strain Energy, F Con I-J

        parameters[atoms] = {
                             values[1],
                             values[2],
                             values[3],
                             values[4],
                             values[5]
        };
    }
    return {atom_types,parameters};

}


void StretchBendEnergyCalc(std::vector<Atom> atoms, std::vector<std::array<int,3>> stretchbends, std::string file_path, std::string force_const){

    BendStretchingData data = ExtractParamters(file_path, force_const,"stretchbending");
    std::vector<double> parameters;
    std::vector<int> types;

    std::vector<double> rparameters;
    std::vector<int> rtypes;


    double energy = 0.0;
    //calculate angle for each strechbend config
    for(auto& group: stretchbends){

        const Atom& atom_i = atoms[group[0] - 1];
        const Atom& atom_j = atoms[group[1] - 1];
        const Atom& atom_k = atoms[group[2] - 1];

        //calculate displacement vectors
        Vector3D b1 = Displacement(atom_j, atom_i);
        Vector3D b2 = Displacement(atom_j, atom_k);

        //Calculate bond lengths
        double r_ij = Magnitude(b1);
        double r_kj = Magnitude(b2);

        //calculate the bond angle
        double theta = CalculateAngle(b1, b2);
        std::cout << "This is theta: " << theta << std::endl; 

        //extract equilibrium constants
        std::vector<std::string> input ={
            atoms[group[0] - 1].name,
            atoms[group[1] - 1].name,
            atoms[group[2] - 1].name
        };

        std::vector<std::string> rev_input(input.rbegin(), input.rend());

        //extract reference values
        //For original sequence
        parameters = data.parameters.at(input);

        //need to reverse sequence to capture rkj equilibrium bond length
        rparameters = data.parameters.at(rev_input);


        double ref_theta = parameters[0] - parameters[1];


        double delta_rij = parameters[2];
        double delta_rkj = rparameters[2];
        double delta_theta = theta - ref_theta;

        double k_ij = parameters[4];
        double k_kj = rparameters[4];
        


        for(auto& p: parameters){
            std::cout << p << " ";
        }
        std::cout << "\n";
        energy += StretchBendFormula(delta_rij, delta_rkj, delta_theta, k_ij, k_kj);
        //double StretchBendFormula(r_ij, r_kj, theta, )
    }
    std::cout << "This is energy: " << energy << std::endl;
}






int main(){
    std::string atoms_file_path = "test_molecules/01_simple/DMEOXA01.mol2";
    std::string force_const = "fconstant_lookup.txt";

    std::vector<Atom> atoms = ExtractCoordinates(atoms_file_path);
    std::vector<Meta> metas = ExtractMetaInfo(atoms_file_path);
    std::vector<Bond> bonds = ExtractBondInfo(atoms_file_path);

    std::unordered_map<int, std::vector<int>> adjacency =  BuildAdjacencyList(bonds);

    std::vector<std::array<int,3>> stretchbends = StretchBendInteractions(adjacency);
    StretchBendEnergyCalc(atoms, stretchbends, atoms_file_path, force_const);


    return 0;
}