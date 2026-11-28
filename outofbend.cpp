//#include "mmff94.hpp"
#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <map>
#include <unordered_map>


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

//Vector3D struct for displacement functions
struct Vector3D {
    double x, y, z;
};


//-------------------------------------------------------------------------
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

std::vector<Atom> ExtractCoordinates(std::string file_path){
    /*
    This function extracts atom and bond information from mol2 file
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
    This function extracts atom and bond information from mol2 file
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
    This function extracts atom and bond information from mol2 file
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

//Build adjacency list 
std::unordered_map<int, std::vector<int>> BuildAdjacencyList(const std::vector<Bond>& bonds){
    std::unordered_map <int, std::vector<int>> adjacency;

    for (const auto& bond: bonds){
        adjacency[bond.atom1].push_back(bond.atom2);
        adjacency[bond.atom2].push_back(bond.atom1);
    }

    return adjacency;
}

//Below is a function to lookup force constants based on atom_type 
struct ForceFieldData {
    std::map<std::vector<std::string>, std::vector<int>> atom_types;
    std::map<std::vector<int>, std::vector<double>> force_constants;
};



ForceFieldData ExtractConstantsData(std::string file_path,std::string force_const, std::string energyfunction){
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
    std::map <std::vector<int>, std::vector<double>> force_constants;


    while(std::getline(file, line)){
        if (line.empty()){
            break;
        }
        std:: istringstream iss(line);

        std::vector<std::string> atoms;
        std::vector<int> types;
        std::string token;

        while (atoms.size() < 4&& iss >> token){
            if (token[0] == '#'){
                continue;
            }

            atoms.push_back(token);
        }

        //Extract atom types, ignoring # annotations
        while (types.size() < 4 && iss >> token){
            if(token[0] == '#'){
                continue;
            }
            types.push_back(std::stoi(token));
        }

        std::vector<double> values;
        double value;
        while(iss >> value){
            values.push_back(value);
        }

        if( energyfunction == "torsional" && values.size() >=3){
            atom_types[atoms] = types;

            force_constants[types]={
                values[values.size() - 3],
                values[values.size() - 2],
                values[values.size() - 1]
            };
        }else if (energyfunction != "torsional" && !values.empty()){
            atom_types[atoms] = types;
            force_constants[types] = {values.back()};
        }
    
    }
    return {atom_types,force_constants};
}

std::vector<double> ForceConstants(ForceFieldData data, std::vector<std::string> input){
    //check original sequence
    std::vector<int> types;
    std::vector<double> constants;
    std::cout << "\n";
    if (data.atom_types.count(input)==0){
        std::reverse(input.begin(), input.end());
        std::cout << "Reverse sequence found: " << std::endl;
        std::cout << input[0] << " "
        << input[1] << " "
        << input[2] << " "
        << input[3];
    }
    //Check if a match exists
    if(data.atom_types.count(input) > 0){
        types = data.atom_types.at(input);
        constants = data.force_constants.at(types);
        std::cout << "Original Sequence matched:" << std::endl;
        std::cout << input[0] << " "
        << input[1] << " "
        << input[2] << " "
        << input[3];
        return constants;
    }
    return {0};
}

double CalculateOutOfPlaneAngle(
    const Atom& i,
    const Atom& j,
    const Atom& k,
    const Atom& l
) {
    // All displacement vectors originate at j
    Vector3D a = Displacement(j, i);
    Vector3D b = Displacement(j, k);
    Vector3D c = Displacement(j, l);

    // Normal to plane i-j-k
    Vector3D n = CrossProduct(a, b);

    double denominator = Magnitude(n) * Magnitude(c);

    if (denominator < 1e-12) {
        throw std::runtime_error(
            "Undefined out-of-plane angle"
        );
    }

    double sin_chi = DotProduct(n, c) / denominator;
    sin_chi = std::clamp(sin_chi, -1.0, 1.0);

    return std::asin(sin_chi);  // Radians
}

double OutOfPlaneEnergy(double chi_degrees, double koop) {
    return 0.5 * 0.043844 * koop
           * chi_degrees * chi_degrees;
}

//Build vector of potential torsions based on valid candidate central bonds
double BuildAtomList (std::vector<Atom> atoms, std::unordered_map<int, std::vector<int>> adjacency, std::string file_path, std::string force_const){
    

    
    double result = 0.0;
    
    //vector containing list of atoms with 3 neighbors
    // std::cout << " Candidate Central atoms" << std::endl;
    for(const auto& [central, neighbors]: adjacency){
        if(neighbors.size() < 3) continue;

        int central_atom = central - 1;
        int a = neighbors[0] - 1;
        int b = neighbors[1] - 1;
        int c = neighbors[2] - 1;



        std::vector<std::string> input ={atoms[neighbors[0] - 1].name,
                                     atoms[central - 1].name,
                                     atoms[neighbors[1] - 1].name,
                                     atoms[neighbors[2] - 1].name};

        std::cout << "This is whats in input: " << std::endl;
        for(auto& atom: input){
            std::cout << atom << " ";
        }
        std::cout << "\n";
        std::cout << "\n";


        //obtain force constant from oop_atoms
        ForceFieldData data = ExtractConstantsData(file_path, force_const, "out-of-planebending");
        std::vector<double> koop = ForceConstants(data, input);
        

       double PI = 3.14159265358979323846;
       double acenterb_c = CalculateOutOfPlaneAngle(atoms[a], atoms[central_atom], atoms[b], atoms[c]) * (180.0/ PI);
       double acenterc_b = CalculateOutOfPlaneAngle(atoms[a], atoms[central_atom], atoms[c], atoms[b])* (180.0/ PI);
       double bcentera_c = CalculateOutOfPlaneAngle(atoms[b], atoms[central_atom], atoms[c], atoms[a])* (180.0/ PI);
       result += OutOfPlaneEnergy(acenterb_c, koop[0]);
       result += OutOfPlaneEnergy(acenterc_b, koop[0]);
       result += OutOfPlaneEnergy(bcentera_c, koop[0]);





    }

    return result;


}





int main(){
    std::string atoms_file_path = "test_molecules/01_simple/DMEOXA01.mol2";
    std::string force_const = "fconstant_lookup.txt";

    std::vector<Atom> atoms = ExtractCoordinates(atoms_file_path);
    std::vector<Meta> metas = ExtractMetaInfo(atoms_file_path);
    std::vector<Bond> bonds = ExtractBondInfo(atoms_file_path);


    for(auto& value: bonds){
        std::cout << value.atom1 << ""
                  << value.atom2 << " "
                  << value.atom_id << " "
                  << value.bond_type << "\n";
    }

    std::unordered_map<int, std::vector<int>> adjacency =  BuildAdjacencyList(bonds);

    std::cout << "\n";
    double energy = BuildAtomList(atoms, adjacency, atoms_file_path, force_const);

    std::cout << "Total OOP energy is : " << energy << std::endl;


    std::cout << "Information for Atoms ------------------" << std::endl;
    std::cout << "value.id |"
                  << " value.name |"
                  << " value.x |"
                  << " value.y |"
                  << "value.z |"
                  << " value.atom_type |"
                  << "\n";
    for(auto& value: atoms){
        std::cout << value.id << " "
                  << value.name << " "
                  << value.x << " "
                  << value.y << " "
                  << value.z << " "
                  << value.atom_type << " " "\n";
    }




    return 0;
}