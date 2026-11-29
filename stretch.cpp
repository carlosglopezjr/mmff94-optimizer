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

struct Vector3D {
    double x, y, z;
};

double Euclidean(const Vector3D& v1, const Vector3D& v2){
    double dx = v1.x - v2.x;
    double dy = v1.y - v2.y;
    double dz = v1.z - v2.z;
    return std::sqrt(dx * dx + dy * dy + dz * dz);
}

// std::vector<std::array<int,2>> BuildBonds (Bond b1, Bond b2) {

//     //Task: build all bond pairs in the molecule

// }


double StretchEnergy(double k, Vector3D v1, Vector3D v2) {

    // Might need input value for ideal (from map)

    double actual = Euclidean(v1, v2);

    double Drij = actual; // actual - ideal
    double Drij_sqr = Drij * Drij;
    double cs = -2; 
    double denominator = 12 * cs * cs * Drij_sqr;
    return 0.5 * 143.9325 * k * Drij_sqr 
                    * (1 + cs * Drij + (7 / denominator) );
}

//Below is a function to lookup force constants based on atom_type 
struct ForceFieldData {
    // N11, C11, H211, 
    std::map<std::vector<std::string>, std::vector<int>> atom_types;
    std::map<std::vector<std::string>, std::vector<double>> force_constants;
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
    std::map<std::vector<std::string>, std::vector<double>> force_constants;


    while(std::getline(file, line)){
        if (line.empty()){
            break;
        }
        std:: istringstream iss(line);

        std::vector<std::string> atoms;
        std::vector<int> types;
        std::string token;

        while (atoms.size() < 2 && iss >> token){
            if (token[0] == '#'){
                continue;
            }
            //std::cout<< line << std::endl;
            atoms.push_back(token);
        }

        // for(auto& val: atoms){
        //     std::cout << val << " ";
        // }
        // std::cout << "\n";

        //Extract atom types, ignoring # annotations
        while (types.size() < 2 && iss >> token){
            if(token[0] == '#'){
                continue;
            }
            types.push_back(std::stoi(token));
        }

        // for(auto& type: types){
        //     std::cout << type << " ";
        // }
        // std::cout << "\n";

        std::vector<double> values;
        double value;
        while(iss >> value){
            values.push_back(value);
        }

        // for(auto& v: values){
        //     std::cout << v << " ";
        // }
        // std::cout << "\n";

        atom_types[atoms] = types;

        force_constants[atoms] = {
            values[1],
            values[2],
            values[3],
            values[4],
            values[5]
        };
    
    }
    return {atom_types,force_constants};
}

std::vector<double> ForceConstants(ForceFieldData data, std::vector<std::string> input){
    //check original sequence
    std::vector<int> types;
    std::vector<double> constants;

    if (data.atom_types.count(input)==0){
        std::reverse(input.begin(), input.end());
        std::cout << "This is the reversed sequence: " << std::endl;
        std::cout << input[1] << " "
        << input[2] << " "
        << input[3];
    }
    //Check if a match exists
    if(data.atom_types.count(input) > 0){
        constants = data.force_constants.at(input);
        return constants;
    }
    return {{0,0}};
}

void CalculateStretchEnergy(std::vector<Bond> bonds, std::vector<Atom> atoms, std::string file_path, std::string force_const) {
    double total_energy = 0.0;

    ForceFieldData data = ExtractConstantsData(file_path, force_const, "bondstretching");
    std::vector<std::array<int,2>> interactions;
    std::vector<double> constants;

    for(auto& groups: bonds) {

        // Atom atom1;
        // Atom atom2;
        interactions.push_back({
            groups.atom1,
            groups.atom2
        });
    }

    for(auto& atoms: interactions){

            // from interactions, create atom types
            for(auto& atom: atoms){
                std::cout << atom << " ";
            }
            std::cout << "\n";
        }
        std::cout << "\n";

    for(auto& in: interactions) {

        // Atom atom1;
        // Atom atom2;

        const Atom& atom_i = atoms[in[0] - 1];
        const Atom& atom_j = atoms[in[1] - 1];
        

        // std::cout << atom_i.name << " "
        // << atom_j.name << std::endl;


        std::vector<std::string> input = {atoms[in[0] - 1].name,
                                          atoms[in[1] - 1].name};



        //well use this vector as input to obtain our force constants
        // std::vector<std::string> input = {i.name, j.name};
        std::cout << "This is input: " << std::endl;
        for(auto& v: input){

            std::cout << v << " " << "\n";
        }

        std::cout << "This is constants: " << std::endl;
        for(auto& c: constants){

            std::cout << c << " ";
        }
        std::cout << "\n";


        Vector3D v1 = {atom_i.x, atom_i.y, atom_i.z};
        Vector3D v2 = {atom_j.x, atom_j.y, atom_j.z};
        //bondlength, ideallength, diff, strain energy, force constant
        constants = data.force_constants.at(input);
        double kstretch = constants[4];
        std::cout << "This is kstretch: " << kstretch << std::endl;

        // total_energy += StretchEnergy(kstretch, v1, v2);


    }
}

int main() {
    std::string atoms_file_path = "test_molecules/01_simple/DESYOP.mol2";
    std::string force_const = "fconstant_lookup.txt";

    std::vector<Atom> atoms = ExtractCoordinates(atoms_file_path);
    //std::vector<Meta> metas = ExtractMetaInfo(atoms_file_path);
    std::vector<Bond> bonds = ExtractBondInfo(atoms_file_path);
    CalculateStretchEnergy(bonds, atoms, atoms_file_path, force_const);


    return 0;
}