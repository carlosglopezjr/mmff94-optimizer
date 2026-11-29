#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <map>
#include <unordered_map>
// #include <numbers>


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

    std::unordered_map<std::string, int> atom_type = {
    {"N21", 40},
    {"C21", 2},
    {"N21", 28},
    {"H311", 5},
    {"H321", 5},
    {"H211", 28},
    {"H221", 28},
    {"C31", 2},
    {"C11",4},
    {"C1",3},
    {"C1 #1", 3},
    {"O1",7},
    {"O2 #4",6},
    {"O2",6},
    {"C2",1},
    {"H1",5},
    {"H1B", 5},
    {"H2",5},
    {"H2B", 5},
    {"H3",5},
    {"H3B",5},
    {"C1B",3},
    {"C1B #8", 3},
    {"C2B",1},
    {"O1B",7},
    {"O2B #10",6},
    {"O2B",6}
        };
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

struct Vector3D {
    double x, y, z;
};

double DotProduct(const Vector3D& a, Vector3D& b){
    return a.x * b.x + a.y * b.y + a.z * b.z;
}

double Magnitude( const Vector3D& v){
    return std::sqrt(v.x * v.x + v.y * v.y + v.z * v.z);

}

Vector3D BondVector(const Atom& a1, const Atom& a2) {
    a1.x - a2.x;
    a1.y - a2.y;
    a1.z - a2.z;
}

std::vector<std::array<int,3>> BuildBends (Atom i, Atom j, Atom k) {

}

double BondAngle(Atom i, Atom j, Atom k) {

    Vector3D bv1 = BondVector(i,j);
    Vector3D bv2 = BondVector(j,k);

    double cos_theta = DotProduct(bv1, bv2) / (Magnitude(bv1) * Magnitude(bv2));
    double theta = std::acos(cos_theta);
    return theta;
}

double BendEnergy(double k, double theta) {
    double rad = (3.141592/180); // Don't think I have the C++ version to support numbers lib
    double actual = theta;
    double DTijk = (actual) * rad; // actual - ideal, don't have ideal yet
    double DTijk_sqr = DTijk * DTijk;
    double cb = -0.4 ;// in rad

    return 0.5 * 0.043844 * k * DTijk_sqr * (1 + cb * DTijk);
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

    if (data.atom_types.count(input)==0){
        std::reverse(input.begin(), input.end());
        std::cout << "This is the reversed sequence: " << std::endl;
        std::cout << input[0] << " "
        << input[1] << " "
        << input[2] << " "
        << input[3];
    }
    //Check if a match exists
    if(data.atom_types.count(input) > 0){
        types = data.atom_types.at(input);
        constants = data.force_constants.at(types);
        return constants;
    }
    return {};
}

void CalculateBendEnergy(std::vector<std::array<int,3>> bends, std::vector<Atom> atoms, std::string file_path, std::string force_const) {
    double total_energy = 0.0;

    for(auto& groups: bends) {
        const Atom& i = atoms[groups[0] - 1];
        const Atom& j = atoms[groups[1] - 1];
        const Atom& k = atoms[groups[2] - 1];

        //well use this vector as input to obtain our force constants
        std::vector<std::string> input = {i.name, j.name, k.name};
        std::cout << "This is input: " << std::endl;
            for(auto& v: input){

                std::cout << v << " ";
            }

        ForceFieldData data = ExtractConstantsData(file_path, force_const, "angle bending");
        std::vector<double> constants = ForceConstants(data, input);


        // Calculate bond angle
        double theta = BondAngle(i, j, k);
        double kbend = constants;

        total_energy += BendEnergy(kbend, theta);

    }
}

int main() {


    return 0;
}