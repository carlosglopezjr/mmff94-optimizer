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
    double dx = a1.x - a2.x;
    double dy = a1.y - a2.y;
    double dz = a1.z - a2.z;

    return {dx, dy, dz};
}

std::unordered_map<int, std::vector<int>> BuildAdjacencyList(const std::vector<Bond>& bonds){
    std::unordered_map <int, std::vector<int>> adjacency;

    for (const auto& bond: bonds){
        adjacency[bond.atom1].push_back(bond.atom2);
        adjacency[bond.atom2].push_back(bond.atom1);
    }

    return adjacency;
}

std::vector<std::array<int,3>> BuildBends(std::unordered_map<int, std::vector<int>> adjacency){

    std::vector<std::array<int,3>> bends;
    for(const auto& [central_atom, neighbors]: adjacency){
        if(neighbors.size() < 2) continue;

        for(size_t i = 0; i <neighbors.size(); i++){
            for(size_t j = i + 1; j < neighbors.size(); j++){
                int A = neighbors[i];
                int C = neighbors[j];

                bends.push_back({A, central_atom, C});
            }

        }
    }
    // //visualize whats in input
    // std::cout << "This is whats in input: " << std::endl;
    // for(auto& bend: bends){
    //     for(auto& b: bend){
    //         std::cout << b << " ";
    //     }
    //     std::cout << "\n";
    // }
    // std::cout << "\n";
    // std::cout << "\n";

    return bends;
}

double BondAngle(Atom i, Atom j, Atom k) {

    Vector3D bv1 = BondVector(j,i);
    Vector3D bv2 = BondVector(j,k);

    double cos_theta = DotProduct(bv1, bv2) / (Magnitude(bv1) * Magnitude(bv2));
    double theta = std::acos(cos_theta);
    return theta; // Returned in radian
}

double CubicBendEnergy(double k, double ideal, double theta) {

    // Calculation is returned in A/degree

    double deg = (180/3.14159265358979323846);

    double actual = theta * deg;
    double DTijk = actual - ideal; 
    double DTijk_sqr = DTijk * DTijk;
    double cb = -0.007;

    return 0.5 * 0.043844 * k * DTijk_sqr * (1 + cb * DTijk);
}

double LinearBendEnergy(double k, double theta) {
    // Returned in A/degree
    return 143.9325 * k * (1 + std::cos(theta));
}

//Below is a function to lookup force constants based on atom_type 
 
struct BendData {
    std::map<std::vector<std::string>, std::vector<int>> atom_types;
    std::map<std::vector<std::string>, std::vector<double>> parameters;
};

BendData ExtractConstantsData(std::string file_path, std::string force_const, std::string energyfunction){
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
    // std::cout << "This is the molecule name: " << molecule << std::endl;


  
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
            // std::cout << line << " " << energyfunction << std::endl;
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
        // for(auto& val: atoms){
        //     std::cout << val << " ";
        // }
        // std::cout << "\n";

        //Extract atom types, ignoring # annotations
        while (types.size() < 3 && iss >> token){
            if(token[0] == '#'){
                continue;
            }
            types.push_back(std::stoi(token));
            // std::cout << line << std::endl;
            // std::cout <<"\n";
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
        // for(auto& val: values){
        //     //std::cout << val << " ";
        // }
        // std::cout << "\n";

        atom_types[atoms] = types;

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

// // Bond order for each bonded pair, keyed by (smaller id, larger id)
// std::map<std::pair<int,int>, int> BuildBondOrders(const std::vector<Bond>& bonds) {
//     std::map<std::pair<int,int>, int> orders;
//     for (const auto& b : bonds) {
//         int order = 0;                       // 0 = ar, am, du, un, nc: not plain 1/2/3
//         if (b.bond_type == "1") order = 1;
//         else if (b.bond_type == "2") order = 2;
//         else if (b.bond_type == "3") order = 3;
//         orders[{std::min(b.atom1, b.atom2), std::max(b.atom1, b.atom2)}] = order;
//     }
//     return orders;
// }

// // bend = {A, central, C}, all 1-based ids as in the MOL2 file
// bool IsLinearBend(const std::array<int,3>& bend,
//                   const std::unordered_map<int, std::vector<int>>& adjacency,
//                   const std::map<std::pair<int,int>, int>& orders,
//                   const std::vector<Atom>& atoms) {
//     const int A = bend[0], B = bend[1], C = bend[2];

//     const std::string& el = elements[B - 1];          // elements is 0-based
//     if (el != "C" && el != "N") return false;
//     if (adjacency.at(B).size() != 2) return false;    // an sp center has exactly two neighbors

//     const int o1 = orders.at({std::min(A, B), std::max(A, B)});
//     const int o2 = orders.at({std::min(C, B), std::max(C, B)});
//     if (o1 == 0 || o2 == 0) return false;
//     return o1 + o2 == 4;                              // triple+single or double+double
// }

bool IsLinearBend(const std::array<int,3>& bend, const std::vector<Atom>& atoms) {
    const std::string& t = atoms[bend[1] - 1].atom_type;   // type of the central atom
    return t == "C.1" || t == "N.1";
}

void CalculateBendEnergy(std::vector<std::array<int,3>> bends, std::vector<Atom> atoms, std::string file_path, std::string force_const) {
    BendData data = ExtractConstantsData(file_path, force_const,"anglebending");
    std::vector<double> parameters;
    
    double total_energy = 0.0;

    for(auto& groups: bends) {
        const Atom& i = atoms[groups[0] - 1];
        const Atom& j = atoms[groups[1] - 1];
        const Atom& k = atoms[groups[2] - 1];

        // //well use this vector as input to obtain our force constants
        std::vector<std::string> input = {i.name, j.name, k.name};

        BendData data = ExtractConstantsData(file_path, force_const, "anglebending");
        parameters = data.parameters.at(input);
        //valenceangle, idealangle, diff, strain energy, force constant
        double ideal = parameters[1];
        double kbend = parameters[4];
        double bondangle = parameters[0];


        // Calculate bond angle
        double theta = BondAngle(i, j, k);
        double deg = (180/3.14159265358979323846);
         std::cout << "My bond angle calculation: " << theta * deg << " From file: " << bondangle << "\n";

        if (IsLinearBend(groups, atoms)) {
            total_energy += LinearBendEnergy(kbend, theta);
            std::cout << "Calculated energy Linear: " << LinearBendEnergy(kbend, theta) << " Actual: " << parameters[3] << std::endl;;
            }
        else
            {total_energy += CubicBendEnergy(kbend, ideal, theta);
            std::cout << "Calculated energy Cubic: " << CubicBendEnergy(kbend, ideal, theta) << " Actual: " << parameters[3] << "\n";}
       

        

    }

    std::cout << "Bend energy is: " << total_energy << std::endl;
}

int main() {
    std::string atoms_file_path = "test_molecules/01_simple/CYANAM01.mol2";
    std::string force_const = "fconstant_lookup.txt";

    std::vector<Atom> atoms = ExtractCoordinates(atoms_file_path);
    //std::vector<Meta> metas = ExtractMetaInfo(atoms_file_path);
    std::vector<Bond> bonds = ExtractBondInfo(atoms_file_path);

    std::unordered_map<int, std::vector<int>> adjacency =  BuildAdjacencyList(bonds);
    std::vector<std::array<int,3>> bends = BuildBends(adjacency);

    CalculateBendEnergy(bends, atoms, atoms_file_path, force_const);


    return 0;
}