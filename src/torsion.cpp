#include "mmff94.hpp"
#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <map>
#include <unordered_map>

// std::vector<Atom> ExtractCoordinates(std::string file_path){
//     /*
//     This function extracts atom and bond information from mol2 file
//     */
//     std::ifstream file(file_path);

//     if (!file.is_open()){
//         throw std:: runtime_error("Error: Could not open the file.");
//     }

//     std::string line;

//     //skips the first line
//     for (int i = 0; i < 1; i++){
//         if(!std::getline(file,line)){
//             throw std::runtime_error("File is too short");
//         }
//     }

//     std::map<int, std::string> element_map = {
//     {1, "H"},
//     {6, "C"},
//     {7, "N"},
//     {8, "O"},
//     {9,"F"}
//     };

//     std::vector<Atom> atoms;
//     bool reading_atoms = false;
  

//     while (std::getline(file, line)) {

//         //start reading when we reach ATOM 
//         if (line == "@<TRIPOS>ATOM"){
//             reading_atoms = true;
//             continue;
//         }

//         //stop reading when we reach the BOND section
//         if (line == "@<TRIPOS>BOND"){
//             break;
//         }

//         if (!reading_atoms){
//             continue;
//         }

//         //separate based on whitespace
//         std::istringstream lineStream(line);

//         Atom current_atom;
//         if(lineStream >> current_atom.id
//                       >> current_atom.name
//                       >> current_atom.x
//                       >> current_atom.y
//                       >> current_atom.z
//                       >> current_atom.atom_type){

//         atoms.push_back(current_atom);
//         }

//     }
//     file.close();

//     return atoms;
// }

// std::vector<Meta> ExtractMetaInfo(std::string file_path){
//     /*
//     This function extracts atom and bond information from mol2 file
//     */
//     std::ifstream file(file_path);

//     if (!file.is_open()){
//         throw std:: runtime_error("Error: Could not open the file.");
//     }


//     std::vector<Meta> metas;
//     std::string line;
  

//     while (std::getline(file, line)) {

//         //start reading when we reach ATOM 
//         if (line == "@<TRIPOS>MOLECULE"){
//             Meta current_meta;

//             //next line contains the molecule ID
//             std::getline(file, current_meta.mol_id);

//             //following line contains atom/bond counts
//             std::getline(file, line);

//             std::istringstream lineStream(line);

//             if(lineStream >> current_meta.num_atoms
//                       >> current_meta.num_bonds){
//             metas.push_back(current_meta);
//             }

//             break;
//         }

//     }
//     file.close();

//     return metas;
// }

// std::vector<Bond> ExtractBondInfo(std::string file_path){
//     /*
//     This function extracts atom and bond information from mol2 file
//     */
//     std::ifstream file(file_path);

//     if (!file.is_open()){
//         throw std:: runtime_error("Error: Could not open the file.");
//     }


//     std::vector<Bond> bonds;
//     std::string line;
//     bool reading_atoms = false;
  

//     while (std::getline(file, line)) {

//         //start reading when we reach ATOM 
//         if (line == "@<TRIPOS>BOND"){
//             reading_atoms = true;
//             continue;
//         }

//         //stop reading when we reach the BOND section
//         if (line == "@<TRIPOS>SUBSTRUCTURE"){
//             break;
//         }

//         if (!reading_atoms){
//             continue;
//         }


//         std::istringstream lineStream(line);

//         Bond current_bond;
//         if(lineStream >> current_bond.atom_id
//                     >> current_bond.atom1
//                     >> current_bond.atom2
//                     >> current_bond.bond_type){
//         bonds.push_back(current_bond);
//         }

//     }
//     file.close();

//     return bonds;
// }

// //Function that represents atoms as a graph
// std::unordered_map<int, std::vector<int>> BuildAdjacencyList(const std::vector<Bond>& bonds){
//     std::unordered_map <int, std::vector<int>> adjacency;

//     for (const auto& bond: bonds){
//         adjacency[bond.atom1].push_back(bond.atom2);
//         adjacency[bond.atom2].push_back(bond.atom1);
//     }

//     return adjacency;
// }

// // function to build vectors between two atoms
// Vector3D Displacement(const Atom&a, const Atom& b){
//     return {
//         b.x - a.x,
//         b.y - a.y, 
//         b.z - a.z
//     };
// }

// //function to obtain perpendicular vector between two displacement vectors
// Vector3D CrossProduct(const Vector3D&a, const Vector3D& b){
//     return {
//         a.y * b.z - a.z * b.y,
//         a.z * b.x - a.x * b.z,
//         a.x * b.y - a.y * b.x
//     };
// }

// double DotProduct(const Vector3D& a, Vector3D& b){
//     return a.x * b.x + a.y * b.y + a.z * b.z;
// }

// double Magnitude( const Vector3D& v){
//     return std::sqrt(v.x * v.x + v.y * v.y + v.z * v.z);

// }

// std::vector<double> ForceConstants(ForceFieldData data, std::vector<std::string> input){
//     //check original sequence
//     std::vector<int> types;
//     std::vector<double> constants;

//     if (data.atom_types.count(input)==0){
//         std::reverse(input.begin(), input.end());
//         std::cout << "This is the reversed sequence: " << std::endl;
//         std::cout << input[0] << " "
//         << input[1] << " "
//         << input[2] << " "
//         << input[3];
//     }
//     //Check if a match exists
//     if(data.atom_types.count(input) > 0){
//         types = data.atom_types.at(input);
//         constants = data.force_constants.at(types);
//         return constants;
//     }
//     return {{0,0,0}};
// }

// ForceFieldData ExtractConstantsData(std::string file_path,std::string force_const, std::string energyfunction){
//     /*
//     This function constants based on atom type
//     */

//     // example file name test_molecules/01_simple/DMEOXA01.mol2
//     std::ifstream file(force_const);
//     if (!file.is_open()){
//         throw std:: runtime_error("Error: Could not open the file.");
//     }

//     std::string line;

//     //extract the molecule from the file_path
//     std::string molecule = std::filesystem::path(file_path).stem().string();
//     std::cout << "This is the molecule name: " << molecule << std::endl;


  
//     //use while loops to get closer to target data table
//     while (std::getline(file, line)) {

//         //find molecule subsection
//         if (line == " New Structure Name/Conformational Index: " + molecule){
//             break;
//         }
//     }
//     if (!file) {
//     throw std::runtime_error("Molecule not found: " + molecule);
//     }
    
//     while (std::getline(file, line)){
//         line.erase(std::remove(line.begin(), line.end(), ' '), line.end());
//         std::transform(line.begin(), line.end(), line.begin(), [] (unsigned char c) {return std::tolower(c);});
//         if(line == energyfunction){
//             std::cout << line << " " << energyfunction << std::endl;
//             break;
//         }
//     }

//     //skip 4 lines, data starts at line 5
//     for(int i = 0; i < 4; i ++){
//         std::getline(file, line);
//     }

//     //initialize atom_type map

//     std::map<std::vector<std::string>, std::vector<int>> atom_types;
//     std::map <std::vector<int>, std::vector<double>> force_constants;


//     while(std::getline(file, line)){
//         if (line.empty()){
//             break;
//         }
//         std:: istringstream iss(line);

//         std::vector<std::string> atoms;
//         std::vector<int> types;
//         std::string token;

//         while (atoms.size() < 4&& iss >> token){
//             if (token[0] == '#'){
//                 continue;
//             }

//             atoms.push_back(token);
//         }

//         //Extract atom types, ignoring # annotations
//         while (types.size() < 4 && iss >> token){
//             if(token[0] == '#'){
//                 continue;
//             }
//             types.push_back(std::stoi(token));
//         }

//         std::vector<double> values;
//         double value;
//         while(iss >> value){
//             values.push_back(value);
//         }

//         if( energyfunction == "torsional" && values.size() >=3){
//             atom_types[atoms] = types;

//             force_constants[types]={
//                 values[values.size() - 3],
//                 values[values.size() - 2],
//                 values[values.size() - 1]
//             };
//         }else if (energyfunction != "torsional" && !values.empty()){
//             atom_types[atoms] = types;
//             force_constants[types] = {values.back()};
//         }
    
//     }
//     return {atom_types,force_constants};
// }

//----------------------------------------------------------------------------------------------------------------------------
//Build vector of potential torsions based on valid candidate central bonds
std::vector<std::array<int,4>> BuildTorsions (std::vector<Bond> bonds, std::unordered_map<int, std::vector<int>> adjacency){
        std::vector<std::array<int,4>> torsions;
        for(const auto& bond: bonds){
            // std::cout << "This is whats inside adjacency:";
            // std::cout << bond.first << " " 
            // << bond.second[0] << " "
            // << bond.second[1] << std::endl;
            int B = bond.atom1;
            int C = bond.atom2;
            //std::cout << "This is working";

            for (int A: adjacency.at(B)){
                if (A == C) continue;

                for (int D: adjacency.at(C)) {
                    if (D == B || D == A) continue;

                    // std::cout << "Torsion: "
                    // << A << "-" << B << "-"
                    // << C << "-" << D << "\n";
                    torsions.push_back({A,B,C,D});
                }
            }
        }
        return torsions;
    }


double CalculateDihedralAngle(Vector3D n1, Vector3D n2){
    double cos_theta = DotProduct(n1, n2) / (Magnitude(n1) * Magnitude(n2));
    cos_theta = std::clamp(cos_theta, -1.0, 1.0);
    double theta = std::acos(cos_theta);
    return theta;
}

//Finally we determine the Torsional Energy
double TorsionEnergyFormula(double phi, double V1, double V2, double V3){
    return 0.5 * ( V1 * (1 + std::cos(phi)) +
                   V2 * (1 - std::cos( 2 * phi)) +
                   V3 * (1 + std::cos(3 * phi))
                );
}

// ForceFieldData ExtractConstantsData(std::string file_path,std::string force_const, std::string energyfunction){
//     /*
//     This function constants based on atom type
//     */

//     // example file name test_molecules/01_simple/DMEOXA01.mol2
//     std::ifstream file(force_const);
//     if (!file.is_open()){
//         throw std:: runtime_error("Error: Could not open the file.");
//     }

//     std::string line;

//     //extract the molecule from the file_path
//     std::string molecule = std::filesystem::path(file_path).stem().string();
//     std::cout << "This is the molecule name: " << molecule << std::endl;


  
//     //use while loops to get closer to target data table
//     while (std::getline(file, line)) {

//         //find molecule subsection
//         if (line == " New Structure Name/Conformational Index: " + molecule){
//             break;
//         }
//     }
//     if (!file) {
//     throw std::runtime_error("Molecule not found: " + molecule);
//     }
    
//     while (std::getline(file, line)){
//         line.erase(std::remove(line.begin(), line.end(), ' '), line.end());
//         std::transform(line.begin(), line.end(), line.begin(), [] (unsigned char c) {return std::tolower(c);});
//         if(line == energyfunction){
//             std::cout << line << " " << energyfunction << std::endl;
//             break;
//         }
//     }

//     //skip 4 lines, data starts at line 5
//     for(int i = 0; i < 4; i ++){
//         std::getline(file, line);
//     }

//     //initialize atom_type map

//     std::map<std::vector<std::string>, std::vector<int>> atom_types;
//     std::map <std::vector<int>, std::vector<double>> force_constants;


//     while(std::getline(file, line)){
//         if (line.empty()){
//             break;
//         }
//         std:: istringstream iss(line);

//         std::vector<std::string> atoms;
//         std::vector<int> types;
//         std::string token;

//         while (atoms.size() < 4&& iss >> token){
//             if (token[0] == '#'){
//                 continue;
//             }

//             atoms.push_back(token);
//         }

//         //Extract atom types, ignoring # annotations
//         while (types.size() < 4 && iss >> token){
//             if(token[0] == '#'){
//                 continue;
//             }
//             types.push_back(std::stoi(token));
//         }

//         std::vector<double> values;
//         double value;
//         while(iss >> value){
//             values.push_back(value);
//         }

//         if( energyfunction == "torsional" && values.size() >=3){
//             atom_types[atoms] = types;

//             force_constants[types]={
//                 values[values.size() - 3],
//                 values[values.size() - 2],
//                 values[values.size() - 1]
//             };
//         }else if (energyfunction != "torsional" && !values.empty()){
//             atom_types[atoms] = types;
//             force_constants[types] = {values.back()};
//         }
    
//     }
//     return {atom_types,force_constants};
// }



double CalculateTorsionalEnergy(std::vector<std::array<int,4>> torsions, std::vector<Atom> atoms, std::string file_path, std::string force_const){

        double result = 0.0;


        for(auto& group: torsions){
            //std::cout<<"outside ";

            //std::cout << group[0];
            Vector3D b1 = Displacement(atoms[group[0] - 1],atoms[group[1] - 1]);
            Vector3D b2 = Displacement(atoms[group[1] - 1],atoms[group[2] - 1]);
            Vector3D b3 = Displacement(atoms[group[2] - 1],atoms[group[3] - 1]);

            Vector3D n1 = CrossProduct(b1, b2);
            Vector3D n2 = CrossProduct(b2, b3);

            double theta = CalculateDihedralAngle(n1, n2);
            // std::cout << "This is theta: " << theta * 180 / 3.14159265358979323846 << std::endl;
            //double energy = TorsionEnergy(theta,0.0, 3.60, 0.0);
            //std::cout << energy << std::endl;
            

            //well use this vector as input to obtain our force constants
            std::vector<std::string> input = {atoms[group[0] - 1].name,
                                    atoms[group[1] - 1].name,
                                    atoms[group[2] - 1].name,
                                    atoms[group[3] - 1].name

            };
            // std::cout << "This is input: " << std::endl;
            // for(auto& v: input){

            //     std::cout << v << " ";
            // }
            // std::cout << "\n";
            // std::cout << "\n";

  

            // std::cout << atoms[group[0] - 1].name << " "
            //  << atoms[group[1] - 1].name << " "
            //  << atoms[group[2] - 1].name << " "
            //  << atoms[group[3] - 1].name;

            //  std::cout << "\n";

            ForceFieldData data = ExtractConstantsData(file_path, force_const, "torsional");
            std::vector<double> constants = ForceConstants(data, input);
            // //check original sequence
            // if (data.atom_types.count(input)==0){
            //     std::reverse(input.begin(), input.end());
            //     std::cout << "This is the reversed sequence: " << std::endl;
            //     std::cout << input[0] << " "
            //     << input[1] << " "
            //     << input[2] << " "
            //     << input[3];

            // }
            // //Check if a match exists
            // if(data.atom_types.count(input) > 0){
            //     types = data.atom_types.at(input);
            //     constants = data.force_constants.at(types);

            // } else{
            //     continue;
            // }




            
            // std::cout << "whats in types: " << std::endl;
            // for(auto& val: types){

            //     std::cout << val << " ";
            // }



            // std::cout << "whats in input: " << std::endl;
            // for(auto& val: input){

            //     std::cout << val << " ";
            // }

            //initialized force_constants vector
            // std::vector<double> force_constants;
            // std::vector<int> rev(input.rbegin(), input.rend());

            // if (fconst_map.find(input) != fconst_map.end()){
            //     std::cout << "Found original" << std::endl;
            //     force_constants = fconst_map[input];
            // }
            // else if (fconst_map.find(rev) != fconst_map.end()){
            //         std::cout << "Found reversed!" << std::endl;
            //         force_constants = fconst_map[rev];
            //     }
            // else{
            //     continue;
            // }
            // std::cout << "\n";


            double V1 = constants[0];
            double V2 = constants[1];
            double V3 = constants[2];

            result += TorsionEnergyFormula(theta, V1, V2, V3);
        }


        return result;

    }



// int main(){
//     std::string atoms_file_path = "../molecules/01_simple/DESYOP.mol2";
//     std::string force_const = "fconstant_lookup.txt";

//     std::vector<Atom> atoms = ExtractCoordinates(atoms_file_path);
//     std::vector<Meta> metas = ExtractMetaInfo(atoms_file_path);
//     std::vector<Bond> bonds = ExtractBondInfo(atoms_file_path);

//     std::unordered_map<int, std::vector<int>> adjacency =  BuildAdjacencyList(bonds);

//     std::vector<std::array<int,4>> torsions = BuildTorsions(bonds, adjacency);

//     double torsional_energy = CalculateTorsionalEnergy(torsions, atoms, atoms_file_path, force_const);
//     std::cout << torsional_energy << std::endl;

//     return 0;
// }