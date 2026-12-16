#include "mmff94.hpp"
#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <map>
#include <unordered_map>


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
//     //std::cout << "This is the molecule name: " << molecule << std::endl;


  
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
//             //std::cout << line << " " << energyfunction << std::endl;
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

// std::vector<double> ForceConstants(ForceFieldData data, std::vector<std::string> input){
//     //check original sequence
//     std::vector<int> types;
//     std::vector<double> constants;
//     // std::cout << "\n";
//     if (data.atom_types.count(input)==0){
//         std::reverse(input.begin(), input.end());
//         // std::cout << "Reverse sequence found: " << std::endl;
//         // std::cout << input[0] << " "
//         // << input[1] << " "
//         // << input[2] << " "
//         // << input[3];
//     }
//     //Check if a match exists
//     if(data.atom_types.count(input) > 0){
//         types = data.atom_types.at(input);
//         constants = data.force_constants.at(types);
//         // std::cout << "Original Sequence matched:" << std::endl;
//         // std::cout << input[0] << " "
//         // << input[1] << " "
//         // << input[2] << " "
//         // << input[3];
//         return constants;
//     }
//     return {0};
// }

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

double OutOfPlaneEnergyFormula(double chi_degrees, double koop) {
    return 0.5 * 0.043844 * koop
           * chi_degrees * chi_degrees;
}

//Build vector of potential torsions based on valid candidate central bonds
double OutofPlaneEnergy (std::vector<Atom> atoms, std::unordered_map<int, std::vector<int>> adjacency, std::string file_path, std::string force_const){
    

    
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

        // std::cout << "This is whats in input: " << std::endl;
        // for(auto& atom: input){
        //     std::cout << atom << " ";
        // }
        // std::cout << "\n";
        // std::cout << "\n";


        //obtain force constant from oop_atoms
        ForceFieldData data = ExtractConstantsData(file_path, force_const, "out-of-planebending");
        std::vector<double> koop = ForceConstants(data, input);
        

       double PI = 3.14159265358979323846;
       double acenterb_c = CalculateOutOfPlaneAngle(atoms[a], atoms[central_atom], atoms[b], atoms[c]) * (180.0/ PI);
       double acenterc_b = CalculateOutOfPlaneAngle(atoms[a], atoms[central_atom], atoms[c], atoms[b])* (180.0/ PI);
       double bcentera_c = CalculateOutOfPlaneAngle(atoms[b], atoms[central_atom], atoms[c], atoms[a])* (180.0/ PI);
       result += OutOfPlaneEnergyFormula(acenterb_c, koop[0]);
       result += OutOfPlaneEnergyFormula(acenterc_b, koop[0]);
       result += OutOfPlaneEnergyFormula(bcentera_c, koop[0]);





    }

    return result;


}
