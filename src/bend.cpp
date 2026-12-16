#include "mmff94.hpp"
#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <map>
#include <unordered_map>
#include <filesystem>



Vector3D BondVector(const Atom& a1, const Atom& a2) {
    double dx = a1.x - a2.x;
    double dy = a1.y - a2.y;
    double dz = a1.z - a2.z;

    return {dx, dy, dz};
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

    return bends;
}

double BondAngle(Atom i, Atom j, Atom k) {

    double rad = (180/3.141592);

    Vector3D bv1 = BondVector(j,i);
    Vector3D bv2 = BondVector(j,k);

    double cos_theta = DotProduct(bv1, bv2) / (Magnitude(bv1) * Magnitude(bv2));
    double theta = std::acos(cos_theta);
    return theta * rad;
}

double CubicBendEnergy(double k, double ideal, double theta) {
    double actual = theta;
    double DTijk = actual - ideal; 
    double DTijk_sqr = DTijk * DTijk;
    double cb = -0.007;

    return 0.5 * 0.043844 * k * DTijk_sqr * (1 + cb * DTijk);
}

double LinearBendEnergy(double k, double theta) {
    return 143.9325 * k * (1 + std::cos(theta));
}

//Below is a function to lookup force constants based on atom_type 
 
struct BendData {
    std::map<std::vector<std::string>, std::vector<int>> atom_types;
    std::map<std::vector<std::string>, std::vector<double>> parameters;
};

BendStretchingData BendExtractConstantsData(std::string file_path, std::string force_const, std::string energyfunction){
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
            
            break;
        }
    }

    //skip 4 lines, data starts at line 5
    for(int i = 0; i < 4; i ++){
        std::getline(file, line);
    }

    //initialize atom_type map

    std::map<std::vector<std::string>, std::vector<int>> atom_types;
    std::map<std::vector<std::string>, std::vector<double>> parameters;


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

        //Extract atom types, ignoring # annotations
        while (types.size() < 3 && iss >> token){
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

double CalculateBendEnergy(std::vector<std::array<int,3>> bends, std::vector<Atom> atoms, std::string file_path, std::string force_const) {
    BendStretchingData data = BendExtractConstantsData(file_path, force_const,"anglebending");
    std::vector<double> parameters;
    
    double total_energy = 0.0;

    for(auto& groups: bends) {
        const Atom& i = atoms[groups[0] - 1];
        const Atom& j = atoms[groups[1] - 1];
        const Atom& k = atoms[groups[2] - 1];

        // //well use this vector as input to obtain our force constants
        std::vector<std::string> input = {i.name, j.name, k.name};

        BendStretchingData data = BendExtractConstantsData(file_path, force_const, "anglebending");
        
        if(data.parameters.count(input) == 0){
            std::reverse(input.begin(),input.end());
        }
        parameters = data.parameters.at(input);
        //valenceangle, idealangle, diff, strain energy, force constant
        double ideal = parameters[1];
        double kbend = parameters[4];
    


        // Calculate bond angle
        double theta = BondAngle(i, j, k);

        total_energy += CubicBendEnergy(kbend, ideal, theta);

        // std::cout << "My bond angle calculation: " << theta << " From file: " << bondangle << "\n";

        // std::cout << "Calculated energy: " << BendEnergy(kbend, ideal, theta) << " Actual: " << parameters[3] << std::endl;

    }
    return total_energy;
    std::cout << "Bend energy is: " << total_energy << std::endl;
}
