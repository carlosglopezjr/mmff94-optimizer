#include "mmff94.hpp"
#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <map>
#include <unordered_map>
#include <stdexcept>
#include <iomanip>

#include <armadillo> 


// // Imports to delete once done with this function --------------------------------

// struct Meta{
//     std::string mol_id;
//     int num_atoms;
//     int num_bonds;
// };

// struct Atom{
//     int id;
//     std::string name;
//     std::string atom_type;
//     double x, y, z;
//     double charge;
// };

// //two bonds because we only deal with one PAIR bond interaction at a time
// struct Bond {
//     int atom_id;
//     int atom1;
//     int atom2;
//     std::string bond_type;
// };

// //Below is a function to lookup force constants based on atom_type 
// struct ForceFieldData {
//     // N11, C11, H211, 
//     std::map<std::vector<std::string>, std::vector<int>> atom_types;
//     std::map<std::vector<std::string>, std::vector<double>> force_constants;
// };

// std::vector<Atom> ExtractCoordinates(std::string file_path){
//     /*
//     This function extracts atomoic coordinates from mol2 file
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

// //struct for BendStretching Data
// struct BendStretchingData {
//     std::map<std::vector<std::string>, std::vector<int>> atom_types;
//     std::map<std::vector<std::string>, std::vector<double>> parameters;
// };

// struct Vector3D {
//     double x, y, z;
// };

// double Euclidean(const Vector3D& v1, const Vector3D& v2){
//     double dx = v1.x - v2.x;
//     double dy = v1.y - v2.y;
//     double dz = v1.z - v2.z;
//     return std::sqrt(dx * dx + dy * dy + dz * dz);
// }

// // std::vector<std::array<int,2>> BuildBonds (Bond b1, Bond b2) {

// //     //Task: build all bond pairs in the molecule

// // }


// double StretchEnergy(double k, double i, Vector3D v1, Vector3D v2) {

//     // Might need input value for ideal (from map)

//     double actual = Euclidean(v1, v2);

//     double Drij = actual - i; // actual - ideal
//     double Drij_sqr = Drij * Drij;
//     double cs = -2.0; 
//     return 0.5 * 143.9325 * k * Drij_sqr 
//                     * (1 + cs * Drij + (7 / 12.0)* cs * cs * Drij_sqr);
// }


// BendStretchingData Stretch_ExtractConstantsData(std::string file_path,std::string force_const, std::string energyfunction){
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
//             break;
//         }
//     }

//     //skip 4 lines, data starts at line 5
//     for(int i = 0; i < 4; i ++){
//         std::getline(file, line);
//     }

//     //initialize atom_type map

//     std::map<std::vector<std::string>, std::vector<int>> atom_types;
//     std::map<std::vector<std::string>, std::vector<double>> force_constants;


//     while(std::getline(file, line)){
//         if (line.empty()){
//             break;
//         }
//         std:: istringstream iss(line);

//         std::vector<std::string> atoms;
//         std::vector<int> types;
//         std::string token;

//         while (atoms.size() < 2 && iss >> token){
//             if (token[0] == '#'){
//                 continue;
//             }
//             //std::cout<< line << std::endl;
//             atoms.push_back(token);
//         }

   
//         //Extract atom types, ignoring # annotations
//         while (types.size() < 2 && iss >> token){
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


//         atom_types[atoms] = types;

//         force_constants[atoms] = {
//             values[1],
//             values[2],
//             values[3],
//             values[4],
//             values[5]
//         };
    
//     }
//     return {atom_types,force_constants};
// }

// std::vector<double> ForceConstants(ForceFieldData data, std::vector<std::string> input){
//     //check original sequence
//     std::vector<int> types;
//     std::vector<double> constants;

//     if (data.atom_types.count(input)==0){
//         std::reverse(input.begin(), input.end());
//         std::cout << "This is the reversed sequence: " << std::endl;
//         std::cout << input[1] << " "
//         << input[2] << " "
//         << input[3];
//     }
//     //Check if a match exists
//     if(data.atom_types.count(input) > 0){
//         constants = data.force_constants.at(input);
//         return constants;
//     }
//     return {{0,0}};
// }

// double CalculateStretchEnergy(std::vector<Bond> bonds, std::vector<Atom> atoms, std::string file_path, std::string force_const) {
//     double total_energy = 0.0;

//     BendStretchingData data = Stretch_ExtractConstantsData(file_path, force_const, "bondstretching");
//     std::vector<std::array<int,2>> interactions;
//     std::vector<double> constants;

//     for(auto& groups: bonds) {

//         // Atom atom1;
//         // Atom atom2;
//         interactions.push_back({
//             groups.atom1,
//             groups.atom2
//         });
//     }

//     for(auto& in: interactions) {

//         const Atom& atom_i = atoms[in[0] - 1];
//         const Atom& atom_j = atoms[in[1] - 1];
        


//         std::vector<std::string> input = {atoms[in[0] - 1].name,
//                                           atoms[in[1] - 1].name};



//         Vector3D v1 = {atom_i.x, atom_i.y, atom_i.z};
//         Vector3D v2 = {atom_j.x, atom_j.y, atom_j.z};
//         //bondlength, ideallength, diff, strain energy, force constant
//         constants = data.parameters.at(input);
//         double ideal = constants[1];
//         double kstretch = constants[4];
//         // std::cout << "This is kstretch: " << kstretch << std::endl;

//         total_energy += StretchEnergy(kstretch, ideal, v1, v2);


//     }
//     return total_energy;
// }
//ADD THE FOLLOWING FUNCTION TO GENERAL
double MMFF94_ENERGY(std::vector<Bond> bonds,
    std::vector<Atom> atoms,
    std::string atoms_file_path,
    std::string force_const){


    std::unordered_map<int, std::vector<int>> adjacency =  BuildAdjacencyList(bonds);
    
    //OutofPlane energy
    double oop_energy = OutofPlaneEnergy(atoms, adjacency, atoms_file_path, force_const);

    //Torsional Energy
    std::vector<std::array<int,4>> torsions = BuildTorsions(bonds, adjacency);
    double torsion_energy = CalculateTorsionalEnergy(torsions, atoms, atoms_file_path, force_const);

    //StretchBending energy
    std::vector<std::array<int,3>> stretchbends = StretchBendInteractions(adjacency);
    double stretchbend_energy = StretchBendEnergyCalc(atoms, stretchbends, atoms_file_path, force_const);

    //Van der Waals Energy
    auto vdw_parameters = ExtractVdwParameters(atoms_file_path,force_const);
    EnergyResults vdw = CalculateVdwEnergy(atoms, bonds, vdw_parameters);

    //Electrostatic Interactions Energy NOT READY
    auto elec_atoms = Elec_ExtractCoordinates(atoms_file_path);
    for (size_t i = 0; i < atoms.size(); i++) {

        elec_atoms[i].x = atoms[i].x;
        elec_atoms[i].y = atoms[i].y;
        elec_atoms[i].z = atoms[i].z;
    }

    Elec_EnergyResults electro =
        CalculateElectrostaticEnergy(elec_atoms, bonds, 1.0);


    //Stretch Energy
    double stretch_energy = CalculateStretchEnergy(bonds, atoms, atoms_file_path, force_const);

    //Bend Energy
    std::vector<std::array<int,3>> bends = BuildBends(adjacency);
    double bend_energy = CalculateBendEnergy(bends, atoms, atoms_file_path, force_const);

    double total_Energy = oop_energy + torsion_energy + stretchbend_energy + vdw.energy + stretch_energy + bend_energy + electro.energy;
    //std::cout << "This is Total energy: " << total_Energy << std::endl;

    return total_Energy;
}
//A --------------------------------------------------------------------------------- 

arma::mat ExtractCoordinateMatrix(const std::vector<Atom>& atoms){
    arma::mat coordinates(atoms.size(), 3);

    for(size_t i = 0; i < atoms.size(); i++){
        coordinates(i,0) = atoms[i].x;
        coordinates(i,1) = atoms[i].y;
        coordinates(i,2) = atoms[i].z;
    }
    return coordinates;
}

arma::mat CentralDifferenceForceMatrix(std::vector<Bond> bonds, std::vector<Atom> atoms,std::string file_path, std::string force_const){
    double h = 1e-4;

    arma::mat forces(atoms.size(), 3, arma::fill::zeros);

    for (size_t i = 0; i < atoms.size(); i++) {
        for (size_t j = 0; j < 3; j++) {

            std::vector<Atom> atoms_plus = atoms;
            std::vector<Atom> atoms_minus = atoms;

            if (j == 0) {
                atoms_plus[i].x += h;
                atoms_minus[i].x -= h;
            }
            else if (j == 1) {
                atoms_plus[i].y += h;
                atoms_minus[i].y -= h;
            }
            else {
                atoms_plus[i].z += h;
                atoms_minus[i].z -= h;
            }

            double E_plus = MMFF94_ENERGY(bonds, atoms_plus, file_path,force_const);
            double E_minus = MMFF94_ENERGY(bonds, atoms_minus, file_path,force_const);

            forces(i, j) = -(E_plus - E_minus) / (2 * h);
        }
    }
    //forces.print("Force Matrix");
    return forces;
}

// //Golden section search to look for optimal stepsize
// struct Bracket{
//     double xleft;
//     double xright;
// };

double GoldenSectionSearch(Bracket bracket,
    std::vector<Bond> bonds,
    std::vector<Atom> atoms,
    arma::mat coordinates,
    arma::mat direction,
    std::string file_path,
    std::string force_const){

    double x1, x2, xl, xr, L, phi;

    xl = std::min(bracket.xleft, bracket.xright);
    xr = std::max(bracket.xleft, bracket.xright);

    double tolerance = 1e-06;

    // Calculate interval of uncertainty
    L = xr - xl;
    phi = (std::sqrt(5.0) - 1.0) / 2.0;

    // Calculate initial x1 and x2
    x1 = xl + std::pow(phi, 2) * L;
    x2 = xl + phi * L;

    // Lambda function to calculate energy at a given stepsize
    auto EvaluateEnergy = [&](double alpha) -> double {

        arma::mat new_coords = coordinates + (alpha * direction);
        std::vector<Atom> updated_atoms = atoms;

        for(size_t i = 0; i < atoms.size(); i++){
            updated_atoms[i].x = new_coords(i,0);
            updated_atoms[i].y = new_coords(i,1);
            updated_atoms[i].z = new_coords(i,2);
        }

        return MMFF94_ENERGY(
            bonds, updated_atoms, file_path, force_const
        );
    };

    // Calculate both initial energies outside the while loop
    double Ea_energy = EvaluateEnergy(x1);
    double Eb_energy = EvaluateEnergy(x2);

    while(L >= tolerance){

        if(Ea_energy > Eb_energy){

            // Shift interval to the right
            xl = x1;
            x1 = x2;

            // Reuse previously calculated energy
            Ea_energy = Eb_energy;

            L = xr - xl;
            x2 = xl + phi * L;

            // Only calculate energy for the new x2
            Eb_energy = EvaluateEnergy(x2);
        }
        else{

            // Shift interval to the left
            xr = x2;
            x2 = x1;

            // Reuse previously calculated energy
            Eb_energy = Ea_energy;

            L = xr - xl;
            x1 = xl + std::pow(phi, 2) * L;

            // Only calculate energy for the new x1
            Ea_energy = EvaluateEnergy(x1);
        }
    }

    double stepsize = (xl + xr) / 2.0;

    return stepsize;
}

std::vector<Atom> SteepestDescent(bool goldensectionsearch,
    double stepsize, double threshold,
    std::vector<Bond> bonds,
    std::vector<Atom> atoms,
    arma::mat coordinates,
    std::string file_path,
    std::string force_const){
    //constants
    double min_stepsize = 1e-10;
    bool converged = false;
    double GOLD = 1.618034;
    
    //pass in coords 
    arma::mat optimized_coords = coordinates; //oriignal atom coordinates at first

    optimized_coords.print("These are the initial coordinates: ");

    //calculate central difference force matrix
    arma::mat F = CentralDifferenceForceMatrix(bonds, atoms, file_path, force_const);

    double Old_E = MMFF94_ENERGY(bonds, atoms, file_path, force_const); //original atoms


    //begin while loop with a convergence threshold and counter
    int counter = 0;
    while (!converged && counter < 500){

        //Create new coordinates
        double F_norm = arma::norm(F,"fro");
        if (F_norm < threshold) {
            converged = true;
            break;
        }
        if (stepsize < min_stepsize) {
            std::cout << "Minimum step size reached.\n";
            break;
        }

        arma::mat direction = F / F_norm;

        if(goldensectionsearch){
            //insert equation here since we have to determine the stepsize using goldensectionsearch before calculating the new coords matrix
        auto findBracket = [&](double a, double b)-> Bracket {
            /*optimized_coords, direction, GOLD
            This lambda function brackets an interval where the energy point bx is lower than both ax and cx
            - This function assumes we are always going 'downhill' towards the min
            - If the starting energies result in Eb > Ea (Eb being uphill of Ea) we then:
                - swap ax, bx
                - swap Ea, Eb
            - cx could be negative which means it will either go along the direction variable,
            or go against it
            - we finally return brack [ax,cx]
            */
            double ax,bx,cx;
            bool bracketed = false;

            ax = a;
            bx = b;
            // std::cout << "This is ax: " << ax << std::endl;
            // std::cout << "This is bx: " << bx << std::endl;
            // std::cout << "\n" <<std::endl;

            arma::mat a_coords = optimized_coords + (ax * direction);
            std::vector<Atom> a_atoms = atoms;
            for(size_t i = 0; i <atoms.size();i++){
                a_atoms[i].x = a_coords(i,0);
                a_atoms[i].y = a_coords(i,1);
                a_atoms[i].z = a_coords(i,2);
            }
            //replace this with total energy later (instead of just stretch energy)
            double Ea_energy = MMFF94_ENERGY(bonds, a_atoms, file_path, force_const);

            arma::mat b_coords = optimized_coords + (bx * direction);
            std::vector<Atom> b_atoms = atoms;
            for(size_t i = 0; i <atoms.size();i++){
                b_atoms[i].x = b_coords(i,0);
                b_atoms[i].y = b_coords(i,1);
                b_atoms[i].z = b_coords(i,2);
            }
            //replace this with total energy later (instead of just stretch energy)
            double Eb_energy = MMFF94_ENERGY(bonds, b_atoms, file_path, force_const);

            // std::cout << "This is cluster b , a: " << Eb_energy << " , " << Ea_energy <<std::endl;
            if (Eb_energy > Ea_energy){
                std::swap(ax,bx);
                std::swap(Ea_energy,Eb_energy);
                // std::cout << "PERFORMING SWAP" << std::endl;
            }

            int counter = 0;

            while(!bracketed && counter < 100){
                cx = bx + GOLD * (bx-ax); //farther point built on b essentailly
                // std::cout << "This is cx: " << cx << std::endl;
                // std::cout << "\n" <<std::endl;


                arma::mat c_coords = optimized_coords + (cx * direction);
                std::vector<Atom> c_atoms = atoms;
                for(size_t i = 0; i <atoms.size();i++){
                    c_atoms[i].x = c_coords(i,0);
                    c_atoms[i].y = c_coords(i,1);
                    c_atoms[i].z = c_coords(i,2);
                }
                //replace this with total energy later (instead of just stretch energy)
                double Ec_energy = MMFF94_ENERGY(bonds, c_atoms, file_path, force_const);

                //1/2 Possiblilities - Were done bracketing or our point is lower and we need to shift our window
                if (Eb_energy < Ec_energy && Eb_energy < Ea_energy){
                    bracketed = true;
                    // std::cout << "This is Ea:" << Ea_energy <<std::endl;
                    // std::cout << "This is Eb:" << Eb_energy <<std::endl;
                    // std::cout << "This is Ec:" << Ec_energy <<std::endl;
                    // std::cout <<"This is bracket counter: " << counter << std::endl;
                    // std::cout << "This is current interval INSIDE: " << ax << ", " << bx << ", " << cx << std::endl;
                    return {ax,cx};
                }
                else if (Ec_energy < Ea_energy && Ec_energy < Eb_energy){
                    ax = bx;
                    bx = cx;
                    Ea_energy = Eb_energy;
                    Eb_energy = Ec_energy;
                    // std::cout << "Switching..." << std::endl;
                }
                // std::cout <<"This is bracket counter OUTSIDE: " << counter << std::endl;
                // std::cout << "This is current interval: " << ax << ", " << cx << std::endl;
                counter++;
                }
                throw std::runtime_error("Unable to bracket minimum.");
        };
        // end of Bracket -------------------------------------------------------------------------------------------------------

        //start of goldensearch implementation------------------------------------------------------------------------------------
        auto bracket = findBracket(0,stepsize);

        //std::cout << "This is our bracket interval: " << bracket.xleft << " , " << bracket.xright << std::endl;

        stepsize =  GoldenSectionSearch(bracket,bonds, atoms, optimized_coords, direction,file_path, force_const);


        }

        arma::mat new_coords = optimized_coords + (stepsize * direction);

        std::vector<Atom> updated_atoms = atoms;
        for(size_t i = 0; i <atoms.size();i++){
            updated_atoms[i].x = new_coords(i,0);
            updated_atoms[i].y = new_coords(i,1);
            updated_atoms[i].z = new_coords(i,2);
        }
        
        //Calculate the new enerrgy
        double New_E = MMFF94_ENERGY(bonds, updated_atoms, file_path, force_const);
        // if (counter % 50 == 0) {
        //     std::cout << "Iteration: " << counter << std::endl;
        //     std::cout << "Old energy: " << Old_E << std::endl;
        //     std::cout << "New energy: " << New_E << std::endl;
        //     std::cout << "Force norm: " << F_norm << std::endl;
        //     std::cout << "Step size: " << stepsize << "\n\n";
        // }
        std::cout << "Iteration: " << counter << std::endl;
        std::cout << "Old energy: " << Old_E << std::endl;
        std::cout << "New energy: " << New_E << std::endl;
        std::cout << "Force norm: " << F_norm << std::endl;
        std::cout << "Step size: " << stepsize << "\n\n";

        if(New_E < Old_E){
            double delta_E = std::abs(New_E - Old_E);
            std::cout << "Accepted\n";

            atoms = updated_atoms;
            optimized_coords = new_coords;
            Old_E = New_E;

            if(!goldensectionsearch){
                stepsize *= 1.2;
            }

            F = CentralDifferenceForceMatrix(bonds, atoms, file_path, force_const);

            // //Check to see if the difference is below the threshold
            // if( delta_E < threshold){
            //     std::cout << "CONVERGENCE HAS BEEN ACHIEVED!";
            //     converged = true;
            // }
        }
        else{
            std::cout << "Rejected\n";
            stepsize*=0.5;
        }
        
        counter++;
    }

    optimized_coords.print("These are the optimized coordinates: ");
    std::cout << "Converged: " << std::boolalpha
              << converged << std::endl;

    std::cout << "\nOptimization Method: "
          << (goldensectionsearch ?
              "Golden Section Search" :
              "Adaptive Steepest Descent")
          << std::endl;

    std::cout << "Converged: "
            << std::boolalpha << converged << std::endl;

    std::cout << "Final energy: "
            << Old_E << std::endl;

    std::cout << "Final force norm: "
            << arma::norm(F, "fro") << std::endl;

    std::cout << "Final step size: "
            << stepsize << std::endl;

    std::cout << "Iterations: "
            << counter << std::endl;

    std::vector<Atom> optimized_atoms = atoms;
            for(size_t i = 0; i <atoms.size();i++){
                optimized_atoms[i].x = optimized_coords(i,0);
                optimized_atoms[i].y = optimized_coords(i,1);
                optimized_atoms[i].z = optimized_coords(i,2);
            }

    return optimized_atoms;

}

void SaveOptimizedGeometry(
    const std::vector<Atom>& optimized_atoms,
    const std::string& input_path,
    const std::string& output_path)
{
    if (input_path == output_path) {
        throw std::runtime_error("Input and output must differ.");
    }

    std::ifstream input(input_path);
    std::ofstream output(output_path);

    if (!input.is_open() || !output.is_open()) {
        throw std::runtime_error("Could not open file.");
    }

    // Associate each atom ID with its optimized atom
    std::unordered_map<int, Atom> atom_map;

    for (const auto& atom : optimized_atoms) {
        atom_map.emplace(atom.id, atom);
    }

    std::string line;
    bool atom_section = false;

    while (std::getline(input, line)) {

        // Identify the section we are currently reading
        if (line.rfind("@<TRIPOS>", 0) == 0) {
            atom_section = (line == "@<TRIPOS>ATOM");

            output << line << "\n";
            continue;
        }

        if (atom_section && !line.empty()) {

            std::istringstream iss(line);

            int id;
            std::string name;
            double x, y, z;

            if (!(iss >> id >> name >> x >> y >> z)) {
                output << line << "\n";
                continue;
            }

            // Preserve everything after the coordinates
            std::string remaining;
            std::getline(iss, remaining);

            // Retrieve the corresponding optimized atom
            const Atom& atom = atom_map.at(id);

            output << std::setw(4) << id
                   << " " << std::left << std::setw(8) << name
                   << std::right
                   << std::fixed << std::setprecision(4)
                   << std::setw(12) << atom.x
                   << std::setw(12) << atom.y
                   << std::setw(12) << atom.z
                   << remaining << "\n";
        }
        else {
            // Copy all other sections without modification
            output << line << "\n";
        }
    }
}

// int main() {
//     std::string atoms_file_path = "../molecules/01_simple/DESYOP.mol2";
//     std::string force_const = "fconstant_lookup.txt";

//     std::vector<Atom> atoms = ExtractCoordinates(atoms_file_path);
//     //std::vector<Meta> metas = ExtractMetaInfo(atoms_file_path);
//     std::vector<Bond> bonds = ExtractBondInfo(atoms_file_path);
//     double stretch_energy = CalculateStretchEnergy(bonds, atoms, atoms_file_path, force_const);
//     //extract molecule name
//     std::filesystem::path molecule_name = atoms_file_path;
//     std::string molecule = molecule_name.stem().string();
//     std::cout << "Molecule: " << molecule << std::endl;
//     std::cout << "This is stretch_energy: " << stretch_energy << std::endl;
//     //ABOVE IS FOR BASIC STRETCH ENERGY CALCULATIONS ----------------------------------------------------------------------------------------------------

//     //VISUALIZATION code ----------------------------------------------------------------------------------------------------------------------------------
//     //CentralDifferences(atoms_file_path, atoms);
//     CentralDifferenceForceMatrix(bonds, atoms, atoms_file_path, force_const);

//     //Testing our SteepestDescent
//     double stepsize = 0.01;
//     double threshold = 1e-4;

//     arma::mat coordinates = ExtractCoordinateMatrix(atoms);

//     //SteepestDescent(stepsize,threshold, bonds, atoms,coordinates,atoms_file_path,force_const);
//     MMFF94_ENERGY(atoms,  bonds, atoms_file_path, force_const);
//     // for(auto atom:atoms){
//     //     std::cout << atom.x << " ";
//     // }
//     // std::cout << "\n";

//     // for(auto dis:atoms){
//     //     std::cout << dis.x + 0.5 << " ";
//     // }

//     // std::cout << "\n";

//     // for(auto change:atoms){
//     //     std::cout << change.x << " ";
//     // }


//     return 0;
// }