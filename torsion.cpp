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


//--------------------------------------------------------------------------
/*
In order to determint the Torsional energy we have to do a few things beforehand
For each valid central bond sequence:
- Be able to obtain the dihedral angle based of the atomic coordinates (Vector3D struct) 
- map force constants based on atom type
- Calculate sum Torsional energy of all combinations of valid central bond sequences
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

                    std::cout << "Torsion: "
                    << A << "-" << B << "-"
                    << C << "-" << D << "\n";
                    torsions.push_back({A,B,C,D});
                }
            }
        }
        return torsions;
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

double CalculateDihedralAngle(Vector3D n1, Vector3D n2){
    double cos_theta = DotProduct(n1, n2) / (Magnitude(n1) * Magnitude(n2));
    cos_theta = std::clamp(cos_theta, -1.0, 1.0);
    double theta = std::acos(cos_theta);
    return theta;
}

//Finally we determine the Torsional Energy
double TorsionEnergy(double phi, double V1, double V2, double V3){
    return 0.5 * ( V1 * (1 + std::cos(phi)) +
                   V2 * (1 - std::cos( 2 * phi)) +
                   V3 * (1 + std::cos(3 * phi))
                );
}


double CalculateTorsionalEnergy(std::vector<std::array<int,4>> torsions, std::vector<Atom> atoms){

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

        std::map<std::vector<int>, std::vector<double>> fconst_map = {
            {{40,2,2,5}, {0.0, 12.0, 0.0}},
            {{4,2,40,28},{0.0, 3.60, 0.0}},
            {{4,2,2,5},{0.0, 12.0, 0.0}},
            {{2,2,40,28},{0.0, 3.756, -0.530}},
            {{3,6,1,5},{0.572, 0.0, -0.304}},
            {{3,3,6,1},{0.0, 5.5, 0.0}},
            {{1,6,3,7},{0.682, 7.184, -0.935}},
            {{1,6,3,3},{0.0, 5.5, 0.0}},
            {{7,3,3,7},{-0.26, 1.084, 0.193}},
            {{7,3,3,6},{-0.495, 0.793, -0.318}},
            {{6,3,3,7},{-0.495, 0.793, -0.318}},
            {{6,3,3,6},{0.269,0.437,0.0}},
            {{3,6,1,5},{0.572,0.0, -0.304}},
            {{7,3,6,1},{0.682,7.184,-0.935}}

        }; 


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
            std::vector<int> input = {atom_type[atoms[group[0] - 1].name],
                                    atom_type[atoms[group[1] - 1].name],
                                    atom_type[atoms[group[2] - 1].name],
                                    atom_type[atoms[group[3] - 1].name]
                                    };

            std::cout << atoms[group[0] - 1].name << " "
             << atom_type[atoms[group[1] - 1].name] << " "
             << atom_type[atoms[group[2] - 1].name] << " "
             << atom_type[atoms[group[3] - 1].name];

             std::cout << "\n";

            // std::cout << "whats in input: " << std::endl;
            // for(auto& val: input){

            //     std::cout << val << " ";
            // }

            //initialized force_constants vector
            std::vector<double> force_constants;
            std::vector<int> rev(input.rbegin(), input.rend());

            if (fconst_map.find(input) != fconst_map.end()){
                std::cout << "Found original" << std::endl;
                force_constants = fconst_map[input];
            }
            else if (fconst_map.find(rev) != fconst_map.end()){
                    std::cout << "Found reversed!" << std::endl;
                    force_constants = fconst_map[rev];
                }
            else{
                continue;
            }
            std::cout << "\n";


            double V1 = force_constants[0];
            double V2 = force_constants[1];
            double V3 = force_constants[2];

            result += TorsionEnergy(theta, V1, V2, V3);
        }


        return result;

    }

//need to find a way to read in the number of atoms and be flexible with the number of vectors
//How will you do thes arithmetic steps with differing atoms?

int main(){
    std::string atoms_file_path = "test_molecules/01_simple/DMEOXA01.mol2";

    std::vector<Atom> atoms = ExtractCoordinates(atoms_file_path);
    std::vector<Meta> metas = ExtractMetaInfo(atoms_file_path);
    std::vector<Bond> bonds = ExtractBondInfo(atoms_file_path);

    std::unordered_map<int, std::vector<int>> adjacency =  BuildAdjacencyList(bonds);

    std::vector<std::array<int,4>> torsions = BuildTorsions(bonds, adjacency);


    double torsional_energy = CalculateTorsionalEnergy(torsions, atoms);
    std::cout << torsional_energy << std::endl;

    return 0;
}