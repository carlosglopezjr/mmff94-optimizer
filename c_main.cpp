/*

Run from terminal

g++ -std=c++17 c_main.cpp mol2_parser.cpp -o mmff94

then run 
./mmff94


You will have to replace c_main.cpp with *your_main*.cpp then its the same thing

*/

#include "mmff94.hpp"
#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <map>



int main(){
    std::string atoms_file_path = "test_molecules/01_simple/CYANAM01.mol2";

    std::vector<Atom> atoms = ExtractCoordinates(atoms_file_path);
    std::vector<Meta> metas = ExtractMetaInfo(atoms_file_path);


    std::cout << "Information for Metas ------------------";
    std::cout     << " value.mol_id |"
                  << " value.num_atoms |"
                  << " value.num_bonds |"
                  << "\n";
    for(auto& value: metas){
        std::cout << value.mol_id << " "
                  << value.num_atoms << " "
                  << value.num_bonds << " " "\n";
    }

    std::cout << "Information for Atoms ------------------";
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
