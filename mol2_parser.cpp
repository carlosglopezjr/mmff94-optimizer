#include "mmff94.hpp"
#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <map>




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
