#pragma once

#include <string>
#include <vector>


//Included structs for files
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
    int id;
    int atom1;
    int atom2;
    std::string bond_type;
};


//included function declaration prototypes here (essentially a function header)
std::vector<Atom> ExtractCoordinates(std::string file_path);
std::vector<Meta> ExtractMetaInfo(std::string file_path);
