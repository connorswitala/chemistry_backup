#ifndef COMMON_H
#define COMMON_H


#include <iostream>
#include <vector>
#include <cassert>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <iomanip>
#include <string>
#include <map>
#include <unordered_map>
#include <chrono>
#include <array>
#include "commonPhysics.h"
#include "commonMath.h"

#define NOW std::chrono::high_resolution_clock::now();

std::ifstream openDataFile(const std::string& filename) {
    const std::vector<std::string> searchPaths = {
        "./",
        "../data/",
        "../../data/",
        "../../../data/"
    };

    for (const auto& path : searchPaths) {
        std::string fullPath = path + filename;
        std::ifstream file(fullPath);
        if (file.is_open()) {
            return file;   // NRVO / move
        }
    }

    throw std::runtime_error("File not found: " + filename);
}


void print_vector(const std::string name, 
                  const std::vector<double> vec) {

    std::cout << "Printing " << name << " vector:\n";

    int count = 0;

    for (int i = 0; i < vec.size(); ++i) {
        count++;
        std::cout << std::setprecision(5) << std::scientific << vec[i] << "\t";
    }

    std::cout << "Vector size = " << count << std::endl;
}

void print_matrix(const std::string name, 
                  const std::vector<double> vec,
                  int& cols,
                  int& rows) {

    std::cout << "Printing " << name << " vector:\n";

    for (int i = 0; i < rows; ++i) {
        for (int j = 0; j < cols; ++j) {
            int idx = i * cols + j ;
            std::cout << std::setprecision(5) << std::scientific << vec[idx] << "\t";
        }
        std::cout << std::endl;
    }
}

void print(double& val) {
    std::cout << val << std::endl;
}


#endif



