#include "utils.h"
#include <iostream>

namespace utils {
    void print_correct_usage()
    {
        std::cout << "Popkin+ Options:\n"
			      << "\t--bfile <input PLINK genotype file> Path to PLINK binary prefix>\n"
			      << "\t--tfile <input tabular file> File path for genotype calls in numeric format (0, 1, 2)\n"
                  << "\t--out <output prefix> Output prefix (default: popkin)\n" 
                  << "\t--nthreads <number of threads>  Number of threads to use (default: omp_get_max_threads())\n"
                  << "\t--help Print out the usage of popkin+\n";
    }
}
