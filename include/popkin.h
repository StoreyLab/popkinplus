#ifndef POPKINPLUS_H
#define POPKINPLUS_H

#include <omp.h>  // OpenMP for parallel processing
#include <vector>
#include <string>
#include <thread>
#include <random>
#include <algorithm>
#include <stdexcept>
#include <Eigen/Dense>
#include <Spectra/SymEigsSolver.h>
#include <Spectra/MatOp/DenseSymMatProd.h>

typedef std::vector<std::vector<int>> intMatrix; 

namespace popkin
{
    Eigen::MatrixXf popkin(const Eigen::MatrixXf &X);

    Eigen::MatrixXf romsc(Eigen::MatrixXf &X);

    Eigen::MatrixXf morsc(Eigen::MatrixXf &X);

    Eigen::MatrixXf king_within_family(Eigen::MatrixXf &X);

    Eigen::MatrixXf king_between_family(Eigen::MatrixXf &X);

    Eigen::MatrixXf daywilliams(Eigen::MatrixXf &X);

    Eigen::MatrixXf weirgoudet(Eigen::MatrixXf &X);
    
    float popkin_fst(const Eigen::MatrixXf &K);

    Eigen::MatrixXf top_k_eigenvectors(const Eigen::MatrixXf& kinship, const Eigen::MatrixXf& W, int k);
} 

#endif // POPKINPLUS_H
