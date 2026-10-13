#ifndef FILEIO_H
#define FILEIO_H

#include <omp.h> // OpenMP for parallel processing
#include <random>
#include <vector>
#include <string>
#include <future> // for async to run functions in parallel
#include <thread>
#include <numeric>
#include <fstream>
#include <iostream>

#define EIGEN_USE_BLAS
#include <Eigen/Core>

typedef std::vector<std::vector<int>> intMatrix;

namespace fileio
{

    // std::tuple<intMatrix, std::vector<std::string>, std::vector<std::string>> loadMatrix(const std::string &filename, bool binary_mode);

    std::tuple<Eigen::MatrixXf, std::vector<std::string>, std::vector<std::string>> loadEigen(const std::string &filename, bool binary_mode, const bool subtract_by_one);

    std::tuple<Eigen::MatrixXf, std::vector<std::string>, std::vector<std::string>> load_grm(const std::string &filenameprefix);
    
    void parsePlinkFam(const std::string &filename, std::vector<std::string> &fid, std::vector<std::string> &iid);
    void write_grm(const Eigen::MatrixXf &K, const std::string &filenameprefix,
                   const std::vector<std::string> &fid, const std::vector<std::string> &iid,
                   const std::vector<std::string> &keep_id);

    void write_qcovar(const Eigen::MatrixXf &eigvecs, const std::string &filenameprefix,
                   const std::vector<std::string> &fid, const std::vector<std::string> &iid);
    
    template <typename Derived>
    void print_matrix(const Eigen::MatrixBase<Derived> &K, bool first_row_only)
    {
        if (first_row_only)
        {
            std::cout << K.row(0) << std::endl;
        }
        else
        {
            std::cout << K << std::endl;
        }
    }

}

#endif
