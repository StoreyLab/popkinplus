#include <omp.h> 
#include <string>
#include <chrono>
#include <iostream>

#include "utils.h"
#include "file_io.h"
#include "popkin.h"

int main(int argc, char* argv[]) {

    auto start = std::chrono::high_resolution_clock::now();
    std::string filename    = "";
    std::string outfilename = "";
    std::string keep_list   = "";
    int n_pc                = 3;
    bool binary_mode        = false;
    bool cal_romsc          = false;
    bool cal_morsc          = false;
    bool cal_king_wf        = false;
    bool cal_king_bf        = false;
    bool cal_wg             = false;
    bool cal_dw             = false;
    bool subtract_by_one    = true;
    bool cal_pca            = false;
    bool is_input_bfile     = false;
    bool is_input_grm       = false;

    int num_threads = omp_get_max_threads(); 

    // Command-line argument parsing
    for (int i = 1; i < argc; i++) {
        std::string arg = argv[i];
        if (arg == "--tfile" && i + 1 < argc) {
            filename = argv[i + 1];
            i++;
        } else if (arg == "--nthreads" && i + 1 < argc) {
            num_threads = std::stoi(argv[i + 1]);
            i++;
        } else if (arg == "--bfile" && i + 1 < argc) {
            filename = argv[i + 1]; 
            binary_mode = true;
            is_input_bfile = true;
            i++;
        } else if (arg == "--grm" && i + 1 < argc) {
            filename = argv[i + 1];
            is_input_grm = true;
            i++;
        } else if (arg == "--keep" && i + 1 < argc) {
            keep_list = argv[i + 1];
            i++;
        } else if (arg == "--out" && i + 1 < argc) {
            outfilename = argv[i + 1];
            i++;
        } else if (arg == "--romsc") {
            cal_romsc = true;
            subtract_by_one = false;
        } else if (arg == "--morsc") {
            cal_morsc = true;
            subtract_by_one = false;
        } else if (arg == "--kingwf") {
            cal_king_wf  = true;
            subtract_by_one = false;
        } else if (arg == "--kingbf") {
            cal_king_bf  = true;
            subtract_by_one = false;
        } else if (arg == "--wg") {
            cal_wg  = true;
            subtract_by_one = true;
        } else if (arg == "--dw") {
            cal_dw  = true;
            subtract_by_one = false;
        } else if (arg == "--pca") {
            cal_pca = true;
        } else if (arg == "--help") {
            utils::print_correct_usage();
            return(0);
        } else if (arg == "--n-pc" && i + 1 < argc)
        {
            n_pc = std::stoi(argv[i + 1]);
            i++;
        } else {
            utils::print_correct_usage();
            return(-1);
        }
    }
    
    // Load genotypes
    try {
        std::vector<std::string> keep_fid, keep_iid;
        if (! keep_list.empty()) 
        {
            fileio::parsePlinkFam(keep_list, keep_fid, keep_iid);
        }
        std::cout << "Keep fam loaded!" << std::endl;
        
        if (is_input_bfile) 
        {
            auto [geno, fid, iid] = fileio::loadEigen(filename, binary_mode, subtract_by_one);
            std::cout << "Genotypes loaded!" << std::endl;

            // Estimate kinship
            Eigen::MatrixXf kinship;
            if (cal_romsc) 
            {
                kinship = popkin::romsc(geno);
                outfilename = outfilename.empty() ? "romsc" : outfilename;
            }
            else if (cal_morsc)
            {
                kinship = popkin::morsc(geno);
                outfilename = outfilename.empty() ? "morsc" : outfilename;
            }
            else if (cal_king_wf)
            {
                kinship = popkin::king_within_family(geno);
                outfilename = outfilename.empty() ? "king_wf" : outfilename;
            }
            else if (cal_king_bf)
            {
                kinship = popkin::king_between_family(geno);
                outfilename = outfilename.empty() ? "king_bf" : outfilename;
            }
            else if (cal_dw) {
                kinship = popkin::daywilliams(geno);
                outfilename = outfilename.empty() ? "daywilliams" : outfilename;
            }
            else if (cal_wg)
            {
                kinship = popkin::weirgoudet(geno);
                outfilename = outfilename.empty() ? "weirgoudet" : outfilename;
            }
            else 
            {
                kinship = popkin::popkin(geno);
                outfilename = outfilename.empty() ? "popkin" : outfilename;
            }

            if (cal_pca) {
                int n_ind = kinship.rows();
                Eigen::MatrixXf covar = Eigen::MatrixXf::Constant(n_ind, 1, 1.0f);
                Eigen::MatrixXf eigvecs = popkin::top_k_eigenvectors(kinship, covar, n_pc);
                if (eigvecs.size() == 0) 
                {
                    eigvecs = popkin::top_k_eigenvectors(kinship, covar, n_pc - 1);
                }
                fileio::write_qcovar(eigvecs, outfilename, fid, iid);
            }
            // Save
            fileio::write_grm(kinship, outfilename, fid, iid, keep_iid);
        }

        if (is_input_grm)
        {
            auto [kinship, fid, iid] = fileio::load_grm(filename);
            std::cout << "Kinship loaded!" << std::endl;
            // Save
            fileio::write_grm(kinship, outfilename, fid, iid, keep_iid);
        }
        

        // Execution time
        auto end = std::chrono::high_resolution_clock::now();
        auto duration = std::chrono::duration_cast<std::chrono::seconds>(end - start).count();
        int minutes = static_cast<int>(duration) / 60;
        int seconds = static_cast<int>(duration) % 60;
        std::cout << "Execution time: " << minutes << ":" << seconds << std::endl;
        return 0;
    }
    catch (const std::ios_base::failure& e)
    {
        std::cout << e.what() << std::endl;
        return 1;
    }
}

