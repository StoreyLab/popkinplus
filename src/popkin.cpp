#include "popkin.h"
#include <iostream>

namespace popkin
{
    
    Eigen::MatrixXf popkin(const Eigen::MatrixXf &X)
    {
        int m_snp = X.cols();
        int n_ind = X.rows();
        double scale = static_cast<float>(-m_snp);
        Eigen::MatrixXf kinship = X * X.transpose();
        kinship.array() /= scale;
        kinship.array() += 1.0f;
        float A_min = kinship.maxCoeff();
        kinship.array() /= (-A_min);
        kinship.array() += 1.0f;  
        return kinship;
    }


    Eigen::MatrixXf romsc(Eigen::MatrixXf &X)
    {
        int m_snp = X.cols();
        int n_ind = X.rows();
        Eigen::RowVectorXf colMeans = 0.5 * X.colwise().mean();
        float scale = 4 * colMeans.dot(Eigen::RowVectorXf::Ones(m_snp) - colMeans);
        X.rowwise() -= 2 * colMeans;
        Eigen::MatrixXf kinship = X * X.transpose();
        kinship /= scale;
        return kinship;
    }

    Eigen::MatrixXf morsc(Eigen::MatrixXf& X)
    {
        int m_snp = X.cols();
        int n_ind = X.rows();

        // Step 1: compute allele frequencies \hat{p}_i
        Eigen::VectorXf p_hat = X.colwise().mean() / 2.0; 
        for (int i = 0; i < m_snp; ++i) {
            float pi = p_hat(i);
            float denom = std::sqrt(4.0f * pi * (1.0f - pi));
            if (denom != 0.0) {
                X.col(i).array() -= 2.0f * pi;
                X.col(i).array() /= denom;
            } else {
                X.col(i).setZero(); // monomorphic SNP → zero out column
            }
        }
        Eigen::MatrixXf kinship = (X * X.transpose()) / static_cast<double>(m_snp);
        return kinship;
    }

    Eigen::MatrixXf king_within_family(Eigen::MatrixXf &X)
    {
        int m_snp = X.cols();
        int n_ind = X.rows();
       
        Eigen::MatrixXf numer = 2.0f * (X * X.transpose()) / static_cast<float>(-m_snp);

        Eigen::VectorXf row_mean_sq = X.array().square().rowwise().mean();
        numer += row_mean_sq.replicate(1, n_ind);
        numer += row_mean_sq.transpose().replicate(n_ind, 1);

        Eigen::VectorXf denom_vec = (X.array() == 1).cast<float>().rowwise().mean();
        Eigen::MatrixXf denom = denom_vec.replicate(1, n_ind);
        denom += denom_vec.transpose().replicate(n_ind, 1);

        Eigen::MatrixXf kinship = 0.5f - 0.5f * (numer.cwiseQuotient(denom)).array();
        return kinship;

    }

    Eigen::MatrixXf king_between_family(Eigen::MatrixXf &X)
    {
        int m_snp = X.cols();
        int n_ind = X.rows();
       
        Eigen::MatrixXf numer = 2.0f * (X * X.transpose()) / static_cast<float>(-m_snp);

        Eigen::VectorXf row_mean_sq = X.array().square().rowwise().mean();
        numer += row_mean_sq.replicate(1, n_ind);
        numer += row_mean_sq.transpose().replicate(n_ind, 1);

        Eigen::VectorXf denom_vec = (X.array() == 1).cast<float>().rowwise().mean();
        Eigen::MatrixXf denom = denom_vec.replicate(1, n_ind).cwiseMin(denom_vec.transpose().replicate(n_ind, 1));
        Eigen::MatrixXf kinship = 0.5f - 0.25f * (numer.cwiseQuotient(denom)).array();
        return kinship;
    }

    Eigen::MatrixXf weirgoudet(Eigen::MatrixXf &X)
    {
        std::size_t m_snp = X.cols();
        std::size_t n_ind = X.rows();
        float scale = static_cast<float>(m_snp);
        Eigen::MatrixXf kinship = X * X.transpose();
        kinship.array() /= scale;
        kinship.array() -= 1.0;
        double sum = 0.0;
        for (std::size_t i = 0; i < n_ind - 1; ++i)
        {
            for (std::size_t j = i + 1; j < n_ind; ++j)
            {
                sum += static_cast<double>(kinship(i, j));
            }
        }
        
        std::size_t count = n_ind * (n_ind - 1);
        float mean = static_cast<float>(2.0 * sum / count);

        kinship.noalias() = -kinship;

        kinship.array() += mean;
        kinship.array() /= mean;
        return kinship;
    }

    Eigen::MatrixXf daywilliams(Eigen::MatrixXf &X)
    {
        int m_snp = X.cols();
        int n_ind = X.rows();
        double scale = static_cast<double>(m_snp);
        Eigen::VectorXf p_hat = X.colwise().mean() / 2.0; 
        X.array() -= 1.0;
        Eigen::MatrixXf kinship = X * X.transpose();
        kinship /= scale;

        double offset = (4 * p_hat.array() * (1 - p_hat.array())).mean();
        kinship.array() += (offset - 1);
        kinship.array() /= offset;
        return kinship;
    }


    float popkin_fst(const Eigen::MatrixXf &K)
    {
        int n_ind = K.rows();
        double sum = 0.0;
        for (int i = 0; i < n_ind; ++i)
        {
           
            sum += static_cast<double>(K(i, i));
        }
            
        double mean = sum / n_ind;
        return 2.0f * (static_cast<float>(mean) - 0.5f);
    }

    Eigen::MatrixXf top_k_eigenvectors(const Eigen::MatrixXf& kinship, const Eigen::MatrixXf& W, int k) {
        Eigen::MatrixXf proj_kinship = kinship;
        if (W.size() != 0)
        {
            Eigen::MatrixXf WtW = W.transpose() * W;
            //Eigen::MatrixXf WtWinv = WtW.inverse();  // Or use LLT for stability
            Eigen::MatrixXf WtWinv = WtW.ldlt().solve(Eigen::MatrixXf::Identity(WtW.rows(), WtW.cols()));
            proj_kinship.noalias() -= (kinship * W) * WtWinv * W.transpose();
        }

        Spectra::DenseSymMatProd<float> op(proj_kinship);

        // Construct eigen solver object, requesting the largest three eigenvalues
        Spectra::SymEigsSolver<Spectra::DenseSymMatProd<float>> eigs(op, k, k * 2);

        // Initialize and compute
        eigs.init();
        int nconv = eigs.compute(Spectra::SortRule::LargestAlge);

        // Retrieve results
        Eigen::MatrixXf eigvecs;
        if(eigs.info() == Spectra::CompInfo::Successful)
            eigvecs = eigs.eigenvectors();
        return eigvecs;
    }


}
