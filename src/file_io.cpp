#include "file_io.h"

namespace fileio
{
    const uint8_t plink_bed_byte_header[3] = {0x6c, 0x1b, 1};

    // Count number of SNPs and number of individuals
    int countLines(const std::string &filename)
    {
        std::ifstream file(filename);
        if (!file)
        {
           throw std::ios_base::failure("Failed to open file: " + filename);
        }
        std::string line;
        int linenum = 0;
        while (std::getline(file, line))
        {
            if (line.empty())
            {
                continue;
            }
            char c = line[0];
            if (c == '#')
            {
                continue;
            }
            linenum++;
        }
        file.close();
        return linenum;
    }

    // Function to parse lines into a matrix (executed in parallel)
    intMatrix parseTextRow(const std::vector<std::string> &lines, const bool substract_by_one)
    {
        intMatrix matrix;
        matrix.reserve(lines.size());

        for (const auto &line : lines)
        {
            std::stringstream ss(line);
            std::vector<int> row;
            int value;
            while (ss >> value)
            {
                (substract_by_one) ? row.push_back(value - 1) : row.push_back(value);
            }
            matrix.push_back(std::move(row));
        }
        return matrix;
    }

    std::vector<std::future<intMatrix>> parseText(const std::string &filename, int &n_ind, int &m_snp,
                                                  std::vector<std::string> &fid, std::vector<std::string> &iid,
                                                  const bool substract_by_one)
    {
        std::ifstream file(filename);
        if (!file)
        {
            throw std::ios_base::failure("Failed to open file: " + filename);
        }
       
        std::vector<std::future<intMatrix>> futures;
        std::vector<std::string> batch;
        size_t batchSize = 1000; // Adjust based on file size and memory
        
        m_snp = countLines(filename);
        n_ind = 0;
        std::string line;
        // First read
        if (std::getline(file, line))
        {
            int value;
            std::istringstream iss(line);
            while (iss >> value)
            {
                n_ind++;
            }
        }

        // Reset file pointer to the beginning
        file.clear(); // Clear any EOF flags
        file.seekg(0, std::ios::beg);

        // Second read
        while (std::getline(file, line))
        {
            batch.push_back(std::move(line));
            // Process batch in a new thread when batch is full
            if (batch.size() >= batchSize)
            {
                futures.push_back(std::async(std::launch::async, parseTextRow, std::move(batch), substract_by_one));
                batch.clear();
            }
        }

        // Process the last batch
        if (!batch.empty())
        {
            futures.push_back(std::async(std::launch::async, parseTextRow, std::move(batch), substract_by_one));
        }

        file.close();
        fid.resize(n_ind, "0");
        iid.resize(n_ind);
        int count = 1;
        std::generate(iid.begin(), iid.end(), [&count]()
                      { return "id" + std::to_string(count++); });

        return futures;

    }

    void parsePlinkFam(const std::string &filename, std::vector<std::string> &fid, std::vector<std::string> &iid)
    {
        std::ifstream file(filename);
        if (!file)
        {
            throw std::ios_base::failure("Failed to open file: " + filename);
        }
        std::string line, tmpString;
        while (std::getline(file, line))
        {
            std::stringstream ss(line);
            ss >> tmpString;
            fid.push_back(tmpString);
            ss >> tmpString;
            iid.push_back(tmpString);
        }
    }

    intMatrix parsePlinkBedRow(std::vector<std::unique_ptr<unsigned char[]>> lines, int n_ind, 
                               const bool substract_by_one)
    {
        intMatrix matrix;
        const int N_INDIV_PER_BYTE = 4;
        int n_buf = ceil(1.0 * n_ind / 4);
        std::random_device rd;
        std::mt19937 gen(rd());

        // Calculate average allele frequency
        for (const auto &linePtr : lines)
        {
            std::vector<int> row;
            unsigned char value;

            int sum = 0;
            int count = 0;
            for (int pos = 0; pos < n_buf; ++pos)
            {
                // Handle number of individuals not a multiplier of 4
                int jmax = N_INDIV_PER_BYTE;
                if (pos == n_buf - 1)
                {
                    jmax = n_ind % N_INDIV_PER_BYTE;
                    jmax = (jmax == 0) ? N_INDIV_PER_BYTE : jmax;
                }
                unsigned char buf_k = linePtr[pos];
                // std::cout << std::bitset<8>(buf_k) << std::endl;
                for (int j = 0; j < jmax; ++j)
                {
                    value = (buf_k >> (2 * j)) & 3;
                    value--;
                    if (value != 0)
                        count++;
                    value = (value == 255) ? 0 : value;
                    sum += value;
                }
            }

            double prob = (sum * 1.0) / (count * 2.0);
            std::binomial_distribution<int> binom(2, prob);

            for (int pos = 0; pos < n_buf; ++pos)
            {
                // Handle number of individuals not a multiplier of 4
                int jmax = N_INDIV_PER_BYTE;
                if (pos == n_buf - 1)
                {
                    jmax = n_ind % N_INDIV_PER_BYTE;
                    jmax = (jmax == 0) ? N_INDIV_PER_BYTE : jmax;
                }
                // PLINK coding:
                // 00 -> 0
                // 01 -> missing
                // 10 -> 1
                // 11 -> 2
                unsigned char buf_k = linePtr[pos];
                for (int j = 0; j < jmax; ++j)
                {
                    value = (buf_k >> (2 * j)) & 3;
                    value--;
                    // Handle missing value
                    if (value == 0)
                    {
                        value = binom(gen);
                    }
                    // Convert 255 -> 0
                    value = (value == 255) ? 0 : value;
                    // row.push_back(1 - value);
                    (substract_by_one) ? row.push_back(1 - value) : row.push_back(value);
                }
            }
            matrix.push_back(std::move(row));
        }
        return matrix;
    }

    std::vector<std::future<intMatrix>> parsePlink(const std::string &filenameprefix, int &n_ind, int &m_snp,
                                                   std::vector<std::string> &fid, std::vector<std::string> &iid,
                                                   const bool subtract_by_one)
    {
        std::string filename;

        // Count number of individuals
        filename = filenameprefix + ".fam";
        n_ind = countLines(filename);
        int n_buf = ceil(1.0 * n_ind / 4);
        parsePlinkFam(filename, fid, iid);

        // Count number of snps
        filename = filenameprefix + ".bim";
        m_snp = countLines(filename);

        // Open .bed
        filename = filenameprefix + ".bed";
        std::ifstream file(filename, std::ios::in | std::ios::binary);
        if (!file)
        {
            throw std::ios_base::failure("Failed to open file: " + filename);
        }

        // Create an array to save the magic number
        uint8_t magic[3];
        file.read(reinterpret_cast<char *>(magic), sizeof(magic));
        for (int pos = 0; pos < 3; ++pos)
        {
            if (plink_bed_byte_header[pos] != magic[pos])
            {
                std::cout << "Input BED file is not in supported format. ";
                std::cout << "Either magic numbers do not match, or requested sample-major format is not supported.";
                std::cout << "Only latest locus-major format is supported!";
                exit(-1);
            }
        }

        // Read-in genotypes
        std::vector<std::future<intMatrix>> futures;
        std::vector<std::unique_ptr<unsigned char[]>> batch;
        size_t batchSize = 1000; // Adjust based on file size and memory
        // vector<unsigned char*> lines;
        for (int i = 0; i < m_snp; ++i)
        {
            std::unique_ptr<unsigned char[]> linePtr = std::make_unique<unsigned char[]>(n_buf);
            file.read(reinterpret_cast<char *>(linePtr.get()), n_buf);
            batch.push_back(std::move(linePtr));

            // // Process batch in a new thread when batch is full
            if (batch.size() > batchSize)
            {
                futures.push_back(std::async(std::launch::async, parsePlinkBedRow, std::move(batch), n_ind, subtract_by_one));
                batch.clear();
            }
        }
        // Process the last batch
        if (!batch.empty())
        {
            futures.push_back(std::async(std::launch::async, parsePlinkBedRow, std::move(batch), n_ind, subtract_by_one));
            batch.clear();
        }
        file.close();

        return futures;
    }

    std::tuple<Eigen::MatrixXf, std::vector<std::string>, std::vector<std::string>> loadEigen(const std::string &filename, bool binary_mode,
                                                                                              const bool subtract_by_one)
    {
        int n_ind, m_snp;
        std::vector<std::string> fid, iid;
        std::vector<std::future<intMatrix>> futures;
        if (binary_mode)
        {
            futures = parsePlink(filename, n_ind, m_snp, fid, iid, subtract_by_one);
        }
        else
        {
            futures = parseText(filename, n_ind, m_snp, fid, iid, !subtract_by_one);
        }

        Eigen::MatrixXf matrix(n_ind, m_snp);
        float *mat_data = matrix.data();
        size_t mat_idx = 0;
        for (auto &fut : futures)
        {
            std::vector<std::vector<int>> part = fut.get();
            for (int i = 0; i < part.size(); ++i)
            {
                for (int j = 0; j < n_ind; ++j)
                {
                    mat_data[mat_idx] = static_cast<double>(part[i][j]);
                    //mat_data[mat_idx] = static_cast<double>(part[i][j]);
                    mat_idx++;
                }
            }
        }
        return std::tuple<Eigen::MatrixXf, std::vector<std::string>, std::vector<std::string>>(matrix, fid, iid);
    }

    std::tuple<Eigen::MatrixXf, std::vector<std::string>, std::vector<std::string>> load_grm(const std::string &filenameprefix)
    {
        std::string filename;
        std::vector<std::string> fid, iid;
        filename = filenameprefix + ".grm.id";
        std::ifstream idfile(filename);
        if (!idfile)
        {
            throw std::ios_base::failure("Failed to open file: " + filename);
        }

        std::string f, i;
        while (idfile >> f >> i)
        {
            fid.push_back(f);
            iid.push_back(i);
        }
        idfile.close();

        filename = filenameprefix + ".grm.bin";
        std::ifstream binfile(filename, std::ios::binary);
        if (!binfile)
        {
            throw std::ios_base::failure("Failed to open file: " + filename);
        }

        std::size_t n_ind = fid.size();
        std::size_t num_values = n_ind * (n_ind + 1) / 2;
        std::vector<float> values(num_values);
        binfile.read(reinterpret_cast<char *>(values.data()), num_values * sizeof(float));
        binfile.close();

        // Fill Eigen matrix
        Eigen::MatrixXf K(n_ind, n_ind);
        K.setZero();
        std::size_t idx = 0;
        for (int i = 0; i < n_ind; ++i)
        {
            for (int j = 0; j <= i; ++j)
            {
                float val = values[idx++] / 2.0f; // Undo 2.0f scaling
                K(i, j) = val;
                K(j, i) = val; // Symmetric
            }
        }
        return std::tuple<Eigen::MatrixXf, std::vector<std::string>, std::vector<std::string>>(K, fid, iid);
    }

    void write_grm(const Eigen::MatrixXf &K, const std::string &filenameprefix,
                   const std::vector<std::string> &fid, const std::vector<std::string> &iid,
                   const std::vector<std::string> &keep_id)
    {
        // Count number of individuals
        std::string filename = filenameprefix + ".grm.bin";
        std::ofstream binfile(filename, std::ios::binary);
        if (!binfile)
        {
            std::cerr << "Error opening file!" << std::endl;
            return;
        }

        std::vector<int> indices;
        if (keep_id.empty()) 
        {
            indices.resize(K.rows());
            std::iota(indices.begin(), indices.end(), 0);
        } else 
        {
            for (const auto& s : keep_id) {
            auto it = std::find(iid.begin(), iid.end(), s);
            if (it != iid.end())
                indices.push_back(std::distance(iid.begin(), it)); 
            }
        }

        int n_ind = indices.size();
        // Write binary file
        for (size_t i = 0; i < n_ind; ++i) {
            for (size_t j = 0; j <= i; ++j) {
                float value = 2.0f * K(indices[i], indices[j]);
                binfile.write(reinterpret_cast<const char *>(&value), sizeof(float));
            }
        }
        binfile.close();
        std::cout << "GRM binary file written to " << filename << std::endl;

        filename = filenameprefix + ".grm.id";
        std::ofstream famfile(filename);
        if (!famfile)
        {
            std::cerr << "Error opening file!" << std::endl;
            return;
        }
        for (int i = 0; i < n_ind; ++i)
        {
            famfile << fid[indices[i]] << "\t" << iid[indices[i]] << std::endl;
        }
        famfile.close();
        std::cout << "Fam file written to " << filename << std::endl;
    }

    void write_qcovar(const Eigen::MatrixXf &eigvecs, const std::string &filenameprefix,
                   const std::vector<std::string> &fid, const std::vector<std::string> &iid) 
    {
        std::string filename = filenameprefix + ".qcovar";
        std::ofstream outfile(filename);
        int n_ind = eigvecs.rows();
        int k = eigvecs.cols();
        for (int i = 0; i < n_ind; ++i)
        {
            outfile << fid[i] << "\t" << iid[i] << "\t";
            for (int j = 0; j < k; ++j)
            {
                outfile << eigvecs(i, j);
                if (j != k - 1) 
                {
                    outfile << "\t";
                }
            }
            outfile << "\n";
        }
    }

}