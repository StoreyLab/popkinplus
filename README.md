# popkin+

`popkin+` is a software package that extends the R package [popkin](https://github.com/StoreyLab/popkin) to be scalable for population kinship analysis in biobank-scale data. The original 

## Installation 

### Mac OS system 

First, install OpenMP via the following commands. One may skip these steps if OpenMP has already been installed. 

```
# Install openmp
brew install llvm
brew install libomp
```

Next, install popkin+ via the following commands.

```
brew install cmake # one may skip if cmake installed 

git clone https:://github.com/StoreyLab/popkinplus
cd popkinplus
cmake -B build \
    -DCMAKE_C_COMPILER=$(brew --prefix llvm)/bin/clang \
    -DCMAKE_CXX_COMPILER=$(brew --prefix llvm)/bin/clang++ 
cd build
make
```

### Windows system 

First, install VS Code IDE to install Windows SDK, Microsoft Visual C++, OpenMP, and etc. 
Next, in the Developer PowerShell for VS 2022, or Developer Command Prompt for VS 2022, run the following command:

```
winget install Kitware.CMake # one may skip if cmake installed 

git clone https:://github.com/StoreyLab/popkinplus
cd popkinplus
cmake -G "NMake Makefiles" -B build
cd build 
nmake 
```

### Linux system 

```
git clone https:://github.com/StoreyLab/popkinplus
cd popkinplus
cmake -B build \
    -DCMAKE_C_COMPILER=$(which gcc) \
    -DCMAKE_CXX_COMPILER=$(which g++) 
cd build
make
```

## Examples 

### Mac OS system

```
build/popkin+ --bfile ./data/geno_example --out ./data/kinship_example
```

### Windows system 

```
 .\build\popkin+.exe --bfile .\data\geno_example --out .\data\kinship_example
```

### Linux system 

```
build/popkin+ --bfile ./data/geno_example --out ./data/kinship_example
```

## Applet 

A pre-configured applet for the UKBB RAP platform is hosted in the <https://github.com/StoreyLab/popkinplus/tree/main/applet/popkinplus-applet>. Comprehensive execution and configuration instructions are provided in the associated README.md.

## License 

This project is licensed under the MIT License. See the LICENSE file for details.

### Third-Party Software

This project incorporates the following open-source libraries:

[Eigen](https://libeigen.gitlab.io/) (MPL 2.0): A C++ template library for linear algebra.

[Spectra](https://spectralib.org/) (MPL 2.0): A library for large-scale eigenvalue problems.

## Citations


