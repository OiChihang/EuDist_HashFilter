# Molecular Feature Array Euclidean Distance Filter

A Fortran package for filtering out molecules with similar molecular structures in xyz format.

## Features

- XYZ trajectory file parsing
- Energy range filtering 
- Molecular structure vector-based representation
- Mitigation of oversampling [ref.1]
- Permutation invariance of identical atoms enforced through invariant polynomials [ref.2]
- Asymptotic complexity reduction via hash-grid-based spatial partitioning [ref.3]
- Dataset filtering and preprocessing utilities

## Directory Structure

```bash
├── src/          # Fortran source files
│   ├── main.f90             # Main program
│   ├── xyz.f90              # Module
│   ├── pre.f90
│   ├── fi.f90               # Invariant polynomials
│   ├── feat.f90
│   └── filter_hash.f90      # Module
├── obj/          # Object File
├── bin/          # Example datasets
│   ├── aparameter           # parameters
│   └── euDist_filter        # Executable file
├── makefile
└── README.md
```

## Requirements

Tested on Linux

- Intel Fortran Compiler (ifort) with full OpenMP support
- GNU Make

## Compilation

``` bash
make
```

The executable will be generated in bin/

## Method

The workflow is

1. Reading geometries
2. Energy Preprocessing and Structure Loading
3. Feature Vector Generation
4. Hash-Grid Filtering

## Input

1. The input trajectory should contain

- Cartesian coordinates (Å)
- Single Point Energy (Hartree)
- Atom Symbols.

Users can modify the code to contain any molecular properties, such as

- Dipole Moment Components (Debye).

Example

```bash
6
-993.123456
O   0.000  0.000  0.000
H   ...
H   ...
...
```

2. Invariant polynomials and xyz module

The elements of a vector are functions of the internuclear distances.

Users can implement invariants themselves in the src/fi.f90.

The author suggests using an invariant polynomial with a similar number to the combination of n taken 2.

Users should modify the variable named nfeat in xyz module.

3. parameters

Users can modify the parameter in bin/aparameter.

```bash
input trajectory filename
output filename
Euclidean distance threshold
energy unit system conversion             1: au2ev, 2: au2cm, 0: au, 11:ev2au, 22:cm2au
energy preprocessing                      1: yes, 0: no
lower energy
upper energy
feature vector conversing function type   1: Exponential function, 2: Fractional functions, 3: linear functions(normally, c=1)
constant in the function
```

## Usage

``` bash
cd bin/
./euDist_filter
```

or

``` bash
cd bin/
./run.sh
```

## References

[1] Rongjun Chen. Fitting Potential Energy Surfaces with Fundamental Invariant Neural Network. PhD diss., Dalian Institute of Chemical Physics, Chinese Academy of Sciences. Advisor: Zhang Donghui.

[2] Bina Fu, Dong H Zhang, Accurate fundamental invariant-neural network representation of ab initio potential energy surfaces, National Science Review, Volume 10, Issue 12, December 2023, nwad321, https://doi.org/10.1093/nsr/nwad321

[3] Thomas Müller, Alex Evans, Christoph Schied, Alexander Keller. Instant neural graphics primitives with a multiresolution hash encoding. ACM Transactions on Graphics, 2022, 41(4), Article 102. https://doi.org/10.1145/3528223.3530127

## Citation

If you use this code in your research, please cite this GitHub repository.
The author appreciates your citation.

## Acknowledgments

The author gratefully acknowledges the use of the following artificial intelligence tools during the course of this work:

- ChatGPT by OpenAI (https://chat.openai.com)
- Claude by Anthropic (https://claude.ai)
- DeepSeek by DeepSeek (https://www.deepseek.com)
