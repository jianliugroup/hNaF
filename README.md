# hNaF

![https://jianliugroup-pku.github.io/GroupPage/images/research/hNAD-logo.png](https://jianliugroup-pku.github.io/GroupPage/images/research/hNAD-logo.png)

hNaF: Nonadiabatic Field for Heterogeneous Hardware

## Introduction

hNaF is a nonadiabatic dynamics program designed for ultra-high throughput model tests and method developments on heterogeneous computation platforms. Homemade computational platforms are usually equipped with specially designed heterogeneous hardwares, parallel interfaces and limited supports to the programming languages. By modularizing the computation tasks and separating out the parallel layers, hNaF enables us to test our new nonadiabatic dynamics methods rapidly, making full use of the homemade hardwares, for example, the new Sunway supercomputer.

Related papers:

1. Baihua Wu, Bingqi Li, Xin He, Xiangsong Cheng, Jiajun Ren, Jian Liu*, "Nonadiabatic Field: A Conceptually Novel Approach for Nonadiabatic Quantum Molecular Dynamics", Journal of Chemical Theory and Computation, 21(8), 3775-3813 (2025) [https://doi.org/10.1021/acs.jctc.5c00181]

## Installation

With Intel MKL and `icx` available, one can use `make install` to compile hNaF.

Otherwise, a C-compiler together with a compatible [LAPACKE](https://netlib.org/lapack/lapacke.html) is required to compile hNaF on a commercial x86 machine. See our tutorial to configure the compiling procedure.

For compiling hNaF on heterogeneous platforms, we currently support Sunway platform only. You can either contact our maintainers, or follow our example of implementation on Sunway platform.

## Documentation

hNaF is documented with Doxygen. Type `doxygen` at the root directory of hNaF to compile the document, and `docs/doxygen/html/index.html` is the entry to the Doxygen documentation.

Otherwise, one can explore tutorials in markdown under `docs/res/tutorials/`.

## Contributor

hNaF is contributed and currently maintained by

- Bingqi Li (bqli@pku.edu.cn, Peking University)

## LICENSE and citation

hNaF is licensed under Apache 2.0 License with a NOTICE file regarding proper citations. Please cite the "related papers" aforementioned together with this repository when citing hNaF.
