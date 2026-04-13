# 01 - Introduction

## What is hNaF?

hNaF is a nonadiabatic dynamics software aimed at large-scale model tests on heterogeneous hardwares.

Heterogeneous hardwares are computation systems including computing devices of different architecture. Some common examples are
- CPU + GPU
- Processors + Coprocessors
The advantages of heterogeneous hardwares are a massive scale of parallelsim, which is the aim that hNaF is designed for. The current version supports the Sunway platform, but thanks to the layered programming model and the minimal C-language, the x86 homogeneous hardwares are also supported. Versions on other platforms can be easily implemented as well.

Nonadiabatic field is a novel independent-trajectory approach to nonadiabatic dynamics. By introducing nonadiabatic forces on nuclei contributed by electronic coherences, the approach benefits from pictorial advantages over mean-field and surface-hopping dynamics. The correlation function formalism further improves the performance. Overall, the NaF approach can give a robust description to various nonadiabatic processes.
The related article(s) are:
1. Baihua Wu, Bingqi Li, Xin He, Xiangsong Cheng, Jiajun Ren, Jian Liu*, "Nonadiabatic Field: A Conceptually Novel Approach for Nonadiabatic Quantum Molecular Dynamics", Journal of Chemical Theory and Computation, 21(8), 3775-3813 (2025).

Before introducing the installation and usage section, we briefly introduce our programming model.
## Concept: Programming model

The two keywords of our programming model are *heterogeneous* and *modularized dynamics*.
![the programming model of hNaF](hNaFProgrammingModel.png)
### Modularized dynamics

Any time-correlation functions by independent-trajectory nonadiabatic dynamics can be rewritten in the form,
$$
C_{AB}(t) \approx C^{-1}\sum^{N_{traj}}_{\alpha = 1}\tilde{A}(\mathbf{R}_\alpha(0),\mathbf{P}_\alpha(0),\mathbf{c}_\alpha(0),\dots)B(\mathbf{R}_\alpha(t),\mathbf{P}_\alpha(t),\mathbf{c}_\alpha(t),\dots)
$$
where $C$ stands for a normalization factor, $\mathbf{R}_\alpha,\mathbf{P}_\alpha$ for the nuclear coordinates and momentums for trajectory $\alpha$, $\mathbf{c}_\alpha$ for the electronic coefficients (the coordinates and momentums $\mathbf{x}_\alpha,\mathbf{p}_\alpha$ on the (generalized) constraint phase space in our formalism) and $\tilde{A},B$ for estimators for the time-correlation functions. The initial conditions $\mathbf{R}_\alpha(0),\mathbf{P}_\alpha(0)$ and $\mathbf{c}_\alpha(0)$ are sampled from pre-determined stochastic algorithms as an estimation of the phase space integral, and the time-evolution of the dynamical variables follows the nonadiabatic dynamics description with the potential and gradients of some systems or processes. Hence, the five-parts programming model for independent-trajectory nonadiabatic dynamics algorithm is
- System: Definition of the target system
- Initializer (IC): Sampling algorithm of the initial conditions. This is further seperated into
	- Nuclear initializer (NIC), and
	- Electronic initializer (EIC)
- Dynamics: Time evolution of the dynamical variables.
- Time-correlation function (TCF): Estimation of the time-correlation functions.
In method development and model testing, it's common to modify only one essential or combine essentials from different approaches, so we separate the essentials out and implement them independently.
### On heterogeneous software

hNaF models heterogeneous software as two layers, *host* and *device*. Host is the part dealing with input, output and parallel controlling, while the main algorithms of trajectory nonadiabatic dynamics are done on device. hNaF requires C support on both host and device, but allows different architecture and compilers. To achieve this, hNaF separates not only the main program but also functions of the modules into *host* part and *device* part according to the places they run on. A brief summary is listed below,
- Host
	- Hardware: Task management and file I/O
	- Main program: Task management, structure construction, the 2 layer parallelization management *among* nodes and *on* the node, tasks appointment to device via communicator and results processing
	- Modules: Parsing of the corresponding input, construction of data structure, selection of which branch of data structure and functions are used and broadcast of data onto devices
- Device
	- Hardware: Load of the main computation
	- Main program: A function with a void pointer input, receiving tasks & data via communicator, tasks calculation and data collection & sending back to host
	- Modules: Receiving the broadcasted data and casting the computation
- Layered parallelism
	- Among nodes: Managed on host by MPI
	- On the node: Managed on host by specified API (or just call the device function on homogeneous platforms)
	- Commucation between host and device: An organized commucator struct, passed through the void pointer of the device function.
