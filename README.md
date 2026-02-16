# Creating Kinks with Quantum Mediation: Numerical Implementation

This repository contains the Fortran source code used for the numerical simulations in the paper:

**"Creating kinks with quantum mediation"** *Omer Albayrak and Tanmay Vachaspati* [arXiv:2308.01962 [hep-ph]](https://arxiv.org/abs/2308.01962)

## Scientific Context

The code simulates a (1+1)-dimensional scalar field theory involving three distinct fields:
1. **$\phi$ (Classical):** The field that supports topological kink/antikink solutions.
2. **$\psi$ (Classical):** The field representing initial scattering wavepackets.
3. **$\rho$ (Quantum):** The mediating field that interacts with both $\phi$ and $\psi$.

The objective is to demonstrate that kink-antikink pairs can be produced from $\psi$-wavepacket scattering even in the absence of a direct $\phi$-$\psi$ interaction term. This is achieved by accounting for the quantum backreaction of the $\rho$ field using the **Classical-Quantum Correspondence (CQC)** method.

## Code Structure & Branches

The repository is organized based on the computing environment and the specific requirements of the simulation runs:

* **`main` branch:** Contains the **Serial Version** of the code. This is the primary development branch, intended for debugging and running smaller-scale simulations on local workstations.
* **Cluster Branches:** Other branches (e.g., `parallel` or specific cluster names) contain optimized versions designed for High-Performance Computing (HPC) environments. These versions handle larger lattice sizes ($N$) and the ensemble averages required for the CQC method more efficiently.

## Technical Details

### Numerical Method
- **Integration:** The evolution of the classical fields ($\phi, \psi$) and the $N^2$ classical oscillators representing the quantum field ($\rho$) is performed using a **Position Verlet** (symplectic) scheme.
- **Lattice:** The simulation is defined on a discrete spatial lattice of size $N$ with lattice spacing $a$.
- **Renormalization:** The code implements the counter-terms derived in the paper to ensure that the physical results remain finite and independent of the ultraviolet cutoff as $a \to 0$.

### Field Equations
The code solves the coupled equations of motion derived from the Hamiltonian:
$$H = H_\phi + H_\psi + H_\rho + H_{int}$$
where the interaction term $H_{int}$ mediates the energy transfer from $\psi$ to $\phi$ via the quantum excitations of $\rho$.

## Transparency & Reproducibility

This code is provided to ensure the transparency of the results presented in the associated publication. It documents the specific discretization of the equations of motion, the initialization of the vacuum state for the mediating field, and the boundary conditions used to study the scattering process.

## Citation

If referencing this work or using the logic within this implementation, please cite:

```bibtex
@article{Albayrak:2023dul,
    author = "Albayrak, Omer and Vachaspati, Tanmay",
    title = "{Creating kinks with quantum mediation}",
    eprint = "2308.01962",
    archivePrefix = "arXiv",
    primaryClass = "hep-ph",
    reportNumber = "CERN-TH-2023-154",
    doi = "10.1103/PhysRevD.109.036001",
    journal = "Phys. Rev. D",
    volume = "109",
    number = "3",
    pages = "036001",
    year = "2024"
}
