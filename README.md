# Finite Elements Exam Project: Groundwater Flow with Vertical Well

## Project Overview
This project presents a numerical investigation into groundwater flow within a domain containing a vertical well . Using a three-dimensional first-order (P1) Finite Element Method, the study compares four distinct mathematical formulations to evaluate their efficiency in handling boundary conditions and near-well singularities 
## Implementation Cases
The project is divided into four primary implementation strategies:

* **Case I**: Solves the problem on an annular cylinder with strong Dirichlet boundary conditions enforced on both the inner ($r$) and outer ($R$) boundaries using the analytical solution 
* **Case II**: Utilizes the same annular domain but replaces the inner Dirichlet condition with an inhomogeneous Neumann flux condition on the well wall ($\Gamma_r$) 
* **Case III**: Extends the domain to a full cylinder, representing the well extraction through a distributed volume source term ($f$) to regularize the mathematical singularity 
* **Case IV**: Models a full cylinder with a high-conductivity contrast ($K = 10^6$) in the inner well region ($\Omega_w$) compared to the soil ($\Omega_o$), with extraction applied via a Neumann condition on the top surface ($\Gamma_e$) .

## Key Findings
* **Convergence Rates**: Numerical results for Case I and II confirm theoretical optimal rates, with $L^2$ error convergence $pprox 1.9$ and $H^1$ error convergence $pprox 0.98$ .
* **Singularity Handling**: Case III demonstrated superior precision for small-radius wells, outperforming Case I by 10-20x through "singularity regularization" via volume sources .
* **Numerical Stability**: Case IV revealed significant implementation challenges, where extreme conductivity contrasts led to ill-conditioned systems and required specialized solver considerations .

## Technical Requirements
* **Framework**: Dune (Distributed and Unified Numerics Environment) .
* **Language**: C++ (supporting C++11 or higher).
* **Build System**: CMake.

## Author
* **Name**: Siqing Cai

* **Submission Date**: August 1, 2025 
