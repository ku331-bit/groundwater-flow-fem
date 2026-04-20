# Finite Elements Exam Project: Groundwater Flow with Vertical Well

## Project Overview
This project presents a numerical investigation into groundwater flow within a domain containing a vertical well [cite: 1]. Using a three-dimensional first-order (P1) Finite Element Method, the study compares four distinct mathematical formulations to evaluate their efficiency in handling boundary conditions and near-well singularities [cite: 219, 449].

## Implementation Cases
The project is divided into four primary implementation strategies:

* **Case I**: Solves the problem on an annular cylinder with strong Dirichlet boundary conditions enforced on both the inner ($r$) and outer ($R$) boundaries using the analytical solution [cite: 251, 252, 319].
* **Case II**: Utilizes the same annular domain but replaces the inner Dirichlet condition with an inhomogeneous Neumann flux condition on the well wall ($\Gamma_r$) [cite: 267, 268].
* **Case III**: Extends the domain to a full cylinder, representing the well extraction through a distributed volume source term ($f$) to regularize the mathematical singularity [cite: 282, 284, 730].
* **Case IV**: Models a full cylinder with a high-conductivity contrast ($K = 10^6$) in the inner well region ($\Omega_w$) compared to the soil ($\Omega_o$), with extraction applied via a Neumann condition on the top surface ($\Gamma_e$) [cite: 298, 299, 301, 872, 873].

## Key Findings
* **Convergence Rates**: Numerical results for Case I and II confirm theoretical optimal rates, with $L^2$ error convergence $pprox 1.9$ and $H^1$ error convergence $pprox 0.98$ [cite: 450, 454].
* **Singularity Handling**: Case III demonstrated superior precision for small-radius wells, outperforming Case I by 10-20x through "singularity regularization" via volume sources [cite: 722, 730].
* **Numerical Stability**: Case IV revealed significant implementation challenges, where extreme conductivity contrasts led to ill-conditioned systems and required specialized solver considerations [cite: 921, 922].

## Technical Requirements
* **Framework**: Dune (Distributed and Unified Numerics Environment) [cite: 357, 398].
* **Language**: C++ (supporting C++11 or higher) [cite: 321, 480].
* **Build System**: CMake.

## Author
* **Name**: Siqing Cai [cite: 2]
* **University ID**: ku331 [cite: 2]
* **Submission Date**: August 1, 2025 [cite: 3]
