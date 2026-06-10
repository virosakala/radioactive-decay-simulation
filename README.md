# Radioactive Decay Chain Simulation

## Project Architecture
This repository contains a Python-based numerical simulation of a three-stage radioactive decay chain (Isotope A -> Isotope B -> Stable Isotope C). The simulation models the continuous-time Markov process governing the decay using the Bateman equations.

## Mathematical Formulation
The macroscopic behavior of the isotope populations is governed by a system of coupled, first-order, linear ordinary differential equations:

* dN_A/dt = -λ_A * N_A
* dN_B/dt = (λ_A * N_A) - (λ_B * N_B)
* dN_C/dt = λ_B * N_B

Where `λ` represents the decay constant for each respective isotope, calculated via `λ = ln(2) / t_half`.

## Computational Methodology
The system of differential equations is solved numerically utilizing the explicit Runge-Kutta method of order 5(4) (`RK45`) provided by the `scipy.integrate.solve_ivp` module. 

## Quantitative Visualization
The resulting population vectors are projected onto a continuous time domain. The simulation dynamically calculates and marks the transient equilibrium point (t_max) where the production rate of Isotope B equals its decay rate.

![Decay Simulation Plot](decay_simulation_plot.png)

## Dependencies
* Python 3.11
* NumPy (Numerical array operations)
* SciPy (ODE Integration)
* Matplotlib (Kinematic visualization)