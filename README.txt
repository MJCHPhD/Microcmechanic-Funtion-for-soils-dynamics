Micromechanical Model for Loose Sands (DMA + Hertz–Mindlin)
===========================================================

Overview
--------
This repository contains the MATLAB implementation of the micromechanical model 
developed to evaluate the dynamic mechanical properties of loose dry sands under 
very low confining stresses. The model integrates:

- Hertz–Mindlin elastic contact theory
- Grain surface roughness effects (σ_rms)
- Sliding and non-sliding contact partition
- Stress-dependent shear modulus degradation
- Micromechanical energy dissipation and damping ratio formulation

The model was developed by Caicedo et al. (2024). It is implemented in this doctoral thesis through Dynamic Mechanical Analysis (DMA) tests on Fontainebleau and TP-Lisbon sands.

Reference
---------

 Caicedo, B., Chaparro, M. J., Castillo Betancourt, J. P., Cabrera, M. A., Delage, P., Lognonné, P., and 
Banerdt, B. (2024). A micromechanical model for estimating loose sands' shear modulus and damping 
ratio under low stresses. Application to a Mars regolith simulant. Géotechnique, 1.37. 
https://doi.org/10.1680/jgeot.23.00244


------------------------------------------------------------

Repository structure
--------------------

micromech-model/
│
├── micromec.m               # Core micromechanical function
├── example_script.m         # Example usage and plotting (G–γ and D–γ)
│
├── Kc_Kh_05.txt             # Kc/Kh table (roughness vs confinement)
├── ft_Fn_initial.txt        # Initial Ft/Fn ratios from experimental data
├── d_initial.txt            # Reference damping per confining stress
│
├── figs/                    # Example figures (optional)
│   ├── G_vs_gamma.png
│   └── D_vs_gamma.png
│
└── README.txt               # Documentation

------------------------------------------------------------

micromec.m
----------
The main function computes three outputs:

- G     — shear modulus as a function of shear strain
- D     — damping ratio as a function of shear strain
- gamma — shear strain vector

Function signature:
[G,D,gamma] = micromec(emin,emax,Dr,n,Rg,Gg,v,rho, ...
                       sigma3,sigma_rms,mu_micro, ...
                       phi_macro,Hmic)

Dependencies:
The function requires three dataset files (included in this repository):

- Kc_Kh_05.txt       — roughness–confinement stiffness table
- ft_Fn_initial.txt  — initial tangential-to-normal force ratios
- d_initial.txt      — small-strain damping reference

------------------------------------------------------------

Example usage
-------------
A clean, simple example is provided in:

example_script.m

This script:
- Defines material parameters  
- Loops over confining stresses and roughness levels  
- Evaluates the micromechanical model  
- Generates subplot figures for each confinement:
    * G vs γ (logarithmic strain axis)
    * D vs γ
- Automatically labels each curve with σ3 and σ_rms

To run:
1. Place all files in the same folder.
2. Open MATLAB.
3. Run: example_script

------------------------------------------------------------

Dataset description
-------------------

1. Kc_Kh_05.txt  
   Matrix containing the ratio between the normal contact stiffness of rough 
   and smooth contacts.  
   Rows: confining stress (kPa)  
   Columns: RMS roughness (µm)

2. ft_Fn_initial.txt  
   Experimental data for the initial tangential-to-normal force ratio (Ft/Fn) 
   as a function of confinement.

3. d_initial.txt  
   Small-strain damping reference values for each confining stress.

------------------------------------------------------------



------------------------------------------------------------

Contact
-------
For questions or collaborations:

María Juliana Chaparro López  
Civil and Geotechnical Engineer  
Email: (mj.chaparro@uniandes.edu.co) 

Professor Bernardo Caicedo  

Email: (bcaicedo@uniandes.edu.co)


