# STAGGER-grid overview
Overview of the updated staggergrid with instructions how to use the data.
Relevant links: [Rodríguez Díaz et al. (2024)](https://ui.adsabs.harvard.edu/abs/2024arXiv240507872R/abstract) and
[STAGGER-website](https://3dsim.oca.eu/fr/the-stagger-grid-2-0)

The grid can be downloaded from Zenodo, divided into dwarfs and giants.
Dwarfs: https://zenodo.org/records/18836730
Giants: https://zenodo.org/records/21809779

The grid contains ten snapshots for each model atmosphere, carefully selected using the procedure defined in the paper.
Each snapshot is presented in the original STAGGER format (316 MB) and a processed format (35 MB) that is ready to be used in spectrum synthesis codes. 
In addition, the equation of state (EOS) is stored in a separate binary file, which can be used to compute additional variables such as pressure, entropy and optical depth at 500 nm. 

Instructions on how to use the data: [INSTRUCTIONS](INSTRUCTIONS.md)

Overview of all the available models: [GRID_STATUS](GRID_STATUS.md). This overview file contains information on the target and emergent temperature (+ error), surface gravity, metallicity, horizontal and vertical extend in units of Mm (10<sup>9</sup> m), if the model is relaxed/finished, if the model is new, if the model has peculiar outer layers (see paper Section 3.2) and general comments. 
Note! If Teff_real is zero, the model is not yet processed to be in the public grid.

To create the initial snapshot, mesh and namelist of a new 3D model by scaling a relaxed grid model:
[initialising_new_models](initialising_new_models/README.md).



Written and maintained by Cis Lagae, University of Warwick (UK).
GDL functions and EOSrhot tables were created by Anish Amarsi (Uppsala University)

email: cis.lagae@warwick.ac.uk
