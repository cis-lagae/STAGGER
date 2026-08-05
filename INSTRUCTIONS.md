## Naming convention

Each model is defined by its temperature, surface gravity and metallicity, which are uniquely represented in the naming convention.
For example, the model t50g20m00 represents a giant with Teff=5000K, logg=2.00 and [Fe/H]=0.0.
More examples are: 
- t50g47m00 -> Teff=5000K, logg=4.75 and [Fe/H]=0.0
- t50g47p05 -> Teff=5000K, logg=4.75 and [Fe/H]=+0.5
- t5777g44m30 -> Teff=5777K, logg=4.44 and [Fe/H]=-3.0 (Only the solar models have their Teff written out completely)

New or updated models have '_new' added to their name: t50g20m00_new

When computing a Stagger model it goes though different versions starting at v00 and usually ending at v05. 
The final version number is not important for the users of the grid, but it is still reflected in the naming of the output.
Example: t50g20m0005.dat, combines the model name 't50g20m00' with the version number '05'.

##

For the latest updates to these scripts, please refer to the github page: https://github.com/cis-lagae/STAGGER

##

## STAGGER format

The STAGGER format consists of three types of files: *.dat, *.msh and *.dx, + the *.hav files.
- *.dat: contains all the hydrodynamic information at a specific point in time, this is essentialy a _snapshot_.
- *.msh: Contains information on the mesh (size and spacing)
- *.dx: Contains additional information on the mesh
- *.hav: Contains averages over surfaces of constant geometrical depth for many variables

Note! The vertical direction of the stagger format is the 'y' direction, or the second index of the 3D data cube.

Each snapshot is set on a cubic mesh of size 240X240X240 with uniform horizontal grid spacing and non-uniform vertical grid spacing that is more refined near the surface. 
The format of these snapshots are not suitable to perform spectrum synthesis! But may be interesting for other science applications.

[Python routines with example script](python/stagger/)



## Post-processed format

The post-processed format consists of two types of files: atm3d.* and mesh.*.
- atm3d.*: contains all the hydrodynamic information at a specific point in time, this is essentialy a _snapshot_.
- mesh.*: Contains information on the mesh (size and spacing)

Note! The vertical direction of the stagger format is the 'z' direction, or the first index of the 3D data cube.

Each snapshot is set on a cubic mesh of size 80X80X240 with uniform horizontal grid spacing and non-uniform vertical grid spacing that is even more refined near the surface than the STAGGER format. 
In addition, both the deep layers ( log tau > ~2) and the most optical thin layers (log tau < ~-5) are removed.

[Python routines with example script](python/post_processed/)



## The EOS files

These are stored in [convec_tables](convec_tables). There are two versions: EOSrhot and EOSrhoe, either linking density and temperature or density and internal energy. All EOS tables are computed using the solar composition of Asplund et al. (2009). There exists a table for each stellar metallicity which is detailed at the end of the file name. 
Example:
- EOSrhoe_AGSS09-2.00a.tab  :  EOS density-internal energy for metallicity [Fe/H] = -2

Typically, python routines call the table as _EOSrhoe.tab_, such that one needs to make a symbolic link (e.g. ln -s EOSrhoe_AGSS09-2.00a.tab EOSrhoe.tab )


## The opacity binning files
The opacity binning are stored for each model in their respective kaprhoT.tab_* file, an old F77 binary formatted file.



## File contents
### *.dat file
Binary file that contains the following information: 
- _rho_ = density in stagger units
- _px, py, pz_ = momentum in all directions in stagger units
- _e_ = internal energy
- _tt_ = temperature in cgs units
  
Additional variables that are computed in the read_stagger.py routine:
- _surface_ = bolometric surface intensity (!This is stored in the first index of the temperature array!)
- _lnr_ = log density in stagger units
- _lnrho_ = log density in cgs units
- _ee_ = internal energy per unit mass in stagger units
- _emass_ = energy  per unit mass in cgs units
- _lnemass_ = log energy per unit mass in cgs units

### *.msh file
- _nxm, nym, nzm_ = number of grid points in each direction (y is the vertical)
- _xm, ym, zm_ = geometrical position in each direction, with z the vertical
- _dym_ = grid spacing
- _dymdn_ = 
- _ymdn_ = 
- _dyidyup_ = 
- _dyidydn_ = 


### *.dx file

        nx ny nz (number of grid points)
        dx dy dz (grid spacing if uniform)
        gamma xvert 
        nvar (number of independent variables: rho, px, py, pz, e, tt)
        0


          240  240  240
          3.333334E-02  1.663254E-02  3.333334E-02
           1.666667               0
                   6
                   0


### STAGGER unit conversions
- Length    10<sup>8</sup> cm
- Velocity  10<sup>6</sup> cm s<sup>-1</sup>
- Pressure  10<sup>5</sup> dyne cm<sup>-2</sup>
- Density   10<sup>7</sup> g cm<sup>-3</sup>
- Energy density per unit volume 10<sup>12</sup>  erg cm<sup>-3</sup>
- Time      10<sup>2</sup> s


### atm3d.* file
- _nne_ = electron number density
- _temp_ = temperature
- _vx,vy,vz_ = velocities in all directions
- _rho_ = density
- _nh_ = hydrogen level populations, n = 1-5 + HII
- _vturb_ = microturbulent velocity if present
- _bscal_ = magnitude of the magnetic field if present

### mesh.* file
- _nx, ny, nz_ = number of grid points in each direction (z is the vertical)
- _x, y, z_ = geometrical position in each direction, with z the vertical




