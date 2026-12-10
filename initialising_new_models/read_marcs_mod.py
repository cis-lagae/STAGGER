# Copied unchanged from pystagger/marcs/read_marcs_mod.py: reader for 1D MARCS .mod files.
import numpy as np


def read_marcs_model(mod_path):

    #--------------------------------------------------#
    # Read MARCS model
    #--------------------------------------------------#

    with open(mod_path, 'r') as f:
        lines = f.readlines()
  

    # Number of depth points
    ndepth = None

    for line in lines:
        if 'Number of depth points' in line:
            ndepth = int(line.split()[0])
            break


    if ndepth is None:
        raise ValueError("Could not determine number of depth points.")

    #--------------------------------------------------#
    # Read first table: Model structure
    #--------------------------------------------------#

    start_structure = None

    for i, line in enumerate(lines):
        if 'Depth' in line:
            start_structure = i + 1
            break

    if start_structure is None:
        raise ValueError("Could not find MARCS model structure table.")

    data_structure = np.loadtxt(
        lines[start_structure:start_structure + ndepth]
    )

    # Column indices:
    # 0: k
    # 1: lgTauR
    # 2: lgTau5
    # 3: Depth
    # 4: T
    # 5: Pe
    # 6: Pg
    # 7: Prad
    # 8: Pturb

    lgTauRoss = data_structure[:, 1]
    temperature = data_structure[:, 4]
    gas_pressure = data_structure[:, 6]

    # Convert logarithmic optical depth to linear scale
    tauRoss = 10.0**lgTauRoss

    #--------------------------------------------------#
    # Read second table: Density
    #--------------------------------------------------#

    start_density = None

    for i, line in enumerate(lines):
        if 'Density' in line:
            start_density = i + 1
            break

    if start_density is None:
        raise ValueError("Could not find MARCS density table.")

    data_density = np.loadtxt(
        lines[start_density:start_density + ndepth]
    )

    # Column indices:
    # 0: k
    # 1: lgTauR
    # 2: KappaRoss
    # 3: Density
    # 4: Mu
    # 5: Vconv
    # 6: Fconv/F
    # 7: RHOX

    gas_density = data_density[:, 3]

    #--------------------------------------------------#
    # Check consistency between tables
    #--------------------------------------------------#

    if not np.array_equal(data_structure[:, 0],
                          data_density[:, 0]):
        raise ValueError("Depth-point indices do not match.")

    if not np.allclose(data_structure[:, 1],
                       data_density[:, 1]):
        raise ValueError("Rosseland optical depths do not match.")

    #--------------------------------------------------#
    # Store quantities in dictionary
    #--------------------------------------------------#

    dic_marcs = {
        'rosseland_optical_depth': tauRoss,
        'log_rosseland_optical_depth': lgTauRoss,
        'gas_pressure': gas_pressure,
        'gas_density': gas_density,
        'temperature': temperature
    }

    return dic_marcs