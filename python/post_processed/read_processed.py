import numpy as np
from itertools import islice
from scipy.interpolate import CubicSpline
from EOS import EOStab
from EOS import lookup_eos as leos
import matplotlib.pyplot as plt

#-------------------------------------------------------------------------------
def Read_mesh(filename):
    """Read in the mesh files using a generator and spit out one value at a time.

    Parameters
    ----------
    filename : str
        The name of the mesh file.

    Returns
    -------
    val : str
        Yields the next value from the file per call.
    """

    with open(filename, 'r') as f:
        for line in f:
            for val in line.split():
                yield val


#-------------------------------------------------------------------------------
def Read_snapshot(atm3d_in, mesh_in = None, swap = False, rnh = False, rvturb = False, ismhd = False):
    """Read in the atmosphere in the atm3d and mesh files.

    Parameters
    ----------
    atm3d_in : str
        The path to the atm3d file.
    mesh_in : str
        The path to the mesh file.
    swap : Bool
        Swap the endian. Default is small.
    rnh : Bool
        Read the hydrogen level populations, n = 1-5 + HII.
    rvturb : Bool
        Read the microturbulence.
    ismhd : Bool
        Read magnitude magnetic field.

    Returns
    -------
    atm : dict
    
    nne  : electron number density
    temp : temperature [K]
    vx   : horizontal velocity in x-direction [cm/s]
    vy   : horizontal velocity in y-direction [cm/s]
    vz   : vertical velocity in z-direction [cm/s]
    rho  : gas density [g/cm^3]
       
       
       
       
    """

    if mesh_in is None:
        mesh = 'mesh.' + atm3d_in
        atm3d = 'atm3d.' + atm3d_in
    else:
        mesh = mesh_in
        atm3d = atm3d_in

    # mesh
    mesh_reader = Read_mesh(mesh)
    nx = int(next(mesh_reader))
    x = np.array(list(map(float, (islice(mesh_reader, nx)))), dtype = 'float64')
    ny = int(next(mesh_reader))
    y = np.array(list(map(float, (islice(mesh_reader, ny)))), dtype = 'float64')
    nz = int(next(mesh_reader))
    z = np.array(list(map(float, (islice(mesh_reader, nz)))), dtype = 'float64')

    endian = '<'
    if swap:
        endian = '>'

    # snapshot
    with open(atm3d, 'rb') as f:
        count = nx*ny*nz
        nne = np.fromfile(f, dtype = endian + 'f', count = count)
        nne.shape = (nz, ny, nx)
        nne = nne.astype('float64')
        temp = np.fromfile(f, dtype = endian + 'f', count = count)
        temp.shape = (nz, ny, nx)
        temp = temp.astype('float64')
        vx = np.fromfile(f, dtype = endian + 'f', count = count)
        vx.shape = (nz, ny, nx)
        vx = vx.astype('float64')
        vy = np.fromfile(f, dtype = endian + 'f', count = count)
        vy.shape = (nz, ny, nx)
        vy = vy.astype('float64')
        vz = np.fromfile(f, dtype = endian + 'f', count = count)
        vz.shape = (nz, ny, nx)
        vz = vz.astype('float64')
        rho = np.fromfile(f, dtype = endian + 'f', count = count)
        rho.shape = (nz, ny, nx)
        rho = rho.astype('float64')
        if rnh:
            nh = np.fromfile(f, dtype = endian + 'f', count = count*6)
            nh.shape = (6, nz, ny, nx)
            nh = nh.astype('float64')
        else:
            nh = None
        if rvturb:
            vturb = np.fromfile(f, dtype = endian + 'f', count = count)
            vturb.shape = (nz, ny, nx)
            vturb = vturb.astype('float64')
        else:
            vturb = None
        if ismhd:
            bscal = np.fromfile(f, dtype = endian + 'f', count = count)
            bscal.shape = (nz, ny, nx)
            bscal = bscal.astype('float64')
        else:
            bscal = None

    atm3d = {'nx':nx, 'x':x, 'ny':ny, 'y':y, 'nz':nz, 'z':z,
             'nne':nne, 'temp':temp,
             'vx':vx, 'vy':vy, 'vz':vz,
             'rho':rho, 'nh':nh, 'vturb':vturb,
             'bscal':bscal}

    return atm3d


#-------------------------------------------------------------------------------
def lgtatm3d(atm3d, table, flag_tau='t500'):

    """
        Compute the Rosseland optical depth, or optical depth at 500nm
    	ross  :  rosseland extinction 
    	t500  :  500nm extinction 

        table: the EOSrhot_* table loaded beforehand, see Example.py
    """


    # if not ross and not bool(five):
    #     ross = True

    if flag_tau == "t500":
        indx = 4 ## tau at 500nm
    elif flag_tau == "ross":
        indx = 1 ## Rosseland tau
    else:
        exit("Please provide a correct flag for the tau calculation! t500 or ross")
    
    lnrho = np.log(atm3d['rho'])
    lntemp = np.log(atm3d['temp'])


    lnx = np.squeeze(table.lookup_eos(lnrho, lntemp, indx, 0, linear = True))
    np.save('CEO', lnx)


    z = -1*atm3d['z']


    if atm3d['nx'] == 1 and atm3d['ny'] == 1:
        lgt = np.log10(table.tau_calc(lnx, z, taumin = 1e-10, spline = False))
        # get_tau(lnx,z,1d-10,linear=linear)
    else:
        lgt = np.squeeze(np.full((atm3d['nz'], atm3d['ny'], atm3d['nx']), 0, dtype = 'float64'))
        for iy in range(atm3d['ny']):
            for ix in range(atm3d['nx']):
                dum = np.squeeze(lnx[:, iy, ix])
                lgt[:, iy, ix] = np.log10(table.tau_calc(dum, z, taumin = 1e-10, spline = False))


    return lgt


#-------------------------------------------------------------------------------
#-------------------------------------------------------------------------------
def plot_vertcross(xm,xi,ym,yi,zm,var):
    """
        Plot 1D or 3D vertical cross-section of a variable with respect to geometrical depth.
        One can easiliy plot to optical depth
        since it has the same data structure as the other 3D cubes.
    """
    # Plot 1D column at indices xi,zi
    fig1 = plt.figure(figsize=(9,7))
    ax1 = fig1.add_subplot(111)
    ax1.plot(zm,var[:,xi,yi],linestyle='-',color='blue') #Excluding ghost zones at the simulation boundary
    ax1.set_xlabel('Geometrical size [Mm]')
    ax1.set_ylabel(r'$T$ [K]')

    # Plot 2D cross-section at index xi or yi
    slice_index = xi

    fig2 = plt.figure(figsize=(9,7))
    ax2 = fig2.add_subplot(111)
    xx, zz = np.meshgrid(xm, zm)
    cp = ax2.contourf(xx, zz, var[:,slice_index,:],100,cmap = 'inferno')#,vmin=4000,vmax=10000)
    plt.colorbar(cp, label = r'$T$ [K]')#, ticks = [4000,6000,8000,10000,20000])
    ax2.set_xlabel('Horizontal size [Mm]')
    ax2.set_ylabel('Height [Mm]')
    # ax2.set_ylim([max(zm[5:-5]),min(zm[5:-5])])

    plt.show()

    return


def plot_horcross(xm,xi,ym,zm,zi,var):
    """
        Plot 1D or 3D horizontal cross-section of a variable with respect to geometrical depth.
        One can easiliy plot to optical depth
        since it has the same data structure as the other 3D cubes.
    """
    # Plot 1D cross-section at indices xi,yi
    fig1 = plt.figure(figsize=(9,7))
    ax1 = fig1.add_subplot(111)
    ax1.plot(xm,var[zi,xi,:],linestyle='-',color='blue')
    ax1.set_xlabel('Geometrical size [Mm]')
    ax1.set_ylabel(r'$T$ [K]')

    # Plot 2D cross-section at index yi
    slice_index = zi

    fig2 = plt.figure(figsize=(9,7))
    ax2 = fig2.add_subplot(111)
    xx, yy = np.meshgrid(xm, ym) #Excluding ghost zones at the simulation boundary
    cp = ax2.contourf(xx, yy, var[slice_index,:,:],100,cmap = 'inferno')#,vmin=4000,vmax=10000)
    plt.colorbar(cp, label = r'$T$ [K]')#, ticks = [4000,6000,8000,10000,20000])
    ax2.set_xlabel('xm [Mm]')
    ax2.set_ylabel('zm [Mm]')
    # ax2.set_ylim([max(ym[5:-5]),min(ym[5:-5])])

    plt.show()

    return
