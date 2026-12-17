import numpy as np
import os
import matplotlib.pyplot as plt
from scipy.interpolate import CubicSpline

#Import: science
from constants import stagger as cst
from EOS import EOStab
from EOS import lookup_eos as leos
from stagger_math.averages import haver


#-------------------------------------------------------------------------------
def Read_snapshot(sim, ver, nsnap, mesh, MHD=False, path=os.getcwd()):
    """
        Reads the 6 variables, (M)HD, contained in the snapshot
        and store them in a dictionary
        
        sim: name of the simulation (e.g. t60g50m00)
        ver: version of the simulation, only used for naming (e.g. 05)
        nsnap: number of the snapshot given as integer (e.g. 310)
        MHD: if True loads in the three magnetic field components
        path: defines the path of the snapshot files, defaults to current run directory
        mesh: the mesh data from the *.msh file
    """

    #Define the full path to the stagger snapshot
    dat_file = path + '/' + sim + ver + '_'+'%05d'%(int(nsnap),) + '.dat'
    # dx_file = path + '/' + sim + ver + '.dx'
    # data_dx = open('%s'%dx_file).read().splitlines()

    #Get the grid size, 
    nxm = int(mesh['nxm'])
    nym = int(mesh['nym'])
    nzm = int(mesh['nzm'])

    resolution = nxm*nym*nzm

    ### Stagger snapshots are written in big endian!
    endian = '>'

    #Name of the variables contained in the snapshot
    if MHD:
    	# density, momentum xyz, internal energy, temperature, magnetic field xyz
        variables = ['rho','px','py','pz','e','tt','Bx','By','Bz']
    else:
        variables = ['rho','px','py','pz','e','tt']
    dat_file = open(dat_file,'rb')
    dat_file.seek(0)
    getdata ={}
#    print('--------------------------------------')
#    print('Reading snapshot %s' %snapshot)
#    print('--------------------------------------')
    for var in variables:
        values = np.reshape(np.fromfile(dat_file,dtype=endian + 'f', count =resolution),(nxm, nym, nzm))
        getdata[var] = values

    #Additional variables are stored as well
    #Surface intensity
    getdata['surface'] = getdata['tt'][:,0,:]
    #log density in stagger units
    getdata['lnr'] = np.log(getdata['rho'])
    #log density in cgs units
    getdata['lnrho'] = getdata['lnr'] + np.log(cst.uur)
    #energy per unit mass in stagger units
    getdata['ee'] = np.array(getdata['e']/getdata['rho'])
    #energy  per unit mass in cgs units
    getdata['emass'] = np.array(getdata['ee']*cst.uue)
    #log energy per unit mass
    getdata['lnemass'] = np.log(np.array(getdata['emass']))

 #   dat_file.seek(0)
    dat_file.close()



    return getdata

#-------------------------------------------------------------------------------
def Read_mesh(sim,ver,path=os.getcwd()):
    """
        Read and storage variables contained in the mesh file.

        sim: name of the simulation (e.g. t60g50m00)
        ver: version of the simulation, only used for naming (e.g. 05)
        path: defines the path of the snapshot files, defaults to run directory
 
       	lun variables denote the number of bytes in the data block, all data written in single precision.
    """
    msh_file = path+'/'+sim+ver+'.msh'
    endian = '>'

    #Keys - variables contained in the mesh file
    variables = ['lun1','nxm','nym','nzm','lun2','lun3','dxm', 'dxmdn', 'xm', 'xmdn', 'dxidxup', 'dxidxdn','lun4','lun5', 'dym', 'dymdn', 'ym', 'ymdn', 'dyidyup', 'dyidydn', 'lun6','lun7', 'dzm', 'dzmdn', 'zm', 'zmdn', 'dzidzup', 'dzidzdn','lun8']

    #Open mesh file
    file = open(msh_file,'rb')
    #Dictionary that will storage the information
    getmesh = {}
    #Read file and storage values
    for var in variables:
        if var in ('lun1','nxm','nym','nzm','lun2','lun3','lun4','lun5','lun6','lun7','lun8') :
            count_v = 1
            dtype_v = endian + 'u4'
            values = np.fromfile(file, dtype = dtype_v, count = count_v)
        else:
            if "x" in var:
                count_v = int(getmesh['nxm'])
            elif "y" in var:
                count_v = int(getmesh['nym'])
            elif "z" in var:
                count_v = int(getmesh['nzm'])

            dtype_v = endian + 'f4'
            values = np.fromfile(file, dtype = dtype_v, count = count_v)
        getmesh[var] = values
    #Compute and storage depth

    getmesh['depth'] = np.arange(0,int(getmesh['nym'])+1,1)

    return getmesh


#-------------------------------------------------------------------------------
def Get_tau(ym, lnrho, lnemass, path, flag_tau='t500'):
    """
        Computes the optical depth (500 nm or Rosseland) using the EOSrhoe.tab file.
        
        ym: 1-dimensional array containing the vertical geometrical depth
        lnrho: log density in cgs units, direct output from read_snapshot
        lnemass: log energy per unit mass, direct output from read_snapshot
        path: path to the EOSrhoe.tab file
        flag_tau: flag to decide which optical depth to compute
                -> t500: optical depth at 500nm  (table variable j=5, ln alpha_500)
                -> ross: rosseland optical depth (table variable j=1, ln alpha_Ross)
        EOSrhoe table variables: 0 ln P, 1 ln alpha_Ross, 2 ln T, 3 ln n_e,
                                 4 ln alpha_Planck, 5 ln alpha_500

    """
    if flag_tau == 't500':
        #Extinction coefficient at 500 nm in log scale (cgs units); j=4 is the Planck mean
        lnabross = leos.lookup_eos(lnrho,lnemass,5,0,linear=False,PATH=path) - np.log(cst.uua)
    elif flag_tau == 'ross':
        #Rosseland extinction coefficient in log scale (cgs units)
        lnabross = leos.lookup_eos(lnrho,lnemass,1,0,linear=False,PATH=path) - np.log(cst.uua)
    else:
        print('Please specifiy which tau to calculate! t500 or ross')
        exit('Exiting')
        
    #Calculate optical depth in log10 scale
    tau = leos.tau_calc(lnabross, ym, taumin = 1.0e-10, vertical = 1, spline = True, logvar = True)

    return tau


#-------------------------------------------------------------------------------
def Get_entropy(lnrho, lnemass,path):
    """
        Computes entropy using the EOSrhoe.tab file.
    """
    entropy = leos.lookup_eos(lnrho,lnemass,6,0,linear=False, ss = True, PATH=path)
    return entropy


#-------------------------------------------------------------------------------
def Calculate_pturb(rho,py):
    """
        Pturb is defined as Pt = rho*uy^2 in Magic et al. 2013
    """
    Pturb = rho*uy(rho,py)**2
    return Pturb


#-------------------------------------------------------------------------------
def Get_pressure(ym,py,rho,lnrho,lnemass,path):
    """
        Computes the total pressure, its gradient and hydrostatic gravity.
    """
    #Get pressure from the EOS table
    lnpp = leos.lookup_eos(lnrho,lnemass,0,0,linear=False,PATH=path)
    lnpp -= np.log(cst.uup)

    #Calculate turbulent pressure
    pturb = Calculate_pturb(rho,py)

    #Total pressure
    ptot = np.exp(lnpp) + pturb

    #Horizontal average of total pressure
    ptot_haver = haver(ptot, y=True)

    #Derivatives
    dP = np.gradient(ptot_haver)
    dy = np.gradient(ym)
    dpdy = dP/dy

    #Return gravity in cgs units
    gravity = -dpdy/haver(rho, y=True)
    gravity *= cst.uug

    return ptot, dpdy, gravity


#-------------------------------------------------------------------------------
def restructure_geom_to_lgtau(var,lgtau,taubounds, N=230):
    """
        Restructure a 3D cube (='var') to be as a function of lgtau instead of geometrical depth.
        This is achieved by interpolating each vertical column onto
        a common optical depth scale. The resulting array has the same structure as
        the original array.

        Allows the user to specify the extend of the optical depth scale.
        taubounds is array of three elements: [boolean, minimun lgtau, maximum lgtau]

        Allows the user to specify the number of grid points in the new array.
        Default is N=230+10 ghost zones,similar to the size of the original 3D cubes.
        
        Ghost zones are ignored, hence excluding the first and last five datapoints.
    """

    if taubounds[0] == True:
        newlgtau_scale = np.linspace(taubounds[1],taubounds[2],N)
    elif taubounds[0] == False:
        newlgtau_scale = np.linspace(lgtau.min(),lgtau.max(),N)

    new_cube = np.zeros((var.shape[0],N+10,var.shape[2])) 

    for i, ix in enumerate(var):
        for j, jy in enumerate(ix):
            #interpolate the variable onto the reference optical depth scale 
            cs = CubicSpline(lgtau[i,:,j][5:-5],var[i,:,j][5:-5])
            new_cube[i,:,j][5:-5] = cs(newlgtau_scale[5:-5])

            # new_cube[i,:,j][5:-5] = np.interp(newlgtau_scale[5:-5],lgtau[i,:,j][5:-5],var[i,:,j][5:-5])

    return newlgtau_scale, new_cube



#-------------------------------------------------------------------------------
"""
    Calculate the velocities in the 3 directions
    in Stagger units
    
    Momentum is stored at cell faces, instead of center. See Figure 1 in https://ui.adsabs.harvard.edu/abs/2024ApJ...970...24S/abstract 
    Hence the need to roll the momentum to grid centre first to get accurate values.
    
"""
def ux(rho,px):
    return np.divide(xup(px),rho)

def uy(rho,py):
    return np.divide(yup(py),rho)

def uz(rho,pz):
    return np.divide(zup(pz),rho)


#-------------------------------------------------------------------------------
def Shifts(dir, num_axis, cube):
    """
        Shift a variable half a cell up or down along one axis (5th-order interpolation),
        identical to xup/xdn/... in the Fortran code (stagger-code-master/src/stagger.f90).

        dir: 'up'   : f at the cell face i-1/2 -> value at the cell centre i
                      (= a(f[i]+f[i+1]) + b(f[i-1]+f[i+2]) + c(f[i-2]+f[i+3]))
             'down' : f at the cell centre i   -> value at the cell face i-1/2
                      (= a(f[i]+f[i-1]) + b(f[i+1]+f[i-2]) + c(f[i+2]+f[i-3]))
        num_axis: index in array x=0, y=1, z=2
        cube: dataset

        The shift is periodic (np.roll): near the top and bottom of the vertical (y) axis
        the result mixes in values from the other boundary (ghost zones only).
    """
    c = 3.0/256.0
    b = -25.0/256.0
    a = 0.5 - b - c     # = 150/256, weights sum to 1

    if dir == 'up':
        val = -1        # np.roll(cube, -1)[i] = cube[i+1]
    if dir == 'down':
        val = 1         # np.roll(cube, +1)[i] = cube[i-1]
    return a*(cube+np.roll(cube, val*1, axis = num_axis)) + b*(np.roll(cube, val*-1, axis = num_axis)+np.roll(cube, val*2, axis = num_axis)) + c*(np.roll(cube, val*-2, axis = num_axis)+np.roll(cube, val*3, axis = num_axis))

"""
    The following functions shift the data
    up or down in any of the 3 directions
"""
def xup(data):
    return Shifts('up',0,data)

def xdn(data):
    return Shifts('down',0,data)

def yup(data):
    return Shifts('up',1,data)

def ydn(data):
    return Shifts('down',1,data)

def zup(data):
    return Shifts('up',2,data)

def zdn(data):
    return Shifts('down',2,data)


#-------------------------------------------------------------------------------
#-------------------------------------------------------------------------------
def plot_vertcross(xm,xi,ym,zm,zi,var):
    """
        Plot 1D or 3D vertical cross-section of a variable with respect to geometrical depth.
        One can easiliy plot to optical depth
        since it has the same data structure as the other 3D cubes.
        
        Ghost zones are ignored!
        
    """
    # Plot 1D column at indices xi,zi
    fig1 = plt.figure(figsize=(9,7))
    ax1 = fig1.add_subplot(111)
    ax1.plot(ym[5:-5],var[xi,5:-5,zi],linestyle='-',color='blue') #Excluding ghost zones at the simulation boundary
    ax1.set_xlabel('Geometrical size [Mm]')
    ax1.set_ylabel(r'$T$ [K]')

    # Plot 2D cross-section at index xi or zi
    slice_index = xi

    fig2 = plt.figure(figsize=(9,7))
    ax2 = fig2.add_subplot(111)
    xx, yy = np.meshgrid(xm, ym[5:-5])
    cp = ax2.contourf(xx, yy, var[slice_index,5:-5,:],100,cmap = 'inferno')#,vmin=4000,vmax=10000)
    plt.colorbar(cp, label = r'$T$ [K]')#, ticks = [4000,6000,8000,10000,20000])
    ax2.set_xlabel('Horizontal size [Mm]')
    ax2.set_ylabel('Height [Mm]')
    ax2.set_ylim([max(ym[5:-5]),min(ym[5:-5])])

    plt.show()

    return


def plot_horcross(xm,xi,ym,yi,zm,var):
    """
        Plot 1D or 3D horizontal cross-section of a variable with respect to geometrical depth.
        One can easiliy plot to optical depth
        since it has the same data structure as the other 3D cubes.
    """
    # Plot 1D cross-section at indices xi,yi
    fig1 = plt.figure(figsize=(9,7))
    ax1 = fig1.add_subplot(111)
    ax1.plot(xm,var[xi,yi,:],linestyle='-',color='blue')
    ax1.set_xlabel('Geometrical size [Mm]')
    ax1.set_ylabel(r'$T$ [K]')

    # Plot 2D cross-section at index yi
    slice_index = yi

    fig2 = plt.figure(figsize=(9,7))
    ax2 = fig2.add_subplot(111)
    xx, zz = np.meshgrid(xm, zm) #Excluding ghost zones at the simulation boundary
    cp = ax2.contourf(xx, zz, var[:,slice_index,:],100,cmap = 'inferno')#,vmin=4000,vmax=10000)
    plt.colorbar(cp, label = r'$T$ [K]')#, ticks = [4000,6000,8000,10000,20000])
    ax2.set_xlabel('xm [Mm]')
    ax2.set_ylabel('zm [Mm]')
    # ax2.set_ylim([max(ym[5:-5]),min(ym[5:-5])])

    plt.show()

    return
