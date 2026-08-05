import matplotlib.pyplot as plt

#import: Science
import read_stagger as st
from read_hav import get_hav
from constants import stagger as cst

#-------------------------------------------------------------------------------
def example_script():
    """
        Example to read and plot stagger data using the read_stagger and read_hav functions
        Adapt the filepaths and simulation names accordingly

        Reminders:
        - The vertical direction in stagger is 'y', array dimensions are [x,y,z]
        - The vertical axis points inwards the star, hence, negative velocities correspond to upflows
        - The geometrical zero point is approximately at the optical surface, but not exact!! Need to compute optical depth for exact coordinates.
        - Stagger uses his own unit system, conversions to CGS are given in constants.py and can be loaded as a class
        - Stagger has 5 ghost zones at both the top and bottom boundary -> remove these indices when plotting data
        - The first index in the vertical direction of the temperature array is emergent bolometric intensity!
    """


    #Define basic simulation parameters
    path_to_stagger = '/home/cila0745/science/stagger/runs_stagger/t5777g44m00/long_24-06-2026/'
    path_to_stagger = "/home/cila0745/science/stagger/runs_stagger/t60g50m00/2026-05-20/"
    sim="t60g50m00"#'t5777g44m00'
    ver='05'
    num='380'

    #Load data
    print('Reading mesh file')
    data_mesh = st.Read_mesh(sim, ver, path=path_to_stagger)
    print(data_mesh.keys())
    print(data_mesh['nxm'],data_mesh['nym'],data_mesh['nzm'])

    print('Reading full data cube')
    data_snap = st.Read_snapshot(sim, ver, num, mesh=data_mesh, path=path_to_stagger)
    print(data_snap.keys())


    print('Reading hav file')
    data_hav  = get_hav(sim, ver, num, path=path_to_stagger)
    print(data_hav.keys())

    print('---------------------------')
    print('Time of the snapshot in seconds', data_hav['t']*cst.uut) #Conversions from stagger units to cgs using the constants class



    #Setting ramdom column and row indices to plot
    xi= 185
    yi = 80
    zi = 185

    #Plotting vertical and horizontal cross sections of temperature
    #!!! The first index (0) of the vertical axis in the temperature array is emergent bolometric intensity!
    st.plot_vertcross(data_mesh['xm'],xi,data_mesh['ym'],data_mesh['zm'],zi,data_snap['tt'])
    st.plot_horcross(data_mesh['xm'],xi,data_mesh['ym'],yi,data_mesh['zm'],data_snap['tt'])


    #Computing velocities
    vx = st.ux(data_snap['rho'],data_snap['px'])
    print('Computing horizontal velocity')
    # print('vx',vx[0,:,0]) # print random vertical column

    #Computing turbulent pressure
    pturb = st.Calculate_pturb(data_snap['rho'],data_snap['py'])
    print('Computing turbulent pressure')
    # print('pturb',pturb[0,:,0]) # print random vertical column

    #Compute total pressure
    ptot, dpdy, gravity = st.Get_pressure(data_mesh['ym'],data_snap['py'],data_snap['rho'],data_snap['lnrho'],data_snap['lnemass'],path_to_stagger)
    print('Computing total pressure')
    # print('ptot',ptot[0,:,0]) # print random vertical column

    #Compute optical depth at 500 nm
    tau = st.Get_tau(data_mesh['ym'], data_snap['lnrho'], data_snap['lnemass'],path_to_stagger, flag_tau='ross')
    print('Computing optical depth')
    print('tau',tau[0,:,0]) # print random vertical column


    return

#-------------------------------------------------------------------------------

example_script()
