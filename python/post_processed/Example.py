import matplotlib.pyplot as plt

#Import: science
import read_processed as rp
from CEOStab import CEOStab

#-------------------------------------------------------------------------------
def example_script():
    """
        Example to read and plot stagger data in processed format using the read_processed functions
        Adapt the filepaths and simulation names accordingly

        Reminders:
        - The vertical direction in processed is 'z', array dimensions are [x,y,z]
        - The vertical axis points outwards the star, hence, positive velocities correspond to upflows
        - The geometrical zero point is approximately at the optical surface, but not exact!! Need to compute optical depth for exact coordinates.
    """

    #Define basic simulation parameters
    PATH = '/home/cila0745/science/stagger/public_grid_repo/dwarfs/t5777g44m00'
    sim = 't5777g44m00'
    ver = '05'
    num = '76'

    #Set up path to the data
    atm3d = PATH + '/atm3d.' + sim+ver+ '_{:>05}'.format(num) + '_80x80x240'
    mesh  = PATH + '/mesh.'  + sim+ver+ '_{:>05}'.format(num) + '_80x80x240'

    # read in the Balder atmosphere
    data = rp.Read_snapshot(atm3d, mesh)

    #Setting ramdom column and row indices to plot
    xi= 60
    yi = 60
    zi = 150

    #Plotting temperature
    rp.plot_vertcross(data['x'],xi,data['y'],yi,data['z'],data['temp'])
    rp.plot_horcross(data['x'],xi,data['y'],data['z'],zi,data['temp'])

    #Set path to the RhoT tables with the correct metallicity
    #AGSS09 refers to the solar composition from Asplund & Grevesse (2009)
    EOSrhot_table = '../../convec_tables/EOSrhot_AGSS09+0.00.tab'

    #Read in the EOSrhot_AGSS09 table with the correct metallicity
    EOS = CEOStab(EOSrhot_table)

    #Compute the optical depth at each grid point (also works for 1D models)
    print('Computing Rosseland optical depth')
    lgtau = rp.lgtatm3d(data, EOS, flag_tau='ross')

    return

#-------------------------------------------------------------------------------

example_script()
