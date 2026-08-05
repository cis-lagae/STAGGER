#Import: science
from constants import stagger
from EOS import EOStab

#Import: internal
import numpy as np
import sys
import os
"""

    *****************************************************
    *****************************************************

    StaggerPy - lookup_eos
    Interpolation is performed in the EOS table to get
    some thermodynamic variables.

    Optical depth can also be calculated.

    Based on Regner's and Louis routines

    *****************************************************
    *****************************************************

"""


def lookup_eos(lnrho,lne,j,i,linear=False, ss = False, PATH=os.getcwd()):
    """
        Program to perform linear interpolation in the EOSrhoe.tab-tables


        Parameters:
        -----------
        lnrho: ln(density in cgs units)
        lne: ln(internal energy per mass in cgs units).
        j index of variable: 0=lnPtot, 1=ln\kap_Ross, 2=lnT, 3=ln\kap_Planck, 4=ln\kap_5000.
        i: derivative index; 0=f, 1=df/dlne, 2=df/dlnrho
        linear: Set this keyword to perform linear interpolation even when i=0.

        Returns the variable (data cube)
    """
    if linear ==True:
        ii=i
    else:
        ii =0

    if ss == False:
        table = EOStab.main(False, False, PATH)
    else:
        table = EOStab.main(False, True, PATH)
    tb = (table['tab'])[j,ii,:,:]
    dlnrtb = (table['lnrmax']-table['lnrmin'])/(table['Nrtab']-1)
    dlnetb = (table['lnemax']-table['lnemin'])/(table['Netab']-1)
    #Density index
    ri = (lnrho-table['lnrmin'])/dlnrtb
    ir = np.floor(ri)
    np.putmask(ir, ir < 0., 0.)
    np.putmask(ir, ir > table['Nrtab'] - 2., table['Nrtab'] - 2.)
    ir = ir.astype('i2')

    #Distance from the lower neighbour
    py = ri - ir
    #Distance from the upper neighbour
    qy = 1.0 - py
    #Energy index
    ei     = (lne-table['lnemin'])/dlnetb
    ie = np.floor(np.array(ei))
    np.putmask(ie, ie < 0., 0.)
    np.putmask(ie, ie > table['Netab'] - 2., table['Netab'] - 2.)
    ie = ie.astype('i2')
    #Distance from the lower neighbour
    px = ei - ie
    #Distance from the upper neighbour
    qx = 1.0 - px
    #Perform interpolation
    if linear == False:
        tbx  = (table['tab'])[j,1,:,:]
        tby  = (table['tab'])[j,2,:,:]
        #X-terms
        pxqx = px*qx
        qxqx = qx*qx
        pxpx = px*px
        dfx1 = tb[ir, ie+1] - tb[ir, ie]
        dfx2 = tb[ir+1, ie+1] - tb[ir+1, ie]
        #Y-terms
        pyqy = py*qy
        qyqy = qy*qy
        pypy = py*py
        dfy1 = tb[ir+1, ie] - tb[ir, ie]
        dfy2 = tb[ir+1, ie+1] - tb[ir, ie+1]

        if i == 0:
            a1 = tb[ir, ie] + pxqx*(tbx[ir, ie] - dfx1) + pyqy*(tby[ir, ie] - dfy1)
            a2 = tb[ir + 1, ie] + pxqx*(tbx[ir + 1, ie] - dfx2) - pyqy*(tby[ir + 1, ie] - dfy1)
            tabvar = qx*(qy*a1 + py*a2)
            b1 = (tb[ir + 1, ie + 1] - pxqx*(tbx[ir + 1, ie + 1] - dfx2) - pyqy*(tby[ir + 1, ie + 1] - dfy2))
            b2 = (tb[ir, ie + 1] - pxqx*(tbx[ir, ie + 1] - dfx1) + pyqy*(tby[ir, ie + 1] - dfy2))
            tabvar += px*(py*b1 + qy*b2)
        elif i == 1:
            print('Computing lne-derivatives')
            a1 = - tb[ir, ie] + (qxqx - 2.0*pxqx)*(tbx[ir, ie] - dfx1)
            a2 = - pyqy * (tby[ir, ie] - dfy1) + tb[ir, ie + 1]
            a3 = (pxpx - 2. * pxqx) * (tbx[ir, ie + 1] - dfx1) + pyqy*(tby[ir, ie + 1] - dfy2)
            tabvar = qy*(a1 + a2 + a3)
            b1 = tb[ir + 1, ie + 1] + (pxpx - 2.0*pxqx)*(tbx[ir + 1, ie + 1] - dfx2)
            b2 = - pyqy*(tby[ir + 1, ie + 1] - dfy2) - tb[ir + 1, ie]
            b3 = (qxqx - 2.0*pxqx)*(tbx[ir + 1, ie] - dfx2) + pyqy*(tby[ir + 1, ie] - dfy1)
            tabvar += py*(b1 + b2 + b3)
        elif i == 2:
            print('Computing lnr-derivatives')
            a1 = - tb[ir, ie] - pxqx*(tbx[ir, ie] - dfx1)
            a2 = (qyqy - 2.0*pyqy)*(tby[ir, ie] - dfy1) + tb[ir + 1, ie]
            a3 = pxqx*(tbx[ir + 1, ie] - dfx2) + (pypy - 2.0*pyqy)*(tby[ir + 1, ie] - dfy1)
            tabvar = qx*(a1 + a2 + a3)
            b1 = - tb[ir, ie + 1] + pxqx*(tbx[ir, ie + 1] - dfx1)
            b2 = (qyqy - 2.0*pyqy)*(tby[ir, ie + 1] - dfy2) + tb[ir + 1, ie + 1]
            b3 = - pxqx*(tbx[ir + 1, ie + 1] - dfx2) + (pypy - 2.0*pyqy)*(tby[ir + 1, ie + 1] - dfy2)
            tabvar += px*(b1 + b2 + b3)
        else:
            print("WARNING: Calling lookup_eos with i = %i doesn't make sense. i must be equal to 0, 1, or 2."%i )
    else:
        tabvar = qy*(qx*tb[ir, ie] + px*tb[ir, ie + 1]) + py*(px*tb[ir + 1, ie + 1] + qx*tb[ir + 1, ie])

    #The table contains derivatives multiplied by the grid-spacing, e.g.
    #(dlnP/dlne)*\Del(lne)  - this is what's needed for the interpolations.
    #Divide by \Del(lne) and \Del(lnrho), respectively, to get the proper
    #thermodynamic derivatives.
    if i == 1:
        tabvar = tabvar/dlnetb
    if i == 2:
        tabvar = tabvar/dlnrtb
    return tabvar

def depth_int(data, depth, minim = 0., vertical = 1, spline = True, logvar = True):
    """
    Depth integrate data cube. Returns the new depth scale.

    Parameters
    ----------
    data : Data cube.
    depth : Geometrical depth.
    minim : Minimum value contained in the new depth cube.
    vertical : Dimension corresponding to the vertical.
    spline : If 'False', linear interpolation.
    logvar : If 'True', the data are in log scale.

    Returns
    -------
        Depth cube with the same shape of the data cube.
    """
    eps = 1.e-14
    ndim = data.ndim
    if ndim == 1:
        nsize = data.size
        var = np.reshape(data, (1, 1, nsize))
        vertical = 2
    if ndim == 3:
        if vertical == 0:
            var = np.transpose(data, (2, 1, 0))
        elif vertical == 1:
            var = np.transpose(data, (0, 2, 1))
        elif vertical == 2:
            var = data
        else :
            print ('Vertical must be equal to 0, 1, or 2.')
            sys.exit()
    else:
        print ('Unsupported ndim value: ndim =', ndim)
        sys.exit()

    # Dimensions of var array;
    # Define arrays res and dres that will contain result and its finite increment
    nx, ny, nz = var.shape
    dresult = np.empty((nx, ny, nz), dtype = 'f4')
    result = np.empty((nx, ny, nz), dtype = 'f4')

    # spline integration ?
    if spline:
        dvarl = np.empty((nx, ny, nz), dtype = 'f4')

    # logarithmic input data?
    var = var.astype('float128')
    if logvar == True:
        varl = var
        var = np.exp(varl)
    else:
        varl = np.log(var)

    # spline integration ?
    if spline:
        for n in range(1, nz - 2):
            dvarl[:, :, n] = varl[:, :, n + 1] - varl[:, :, n - 1]

        dvarl[:, :, 0] = 2.0*(varl[:, :, 1] - varl[:, :, 0])
        dvarl[:, :, nz - 1] = 2.0*(varl[:, :, nz - 1] - varl[:, :, nz - 2])
        dresult[:, :, 0] = var[:, :, 0]*(depth[1] - depth[0])

        for n in range(1,  nz - 1):
            delta = depth[n] - depth[n - 1]
            a1 = var[:,:,n - 1]*0.5*(1.0 + 0.08333333*dvarl[:, :, n - 1])
            np.putmask(a1, a1 < eps, eps)
            a2 = var[:, :, n]*0.5*(1.0 - 0.08333333*dvarl[:, :, n])
            np.putmask(a2, a2 < eps, eps)
            dresult[:, :, n] = delta * (a1 + a2)
    else:
        f1 = 0.5
        dresult[:, :, 0] = f1*(depth[1] - depth[0])*var[:, :, 0]

        for n in range(1, nz - 1):
            delta = depth[n] - depth[n - 1]
            dresult[:,:,n] = f1*delta*(var[:,:, n - 1] + var[:,:, n])

    result[:, :, 0] = minim + dresult[:, :, 0]
    for n in range(1,nz - 1):
        result[:,:,n] = result[:,:,n - 1] + dresult[:,:,n]

    # if one-dimensional, reshape result arrays
    if ndim == 1:
        result = np.reshape(result, (nx, ny, nz))
        dresult = np.reshape(dresult, (nx, ny, nz))

    # transpose back ?
    if vertical == 0:
        result = np.transpose(result, (2, 1, 0))
        dresult = np.transpose(dresult, (2, 1, 0))
    elif vertical == 1:
        result = np.transpose(result, (0, 2, 1))
        dresult = np.transpose(dresult, (0, 2, 1))
    else:
        pass
    return result

def tau_calc(lnab, depth, taumin = 1.0e-10, vertical = 1, spline = True, logvar = True):
    """
        Compute optical depth tau given ln extinction coefficient lnab and geometrical depth ym.

        Parameters
        ----------
        lnab : np.array
            Logarithmic extinction coefficient (usually a cube).
        depth : np.array
            Geometrical depth.
        taumin : float
            Minimum value contained in the new depth cube.
        vertical : int
            Dimension corresponding to the vertical.
        spline : bool
            If 'False', linear interpolation.
        logvar : bool
            If 'True', the data are in log scale (lnab).
    """
    return depth_int(lnab, depth, minim = taumin, vertical = vertical, spline = spline, logvar = logvar)
