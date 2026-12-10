#!/anaconda/bin/python
# coding: utf-8


"""
@AUTHOR: Louis Manchon                             
@ORGN: Århus University, Stellar Astrophysic Center
@FILE: CEOStab.py                                   
@DATE: July 2016                                   
"""

import numpy as np
from scipy import interpolate
from bisect import *
import math, os, glob


#At the end, -ln(uua) 

__metaclass__ = type

class CEOStab:
    """
    Class that read, load and interpolate an EOS table. The table can be
    rhoe type (quantities as a function of rho,ee) or rhot type
    (quantities as a function of rho,T). The bulk of the table,
    contained in self.tab, is organized as an ``Netab * Nrtab * 3 * Ntbvar``
    array of the ``Ntbvar`` variables: ``lnPtot``, ``ln kap_Ross``,
    ``lnT`` (or ``lnee``), ``ln kap_Planck``, ln kap_500``,
    and arranged as: the variable, and derivatives w.r.t.
    ``ln ee``, and ``ln rho`` for rhoe table.
        For rhoe table, entries are functions of lnee and lnrho which are
    both equidistant grids, with extent and resolution as given in the header.
        All units of quantities in the table are simulation units, as given by ``ul``(length), ``ur``(density)
    and ``ut``(time) w.r.t. cgs-units.
    """
    def __init__(self, tabfile = '', read = True, repair_deriv = False):
        """
        ``CEOStab.__init__(self, tabfile = '', read = True, repair_deriv = True)``

        Parameters
        ----------
        tabfile : str
        Name of the opacity table file.
        read : ool
        If ``False``, doesn't read the file.
        repair_deriv : bool
        If ``True``, repair
        """
        # Attribute given when creating the class
        if tabfile:
            self.tab_file = tabfile # Unformatted F77 binary file
        else :
            self.tab_file = sorted(glob.glob('*EOS*'))[0]
        if read:
            self.read_eos()
            # Define ln ee and ln rho, respectively the abscissa and the ordinates
            self.dlnetb = (self.lnemax - self.lnemin)/(self.Netab - 1.)
            self.lnetb = np.arange(self.Netab) * self.dlnetb + self.lnemin
            self.dlnrtb = (self.lnrmax - self.lnrmin)/(self.Nrtab - 1.)
            self.lnrtb = np.arange(self.Nrtab) * self.dlnrtb + self.lnrmin
        if repair_deriv:
            self.repair_deriv()
        if (self.ul, self.ur, self.ut) != (1., 1., 1.):
            # If not in simulation units
            self.conversion()
			

    def read_eos(self, endian = '>'):
        """
        Read ``.eos`` file.

        Parameter
        ---------
        endian : str
            Endianness.
        """
        print("Reading %s ..." % self.tab_file,)
        f = open(self.tab_file,'rb')

        u = np.fromfile(f, dtype = endian + 'u4', count = 1)

        # Netab: size along the energy dimension; Nrtab: size along the density dimension;
        # Ntbvar: number of physical quantities stored in tab; Nelem: Number of abundances stored in self.iel and in self.abund
        self.Netab, self.Nrtab, self.Ma, self.Na, self.Ntbvar, self.Nelem = np.fromfile(f, dtype = endian + 'i4', count = 6) # sizes
        self.Nxopt = np.fromfile(f, dtype = endian + 'i4', count = 20)
        self.Nxrev = np.fromfile(f, dtype = endian + 'i4', count = 20)
        u = np.fromfile(f, dtype = endian + 'u4', count = 1)

        u = np.fromfile(f, dtype = endian + 'u4', count = 1)
        # Date and time of creation
        self.date, self.time = np.fromfile(f, dtype=endian + 'a8', count = 2)
        # lnrmin: minimum density; lnrmax: maximum density
        # lnemin: minimum energy per u. mass; lnemax: maximum energy per u. mass
        # factor w.r.t. to CGS units
        # ul: length; ur: density; ut: time
        self.lnrmin, self.lnrmax, self.lnemin, self.lnemax, self.ul, self.ur, self.ut = np.fromfile(f, dtype = endian + 'f4', count = 7)
        # Name of Chemical elements
        self.iel = np.fromfile(f, dtype= endian + 'a4', count = self.Nelem)
        # ABundances
        self.abund = np.fromfile(f, dtype= endian + 'f4', count = self.Nelem)
        self.arr = np.reshape(np.fromfile(f, dtype= endian + 'f4', count = self.Ma * self.Na), (self.Na, self.Na))
        u = np.fromfile(f, dtype = endian + 'u4', count = 1)

        u = np.fromfile(f, dtype = endian + 'u4', count = 1)
        #Opacity table
        count = self.Netab * self.Nrtab * 3 * self.Ntbvar
        self.tab = np.reshape(np.fromfile(f, dtype= endian + 'f4', count = count), (self.Ntbvar, 3, self.Nrtab, self.Netab))

        f.close()
        #print("[Done]")
        
        
    def conversion(self):
        """
        Convert ``tab`` to simulation unit.
        """
        # Simulation units w.r.t. CGS units
        uur = 1.e-7	# density
        uul = 1.e8	# distance
        uut = 1.e2	# time
        uuv = 1.e6	# velocity: uul/uut

        # Conversion factors for converting from table to simulation units.
        ulnr  = math.log(self.ur / uur); ulne = 2. * math.log(self.ul / self.ut / uuv)
        ulnP  = (ulnr + ulne); ulnabs = math.log(uul / self.ul)
        if abs(ulnr) > 1.e-3:
            self.lnrtb += ulnr
            self.lnrmin += ulnr
            self.lnrmax += ulnr
        if abs(ulne) > 1.e-3:
            self.lnetb += ulne
            self.lnemin += ulne
            self.lnemax += ulne
        if abs(ulnP) > 1.e-3:
            self.tab[0, 0, :, :] += ulnP
        if abs(ulnabs) > 1.e-3:
            self.tab[1, 0, :, :] += ulnabs
            self.tab[-2, 0, :, :] += ulnabs
            self.tab[-1, 0, :, :] += ulnabs
        # Reset the table unit conversion factor
        ur = uur; ul = uul; ut = uut

    def repair_deriv(self, endian = '>'):
        """
        Repair the ``dlnNe/dlnrho`` derivative of the table and write the repaired tab in new ``tab`` file.

        Parameter
        ---------
        endian : str
            Endianness.
        """
        if self.Ntbvar > 5:
            ir = np.where((self.lnrtb >= -15.)  &  (self.lnrtb <= -10.))
            if np.abs(np.mean(self.tab[3, 2, ir, 0])-0.3) > 0.1:
                # Origin code by Manchon:
                # self.tab[:,:,2,3] = self.tab[3, 2, :, :] - self.dlnrtb
                # Zhou modified:
                self.tab[3,2,:,:] = self.tab[3,2,:,:] - self.dlnrtb
                with open(self.tab_file + '.bad-dlnNedlnr', 'wb') as f:
                    np.array([184], dtype = endian + 'u4').tofile(f)
                    np.append(np.append([self.Netab, self.Nrtab, self.Ma, self.Na, self.Ntbvar, self.Nelem], self.Nxopt), self.Nxrev).astype(endian + 'i4').tofile(f)
                    np.array([184, 184], dtype = endian + 'u4').tofile(f)
                    np.array([self.date, self.time]).astype(endian + 'a8').tofile(f)
                    np.array([self.lnrmin, self.lnrmax, self.lnemin, self.lnemax, self.ul, self.ur, self.ut]).astype(endian + 'f4').tofile(f)
                    self.iel.astype(endian + 'a4').tofile(f)
                    self.abund.astype(endian + 'f4').tofile(f)
                    self.arr.flatten().astype(endian + 'f4').tofile(f)
                    np.array([184, 184], dtype = endian + 'u4').tofile(f)
                    self.tab.flatten().astype(endian + 'f4').tofile(f)

    def lookup_eos(self, lnrho, lne, j, i, linear = False):
        """
        Program to perform linear interpolation in the ``EOSrhoe.tab-tables``.

        Parameters
        ----------
        lnrho : np.array
            ln(density) in table units (cf. ``ur`` in common ``ceostab``).
        lne : np.array
            ln(internal energy per mass) in table units for rhoe table,
            ln(temperature) in table units for rhot table.
        j : int
            Index of variable: ``0 = lnPther`` (thermal pressure),
            ``1 = ln alpha_Ross`` (Rosseland extinction coefficient),
            ``2 = lnT`` (temperature) for rhoe table,
            ``2 = lne`` (internal energy per mass) for rhot table,
            ``3 = ln ne`` (electron density ATTENTION: normalized to 10^12),
            ``4 = ln alpha_Planck`` (Planck mean extinction coefficient),
            ``5 = ln alpha_500`` (standard extinction coefficient at 500 nm).
        i : int
            Derivative index; ``0 = f``, ``1 = df/dlne``, ``2 = df/dlnrho``
        linear : bool
            If ``True``, perform a linear interpolation else Taylor developement.

        Returns
        -------
            Array of same format as ``lnrho`` and ``lne`` contaning the interpolated values of the
            specified table-entry.

        Example
        -------
        lnrho and lne should be in cgs units.
        When use from CSnapsh.py:
        >>> lookup_eos(np.log(mdl.rho * mdl.uur), np.log(mdl.ee * mdl.uue), ...)
        """
        if linear:
            ii = i
        else:
            ii = 0
        tb = self.tab[j, ii, :, :]

        # Density index
        ri = (lnrho - self.lnrmin) / self.dlnrtb
        # This will contain the index of the nearest neighbour of ri's items
        ir = np.floor(np.atleast_1d(ri))
        # Keep only the items between 0 and Nrtab - 2
        np.putmask(ir, ir < 0., 0.)
        np.putmask(ir, ir > self.Nrtab - 2., self.Nrtab - 2.)
        ir = ir.astype('i2')
        # Distance from the lower neighbour
        py = (ri - ir)
        # Distance from the upper neighbour
        qy = 1. - py
        #				 +
        #	     . 		 |
        #	+			 |
        #	|			 |
        #	o----|-------o
        #	<----><------>
        #	  py	 qy


        # Energy index
        ei = (lne - self.lnemin) / self.dlnetb
        # This will contain the index of the nearest neighbour of ei's items
        ie = np.floor(np.atleast_1d(ei))
        # Keep only the items between 0 and Netab - 2
        np.putmask(ie, ie < 0., 0.)
        np.putmask(ie, ie > self.Netab - 2., self.Netab - 2.)
        ie = ie.astype('i2')
        # Distance from the lower neighbour
        px = (ei - ie)
        # Distance from the upper neighbour
        qx = 1. - px

        if not linear:
            tbx = self.tab[j, 1, :, :]; tby = self.tab[j, 2, :, :]
            # x-terms
            pxqx = px * qx
            qxqx = qx * qx
            pxpx = px * px
            dfx1 = tb[ir, ie + 1] - tb[ir, ie]
            dfx2 = tb[ir + 1, ie + 1] - tb[ir + 1, ie]
            # y-terms
            pyqy = py * qy
            qyqy = qy * qy
            pypy = py * py
            dfy1 = tb[ir + 1, ie] - tb[ir, ie]
            dfy2 = tb[ir + 1, ie + 1] - tb[ir, ie + 1]
        #  Perform the interpolation
        if not linear:
            if i == 0:
                a1 = tb[ir, ie] + pxqx * (tbx[ir, ie] - dfx1) + pyqy * (tby[ir, ie] - dfy1)
                a2 = tb[ir + 1, ie] + pxqx * (tbx[ir + 1, ie] - dfx2) - pyqy * (tby[ir + 1, ie] - dfy1)
                tabvar = qx * (qy * a1 + py * a2)
                b1 = (tb[ir + 1, ie + 1] - pxqx* (tbx[ir + 1, ie + 1] - dfx2) - pyqy * (tby[ir + 1, ie + 1] - dfy2))
                b2 = (tb[ir, ie + 1] - pxqx * (tbx[ir, ie + 1] - dfx1) + pyqy * (tby[ir, ie + 1] - dfy2))
                tabvar += px * (py * b1 + qy * b2)
            elif i == 1:
                #(dlnP/dlne)_rho	d/dx
                a1 = - tb[ir, ie] + (qxqx - 2. * pxqx) * (tbx[ir, ie] - dfx1)
                a2 = - pyqy * (tby[ir, ie] - dfy1) + tb[ir, ie + 1]
                a3 = (pxpx - 2. * pxqx) * (tbx[ir, ie + 1] - dfx1) + pyqy * (tby[ir, ie + 1] - dfy2)
                tabvar = qy * (a1 + a2 + a3)
                b1 = tb[ir + 1, ie + 1] + (pxpx - 2. * pxqx) * (tbx[ir + 1, ie + 1] - dfx2)
                b2 = - pyqy * (tby[ir + 1, ie + 1] - dfy2) - tb[ir + 1, ie]
                b3 = (qxqx - 2. * pxqx) * (tbx[ir + 1, ie] - dfx2) + pyqy * (tby[ir + 1, ie] - dfy1)
                tabvar += py * (b1 + b2 + b3)
            elif i == 2:
                #(dlnP/dlnr)_ee			d/dy
                a1 = - tb[ir, ie] - pxqx * (tbx[ir, ie] - dfx1)
                a2 = (qyqy - 2. * pyqy) * (tby[ir, ie] - dfy1) + tb[ir + 1, ie]
                a3 = pxqx * (tbx[ir + 1, ie] - dfx2) + (pypy - 2. * pyqy) * (tby[ir + 1, ie] - dfy1)
                tabvar = qx * (a1 + a2 + a3)
                b1 = - tb[ir, ie + 1] + pxqx * (tbx[ir, ie + 1] - dfx1)
                b2 = (qyqy - 2. * pyqy) * (tby[ir, ie + 1] - dfy2) + tb[ir + 1, ie + 1]
                b3 = - pxqx * (tbx[ir + 1, ie + 1] - dfx2) + (pypy - 2. * pyqy) * (tby[ir + 1, ie + 1] - dfy2)
                tabvar += px * (b1 + b2 + b3)
            else:
                print("WARNING: Calling lookup_eos with i = ", i, "Doesn't make sense. imust be equal to 0, 1, or 2.")
        else:
            tabvar = qy * (qx * tb[ir, ie] + px * tb[ir, ie + 1]) + py * (px * tb[ir + 1, ie + 1] + qx * tb[ir + 1, ie])

        #  The table contains derivatives multiplied by the grid-spacing, e.g.,
        #  (dlnP/dlne)*\Del(lne) - this is what's needed for the interpolations.
        #  Divide by \Del(lne) and \Del(lnrho), respectively, to get the proper
        #  thermodynamic derivatives.
        if i == 1:
            tabvar /= self.dlnetb
        if i == 2:
            tabvar /= self.dlnrtb
        return tabvar

    def depth_int(self, data, depth, minim = 0., vertical = 1, spline = True, logvar = True):
        """
        Depth integrate data cube. Returns the new depth scale.

        Parameters
        ----------
        data : np.array
            Data cube.
        depth : np.array
            Geometrical depth.
        minim : float
            Minimum value contained in the new depth cube.
        vertical : int
            Dimension corresponding to the vertical.
        spline : bool
            If ``False``, linear interpolation.
        logvar : bool
            If ``True``, the data are in log scale.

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
        elif ndim == 3:
            if vertical == 0:
                var = np.transpose(data, (2, 1, 0))
            elif vertical == 1:
                var = np.transpose(data, (0, 2, 1))
            elif vertical == 2:
                var = data
            else :
                print('Vertical must be equal to 0, 1, or 2.')
        else:
            print('Unsupported ndim value: ndim =', ndim)
	
        # Dimensions of var array;
        # Define arrays res and dres that will contain result and its finite increment
        nx, ny, nz = var.shape
        dresult = np.empty((nx, ny, nz), dtype = 'f4')
        result = np.empty((nx, ny, nz), dtype = 'f4')
		
        # spline integration ?
        if spline:
            dvarl = np.empty((nx, ny, nz), dtype = 'f4')

        # logarithmic input data?
        if logvar:
            varl = var
            var = np.exp(varl)
        else:
            varl = np.log(var)

        # spline integration ?
        if spline:
            for n in range(1, nz - 2):
                #dvarl[n, :, :] = varl[n + 1, :, :] - varl[n - 1, :, :]
                dvarl[:, :, n] = varl[:, :, n + 1] - varl[:, :, n - 1]

            #dvarl[0, :, :] = 2.0 * (varl[1, :, :] - varl[0, :, :])
            #dvarl[nz - 1, :, :] = 2.0 * (varl[nz - 1, :, :] - varl[nz - 2, :, :])
            #dresult[0, :, :] = var[0, :, :] * (depth[1] - depth[0])

            dvarl[:, :, 0] = 2.0 * (varl[:, :, 1] - varl[:, :, 0])
            dvarl[:, :, nz - 1] = 2.0 * (varl[:, :, nz - 1] - varl[:, :, nz - 2])
            dresult[:, :, 0] = var[:, :, 0] * (depth[1] - depth[0])
			
            for n in range(1,  nz - 1):
                #delta = depth[n] - depth[n - 1]
                #a1 = var[n - 1, :, :] * 0.5 * (1.0 + 0.08333333 * dvarl[n - 1, :, :])
                #np.putmask(a1, a1 < eps, eps)
                #a2 = var[n, :, :] * 0.5 * (1.0 - 0.08333333 * dvarl[n, :, :])
                #np.putmask(a2, a2 < eps, eps)
                #dresult[n, :, :] = delta * (a1 + a2)

                delta = depth[n] - depth[n - 1]
                a1 = var[:, :, n - 1] * 0.5 * (1.0 + 0.08333333 * dvarl[:, :, n - 1])
                np.putmask(a1, a1 < eps, eps)
                a2 = var[:, :, n] * 0.5 * (1.0 - 0.08333333 * dvarl[:, :, n])
                np.putmask(a2, a2 < eps, eps)
                dresult[:, :, n] = delta * (a1 + a2)
        else:
            #dresult = 0.5 * (depth - np.roll(depth, 1, axis = 0)) * (var + np.roll(var, 1, axis = 0))
            #dresult[0, :, :] = 0.5 * (depth[1] - depth[0]) * var[0, :, :]
            f1 = 0.5
            dresult[:, :, 0] = 0.5 * (depth[1] - depth[0]) * var[:, :, 0]

            for n in range(1, nz - 1):
                delta = depth[n] - depth[n - 1]
                dresult[:, :, n] = 0.5 * delta * (var[:, :, n - 1] + var[:, :, n])

            #dresult = 0.5 * (depth - np.roll(depth, 1)) * (var + np.roll(var, 1, axis = 2))
            #dresult[:, :, 0] = 0.5 * (depth[1] - depth[0]) * var[:, :, 0]

            #result[0, :, :] = minim + dresult[0, :, :]
            result[:, :, 0] = minim + dresult[:, :, 0]
            for n in range(1,  nz - 1):
                #result[n, :, :] = result[n - 1, :, :] + dresult[n, :, :]
                result[:, :, n] = result[:, :, n - 1] + dresult[:, :, n]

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

    def tau_calc(self, lnab, depth, taumin = 1.0e-10, vertical = 1, spline = True, logvar = True):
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
            If ``False``, linear interpolation.
        logvar : bool
            If ``True``, the data are in log scale.
        """
        return self.depth_int(lnab, depth, minim = taumin, vertical = vertical, spline = spline, logvar = logvar)

    #===========================Added by Zhou===========================#
    # Correspond to the tmake_eos.pro routine.
    #
    # Compute, by iterative correction, the internal energy per mass that is
    # consistent with the input temperature 'tt' and natural logarithm density
    # The table lookup must be activated first.
    #
    # Input quantities must be in cgs unit:
    # 1. vari: temperature or pressure
    # 2. lnrho: ln(density)
    # 3. e_init: initial guess for internal energy per mass.
    # 4. linear_interp_in_lookup_eos: use linear interpolation in lookup_eos?
    #
    # NOTE: This routine is not suitable for rhot tables!
    def reverse_rhoetab_get_e(self, vari, lnrho, e_init, \
    linear_interp_in_lookup_eos=False, vari_name='temperature', \
    itmax=50, eps=1.0e-4, dbg=False, quiet=True):
    
        # Input quantity can be (T,lnrho) or (P,lnrho).
        if vari_name=='temperature':
            index_vari = 2
        elif vari_name=='pressure':
            index_vari = 0
        else:
            print('Error: vari_name must be temperature or pressure.')
            return
        #end if
    
        for it in range(itmax):
            # Read EOS table to get the temperature for the guess of
            # internal energy per mass.
            lnf_guess = self.lookup_eos(lnrho, np.log(e_init), \
            index_vari, 0, linear=linear_interp_in_lookup_eos)
            dlnfguess_dlne = self.lookup_eos(lnrho, np.log(e_init), \
            index_vari, 1, linear=linear_interp_in_lookup_eos)

            f_guess = np.exp(lnf_guess)
            # Pay attention to units here: internal energy per mass
            # is converted back to simulation unit.
            df_de = dlnfguess_dlne * (f_guess / (e_init*1e-12))

            # Calculate the difference between real and obtained temperature.
            diff_f = np.subtract(vari, f_guess)
            err = np.max( np.divide(np.abs(diff_f), vari) )

            # Revise the inital guess, still in simulation unit.
            delta_e = np.divide(diff_f, df_de)
            demax = 1.0
            de = np.divide(delta_e, 1.0 + np.abs(delta_e/demax))
            # (e + delta_e) as new guess, in cgs unit.
            e_init = (e_init*1e-12 + de)*1e+12

            if dbg:
                print( "Maximum difference in " + vari_name + ": \n", \
                np.max(np.abs(diff_f)) )
            #end if

            # Exit if reaches the required accuracy.
            if (err<eps): return e_init
        #end for

        if not quiet: print("Warning, not converged: ", err, eps)

        return

    #===========================Added by Zhou===========================#
    # Compute, by iterative correction, the density that is consistent with
    # the input thermal pressure and natural logarithm temperature.
    # The table lookup must be activated first.
    #
    # Input quantities must be in cgs unit:
    # 1. Pther: thermal pressure
    # 2. lnT: ln(temperature)
    # 3. lnrho_init: initial guess for ln density.
    #
    # NOTE: This routine is not suitable for EOSrhoe tables!
    def reverse_rhottab_get_lnrho(self, Pther, lnT, \
    lnrho_init, linear_interp_in_lookup_eos=False, \
    itmax=50, eps=1e-4, dbg=False, quiet=True):

        for it in range(itmax):
            # Read EOSrhot table to get the thermal pressure for the guess of density.
            Pther_guess = np.exp( self.lookup_eos(lnrho_init, lnT, 0, 0, \
            linear=linear_interp_in_lookup_eos) )

            # dlnP_dlnrho for the guess of density.
            dlnPtherguess_dlnrho = self.lookup_eos(lnrho_init, lnT, 0, 2, \
            linear=linear_interp_in_lookup_eos)
            dPther_drho = dlnPtherguess_dlnrho * (Pther_guess / np.exp(lnrho_init))

            # Calculate the difference between real and obtained thermal pressure.
            diff_Pther = np.subtract(Pther, Pther_guess)
            err = np.max( np.divide(np.abs(diff_Pther), Pther) )

            # Revise the inital guess.
            delta_rho = np.divide(diff_Pther, dPther_drho)
            drho = np.divide(delta_rho, 1.0 + np.abs(delta_rho))
            # (rho + drho) as new guess, in cgs unit.
            lnrho_init = np.log( np.exp(lnrho_init) + drho )

            if dbg:
                print("Maximum thermal pressure difference: \n", np.max(np.abs(diff_Pther)))

            # Exit if reaches the required accuracy.
            if (err<eps): return lnrho_init


        if not quiet: print("Warning, not converged: ", err, eps)

        return

    #=================Added by Zhou: get entropy from EOS table==================#
    # ATTENTION: this routine might be problematic, need to investigate further!
    # Input: ss_unit -- unit in which the entropy is returned, e.g. ss_unit=1e8
    #   returns entropy in units of 1e8 erg/g/K (table in CGS). Default: table units.
    #   NOTE: earlier versions hard-coded a factor 1e-8 on both the first AND second
    #   derivatives, which scaled the Euler-Maclaurin correction term twice (1e-16).
    #   The scaling is now applied once, to the integrated entropy.
    def entropy_tab(self, ss_unit=1.0):
    
        #---------------------------------------------------------------------------#
        # Integration based on the Euler–Maclaurin formula
        # int_x1^x2 = 0.5*(f(x1)+f(x2))*(x2-x1) + (1/12)*(f'(x1)-f'(x2))*(x2-x1)^2 + O((x2-x1)^4)
        def EM_int(x, f, df, i0):
            intf = np.empty([len(x)], dtype=float)
            intf[0] = i0
            for jj in range(1, len(x)):
                dx = x[jj] - x[jj-1]
                intf[jj] = intf[jj-1] + \
                0.5*(f[jj-1] + f[jj])*dx + (1.0/12.0)*(df[jj-1] - df[jj])*dx**2

            return intf
        #---------------------------------------------------------------------------#

        # Read thermal pressures and temperatures at every mesh.
        Ptab = np.exp(self.tab[0, 0, :, :])
        Ttab = np.exp(self.tab[2, 0, :, :])
        # Read derivatives: dlnP_dlnrho, dlnT_dlne and dlnT_dlnrho
        # ATTENTION: The table contains derivatives multiplied by the grid-spacing,
        # e.g., (dlnP/dlne)*delta(lne). So one must divide by delta(lne) or delta(lnrho)
        # to get the proper thermodynamic derivatives (comment from Magic's IDL routine).
        dlnP_dlnrho = self.tab[0, 2, :, :] / self.dlnrtb
        dlnT_dlne = self.tab[2, 1, :, :] / self.dlnetb
        dlnT_dlnrho = self.tab[2, 2, :, :] / self.dlnrtb

        # Initialize specific entropy array.
        ss = np.zeros((self.Nrtab, self.Netab), dtype=float)

        # First law: ds = de/T - (P/(T*rho^2))*drho
        # We first fix density: ds = (de/T)_{rho} ==> (ds/de)_{rho} = 1/T
        dss_dlne = np.divide(np.exp(self.lnetb), Ttab[0,:])
        # d^2s/dlne^2 = (d/dlne)(e/T) = (e/T)*(1-dlnT/dlne)
        d2ss_dlne2 = dss_dlne * (1.0 - dlnT_dlne[0,:])

        # Integrate specific entropy using the Euler–Maclaurin formula
        # Note: here we assume that the specific entropy at minimum density
        # and energy density is zero!
        ss[0,:] = EM_int(self.lnetb, dss_dlne, d2ss_dlne2, ss[0,0])

        # We already have specific entropy at minimum density,
        # now integrate over density (at fixed energy density).
        # (ds/drho)_{e} = -P/(T*rho^2)
        for jj in range(0,self.Netab):
            dss_dlnrho = np.divide( -Ptab[:,jj], \
            np.multiply(np.exp(self.lnrtb), Ttab[:,jj]) )
            d2ss_dlnrho2 = np.multiply( dss_dlnrho, \
            -1.0 + dlnP_dlnrho[:,jj] - dlnT_dlnrho[:,jj] )

            # Integrate over density (at fixed energy density).
            ss[:,jj] = EM_int(self.lnrtb, dss_dlnrho, d2ss_dlnrho2, ss[0,jj])

        return ss / ss_unit

    #=================Added by Zhou: interpolate entropy table==============#
    # Different between this routine and the corresponding IDL script is <~10^(-3)
    # Input: 1. ln(rho) in table unit
    # 2. ln(energy per mass) in table unit
    # 3. interpolation method: linear or spline?
    # Output: entropy in simulation box.
    def lookup_entropy(self, lnrho, lne, linear=False, ss_unit=1.0):

        # Calculate the table value of specific entropy.
        ss = self.entropy_tab(ss_unit=ss_unit)
        # Use scipy function to do interpolation, self.lnrtb and self.lnetb are used to create mesh.
        if linear:
            func_ss = interpolate.RectBivariateSpline(x=self.lnrtb, y=self.lnetb, z=ss, kx=1, ky=1)
        else:
            func_ss = interpolate.RectBivariateSpline(x=self.lnrtb, y=self.lnetb, z=ss, kx=3, ky=3)

        # Evaluate entropy.
        ss_interp = func_ss.ev(lnrho, lne)
        return ss_interp

