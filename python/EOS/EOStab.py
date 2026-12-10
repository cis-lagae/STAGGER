#IMPORT: science
from constants import stagger
from stagger_math.averages import aver


import numpy as np
import sys

"""

    *****************************************************
    *****************************************************

    StaggerPy - EOStab
    Load and read an EOS table, including the entropy

    Routine based on Louis's and Regner's routines

    Parameters
    ----------
    EOStable: 'EOSrhoe.tab'

    Bulk of the table: array[Netab,Nrtab,3,Ntbvar]
    *****************************************************
    *****************************************************

"""

def load_table(data):
    """
        Reads the variables contained in the EOStab and store them in
        a dictionary

        Dimensions of the table: Netab*Nrtab*3*Ntbvar

        Structure contents: based on README_eosrad file from Remo
        Netab: number of tabulated ln energy per unit mass points
        Nrtab = number of tabulated ln density points
        Ma = first dimension of auxiliary array arr
        Na = second dimension of arr
        Ntbvar = number of variables in IDL EOS table.
                 0 = IDL, 1 = derivative with respect to energy per unit mass,
                 2 = derivative with respect to density
        Nelem = number of chemical elements

        lnrmin = lower boundary for tabulated ln density values
        lnrmax = upper boundary for ln density
        lnemin = lower boundary for tabulated ln energy per unit mass
        lnemax = upper boundary for ln energy per unit mass
        ul = conversion factor from table to cgs units for length
        ur = conversion factor for density
        ut = conversion factor for time
        iel = list of elements considered in the composition
        abund = elemental abundances (log scale with abund(H)=12)
        arr = auxiliary array (currently empty)
        tab = actual table
    """
    def read_eos(data, n,type):
        """
            Load every variable of the table

            Parameters
            ----------
            n = variable
            type = format
        """
        val = np.fromfile(data, dtype= '>'+type, count=n)
        return val


    #Variables associated to the header and their dimensions
    eos_variables = {'lun':1, 'Netab':1, 'Nrtab':1, 'Ma':1,'Na':1,'Ntbvar':1,'Nelem':1,'Nxopt':20,'Nxrev':20, 'lun1':1,'lun2':1,'date':1,'time':1,'lnrmin':1,'lnrmax':1,'lnemin':1,'lnemax':1,'ul':1,'ur':1,'ut':1}

    #Format of every variable
    variables_type = {'lun':'u4', 'Netab':'i4', 'Nrtab':'i4', 'Ma':'i4','Na':'i4','Ntbvar':'i4','Nelem':'i4','Nxopt':'i4','Nxrev':'i4', 'lun1':'u4','lun2':'u4','date':'a8','time':'a8','lnrmin':'f4','lnrmax':'f4','lnemin':'f4','lnemax':'f4','ul':'f4','ur':'f4','ut':'f4'}

    #Values associated to the variables
    value_variables = {}
    def get_values(dict1,dict2,dictout):
        """
            Returns the value of every given variable
        """
        for (k,v), (k2,v2) in zip(dict1.items(), dict2.items()):
            value = read_eos(data, int(v), v2)
            dictout[k] = value
        return dictout


    get_values(eos_variables,variables_type,value_variables)

    #Variables associated to the chemical elements and the bulk of the table
    eos_elements = {'iel':value_variables['Nelem'], 'abund':value_variables['Nelem'], 'arr':value_variables['Na']*value_variables['Ma'], 'lun3':1,'lun4':'1', 'tab':value_variables['Ntbvar']*3*value_variables['Nrtab']*value_variables['Netab']}

    #Format of every variable
    elements_type = {'iel':'a4', 'abund':'f4','arr':'f4','lun3':'u4','lun4':'u4','tab':'f4'}

    get_values(eos_elements,elements_type,value_variables)

    #Reshape arr and tab arrays
    #Keep in mind that IDL reads the arrays as [column,row], while Python
    #reads arrays as [row,column]. The order of the indices then is interchanged.

    value_variables['arr'] = np.reshape(value_variables['arr'], (int(value_variables['Na']),int(value_variables['Ma'])))

    value_variables['tab'] = np.reshape(value_variables['tab'], (int(value_variables['Ntbvar']),3,int(value_variables['Nrtab']),int(value_variables['Netab'])))

    #lne and lnrho of the table
    value_variables['lnetb'] = np.arange(value_variables['Netab'])/(value_variables['Netab']-1)*(value_variables['lnemax']-value_variables['lnemin'])+ value_variables['lnemin']

    value_variables['lnrtb'] = np.arange(value_variables['Nrtab'])/(value_variables['Nrtab']-1)*(value_variables['lnrmax']-value_variables['lnrmin'])+ value_variables['lnrmin']
    #To start reading the table again
    data.seek(0)
    return value_variables


def entropy(data, iS):
    """
        Calculate the entropy and it will be added
        at the end of the table [Ntbvar]

        Parameter:
        ----------
        iS = index into the tab variable for the entropy entry

        The entropy is calculated using the first law of thermodynamics
        dU = TdS - PdV  ----> dS = dU/T + PdV/T
        In Stagger, the energy is given per unit volume, but it is better
        to express in terms of per unit mass (de).
        Changing dV for dRho and dividing by Rho:
        dS = de/T - PV/(TRho**2)dRho

        2) Fixing density: dS/de = T or dS/dlne = e/T
        Calculating the second derivative: d^2S/d^2lne = d/dlne(dS/dlne)
        = d/dlne(e/T) = (Tdlne*de -edlne*dT/dlne)*1/(Tdlne)^2
        ==> d^2S/d^2lne = e/T*(1-(1/T)*dT/dlne)
    """
    vars = load_table(data)
    Ntbvar = int(vars['Ntbvar'])
    tab = vars['tab']
    #Add entropy to the end of the table
    if (iS >= Ntbvar or iS <=0):
        iS = Ntbvar
        Ntbvar = iS + 1
        tmp = np.zeros((Ntbvar,3,int(vars['Nrtab']),int(vars['Netab'])))
        tmp[0:Ntbvar-1,:,:,:] = tab
        tab = tmp; tmp = 0.0
    else:
        print("WARNING: Replacing entry number %i with entropy!"%iS)
        print("Reload the table to restore the original variable.")

    #Indices of the various entries needed for the calculation
    ilnP = 0
    ilnT = 2
    #The (fixed) array of internal energy per mass
    dlne = (vars['lnemax']-vars['lnemin'])/(vars['Netab']-1.)
    #energy per unit mass
    ee   = np.exp(vars['lnemin'] + np.arange(vars['Netab'])*dlne)
    dlnr = (vars['lnrmax']-vars['lnrmin'])/(vars['Nrtab']-1.)
    ulge = 2.*np.log10(vars['ut']/vars['ul'])

    #Narrow down the energy range that should be considered in the aligning
    #of the isochores.
    log10ee = np.log10(ee)
    ii   = np.where((log10ee  >= 12.95+ulge) & (log10ee <= 13.95+ulge ))
    Ni = len(ii[0])

    #Loop over isochores in the table
    dS2  = np.zeros((int(vars['Nrtab']),int(vars['Netab']-1)))
    SS   = np.empty(int(vars['Netab']))
    i12  = 1./12.
    for ir in range(0,int(vars['Nrtab'])):
        #rho minimum
        rho   = np.exp(vars['lnrmin'] + ir*dlnr)
        TT    = np.exp((tab[ilnT,0,ir,:]))
        #dT/dlne
        dTdlne=  TT*(tab[ilnT,1,ir,:])
        #gas pressure
        Pg    = np.exp(tab[ilnP,0,ir,:])
        #dlnP/dlnr
        dlnPdlnr = tab[ilnP,2,ir,:]
        #dS/dlnr
        dSdlnr   =-Pg/(rho*TT)
        #d^2S/dlnr^2
        d2Sdlnr2 = dSdlnr*(1.-dlnPdlnr)
        #dS/dlne
        dSdlne   = ee/TT
        #d^2S/dlne^2
        d2Sdlne2 = dSdlne - dTdlne/TT**2
        dS       = dlne*(0.5*(dSdlne[:-1]+dSdlne[1:])+(d2Sdlne2[:-1]-d2Sdlne2[1:])*i12)
        dS2[ir,:]= dS

        for ie in range(1,int(vars['Netab'])):
            SS[ie]= SS[ie-1] + dS[ie-1]
        if ir >0:
            delSrho = dlnr*(0.5*(dSdlnrp[ii]+dSdlnr[ii]) + (d2Sdlnr2p[ii]-d2Sdlnr2[ii])*i12)
            SS   = SS+np.mean(Sp-SS[ii]+dlnr*(0.5*(dSdlnrp[ii]+dSdlnr[ii])+(d2Sdlnr2p[ii]-d2Sdlnr2[ii])*i12))
        tab[iS,0,ir,:] = SS
        tab[iS,1,ir,:] = dSdlne*dlne
        tab[iS,2,ir,:] = dSdlnr*dlnr
        #For the next isochore, Sp becomes S of the previous isochore.
        Sp        = SS[ii]
        dSdlnrp   = dSdlnr
        d2Sdlnr2p = d2Sdlnr2

    vars['tab'] = tab
    return vars

def conversion(data, sim=False, ss = False):
    """
        Conversion factors from table to simulation units
        if sim = True.
        Sim = False returns the variables in cgs units
    """
    if ss == False:
        vars = load_table(data)
    else:
        vars = entropy(data,6)

    if sim == False:
        uur_t = 1.0; uul_t = 1.0; uut_t = 1.0
    else:
        print('------------------------------')
        print('Converting to simulation units')
        print('------------------------------')
        uur_t = stagger.uur; uul_t = stagger.uul; uut_t = stagger.uut

    #Calculate conversions
    ulnr = np.log(vars['ur']/uur_t)
    ulne = 2.0*np.log((vars['ul']/uul_t)/(vars['ut']/uut_t))
    ulnP = ulnr + ulne
    ulnabs = np.log(stagger.uul/vars['ul'])

    if abs(ulnr) > 1.e-3:
        vars['lnrtb'] += ulnr
        vars['lnrmin'] += ulnr
        vars['lnrmax'] += ulnr
    if abs(ulne) > 1.e-3:
        vars['lnetb'] += ulne
        vars['lnemin'] += ulne
        vars['lnemax'] += ulne
   # if abs(ulnP) > 1.e-3:
   #     vars['tab'][0, 0, :, :] += ulnP
   # if abs(ulnabs) > 1.e-3:
   #     vars['tab'][0,0,:,:] += ulnabs
   #     vars['tab'][-2, 0,:,:] += ulnabs
   #     vars['tab'][-1, 0,:,:] += ulnabs

    #Reset the table unit conversion factor
    vars['ur'] = uur_t
    vars['ul'] = uul_t
    vars['ut'] = uut_t
   # data.close()
    data.seek(0)
    return vars

def main(sim_bol, ss_bol, PATH):
    data = open(PATH+'/EOSrhoe.tab','r')
    table = conversion(data, sim_bol, ss_bol)
    data.close()
    return table

def plot(sim=False):
    """
        Plot EOS table: pressure, Rosseland opacity, temperature,
        Planck opacity, 5000, opacity and electron density against
        density and energy.
        Derivatives with respect to energy and density are also shown.

        sim = False is the default option, which means that
        the plot will be in CGS units ang log10 scale.
        sim = True will be in simulation units ang ln scale.
    """

    #Change to base 10 logarithm and cgs units
    vars = conversion(sim=False)
    #Variables that will be used later on
    ln10 = np.log(10)
    uE = (vars['ul'] /vars['ut'])**2
    uP = vars['ur'] *uE
    uk = 1./(vars['ul'] *vars['ur'])
    dd    = ['', 'd', 'd']
    #Variables to load depending on the size of the table
    if vars['Ntbvar'] == 5:
        names = ['Pressure', 'Rosseland opacity', 'Temperature', 'Planck opacity', '5000 opacity']
        ztitl = ['\mathrm{P_{tot}}', '\kappa_\mathrm{Ross}', 'T',
        '\kappa_\mathrm{Planck}','\kappa_\mathrm{5000}']
        ulv   = np.array([[np.log10([uP, uk, 1, uk, uk])],[np.zeros(vars['Ntbvar'])], [np.zeros(vars['Ntbvar'])]])
    elif vars['Ntbvar'] == 6:
        names = ['Pressure', 'Rosseland opacity', 'Temperature','Electron density', 'Planck opacity', '5000 opacity']
        ztitl = ['\mathrm{P_{tot}}', '\kappa_\mathrm{Ross}', 'T', '\mathrm{N_{e}}',
         '\kappa_\mathrm{Planck}','\\tau_\mathrm{5000}']
        ulv   = np.array([[np.log10([uP, uk, 1, 1, uk, uk])],[np.zeros(vars['Ntbvar'])], [np.zeros(vars['Ntbvar'])]])
    else:
        print(" ERROR: An Ntbvar other than 5 or 6 is not supported.")
        sys.exit()

    #Axes labels and limits
    if sim == True:
        etitl = r'$\mathrm{\ln}\epsilon$ [sim]'
        rtitl = r'$\mathrm{\ln}\rho$ [sim]'
        Letb  = vars['lnetb']
        Lrtb  = vars['lnrtb']
        dtitl = ['', '/\mathrm{d\ln}\epsilon','/\mathrm{d\ln}\rho']
        dname = ['', 'ln ee-', 'ln rho-']
        fd = [1, 1, 1]
        ulv[0] = np.zeros(6)
    else:
        etitl = r'$\mathrm{\log_{10}} \epsilon \ [cgs]$'
        rtitl = r'$\mathrm{\log_{10}} \rho  \ [cgs]$'
        Letb  = vars['lnetb']/ln10 + np.log10(uE)
        Lrtb  = vars['lnrtb']/ln10 + np.log10(vars['ur'])
        dtitl = ['','/\mathrm{\log_{10}} \epsilon', '/\mathrm{\log_{10}} \\rho']
        dname = ['', 'log10 ee-', 'log10 rho-']
        fd = [ln10, 1, 1]


    from mpl_toolkits.mplot3d import Axes3D
    import matplotlib.pyplot as plt

    #To generate nice plots

    plt.rc('text', usetex=True)
    font = {'family': 'serif', 'serif': ['Palatino'], 'size': 12}
    plt.rc('font', **font)

    for j in range(0, int(vars['Ntbvar'])):
        for k in range(0,3):
            fig = plt.figure(figsize=(10,8))
            ax = fig.add_subplot(111, projection='3d')
            X, Y = np.meshgrid(Letb, Lrtb)

            zs = np.array(vars['tab'][j,k,:,:]/fd[k]) +ulv[k,0,j]
            Z = zs.reshape(X.shape)
            ax.plot_surface(X, Y, Z, alpha=0.9,color='Green')
            ax.set_zlabel(r'$%s%s%s$'%(dd[k],ztitl[j],dtitl[k]))

            ax.set_xlabel(etitl)
            ax.set_ylabel(rtitl)

            plt.show()
