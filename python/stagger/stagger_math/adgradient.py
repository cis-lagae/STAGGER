import numpy as np
from EOS import lookup_eos as leos

def adiabatic_gradient(lnrho, lnemass):
    """
        Calculate adiabatic temperature gradient
        
        nabla_ad = dlnT/dlnP
        
        Parameters:
        -----------
        lnrho = density in log scale and in cgs units
        lnemass = energy per unit mass in log scale and in cgs units
    """
    #energy per unit mass
    ee = np.exp(lnemass)
    
    #total pressure in log scale, in cgs units
    lnpp = leos.lookup_eos(lnrho,lnemass,0,0,linear=False)
    
    #temperature in K
    tt = np.exp(leos.lookup_eos(lnrho,lnemass,2,0,linear=False))

    #derivative of ln gas pressure with respect to (ln) internal energy
    dlnpdlnee = leos.lookup_eos(lnrho,lnemass,0,1,linear=False)
    dlnpdee = dlnpdlnee/ee
    
    #derivative of temperature with respect to (ln) internal energy
    dttdlnee = np.exp(leos.lookup_eos(lnrho,lnemass,2,1,linear=False))
    dttdee = dttdlnee/ee
    
    #derivative of ln gas pressure with respect to (ln) gas density
    dlnpdlnr = leos.lookup_eos(lnrho,lnemass,0,2,linear=False)
    
    #derivative of temperature with respect to temperature
    dttdlnr = np.exp(leos.lookup_eos(lnrho,lnemass,2,2,linear=False))

    #derivative of internal energy with respect to ln gas density at constant entropy
    deedlnr_s = np.exp(lnpp-lnrho)
    
    #Adiabatic temperature gradient
    adgrad = (dttdlnr + dttdee*deedlnr_s)/(dlnpdlnr + dlnpdee*deedlnr_s)/tt

    return adgrad
