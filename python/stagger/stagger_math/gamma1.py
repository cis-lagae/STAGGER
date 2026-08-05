import numpy as np
from EOS import lookup_eos as leos

def gamma1(lnrho, lnemass):
    """
        Calculate adiabatic exponent 1 (gamma1)
        Parameters:
        -----------
        lnrho = density in log scale and in cgs units
        lnemass = energy per unit mass in log scale and in cgs units
    """
    ee = np.exp(lnemass)
    #total pressure in log scale, in cgs units
    lnpp = leos.lookup_eos(lnrho,lnemass,0,0,linear=False)
    
    #derivative of ln gas pressure with respect to (ln) internal energy
    dlnpdlnee = leos.lookup_eos(lnrho,lnemass,0,1,linear=False)
    dlnpdee = dlnpdlnee/ee
    
    #derivative of ln gas pressure with respect to (ln) gas desnity
    dlnpdlnr = leos.lookup_eos(lnrho,lnemass,0,2,linear=False)
    
    #derivative of internal energy with respect to ln gas density at constant entropy
    deedlnr_s = np.exp(lnpp-lnrho)
    
    #Gamma exponent
    gamma1 = dlnpdlnr + dlnpdee * deedlnr_s

    return gamma1
