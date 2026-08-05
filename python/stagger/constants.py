import numpy as np

class stagger:
    uur = 1.0E-7  #density:   gcm-3
    uul = 1.0E8   #length:    cm
    uut = 1.0E2   #time:      s
    uuv = uul/uut #velocity:  cms-1
    uue = (uuv)**2
    uup = (uur*uuv**2) #Momentum
    uua = (1.0/uul)
    uub = np.sqrt(4*np.pi*uup)
    uug = uul/(uut)**2
    speed_light = 2.99792458e10
    sb_constant = 5.6704e-5




