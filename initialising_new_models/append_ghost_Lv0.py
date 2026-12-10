# Copied unchanged from Yixiao Zhou's yixiao_python_for_stagger/scale/append_ghost_Lv0.py (credit: Yixiao Zhou).
# Used only by mesh mode 'yixiao' (mesh.py).

# coding: utf-8

# In[1]:

#!/usr/bin/env ipython


# In[2]:

import numpy as np


# In[3]:

# Determine geometric depth for ghost layers in vertical direction.
# Copyed from corresponding IDL routine.
# Input: vertical mesh array without ghost zones.
# Output: vertical mesh array with ghost zones.
def append_ghost(ym_nogz, num_ghost=5):
    
    num_ny = int(len(ym_nogz) + 2*num_ghost)

    ym_gz = np.zeros(num_ny, dtype=float)
    ym_gz[num_ghost:-num_ghost] = ym_nogz
    
    # Top ghost layers.
    for jj in range(num_ghost,0,-1):
        ym_gz[num_ghost-jj] = float(jj+1) * ym_gz[num_ghost] -         float(jj) * ym_gz[num_ghost+1]
    
    # Bottom ghost layers.
    for jj in range(num_ny-5,num_ny):
        ym_gz[jj] = 3.0*ym_gz[jj-1] - 3.0*ym_gz[jj-2] + ym_gz[jj-3]
        
    return ym_gz


# In[ ]:



