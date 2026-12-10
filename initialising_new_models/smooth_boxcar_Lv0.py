# Copied unchanged from Yixiao Zhou's yixiao_python_for_stagger/tools/smooth_boxcar_Lv0.py (credit: Yixiao Zhou).
# Used only by mesh mode 'yixiao' (mesh.py).
#!/usr/bin/env python
# coding: utf-8

# In[1]:


import numpy as np


# In[2]:


# This function mimic the IDL function 'smooth', it is equivalent to
# IDL > smooth(arr, kernel_width, /EDGE_TRUNCATE)
# kernel_width (odd number only) is the width of the box fliter, 
# if kernel_width=i, then 
# x_out[j] = (x_in[j-(i-1)/2] + ... + x_in[j+(i-1)/2]) / i
def smooth_boxcar(arr, kernel_width: int):
    
    # Even number kernel width is not allowed.
    if (kernel_width%2==0):
        print('Error: kernel width must be odd number!')
        return
    #end if
    
    arr_smooth = np.empty(arr.shape, dtype=float)
    for ii in range(len(arr)):
        # The left boundary, components out of the edge will be set to arr[0].
        if (ii-kernel_width//2<0):
            arr_smooth[ii] = ( float( kernel_width//2-ii ) * arr[0] +             np.sum(arr[:ii+kernel_width//2+1]) ) / float(kernel_width)
        # The right boundary, components out of the edge will be set to arr[-1].
        elif (ii+kernel_width//2>=len(arr)):
            arr_smooth[ii] = ( np.sum(arr[ii-kernel_width//2:]) +             float( kernel_width//2+ii-len(arr)+1 ) * arr[-1] ) / float(kernel_width)
        else:
            arr_smooth[ii] = np.mean(arr[(ii-kernel_width//2):(ii+kernel_width//2+1)])
        #end if
    #end for
        
    return arr_smooth


# In[ ]:




