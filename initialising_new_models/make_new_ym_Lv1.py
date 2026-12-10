# Copied unchanged from Yixiao Zhou's yixiao_python_for_stagger/scale/make_new_ym_Lv1.py (credit: Yixiao Zhou).
# Used only by mesh mode 'yixiao' (mesh.py).
#!/usr/bin/env python
# coding: utf-8

# In[1]:


import numpy as np
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from scipy.stats import linregress
from scipy import interpolate
import smooth_boxcar_Lv0, append_ghost_Lv0


# In[2]:


# Optimize vertical depth scale. Different from IDL routine make_ym.pro
# Input: 1. grad_T and tau -- averaged actual temperature gradient and optical depth.
# 2. ym -- original depth scale without ghost layers.
# 3. dx -- horizontal mesh spacing.
# Optional: 4. tau_limit -- optical depth value, less than which use higher 
# vertical resolution.
# 5. dym_highres -- vertical mesh spacing in high resolution region.
# 6. new_ym_top -- geometric depth at top of the physical simulation domain.
# 7. new_ny_nogz -- number of vertical mesh point without ghost layers. 
# 8. slope_in (slope_out) and intercept_in (intercept_out) -- 
# slope and intercept of dy(y) function in stellar interior (atmosphere).
def make_new_ym(grad_T: np.ndarray, tau: np.ndarray, ym: np.ndarray, dx: float, tau_limit=1000.0, dym_highres=None, new_ym_top=None, new_ny_nogz=None, slope_in=None, intercept_in=None, slope_out=None, intercept_out=None, save_plot=False, model_name=''):
    
    # Check arrays.
    if (grad_T.shape!=tau.shape) or (grad_T.shape!=ym.shape):
        print('Error: grad_T, tau and ym array do not have the same size.')
        return
    #end if
    
    #--------Determine the region where high vertical resolution is needed--------#
    # The upper boundary of this region is defined by the actual temperature gradient: 
    # when grad_T above a certain limit, we use high vertical resolution.
    
    # Avoid negative values
    grad_T_posi = grad_T[grad_T>0]
    ind_gradTmax = np.argmax(grad_T_posi)
    
    # The grad_T limit, above which we apply high vertical resolution.
    grad_T_limit = np.min(grad_T_posi[ind_gradTmax:])

    # The upper boundary of high resolution region.
    index_ub = np.max( np.argwhere(grad_T_posi[:ind_gradTmax]<grad_T_limit) )
    ym_ub = ym[index_ub]
    
    if save_plot: figs = PdfPages('fig_' + model_name + '_new_ym.pdf')
    
    plt.plot(ym, grad_T)
    plt.axhline(grad_T_limit, color='black', linestyle='dashed')
    plt.xlabel('Geometric depth', fontsize=12)
    plt.ylabel(r'$\nabla_T$', fontsize=12)
    if save_plot: plt.savefig(figs, format='pdf', bbox_inches='tight')
    plt.show()
    plt.close()

    # Lower boundary of high resolution region is deterined based on optical depth.
    # Use higher resolution if optical depth less than tau_limit.
    index_lb = np.argmin(np.abs(tau - tau_limit))
    ym_lb = ym[index_lb]
    
    plt.plot(ym, np.log10(tau))
    plt.axvline(ym_lb, color='black', linestyle='dashed')
    plt.axvline(x=0, color='grey', linestyle='dotted', linewidth=1)
    plt.axhline(y=0, color='grey', linestyle='dotted', linewidth=1)
    plt.xlabel('Geometric depth', fontsize=12, color='black')
    plt.ylabel(r'$\log_{10}\tau_{\rm Ross}$', fontsize=12, color='black')
    plt.ylim([-2,6])
    if save_plot: plt.savefig(figs, format='pdf', bbox_inches='tight')
    plt.show()
    plt.close()
    
    #---------Vertical grid spacing in high resolution region---------#
    dym = np.gradient(ym)
    dym_s5 = smooth_boxcar_Lv0.smooth_boxcar(arr=dym, kernel_width=5)
    
    # dy in high resolution region.
    # Note that for numerical reasons, dy/dx must be greater than 0.25.
    # Here we set this limit to 0.26.
    if dym_highres is None: dym_highres = max(min(dym_s5[index_ub:index_lb]), dx*0.26)
    
    #---------Vertical grid spacing outside high resolution region---------#
    # dy below high resolution region, in stellar interior.
    if (slope_in is None) and (intercept_in is None):

        slope_in, intercept_in = linregress(x=ym[-50:-10], y=dym[-50:-10])[0:2]
        dym_guess_in = slope_in*ym[index_lb+6] + intercept_in

        # Adjust fitting result if dym get from linear fitting is too large or too small.
        if (dym_guess_in>1.2*dym_highres):
            intercept_in = 1.2*dym_highres - slope_in*ym[index_lb+6]

        elif (dym_guess_in<1.05*dym_highres):
            intercept_in = 1.05*dym_highres - slope_in*ym[index_lb+6]

        print('slope_in = ', slope_in)
        print('intercept_in = ', intercept_in)
    #end if  
        
    # dy above high resolution region, in stellar atmosphere.
    if (slope_out is None) and (intercept_out is None):
        slope_out, intercept_out = linregress(x=ym[10:30], y=dym[10:30])[0:2]
        dym_guess_out = slope_out*ym[index_ub-5] + intercept_out

        if (dym_guess_out>1.2*dym_highres):
            intercept_out = 1.2*dym_highres - slope_out*ym[index_ub-5]

        elif (dym_guess_out<1.05*dym_highres):
            intercept_out = 1.05*dym_highres - slope_out*ym[index_ub-5]

        print('slope_out = ', slope_out)
        print('intercept_out = ', intercept_out)
    #end if
        
    plt.plot(ym, np.gradient(ym), 'b^', label='old')
    plt.plot(ym[index_lb+6:], slope_in*ym[index_lb+6:] + intercept_in, 'r--')
    plt.plot(ym[:index_ub-5], slope_out*ym[:index_ub-5] + intercept_out, 'y--')
    plt.vlines([ym_lb,ym_ub], ymin=0, ymax=5)
    plt.ylim([0.9*min(np.gradient(ym)),1.1*max(np.gradient(ym))])
    plt.xlabel('Geometric depth', fontsize=12, color='black')
    plt.ylabel('Vertical mesh spacing', fontsize=12, color='black')
    plt.legend(fontsize=12)
    if save_plot: plt.savefig(figs, format='pdf', bbox_inches='tight')
    plt.show()
    plt.close()
    
    #------------------------Get the new dy curve------------------------#
    new_dym = np.zeros(dym.shape, dtype=float)
    new_dym[:index_ub-5] = slope_out*ym[:index_ub-5] + intercept_out
    new_dym[index_ub:index_lb+1] = dym_highres
    new_dym[index_lb+6:] = slope_in*ym[index_lb+6:] + intercept_in
    
    func_ym_dym = interpolate.splrep(ym[new_dym.nonzero()],     new_dym[new_dym.nonzero()], s=0)
    new_dym[index_ub-5:index_ub] = interpolate.splev(    ym[index_ub-5:index_ub], func_ym_dym)
    new_dym[index_lb+1:index_lb+6] = interpolate.splev(    ym[index_lb+1:index_lb+6], func_ym_dym)
    
    plt.plot(ym, new_dym/dx, 'k-', label='new')
    plt.axhline(0.25, color='grey', linestyle='dotted')
    plt.xlabel('Geometric depth', fontsize=12, color='black')
    plt.ylabel(r'$\Delta y / \Delta x$', fontsize=12, color='black')
    plt.legend(fontsize=12)
    if save_plot: plt.savefig(figs, format='pdf', bbox_inches='tight')
    plt.show()
    plt.close()
    
    #--------------Calculate new depth scale based on the new dy curve--------------#
    # The number vertical mesh point is defined by new_ny_nogz if set.
    if new_ny_nogz is None:
        new_ym = np.zeros(ym.shape, dtype=float)
    else:
        new_ym = np.zeros(new_ny_nogz, dtype=float)
    #end if
    # Define the geometric depth at top of the simulation domain.
    if new_ym_top is None:
        new_ym[0] = ym[0]
    else:
        new_ym[0] = new_ym_top
    #end if
    
    for ii in range(1,len(new_ym)):
        # Use boundary value when new depth scale is outside the ym-dym function.
        dy_temp = interpolate.splev(new_ym[ii-1], func_ym_dym, ext=3)
        new_ym[ii] = new_ym[ii-1] + dy_temp
     
    
    # Add ghost layers.
    new_ym_gz = append_ghost_Lv0.append_ghost(ym_nogz=new_ym)
    new_dym_gz= np.gradient(new_ym_gz)
    
    plt.plot(ym, np.gradient(ym), 'b--', label='old')
    plt.plot(new_ym_gz, new_dym_gz, 'g-', label='new')
    plt.plot(new_ym_gz[:5], new_dym_gz[:5], 'r-', label='ghost')
    plt.plot(new_ym_gz[-5:], new_dym_gz[-5:], 'r-')
    plt.xlabel('Geometric depth', fontsize=12, color='black')
    plt.ylabel('Vertical mesh spacing', fontsize=12, color='black')
    plt.legend(fontsize=12)
    if save_plot: 
        plt.savefig(figs, format='pdf', bbox_inches='tight')
        figs.close()
    #end if
    plt.show()
    plt.close()
    
    print('Vertical size without ghost layers: ', new_ym[-1] - new_ym[0])
    print('Vertical size with ghost layers: ', new_ym_gz[-1] - new_ym_gz[0])
    
    return new_ym_gz


# In[ ]:




