#Import: internal
import numpy as np

###Functions based on Åke's routines
def aver(var,axis=None, sum=None):
    """
        Average of a 3D datacube using
        double precision
        
        Parameters:
        var: 3D datacube. For example, temperature.
        axis: number of axis/axes where the average is
        going to be performed. It can be 1 or a list of numbers.
          Axis = 0 represents the x direction.
          Axis = 1 represents the y direction.
          Axis = 2 represents the z direction.
        sum = sum values on the given axis.
    """
    sz = var.ndim
    #If the axis provided is greater than the number of
    #dimensions, then it returns a 3D data cube for
    #the available axes/directions
    if axis:
        if max(axis) > sz:
            w = np.where(axis <= sz[0])
            if len(w) > 0:
                axis = axis[w]
            else:
                return var
        
    s = var.shape
    #if no axis is provided then a normal sum or
    #average is returned
    if axis == None:
        n = len(var)
        if sum:
            av = np.sum(var,dtype = np.dtype('d'))
        else:
            av = np.sum(var,dtype = np.dtype('d'))/n
    #if only one axis is provided then a sum or average
    #is calculated over the given axis
    if axis != None and len(axis) == 1:
        if sum:
            av = np.sum(var, axis = axis[0], dtype = np.dtype('d'))
        else:
            av = np.sum(var, axis = axis[0], dtype = np.dtype('d'))/np.product(s[axis[0]])
    #if more than 2 axes are provided, an average over
    #the first axis is calculated. Then, a second average
    #is calculated over the previous result, using the second
    #axis.
    if axis != None and len(axis) > 1:
        av = np.mean(var, axis = axis[0], dtype = np.dtype('d'))
        av = np.mean(av, axis = axis[1]-1, dtype = np.dtype('d'))
        return av

    
def haver(var, x = False, y = False, z = False):
    """
        Horizontal average of a 3D datacube
        
        Parameters:
        var: 3D datacube.
        x = horizontal average over the x direction.
        y = horizontal average over the y direction.
        z = horizontal average over the z direction.
    """
    
    s = var.ndim
    if s == 2:
        h = np.sum(var,2)/s[2]
    #H. average over x: averages over y and z directions
    if x == True:
        h = aver(var, [1,2])
    #H. average over y: averages over x and z directions
    if y == True:
        h = aver(var, [0,2])
    #H. average over z: averages over x and y directions
    if z == True:
        h = aver(var, [0,1])
    return h
