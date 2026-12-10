#import: General
import os
import numpy as np
from scipy.interpolate import CubicSpline

"""
    Routines to write Stagger snapshot (.dat), mesh (.msh) and header (.dx) files,
    and to build a complete Stagger mesh from cell-centre coordinates.

    Counterpart of read_stagger.py: what Read_mesh / Read_snapshot return can be
    written back with writemesh / writedat.

    Conventions (same as read_stagger.py):
    - big-endian, single precision
    - file names: <sim><ver>_<num:05d>.dat, <sim><ver>.msh, <sim><ver>.dx,
      with an optional '_<atmosid>' suffix
    - by default existing files are NOT overwritten (overwrite=True to allow)
"""

ENDIAN = '>'
DAT_VARIABLES_HD  = ['rho','px','py','pz','e','tt']
DAT_VARIABLES_MHD = ['rho','px','py','pz','e','tt','Bx','By','Bz']
MESH_VARIABLES = ['lun1','nxm','nym','nzm','lun2',
                  'lun3','dxm','dxmdn','xm','xmdn','dxidxup','dxidxdn','lun4',
                  'lun5','dym','dymdn','ym','ymdn','dyidyup','dyidydn','lun6',
                  'lun7','dzm','dzmdn','zm','zmdn','dzidzup','dzidzdn','lun8']
MESH_INTEGERS = ('lun1','nxm','nym','nzm','lun2','lun3','lun4','lun5','lun6','lun7','lun8')

#-------------------------------------------------------------------------------
def _outname(path, base, atmosid, ext):
    """Build <path>/<base>[_<atmosid>]<ext>."""
    if atmosid == '':
        return os.path.join(path, base + ext)
    return os.path.join(path, base + '_' + atmosid + ext)

def _scalar(value):
    """Return a python int from an int, a 0-d or a length-1 array (as given by Read_mesh)."""
    return int(np.squeeze(value))

#-------------------------------------------------------------------------------
def writedat(data, sim, ver, num, atmosid='', MHD=False, path=os.getcwd(), overwrite=False):
    """
        Write a snapshot to <path>/<sim><ver>_<num:05d>[_<atmosid>].dat

        data:      dictionary with 3D arrays 'rho','px','py','pz','e','tt' (+ 'Bx','By','Bz' if MHD)
        sim:       name of the simulation (e.g. t60g50m00)
        ver:       version of the simulation (e.g. 05)
        num:       snapshot number (int or str)
        atmosid:   optional suffix in the file name
        MHD:       also write the magnetic field components
        path:      directory to write to, defaults to the current working directory
        overwrite: allow overwriting an existing file (default False: raise FileExistsError)
    """
    dat_variables = DAT_VARIABLES_MHD if MHD else DAT_VARIABLES_HD
    outname = _outname(path, sim + ver + '_' + '%05d' % (int(num),), atmosid, '.dat')

    with open(outname, 'wb' if overwrite else 'xb') as dat_file:
        for var in dat_variables:
            value = np.array(data[var], dtype=ENDIAN + 'f4').flatten()
            value.tofile(dat_file)
    return outname

def writedat_MHD(data, sim, ver, num, atmosid='', path=os.getcwd(), overwrite=False):
    """
        Write an MHD snapshot (rho, px, py, pz, e, tt, Bx, By, Bz). Same as writedat(..., MHD=True).
    """
    return writedat(data, sim, ver, num, atmosid=atmosid, MHD=True, path=path, overwrite=overwrite)

#-------------------------------------------------------------------------------
def writemesh(data_mesh, sim, ver, atmosid='', path=os.getcwd(), overwrite=False, verbose=False):
    """
        Write a mesh to <path>/<sim><ver>[_<atmosid>].msh

        data_mesh: dictionary as returned by read_stagger.Read_mesh or make_mesh
                   (needs nxm, nym, nzm and the 6 arrays per direction; lun* keys are optional)
        path:      directory to write to, defaults to the current working directory
        overwrite: allow overwriting an existing file (default False: raise FileExistsError)
        verbose:   print the physical box size sx, sy, sz

        The Fortran record markers lun1...lun8 are recomputed from nxm, nym, nzm, so they are
        always consistent with the array sizes (e.g. after up-sampling or trimming a mesh).
    """
    nx, ny, nz = _scalar(data_mesh['nxm']), _scalar(data_mesh['nym']), _scalar(data_mesh['nzm'])
    counts = {'x': nx, 'y': ny, 'z': nz}
    luns = record_markers(nx, ny, nz)

    outname = _outname(path, sim + ver, atmosid, '.msh')
    with open(outname, 'wb' if overwrite else 'xb') as mesh_file:
        for var in MESH_VARIABLES:
            if var in luns:
                values = np.array([luns[var]], dtype=ENDIAN + 'u4')
            elif var in ('nxm','nym','nzm'):
                values = np.array([_scalar(data_mesh[var])], dtype=ENDIAN + 'u4')
            else:
                values = np.array(data_mesh[var], dtype=ENDIAN + 'f4').flatten()
                if values.size != counts[var.lstrip('d')[0]]:
                    raise ValueError(f"{var} has size {values.size}, expected {counts[var.lstrip('d')[0]]}")
            values.tofile(mesh_file)

    if verbose:
        sx, sy, sz = mesh_size(data_mesh)
        print('sx:   ', np.round(sx,4))
        print('sy:   ', np.round(sy,4))
        print('sz:   ', np.round(sz,4))
    return outname

#-------------------------------------------------------------------------------
def writedx(data_mesh, sim, ver, atmosid='', path=os.getcwd()):
    """
        Write the header file <path>/<sim><ver>[_<atmosid>].dx
        (dimensions, mean grid spacing, gamma, nvar).

        path: directory to write to, defaults to the current working directory
    """
    nvar  = 6
    gamma = 1.666667
    xvert = 0
    zero  = 0

    nx, ny, nz = _scalar(data_mesh['nxm']), _scalar(data_mesh['nym']), _scalar(data_mesh['nzm'])
    xm = np.ravel(data_mesh['xm']); ym = np.ravel(data_mesh['ym']); zm = np.ravel(data_mesh['zm'])
    dx = abs(float((xm[0]-xm[-1])/nx))
    dy = abs(float((ym[0]-ym[-1])/ny))
    dz = abs(float((zm[0]-zm[-1])/nz))

    lines = ["%d  %d  %d" % (nx, ny, nz),
             "%f  %f  %f" % (dx, dy, dz),
             "%f  %d" % (gamma, xvert),
             "%d" % (nvar),
             "%d" % (zero)]

    outname = _outname(path, sim + ver, atmosid, '.dx')
    with open(outname, 'w') as dx_file:
        for line in lines:
            dx_file.write(line + '\n')
    return outname

#-------------------------------------------------------------------------------
def record_markers(nx, ny, nz):
    """
        Fortran record markers (number of bytes per record) of a .msh file:
        lun1/lun2 enclose (nxm,nym,nzm), lun3/lun4, lun5/lun6, lun7/lun8 enclose the
        6 single-precision arrays of the x, y and z direction.
    """
    return {'lun1': 3*4,    'lun2': 3*4,
            'lun3': 6*4*nx, 'lun4': 6*4*nx,
            'lun5': 6*4*ny, 'lun6': 6*4*ny,
            'lun7': 6*4*nz, 'lun8': 6*4*nz}

def _axis_mesh(q):
    """
        Staggered-mesh quantities along one axis from the cell-centre coordinates q,
        following the IDL routine make_stagger_mesh (spline interpolation in index space):

        qmdn    : cell-face coordinates, q interpolated to index i-1/2
        dqmdn   : distance between cell centres, q[i] - q[i-1]   (first value copied)
        dqm     : cell size, qmdn[i+1] - qmdn[i]                  (last value copied)
        dqidqup : d(index)/dq at the cell centres
        dqidqdn : d(index)/dq at the cell faces

        For a uniform grid this reduces to qmdn = q - dq/2, dqm = dqmdn = dq, dqidq = 1/dq.
    """
    q = np.asarray(q, dtype=float).ravel()
    n = q.size
    i = np.arange(n, dtype=float)

    spline_q = CubicSpline(i, q)
    qmdn = spline_q(i - 0.5)                        # extrapolates half a cell at i = -1/2

    dqmdn = np.empty(n); dqmdn[1:] = np.diff(q);    dqmdn[0] = dqmdn[1]
    dqm   = np.empty(n); dqm[:-1]  = np.diff(qmdn); dqm[-1]  = dqm[-2]

    dqidqup = 1.0 / spline_q(i, 1)
    dqidqdn = 1.0 / CubicSpline(i, qmdn)(i, 1)
    return dqm, dqmdn, qmdn, dqidqup, dqidqdn

def make_mesh(xm, ym, zm):
    """
        Build a complete Stagger mesh dictionary (same keys as read_stagger.Read_mesh)
        from the cell-centre coordinates xm, ym, zm (in simulation units, Mm).
        The result can be written directly with writemesh / writedx.

        Example (up-sample the horizontal directions of an existing mesh):
            new_xm = np.linspace(mesh['xm'][0], mesh['xm'][-1] + dx_old - dx_new, new_nx)
            new_mesh = make_mesh(new_xm, mesh['ym'], new_xm)
    """
    mesh = {'nxm': len(np.ravel(xm)), 'nym': len(np.ravel(ym)), 'nzm': len(np.ravel(zm))}
    mesh.update(record_markers(mesh['nxm'], mesh['nym'], mesh['nzm']))
    for a, q in zip('xyz', (xm, ym, zm)):
        dqm, dqmdn, qmdn, dqidqup, dqidqdn = _axis_mesh(q)
        mesh[f'd{a}m']       = dqm
        mesh[f'd{a}mdn']     = dqmdn
        mesh[f'{a}m']        = np.asarray(q, dtype=float).ravel()
        mesh[f'{a}mdn']      = qmdn
        mesh[f'd{a}id{a}up'] = dqidqup
        mesh[f'd{a}id{a}dn'] = dqidqdn
    return mesh

def mesh_size(data_mesh):
    """Physical box size (sx, sy, sz), measured from the first to the last cell face."""
    sizes = []
    for a in 'xyz':
        q, qdn = np.ravel(data_mesh[f'{a}m']), np.ravel(data_mesh[f'{a}mdn'])
        sizes.append(float(q[-1] - q[0] + (q[0] - qdn[0]) + (q[-1] - qdn[-1])))
    return tuple(sizes)
