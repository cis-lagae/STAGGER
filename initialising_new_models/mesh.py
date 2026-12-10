"""
Mesh of the new model (simulation units, Mm) and evaluation of the mean model on it.

Vertical mesh modes (cfg.mesh_mode); all keep the top and bottom of the scaled model:
  interactive: mesh_tool.py (Qt window) on the guide function of the scaled model; falls back
               to 'pot' when no Qt display is available
  pot        : automatic nodes on the guide function (mesh_design.auto_nodes): linear top,
               flat pot at the surface, linear bottom (Magic et al. 2013; IDL make_ym.pro)
  file       : a mesh saved earlier by mesh_tool.py (cfg.mesh_file)
  yixiao     : Yixiao's make_new_ym applied to the scaled mesh (as in his refine_depth)
  homologous : the reference mesh mapped through the scaling (same points per log tau)
  uniform    : equidistant between the top and bottom of the scaled model
"""
import os, io, contextlib
import numpy as np
from scipy.interpolate import interp1d
import write_stagger as ws
from eos import UUR, UUE

NG = 5


def horizontal_size(ref, cfg):
    """sx_new = sx_ref (Teff_B/Teff_A)(g_A/g_B), rounded to 2 significant digits."""
    if cfg.sx_new is not None:
        return cfg.sx_new
    sx = ref['sx'] * (cfg.new_teff / cfg.ref_teff) * 10**(cfg.ref_logg - cfg.new_logg)
    return float(f'{sx:.2g}')


def add_ghosts(y, ref_ym=None, R_top=1.0, R_bot=1.0):
    """
    Extend the physical points by NG ghost points at each end. With ref_ym (reference mesh
    including ghosts) the reference ghost offsets are copied, scaled by R_top / R_bot;
    otherwise the edge spacing of y is used.
    """
    if ref_ym is None:
        top = y[0] - (y[1] - y[0]) * np.arange(NG, 0, -1)
        bot = y[-1] + (y[-1] - y[-2]) * np.arange(1, NG + 1)
    else:
        top = y[0] + (ref_ym[:NG] - ref_ym[NG]) * R_top
        bot = y[-1] + (ref_ym[-NG:] - ref_ym[-NG - 1]) * R_bot
    return np.concatenate([top, y, bot])


# ------------------------------------------------------------------------------------------
def alpha_gradient(layers, y, eos):
    """max over x, z of |d ln alpha_Ross / dy| [1/Mm] of the scaled 3D layers at y."""
    nx, ny, nz = layers['lnr'].shape
    lna = np.empty((nx, ny, nz))
    for j in range(ny):
        lna[:, j, :] = eos.lnalpha((layers['lnr'][:, j, :] + np.log(UUR)).ravel(),
                                   (layers['lnee'][:, j, :] + np.log(UUE)).ravel()).reshape(nx, nz)
    return np.abs(np.gradient(lna, y, axis=1)).max(axis=(0, 2))


def yixiao_mesh(new, cfg, dx):
    """Yixiao's make_new_ym on the scaled mesh (as refine_depth does); bottom matched if < 1 cell off."""
    import matplotlib; matplotlib.use('Agg')
    import make_new_ym_Lv1
    y = new['ym']
    with contextlib.redirect_stdout(io.StringIO()):
        ym_gz = make_new_ym_Lv1.make_new_ym(
            np.gradient(np.log(new['tt']), np.log(new['P'])), 10**new['logtau'], y, dx,
            tau_limit=cfg.yx_tau_limit,
            dym_highres=None if cfg.yx_dym_highres is None else cfg.yx_dym_highres * dx,
            slope_in=cfg.yx_slope_in, intercept_in=cfg.yx_intercept_in,
            slope_out=cfg.yx_slope_out, intercept_out=cfg.yx_intercept_out)
    ym = ym_gz[NG:-NG]
    miss = ym[-1] - y[-1]
    if abs(miss) <= ym[-1] - ym[-2]:     # less than one cell off: stretch to the model bottom
        ym = y[0] + (ym - ym[0]) * (y[-1] - y[0]) / (ym[-1] - ym[0])
    elif miss > 0:
        raise ValueError(f'make_new_ym mesh ends {miss:.4f} Mm below the scaled model: '
                         'adjust yx_slope_in / yx_intercept_in / yx_dym_highres')
    else:
        print(f'warning: make_new_ym mesh ends {-miss:.4f} Mm above the bottom of the scaled model')
    return ym


def designed_mesh(new, cfg, dx, ref, layers, eos):
    """Modes interactive / pot / file; the guide-function inputs are saved to cfg.out_dir."""
    import mesh_design as md
    inp = md.inputs_from_scaled(cfg, new=new, ref=ref, layers=layers, eos=eos)
    md.save_inputs(inp, os.path.join(cfg.out_dir, 'mesh_inputs.npz'))
    kw = dict(a_min=cfg.mesh_min_aspect, a_max=cfg.mesh_max_aspect, soft=cfg.mesh_soft)
    mode = cfg.mesh_mode
    if mode == 'file':
        import mesh_tool
        d = mesh_tool.load_design(cfg.mesh_file)
        ym = d['ym']
        if len(ym) != new['ym'].size or not np.allclose(ym[[0, -1]], new['ym'][[0, -1]], atol=1e-6):
            raise ValueError(f'{cfg.mesh_file}: mesh does not match the scaled model (size or extent)')
        info = {k: d[k] for k in ('yn', 'fn', 'soft', 'a_min', 'a_max', 'active')}
        info['a_max'] = None if not np.isfinite(info['a_max']) else float(info['a_max'])
    elif mode == 'interactive':
        import mesh_tool
        if mesh_tool.qt_available():
            ym, info = mesh_tool.run_tool(inp, out=os.path.join(cfg.out_dir, 'mesh_design.npz'),
                                          top_frac=cfg.pot_top_frac, inset=cfg.pot_inset, **kw)
        else:
            print("no Qt display: mesh mode 'interactive' falls back to 'pot' (automatic)")
            mode = 'pot'
    if mode == 'pot':
        ym, info = md.design(inp, top_frac=cfg.pot_top_frac, inset=cfg.pot_inset, **kw)
    if cfg.mesh_mode != 'file':
        import mesh_tool
        mesh_tool.save_design(os.path.join(cfg.out_dir, 'mesh_design.npz'), inp, ym, info)
    f, fs = md.guide(inp)
    info = dict(info, f=f, f_smooth=fs, mode_used=mode)
    return ym, info


def vertical_mesh(new, cfg, dx, ref=None, layers=None, eos=None):
    """Physical + ghost ym of the new model, and a dict with the guide function / nodes."""
    y = new['ym']
    info = {}
    if cfg.mesh_mode == 'homologous':
        ym = y.copy()
    elif cfg.mesh_mode == 'uniform':
        ym = np.linspace(y[0], y[-1], y.size)
    elif cfg.mesh_mode == 'yixiao':
        ym = yixiao_mesh(new, cfg, dx)
    elif cfg.mesh_mode in ('interactive', 'pot', 'file'):
        if layers is None:
            raise ValueError(f"mesh_mode '{cfg.mesh_mode}' needs the scaled 3D layers")
        ym, info = designed_mesh(new, cfg, dx, ref, layers, eos)
    else:
        raise ValueError(cfg.mesh_mode)
    if cfg.mesh_mode == 'homologous' and ref is not None:
        return add_ghosts(ym, np.ravel(ref['mesh']['ym']), new['R_dy'][0], new['R_dy'][-1]), info
    return add_ghosts(ym), info


def build_mesh(ref, new, cfg, layers=None, eos=None):
    """Full mesh dict (write_stagger.make_mesh), horizontal size sx [Mm], mesh-design info."""
    sx = horizontal_size(ref, cfg)
    dx = sx / cfg.nx
    xm = np.arange(cfg.nx) * dx
    ym, info = vertical_mesh(new, cfg, dx, ref=ref, layers=layers, eos=eos)
    return ws.make_mesh(xm, ym, xm), sx, info


def mesh_summary(ym, dx):
    """dy/dx at the top and bottom of the physical domain, minimum dy/dx, max ratio of neighbouring dy."""
    dy = np.diff(np.ravel(ym)[NG:-NG])
    q = dy[1:] / dy[:-1]
    return dy[0] / dx, dy[-1] / dx, dy.min() / dx, max(q.max(), 1 / q.min())


def mean_on_mesh(new, ym):
    """ln rho, ln ee, log tau of the mean model on the mesh points; ghost zones = edge values."""
    phys = slice(NG, len(ym) - NG)
    out = {}
    for key, f in [('lnr', np.log(new['rho'])), ('lnee', np.log(new['ee'])), ('logtau', new['logtau'])]:
        v = np.empty(len(ym))
        v[phys] = interp1d(new['ym'], f, kind='cubic', fill_value='extrapolate')(ym[phys])
        v[:NG], v[-NG:] = v[NG], v[-NG - 1]
        out[key] = v
    return out
