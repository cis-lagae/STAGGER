"""
Design of the vertical mesh as in the Stagger-grid meshes (Magic et al. 2013, Fig. 2; IDL
make_ym.pro by Z. Magic, make_ym_manual.pro / optim_depth_manual.pro by R. Collet):

  1. guide function f = 1 / sqrt( max_xz |d ln alpha_Ross / dy| ) of the 3D model;
  2. a smooth curve through a few nodes placed on f (auto_nodes, or by hand in mesh_tool.py):
     linear top segment, a "pot" of small spacing at the steep surface gradients, linear
     bottom segment;
  3. dy = a + b * curve, with n points spanning the model exactly and min dy = a_min dx
     (optionally capped: max dy = a_max dx; default unbounded) (stretch_to_fit).

y is the vertical coordinate (positive into the star).
"""
import numpy as np
from scipy.ndimage import median_filter, uniform_filter1d
from scipy.optimize import brentq

NG = 5


# ------------------------------------------------------------------------------------------
# inputs: guide function of a model, cached in an npz file
# ------------------------------------------------------------------------------------------
def _common(cfg, y, logtau, w, nabla, dx, ref):
    return {'sim': cfg.new_sim, 'y': np.asarray(y, float), 'logtau': np.asarray(logtau, float),
            'w': np.asarray(w, float), 'nabla': np.asarray(nabla, float), 'dx': float(dx),
            'n': int(len(y)), 'logtau_match': float(cfg.logtau_match),
            'ref_ym': np.ravel(ref['mesh']['ym']).astype(float),
            'ref_dx': float(ref['sx'] / np.size(ref['mesh']['xm'])), 'ref_sim': cfg.ref_sim}


def inputs_from_scaled(cfg, new=None, ref=None, layers=None, eos=None):
    """Guide function of the scaled model (pipeline objects are built if not given)."""
    from eos import EOS
    from reference import load_reference
    from marcs import MarcsRatio
    import mean_model, cube, mesh
    eos = eos or EOS(cfg.eos_rhoe, cfg.eos_rhot)
    ref = ref or load_reference(cfg)
    if new is None:
        new = mean_model.scale_reference(ref, MarcsRatio(cfg.marcs_A, cfg.marcs_B, cfg.ratio_smooth), eos, cfg)
        if cfg.mesh_zero_tau1:
            new['ym'] = new['ym'] - np.interp(0.0, new['logtau'], new['ym'])
    layers = layers if layers is not None else cube.scaled_layers(new, ref, cfg)
    w = mesh.alpha_gradient(layers, new['ym'], eos)
    dx = mesh.horizontal_size(ref, cfg) / cfg.nx
    nabla = np.gradient(np.log(new['tt']), np.log(new['P']))
    return _common(cfg, new['ym'], new['logtau'], w, nabla, dx, ref)


def inputs_from_reference(cfg):
    """Guide function of the reference model itself (snapshot cfg.ref_snap_cube)."""
    import read_stagger as rs
    from eos import EOS
    from reference import load_reference
    import mesh
    eos = EOS(cfg.eos_rhoe, cfg.eos_rhot)
    ref = load_reference(cfg)
    m = rs.Read_mesh(cfg.ref_sim, cfg.ref_ver, path=cfg.ref_path)
    d = rs.Read_snapshot(cfg.ref_sim, cfg.ref_ver, cfg.ref_snap_cube, mesh=m, path=cfg.ref_path)
    ph = slice(NG, d['rho'].shape[1] - NG)
    layers = {'lnr': np.log(d['rho'][:, ph, :]), 'lnee': np.log(d['e'][:, ph, :] / d['rho'][:, ph, :])}
    del d
    w = mesh.alpha_gradient(layers, ref['ym'], eos)
    nabla = np.gradient(np.log(ref['tt']), np.log(ref['P']))
    out = _common(cfg, ref['ym'], ref['logtau'], w, nabla, ref['sx'] / np.size(ref['mesh']['xm']), ref)
    out['sim'] = cfg.ref_sim
    return out


def save_inputs(inp, fname):
    np.savez(fname, **inp)
    return fname


def load_inputs(fname):
    d = np.load(fname, allow_pickle=False)
    out = {k: d[k] for k in d.files}
    for k in ('dx', 'ref_dx', 'logtau_match'):
        out[k] = float(out[k])
    out['n'] = int(out['n'])
    out['sim'], out['ref_sim'] = str(out['sim']), str(out['ref_sim'])
    return out


def guide(inp, median=9, boxcar=15):
    """f = 1/sqrt(w) and its smoothed version (median filter, then boxcar), as in the IDL."""
    f = 1.0 / np.sqrt(inp['w'])
    fs = uniform_filter1d(median_filter(f, median, mode='nearest'), boxcar, mode='nearest')
    return f, fs


# ------------------------------------------------------------------------------------------
# node curve in guide-function units, and the stretch to dy (optim_depth_manual.pro)
# ------------------------------------------------------------------------------------------
def node_curve(yn, fn, soft=0.01):
    """
    Piecewise-linear curve through the nodes (yn, fn), corners rounded by a Gaussian of
    width `soft` [Mm]; the end segments are extended linearly (no bending at the boundaries).
    """
    o = np.argsort(yn)
    yn, fn = np.asarray(yn, float)[o], np.asarray(fn, float)[o]
    pad = 5 * soft
    yy = np.linspace(yn[0] - pad, yn[-1] + pad, 4001)
    ff = np.interp(yy, yn, fn)
    slope = lambda a, b: (fn[b] - fn[a]) / (yn[b] - yn[a]) if yn[b] > yn[a] else 0.0   # 0: nodes stacked on an end
    s0, s1 = slope(0, 1), slope(-2, -1)
    ff = np.where(yy < yn[0], fn[0] + s0 * (yy - yn[0]), ff)
    ff = np.where(yy > yn[-1], fn[-1] + s1 * (yy - yn[-1]), ff)
    if soft > 0:
        from scipy.ndimage import gaussian_filter1d
        ff = gaussian_filter1d(ff, soft / (yy[1] - yy[0]), mode='nearest')
    return lambda y: np.interp(y, yy, ff)


def march(y_top, n, dy_of_y):
    """n points from y_top, y[i+1] = y[i] + dy(y[i] + dy/2) (midpoint rule)."""
    y = np.empty(n)
    y[0] = y_top
    for i in range(1, n):
        d = dy_of_y(y[i - 1])
        y[i] = y[i - 1] + dy_of_y(y[i - 1] + 0.5 * d)
    return y


def stretch_to_fit(y_top, y_bot, n, shape, dx, a_min=0.25, a_max=None):
    """
    dy(y) = a + b shape(y) (as optim_depth_manual.pro): n points span [y_top, y_bot] exactly,
      1) with min dy = a_min dx (the pot at the aspect limit);
      2) only if a_max is set and max dy > a_max dx: max dy = a_max dx instead (the pot gets coarser).
    a_max None / nan = no upper limit (giants reach dy/dx ~ 3 at the bottom).
    Returns ym [n] and info (a, b, active constraint 'min' | 'max').
    """
    s = shape(np.linspace(y_top, y_bot, 2001))
    s_min, s_max = s.min(), s.max()
    ds = s_max - s_min
    if ds < 1e-12 * max(abs(s_max), 1.0):
        raise ValueError('flat node curve: nothing to stretch')
    span = y_bot - y_top
    if (n - 1) * a_min * dx > span:
        raise ValueError(f'{n} points at dy/dx >= {a_min} do not fit in {span:.4f} Mm')
    capped = a_max is not None and np.isfinite(a_max)
    if capped and (n - 1) * a_max * dx < span:
        raise ValueError(f'{n} points at dy/dx <= {a_max} do not reach {span:.4f} Mm: raise a_max')

    def mesh(a, b):
        return march(y_top, n, lambda yv: a + b * shape(yv))

    # 1) min dy = a_min dx: dy = a_min dx + b (shape - s_min), b > 0 from the extent
    lo = a_min * dx
    miss = lambda b: mesh(lo - b * s_min, b)[-1] - y_bot
    hi = dx / ds
    while miss(hi) < 0:
        hi *= 2
    b = brentq(miss, 0.0, hi, xtol=1e-15)
    a, active = lo - b * s_min, 'min'
    # 2) max dy = a_max dx: dy = a_max dx - b (s_max - shape), b from the extent
    if capped and a + b * s_max > a_max * dx * (1 + 1e-9):
        up = a_max * dx
        miss = lambda b: mesh(up - b * s_max, b)[-1] - y_bot
        b = brentq(miss, 0.0, (up - lo) / ds, xtol=1e-15)
        a, active = up - b * s_max, 'max'
    ym = mesh(a, b)
    ym = y_top + (ym - y_top) * span / (ym[-1] - y_top)       # remove the bisection residual
    return ym, dict(a=a, b=b, active=active, a_min=a_min, a_max=a_max if capped else None, dx=dx)


# ------------------------------------------------------------------------------------------
# automatic nodes from the guide function (Magic's make_ym.pro anchors)
# ------------------------------------------------------------------------------------------
def auto_nodes(inp, top_frac=0.4, inset=0.1, median=9, boxcar=15):
    """
    Six nodes in guide units, following make_ym.pro:
      top      (y_top, top_frac * f(y_bot))        -> linear top segment (make_ym: frac_yn0 = 0.4)
      y_a      local maximum of f_s just above the pot (the atmospheric hump), value f_a
      y1, y2   pot corners, inset * (y_b - y_a) inside [y_a, y_b], value f_min
      y_b      first y below the pot where f_s >= f_a, value f_a
      bottom   (y_bot, f_s(y_bot))                 -> linear bottom segment
    """
    y = inp['y']
    _, fs = guide(inp, median, boxcar)
    lo = max(int(0.1 * len(y)), 1)
    jmin = lo + int(np.argmin(fs[lo:]))
    ja = jmin                                   # climb the hump above the minimum
    while ja > 0 and fs[ja - 1] >= fs[ja]:
        ja -= 1
    f_a, f_min = fs[ja], fs[jmin]
    jb = jmin
    while jb < len(y) - 1 and fs[jb] < f_a:
        jb += 1
    d = inset * (y[jb] - y[ja])
    yn = [y[0], y[ja], y[ja] + d, y[jb] - d, y[jb], y[-1]]
    fn = [max(top_frac * fs[-1], f_a), f_a, f_min, f_min, f_a, fs[-1]]
    return merge_edge_nodes(np.array(yn), np.array(fn), 2 * (y[-1] - y[0]) / (len(y) - 1))


def merge_edge_nodes(yn, fn, min_dy):
    """
    Merge interior nodes closer than min_dy to the top or bottom node into that end node, which
    keeps its y and takes the f of the innermost merged node (so the curve inside is kept; this
    also covers 'no hump': the top node is replaced by y_a). Coincident interior nodes (vertical
    pot walls at inset 0) are left alone.
    """
    yn, fn = np.array(yn, float), np.array(fn, float)
    top = [i for i in range(1, len(yn) - 1) if yn[i] - yn[0] < min_dy]
    bot = [i for i in range(1, len(yn) - 1) if yn[-1] - yn[i] < min_dy and i not in top]
    if top:
        fn[0] = fn[top[-1]]
    if bot:
        fn[-1] = fn[bot[0]]
    keep = [i for i in range(len(yn)) if i not in top + bot]
    return yn[keep], fn[keep]


def design(inp, yn=None, fn=None, a_min=0.25, a_max=None, soft=0.01, **auto_kw):
    """Mesh (physical points) from nodes (default: auto_nodes) and the stretch."""
    if yn is None:
        yn, fn = auto_nodes(inp, **auto_kw)
    ym, info = stretch_to_fit(inp['y'][0], inp['y'][-1], inp['n'], node_curve(yn, fn, soft),
                              inp['dx'], a_min, a_max)
    info.update(yn=np.asarray(yn), fn=np.asarray(fn), soft=soft)
    return ym, info


def mesh_checks(ym_phys, dx, inp=None):
    """dy/dx at top, bottom, min, max; largest ratio of neighbouring dy; extent; pot in log tau."""
    dy = np.diff(ym_phys)
    q = dy[1:] / dy[:-1]
    out = dict(top=dy[0] / dx, bot=dy[-1] / dx, min=dy.min() / dx, max=dy.max() / dx,
               jump=max(q.max(), 1 / q.min()), y0=ym_phys[0], y1=ym_phys[-1])
    if inp is not None:                          # log tau range where dy < min dy * 1.05
        yc = 0.5 * (ym_phys[1:] + ym_phys[:-1])[dy < 1.05 * dy.min()]
        out['logtau_y1'], out['logtau_y2'] = np.interp([yc[0], yc[-1]], inp['y'], inp['logtau'])
    return out


def fmt_checks(c):
    s = (f"dy/dx top {c['top']:.3f}, bottom {c['bot']:.3f}, min {c['min']:.3f}; "
         f"max neighbour ratio {c['jump']:.3f}; y [{c['y0']:.4f}, {c['y1']:.4f}]")
    if 'logtau_y1' in c:
        s += f"; finest cells at log tau [{c['logtau_y1']:.2f}, {c['logtau_y2']:.2f}]"
    return s
