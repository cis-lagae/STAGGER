"""
Continue a relaxing model with a new version: re-mesh it, optionally after trimming top layers.

A snapshot of version <ver> is read, (optionally) its top `ntrim` physical layers are removed,
a new vertical mesh with the same number of points is designed on the remaining layers
(mesh_tool.py / mesh_design.py), the 3D snapshot is interpolated onto it, and version ver+1 is
written: <sim><ver+1>.scr, .msh, .dx, input.txt (copy of the old one with new names and sy).

Used by remesh_model.py (ntrim = 0), trim_top.py (interactive choice of ntrim) and extend_top.py
(isothermal hydrostatic layers added on top first: extend_top / top_logtau_after_extension).
Arrays are [x, y, z]; y is vertical (positive into the star); 5 ghost zones top and bottom.
"""
import os, io, contextlib, datetime
import numpy as np
from scipy.integrate import cumulative_trapezoid, trapezoid
from scipy.interpolate import PchipInterpolator
import read_stagger as rs
import write_stagger as ws

from config import Config, RUNS
from eos import EOS, UUR, UUE, UUP, UUL
import mesh_design as md
import namelist

NG = 5
VARS = ('rho', 'px', 'py', 'pz', 'e', 'tt')


# ------------------------------------------------------------------------------------------
# names and folders
# ------------------------------------------------------------------------------------------
def run_dir(sim, ver):
    """Default run folder: $STAGGER_RUNS/<sim>/V<int(ver)> (e.g. ver '00' -> V0)."""
    return os.path.join(RUNS, sim, f'V{int(ver)}')


def next_ver(ver):
    """'00' -> '01', '09' -> '10' (same width)."""
    return f'{int(ver) + 1:0{len(ver)}d}'


def default_eos():
    c = Config()
    return EOS(c.eos_rhoe, c.eos_rhot)


# ------------------------------------------------------------------------------------------
# read
# ------------------------------------------------------------------------------------------
def snapshot_file(sim, ver, snap, path):
    """snap: snapshot number -> <sim><ver>_<NNNNN>.dat; 'scr' -> <sim><ver>.scr."""
    if str(snap).lower() == 'scr':
        return os.path.join(path, f'{sim}{ver}.scr')
    return os.path.join(path, f'{sim}{ver}_{int(snap):05d}.dat')


def read_cube(fname, mesh):
    """HD snapshot (rho, px, py, pz, e, tt; big-endian float32) as a dict of [x, y, z] arrays."""
    nx, ny, nz = (int(np.squeeze(mesh[k])) for k in ('nxm', 'nym', 'nzm'))
    n = nx * ny * nz
    size = os.path.getsize(fname)
    if size != len(VARS) * 4 * n:
        raise ValueError(f'{fname}: {size} bytes, expected {len(VARS) * 4 * n} for one HD snapshot '
                         f'of {nx}x{ny}x{nz} (MHD snapshots and multi-snapshot files are not supported)')
    with open(fname, 'rb') as f:
        return {v: np.fromfile(f, dtype='>f4', count=n).reshape(nx, ny, nz).astype(np.float32) for v in VARS}


def load_run(sim, ver, snap=None, path=None, fname=None):
    """Mesh and snapshot of version `ver` (fname overrides snap)."""
    path = path or run_dir(sim, ver)
    mesh = rs.Read_mesh(sim, ver, path=path)
    fname = fname or snapshot_file(sim, ver, snap, path)
    return mesh, read_cube(fname, mesh), fname


# ------------------------------------------------------------------------------------------
# mean structure and guide function
# ------------------------------------------------------------------------------------------
def mean_structure(mesh, data, eos):
    """
    Horizontal means on the physical layers: y [Mm], T [K], ee, rho, e, P [sim units],
    alpha_Ross [1/Mm], logtau (Rosseland, from <alpha>, as reference.py / the .hav files),
    nabla = dlnT/dlnP, and the mesh guide w = max_xz |d ln alpha_Ross / dy| [1/Mm].
    """
    ny = data['rho'].shape[1]
    ph = slice(NG, ny - NG)
    y = np.ravel(mesh['ym'])[ph].astype(float)
    nx, nz = data['rho'].shape[0], data['rho'].shape[2]
    lna = np.empty((nx, len(y), nz))
    P = np.empty(len(y))
    for j in range(len(y)):
        r = data['rho'][:, NG + j, :].astype(float)
        lnr = np.log(r).ravel() + np.log(UUR)
        lne = np.log(data['e'][:, NG + j, :] / r).ravel() + np.log(UUE)
        lna[:, j, :] = eos.lnalpha(lnr, lne).reshape(nx, nz)
        P[j] = np.exp(eos.lnP(lnr, lne)).mean() / UUP
    w = np.abs(np.gradient(lna, y, axis=1)).max(axis=(0, 2))
    a3 = np.exp(lna) * UUL                                   # alpha_Ross [1/Mm] per cell
    del lna
    alpha = a3.mean(axis=(0, 2))
    # tau_Ross per column (same top term as for the mean), its maximum over x, z in every layer
    dy0 = y[1] - y[0]
    r = a3[:, 1, :] / a3[:, 0, :]
    H = np.where(r > 1, dy0 / np.log(np.where(r > 1, r, 2.0)), dy0)
    tau3 = cumulative_trapezoid(a3, y, axis=1, initial=0.0) + (a3[:, 0, :] * H)[:, None, :]
    logtau_max = np.log10(tau3.max(axis=(0, 2)))
    del a3, tau3
    H = (y[1] - y[0]) / np.log(alpha[1] / alpha[0]) if alpha[1] > alpha[0] else y[1] - y[0]
    tau = alpha[0] * H + np.concatenate([[0.0], cumulative_trapezoid(alpha, y)])
    m = lambda a: a[:, ph, :].astype(float).mean(axis=(0, 2))
    T = m(data['tt'])
    out = {'y': y, 'T': T, 'ee': (data['e'][:, ph, :] / data['rho'][:, ph, :]).astype(float).mean(axis=(0, 2)),
           'rho': m(data['rho']), 'e': m(data['e']), 'P': P, 'alpha': alpha, 'logtau': np.log10(tau),
           'logtau_max': logtau_max,
           'w': w, 'nabla': np.gradient(np.log(T), np.log(P))}
    return out


def inputs_from_snapshot(st, mesh, sim, ver, ntrim=0):
    """mesh_design inputs (same keys as mesh_design._common) on the layers below the top ntrim."""
    sl = slice(ntrim, None)
    xm = np.ravel(mesh['xm'])
    dx = float(xm[1] - xm[0])
    return {'sim': f'{sim}{next_ver(ver)}', 'y': st['y'][sl], 'logtau': st['logtau'][sl], 'w': st['w'][sl],
            'nabla': st['nabla'][sl], 'dx': dx, 'n': int(len(st['y'])), 'logtau_match': float('nan'),
            'ref_ym': np.ravel(mesh['ym']).astype(float), 'ref_dx': dx, 'ref_sim': f'{sim}{ver} (old mesh)'}


# ------------------------------------------------------------------------------------------
# extend the top
# ------------------------------------------------------------------------------------------
def gravity(input_file):
    """gy [sim units] from a Stagger namelist."""
    with open(input_file) as f:
        v = namelist._get(f.read(), 'gy')
    if v is None:
        raise ValueError(f'{input_file}: no gy')
    return float(v.replace('d', 'e').replace('D', 'e'))


def _top_layer(data):
    """Top physical layer (all variables, float64)."""
    return {k: data[k][:, NG, :].astype(float) for k in VARS}


def top_scale_height(data, eos, gy):
    """Isothermal pressure scale height H = <P>/(<rho> g) of the top physical layer [Mm]."""
    t = _top_layer(data)
    lnr = np.log(t['rho']).ravel() + np.log(UUR)
    lne = np.log(t['e'] / t['rho']).ravel() + np.log(UUE)
    P = np.exp(eos.lnP(lnr, lne)).mean() / UUP
    return P / (t['rho'].mean() * gy)


def _extension_layers(data, dist, H, eos):
    """
    Layers at heights dist [Mm] (> 0) above the top physical layer: in every column the T and the
    velocities of the top layer, density falling as exp(-dist/H), e from the EOS (rho, T) table.
    Returns rho, e, tt, px, py, pz [x, k, z].
    """
    t = _top_layer(data)
    f = np.exp(-np.asarray(dist, float) / H)[None, :, None]
    out = {'rho': t['rho'][:, None, :] * f}
    T = np.broadcast_to(t['tt'][:, None, :], out['rho'].shape)
    lne = eos.lne_rT((np.log(out['rho']) + np.log(UUR)).ravel(), np.log(T).ravel()).reshape(T.shape)
    out['e'] = out['rho'] * np.exp(lne) / UUE
    out['tt'] = np.array(T)
    for k in ('px', 'py', 'pz'):
        out[k] = t[k][:, None, :] * f
    return out


def top_logtau_after_extension(mesh, data, eos, gy, logtau_target, kmax=400):
    """
    Smallest number k of layers (top spacing) to add so that <log tau_Ross> at the new top is at
    most logtau_target, with the same definitions as mean_structure (mean alpha per layer,
    tau_top = alpha_0 H_alpha). Returns (k or None, logtau_top for 0..k, dy_top, H).
    """
    ym = np.ravel(mesh['ym'])[NG:-NG].astype(float)
    dy = ym[1] - ym[0]
    H = top_scale_height(data, eos, gy)

    def mean_alpha(rho, e):
        lnr = np.log(rho).ravel() + np.log(UUR)
        lne = np.log(e / rho).ravel() + np.log(UUE)
        return np.exp(eos.lnalpha(lnr, lne)).mean() * UUL

    a = [mean_alpha(data['rho'][:, NG + 1, :].astype(float), data['e'][:, NG + 1, :].astype(float)),
         mean_alpha(data['rho'][:, NG, :].astype(float), data['e'][:, NG, :].astype(float))]   # bottom up
    lt = []
    for k in range(kmax + 1):
        if k:
            ext = _extension_layers(data, [k * dy], H, eos)
            a.append(mean_alpha(ext['rho'][:, 0, :], ext['e'][:, 0, :]))
        Ha = dy / np.log(a[-2] / a[-1]) if a[-2] > a[-1] else dy
        lt.append(np.log10(a[-1] * Ha))
        if lt[-1] <= logtau_target:
            return k, np.array(lt), dy, H
    return None, np.array(lt), dy, H


def extend_top(mesh, data, eos, k, gy):
    """
    Mesh and snapshot with k layers added above the top physical layer (spacing = top spacing),
    filled isothermally (T per column of the top layer) in hydrostatic equilibrium with the
    scale height of the top layer; velocities of the top layer (momenta scale with rho); e from
    the EOS (rho, T) table. Ghost zones: copies of the edge layers. Returns (mesh, data, H).
    """
    ny = data['rho'].shape[1]
    y = np.ravel(mesh['ym'])[NG:ny - NG].astype(float)
    dy = y[1] - y[0]
    H = top_scale_height(data, eos, gy)
    dist = dy * np.arange(k, 0, -1)
    y_new = np.concatenate([y[0] - dist, y])
    new_mesh = full_mesh(mesh, add_ghosts(y_new, mesh['ym']))
    ext = _extension_layers(data, dist, H, eos)
    nyn = ny + k
    out = {}
    for v in VARS:
        a = np.empty((data[v].shape[0], nyn, data[v].shape[2]), np.float32)
        a[:, NG:NG + k, :] = ext[v]
        a[:, NG + k:, :] = data[v][:, NG:, :]
        a[:, :NG, :] = a[:, NG:NG + 1, :]
        out[v] = a
    return new_mesh, out, H


# ------------------------------------------------------------------------------------------
# new mesh
# ------------------------------------------------------------------------------------------
def add_ghosts(y, old_ym):
    """Ghost points: the old ghost offsets scaled by the ratio of the new to the old edge spacing."""
    o = np.ravel(old_ym).astype(float)
    r_top = (y[1] - y[0]) / (o[NG + 1] - o[NG])
    r_bot = (y[-1] - y[-2]) / (o[-NG - 1] - o[-NG - 2])
    top = y[0] + (o[:NG] - o[NG]) * r_top
    bot = y[-1] + (o[-NG:] - o[-NG - 1]) * r_bot
    return np.concatenate([top, y, bot])


def new_vertical_mesh(inp, mode, out_dir, mesh_file=None, cfg=None):
    """
    Physical + ghost ym on the range of inp['y'] with inp['n'] physical points.
    mode: 'interactive' (Qt mesh tool; falls back to 'pot'), 'pot' (automatic), 'file' (mesh_design.npz).
    Saves mesh_inputs.npz and mesh_design.npz in out_dir.
    """
    import mesh_tool
    cfg = cfg or Config()
    kw = dict(a_min=cfg.mesh_min_aspect, a_max=cfg.mesh_max_aspect, soft=cfg.mesh_soft)
    md.save_inputs(inp, os.path.join(out_dir, 'mesh_inputs.npz'))
    y = inp['y']
    if mode == 'file':
        d = mesh_tool.load_design(mesh_file)
        ym = np.asarray(d['ym'], float)
        if len(ym) != inp['n'] or not np.allclose(ym[[0, -1]], y[[0, -1]], atol=1e-6):
            raise ValueError(f'{mesh_file}: {len(ym)} points on [{ym[0]:.5f}, {ym[-1]:.5f}] Mm; '
                             f"need {inp['n']} on [{y[0]:.5f}, {y[-1]:.5f}]")
        info = {k: d[k] for k in ('yn', 'fn', 'soft', 'a_min', 'a_max', 'active')}
    else:
        if mode == 'interactive':
            if mesh_tool.qt_available():
                ym, info = mesh_tool.run_tool(inp, out=os.path.join(out_dir, 'mesh_design.npz'), **kw)
            else:
                print("no Qt display: mesh mode 'interactive' falls back to 'pot' (automatic)")
                mode = 'pot'
        if mode == 'pot':
            ym, info = md.design(inp, top_frac=cfg.pot_top_frac, inset=cfg.pot_inset, **kw)
        elif mode != 'interactive':
            raise ValueError(f'unknown mesh mode {mode}')
        mesh_tool.save_design(os.path.join(out_dir, 'mesh_design.npz'), inp, ym, info)
    return add_ghosts(ym, inp['ref_ym']), dict(info, mode_used=mode)


def full_mesh(old_mesh, ym):
    """New mesh dict: x and z copied from the old mesh, y from make_mesh."""
    new = ws.make_mesh(np.ravel(old_mesh['xm']), ym, np.ravel(old_mesh['zm']))
    for a in 'xz':
        for k in (f'd{a}m', f'd{a}mdn', f'{a}m', f'{a}mdn', f'd{a}id{a}up', f'd{a}id{a}dn'):
            new[k] = np.ravel(old_mesh[k]).astype(float)
    return new


# ------------------------------------------------------------------------------------------
# interpolation of the snapshot
# ------------------------------------------------------------------------------------------
def _pchip(y_old, a, y_new, chunk=24):
    """PCHIP along axis 1 (shape-preserving; exact at the old nodes), in x-slabs to save memory."""
    out = np.empty((a.shape[0], len(y_new), a.shape[2]), np.float32)
    for i in range(0, a.shape[0], chunk):
        out[i:i + chunk] = PchipInterpolator(y_old, a[i:i + chunk].astype(float), axis=1,
                                             extrapolate=True)(y_new)
    return out


def interpolate_cube(old_mesh, data, new_mesh):
    """
    Snapshot on the new vertical mesh (physical layers): ln rho, ln ee, ln T, px, pz at the cell
    centres ym, py at the staggered ymdn. Source: the physical layers of the old snapshot.
    Ghost zones = copies of the edge layers (Stagger resets them).
    """
    ny = data['rho'].shape[1]
    ph = slice(NG, ny - NG)
    yo, yo_dn = np.ravel(old_mesh['ym'])[ph], np.ravel(old_mesh['ymdn'])[ph]
    nyn = len(np.ravel(new_mesh['ym']))
    phn = slice(NG, nyn - NG)
    yn, yn_dn = np.ravel(new_mesh['ym'])[phn], np.ravel(new_mesh['ymdn'])[phn]
    rho, e = data['rho'][:, ph, :], data['e'][:, ph, :]
    lnr = _pchip(yo, np.log(rho), yn)
    lnee = _pchip(yo, np.log(e / rho), yn)
    phys = {'rho': np.exp(lnr), 'e': np.exp(lnr + lnee),
            'tt': np.exp(_pchip(yo, np.log(data['tt'][:, ph, :]), yn)),
            'px': _pchip(yo, data['px'][:, ph, :], yn), 'pz': _pchip(yo, data['pz'][:, ph, :], yn),
            'py': _pchip(yo_dn, data['py'][:, ph, :], yn_dn)}
    del lnr, lnee
    out = {}
    for k in VARS:
        a = np.empty((phys[k].shape[0], nyn, phys[k].shape[2]), np.float32)
        a[:, phn, :] = phys[k]
        a[:, :NG, :] = a[:, NG:NG + 1, :]
        a[:, -NG:, :] = a[:, -NG - 1:-NG, :]
        out[k] = a
    return out


# ------------------------------------------------------------------------------------------
# write
# ------------------------------------------------------------------------------------------
def output_names(sim, ver):
    return [f'{sim}{ver}{ext}' for ext in ('.scr', '.msh', '.dx')] + ['input.txt']


def check_out_dir(out_dir, sim, new_ver):
    taken = [f for f in output_names(sim, new_ver) if os.path.exists(os.path.join(out_dir, f))]
    if taken:
        raise FileExistsError(f'{out_dir} already holds {", ".join(taken)}: remove them or use --out')


def write_version(out_dir, sim, new_ver, data, mesh, old_input, note, old_path):
    """Write <sim><new_ver>.scr/.msh/.dx and input.txt; link the EOS and opacity tables of the old run."""
    os.makedirs(out_dir, exist_ok=True)
    check_out_dir(out_dir, sim, new_ver)
    base = f'{sim}{new_ver}'
    dat = ws.writedat(data, sim, new_ver, 0, path=out_dir)
    os.replace(dat, os.path.join(out_dir, f'{base}.scr'))
    ws.writemesh(mesh, sim, new_ver, path=out_dir)
    ws.writedx(mesh, sim, new_ver, path=out_dir)
    sy = ws.mesh_size(mesh)[1]
    vals = {'from': f"'{base}.scr'", 'file': f"'{base}.dat'", 'meshfile': f"'{base}.msh'",
            'my': str(len(np.ravel(mesh['ym']))), 'sy': f'{sy:.6f}'}
    namelist.write_namelist(old_input, os.path.join(out_dir, 'input.txt'), vals, after={'meshfile': f'! {note}'})
    for name in ('EOSrhoe.tab', 'kaprhoT.tab'):
        src, dst = os.path.join(old_path, name), os.path.join(out_dir, name)
        if os.path.exists(src) and not os.path.lexists(dst):
            os.symlink(os.path.realpath(src), dst)
    return sy


# ------------------------------------------------------------------------------------------
# checks
# ------------------------------------------------------------------------------------------
def compare(st_old, st_new, old_mesh, new_mesh, ntrim):
    """Mass and energy (per unit area) over the common range, top / extent, mesh dy/dx."""
    yo = st_old['y'][ntrim:]
    M0, M1 = trapezoid(st_old['rho'][ntrim:], yo), trapezoid(st_new['rho'], st_new['y'])
    E0, E1 = trapezoid(st_old['e'][ntrim:], yo), trapezoid(st_new['e'], st_new['y'])
    dx = float(np.ravel(old_mesh['xm'])[1] - np.ravel(old_mesh['xm'])[0])
    c = md.mesh_checks(st_new['y'], dx, {'y': st_new['y'], 'logtau': st_new['logtau']})
    c0 = md.mesh_checks(st_old['y'], dx, {'y': st_old['y'], 'logtau': st_old['logtau']})
    return {'dM': M1 / M0 - 1, 'dE': E1 / E0 - 1, 'new': c, 'old': c0,
            'sy_old': ws.mesh_size(old_mesh)[1], 'sy_new': ws.mesh_size(new_mesh)[1],
            'logtau_top_old': st_old['logtau'][0], 'logtau_top_new': st_new['logtau'][0],
            'logtau_y0_old': np.interp(0.0, st_old['y'], st_old['logtau']),
            'logtau_y0_new': np.interp(0.0, st_new['y'], st_new['logtau']),
            'T_dev': np.max(np.abs(np.interp(st_new['y'], yo, st_old['T'][ntrim:]) / st_new['T'] - 1))}


def report_text(src, out_dir, sim, ver, new_ver, change, mesh_info, cmp):
    c, c0 = cmp['new'], cmp['old']
    lines = [
        f'{datetime.datetime.now():%Y-%m-%d %H:%M}  {sim}{ver} -> {sim}{new_ver}',
        f'source snapshot : {src}',
        f'written to      : {out_dir}',
        f'change           : {change}',
        f"mesh mode        : {mesh_info['mode_used']}, active limit {mesh_info['active']}",
        f'sy [Mm]          : old {cmp["sy_old"]:.6f}, new {cmp["sy_new"]:.6f}',
        f'top <log tau>    : old {cmp["logtau_top_old"]:.3f}, new {cmp["logtau_top_new"]:.3f}',
        f'<log tau>(y=0)   : old {cmp["logtau_y0_old"]:.3f}, new {cmp["logtau_y0_new"]:.3f}',
        f'old mesh: {md.fmt_checks(c0)}',
        f'new mesh: {md.fmt_checks(c)}',
        f"nodes y [Mm]: {np.array2string(np.asarray(mesh_info['yn'], float), precision=4, separator=', ')}",
        f'mass, energy over the kept range: relative change {cmp["dM"]:+.2e}, {cmp["dE"]:+.2e}',
        f'max |<T>_old/<T>_new - 1| on the new mesh: {cmp["T_dev"]:.2e}',
    ]
    return '\n'.join(lines)


def check_figure(st_old, st_new, old_mesh, new_mesh, ntrim, title, fname):
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(2, 3, figsize=(15, 8.5))
    yo, yn = st_old['y'], st_new['y']
    for col, (key, lab) in enumerate((('T', r'$\langle T\rangle$ [K]'), ('ee', r'$\langle e\rangle$ per mass [sim]'))):
        for row, (xo, xn, xl) in enumerate(((yo, yn, 'y [Mm]'),
                                            (st_old['logtau'], st_new['logtau'], r'$\langle\log\tau_{Ross}\rangle$'))):
            a = ax[row, col]
            a.plot(xo, st_old[key], '-', color='0.6', lw=3, label='old')
            if ntrim:
                a.plot(xo[:ntrim], st_old[key][:ntrim], 'rx', ms=4, label=f'trimmed ({ntrim})')
            a.plot(xn, st_new[key], 'b.', ms=3, label='new')
            a.set(xlabel=xl, ylabel=lab)
            a.axvline(0.0 if row else np.interp(0.0, st_new['logtau'], yn), color='k', ls=':', lw=0.8)
            a.legend(fontsize=8)
    dx = float(np.ravel(old_mesh['xm'])[1] - np.ravel(old_mesh['xm'])[0])
    a = ax[0, 2]
    a.plot(0.5 * (yo[1:] + yo[:-1]), np.diff(yo) / dx, '.', color='0.5', ms=3, label='old mesh')
    a.plot(0.5 * (yn[1:] + yn[:-1]), np.diff(yn) / dx, 'b.', ms=3, label='new mesh')
    a.axhline(0.25, color='grey', ls=':')
    a.set(xlabel='y [Mm]', ylabel='dy / dx')
    a.legend(fontsize=8)
    a = ax[1, 2]
    a.plot(yn, np.interp(yn, yo, st_old['T']) / st_new['T'] - 1, 'b-', label=r'$\langle T\rangle$')
    a.plot(yn, np.interp(yn, yo, st_old['ee']) / st_new['ee'] - 1, 'r-', label=r'$\langle e\rangle$')
    a.set(xlabel='y [Mm]', ylabel='old (interpolated) / new - 1')
    a.legend(fontsize=8)
    fig.suptitle(title)
    fig.tight_layout()
    fig.savefig(fname, dpi=110)
    plt.close(fig)
    return fname


# ------------------------------------------------------------------------------------------
# driver
# ------------------------------------------------------------------------------------------
def make_new_version(sim, ver, mesh, data, src, path, out_dir, ntrim=0, mesh_mode='interactive',
                     mesh_file=None, eos=None, st=None, change=None, n_phys=None):
    """
    Trim ntrim top layers (0 = none), new mesh, interpolate, write version ver+1 with checks.
    change: text for the namelist comment, report and figure title (default: 'N top layers trimmed').
    n_phys: number of physical layers of the new mesh (default: as `mesh`; extend_top.py passes the
    count of the run before the extension).
    """
    eos = eos or default_eos()
    new_ver = next_ver(ver)
    check_out_dir(out_dir, sim, new_ver)
    os.makedirs(out_dir, exist_ok=True)
    st = st or mean_structure(mesh, data, eos)
    inp = inputs_from_snapshot(st, mesh, sim, ver, ntrim)
    if n_phys is not None:
        inp['n'] = int(n_phys)
    change = change or f'{ntrim} top layers trimmed'
    ym, info = new_vertical_mesh(inp, mesh_mode, out_dir, mesh_file)
    new_mesh = full_mesh(mesh, ym)
    print('interpolating the snapshot onto the new mesh ...', flush=True)
    new_data = interpolate_cube(mesh, data, new_mesh)
    note = (f'{sim}{new_ver}: from {os.path.basename(src)} of {sim}{ver}; '
            f'{change}; re-meshed ({info["mode_used"]})')
    write_version(out_dir, sim, new_ver, new_data, new_mesh, os.path.join(path, 'input.txt'), note, path)
    st_new = mean_structure(new_mesh, new_data, eos)
    cmp = compare(st, st_new, mesh, new_mesh, ntrim)
    rep = report_text(src, out_dir, sim, ver, new_ver, change, info, cmp)
    with open(os.path.join(out_dir, 'remesh_report.txt'), 'w') as f:
        f.write(rep + '\n')
    check_figure(st, st_new, mesh, new_mesh, ntrim, f'{sim}{ver} -> {sim}{new_ver} ({change})',
                 os.path.join(out_dir, 'remesh_check.png'))
    print(rep)
    return new_mesh, new_data, cmp
