"""
Mean structure of the reference 3D model from its .hav files (geometric horizontal averages).
"""
import io, contextlib
import numpy as np
from scipy.integrate import cumulative_trapezoid
import read_stagger as rs
from read_hav import get_hav

NG = 5   # ghost zones at top and bottom


def load_reference(cfg):
    """
    Returns a dict with the physical layers (ghost zones removed) of the reference model:
        ym [Mm], rho [sim], ee [sim, per mass], tt [K], P [sim], alphaR [1/Mm],
        logtau (Rosseland, from <alphaR>), plus the mesh, the horizontal mesh and
        the .hav header values (teff, gy, lnrbot, eebot, lnravbot, eeavbot).
    Several .hav files (cfg.ref_snaps) are averaged.
    """
    mesh = rs.Read_mesh(cfg.ref_sim, cfg.ref_ver, path=cfg.ref_path)
    keys = ['ym', 'rho', 'ee', 'tt', 'P', 'alphaR']
    hdr_keys = ['teff', 'gy', 'lnrbot', 'eebot', 'lnravbot', 'eeavbot', 'nghost']
    acc = {k: [] for k in keys + hdr_keys}
    for n in cfg.ref_snaps:
        with contextlib.redirect_stdout(io.StringIO()):
            h = get_hav(cfg.ref_sim, cfg.ref_ver, n, path=cfg.ref_path)
        for k in keys + hdr_keys:
            acc[k].append(np.asarray(h[k], dtype=float))
    ref = {k: np.mean(acc[k], axis=0) for k in acc}
    if int(ref['nghost']) != NG:
        raise ValueError(f"expected {NG} ghost zones, .hav says {ref['nghost']}")

    # Using the mesh from the *msh file as the true mesh, they can differ up to 1e-2.
    ref['ym'] = np.asarray(mesh['ym'], dtype=float)

    phys = slice(NG, len(ref['ym']) - NG)
    for k in keys:
        ref[k] = ref[k][phys]

    # Rosseland optical depth from the mean extinction coefficient; the top value assumes an
    # exponential atmosphere above the box: tau_top = alpha_top * H_alpha
    y, a = ref['ym'], ref['alphaR']
    H = (y[1] - y[0]) / np.log(a[1] / a[0])
    tau = a[0] * H + np.concatenate([[0.0], cumulative_trapezoid(a, y)])
    ref['logtau'] = np.log10(tau)
    ref['mesh'] = mesh
    ref['sx'] = float(mesh['xm'][-1] - mesh['xm'][0] + (mesh['xm'][1] - mesh['xm'][0]))
    return ref
