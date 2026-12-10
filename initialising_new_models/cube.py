"""
3D initial cube of the new model (simulation units, arrays [x, y, z]).

mode 'uniform' : horizontally uniform mean + spatially correlated T perturbation, momenta = 0
mode 'scaled3D': relative fluctuations and velocities of a reference snapshot on the new mean
"""
import numpy as np
from scipy.ndimage import gaussian_filter
from scipy.interpolate import interp1d
import read_stagger as rs
from eos import UUR, UUE
from mesh import NG


def _ghosts(a):
    a[:, :NG, :] = a[:, NG:NG + 1, :]
    a[:, -NG:, :] = a[:, -NG - 1:-NG, :]
    return a


def correlated_noise(shape, sigma, seed):
    """Gaussian noise smoothed over `sigma` cells (periodic in x, z), unit rms in every layer."""
    rng = np.random.default_rng(seed)
    n = gaussian_filter(rng.standard_normal(shape).astype(np.float32), sigma,
                        mode=['wrap', 'nearest', 'wrap'])
    return n / n.std(axis=(0, 2), keepdims=True)


def cube_uniform(mean, eos, cfg):
    nx, ny = cfg.nx, len(mean['lnr'])
    shape = (nx, ny, nx)
    lnr = mean['lnr'][None, :, None] + np.log(UUR)
    lne = mean['lnee'][None, :, None] + np.log(UUE)
    lnT = eos.lnT(mean['lnr'] + np.log(UUR), mean['lnee'] + np.log(UUE))
    env = cfg.noise_amp * np.exp(-0.5 * ((mean['logtau'] - cfg.noise_logtau0) / cfg.noise_width)**2)
    dT = correlated_noise(shape, cfg.noise_sigma_cells, cfg.noise_seed) * env[None, :, None]

    rho = np.broadcast_to(np.exp(mean['lnr'])[None, :, None], shape).astype(np.float32)
    ee = np.empty(shape, np.float32)
    tt = np.empty(shape, np.float32)
    for j in range(ny):
        T = np.exp(lnT[j]) + dT[:, j, :]
        # e at the perturbed T relative to e at the mean T (removes rhoe/rhot table offsets)
        lr = np.full(T.size, lnr[0, j, 0])
        d_lne = eos.lne_rT(lr, np.log(T.ravel())) - eos.lne_rT(lr[:1], lnT[j:j + 1])
        ee[:, j, :] = np.exp(mean['lnee'][j] + d_lne).reshape(T.shape)
        tt[:, j, :] = T
    zero = np.zeros(shape, np.float32)
    out = {'rho': rho, 'px': zero, 'py': zero, 'pz': zero, 'e': rho * ee, 'tt': _ghosts(tt)}
    _ghosts(out['e'])
    return out


def scaled_layers(new, ref, cfg):
    """
    Reference snapshot rescaled layer by layer (reference layer j -> new layer j, same
    log tau): ln rho + ln R_rho, ln ee + ln R_e, momenta scaled by R_rho times the
    sound-speed ratio sqrt((P/rho)_new / (P/rho)_ref). Physical layers only, at new['ym'].
    """
    m = rs.Read_mesh(cfg.ref_sim, cfg.ref_ver, path=cfg.ref_path)
    d = rs.Read_snapshot(cfg.ref_sim, cfg.ref_ver, cfg.ref_snap_cube, mesh=m, path=cfg.ref_path)
    phys = slice(NG, d['rho'].shape[1] - NG)
    R_r = new['R_rho'][None, :, None]
    R_v = np.sqrt((new['P'] / new['rho']) / (new['P_ref'] / ref['rho']))[None, :, None]
    out = {'lnr': np.log(d['rho'][:, phys, :]) + np.log(R_r),
           'lnee': np.log(d['e'][:, phys, :] / d['rho'][:, phys, :]) + np.log(new['R_e'][None, :, None])}
    out.update({k: d[k][:, phys, :] * R_r * R_v for k in ('px', 'py', 'pz')})
    return out


def cube_scaled3D(layers, new, mesh_y, eos, cfg):
    """
    3D cube from scaled_layers(); T from the EOS. The scaled layers sit at new['ym']; other
    meshes are interpolated linearly in y (ln rho, ln ee, momenta).
    """
    lnr, lnee = layers['lnr'], layers['lnee']
    p = {k: layers[k] for k in ('px', 'py', 'pz')}
    ny = len(mesh_y)
    yp = mesh_y[NG:ny - NG]
    if not (len(yp) == len(new['ym']) and np.allclose(yp, new['ym'])):
        f = lambda a: interp1d(new['ym'], a, axis=1, fill_value='extrapolate')(yp)
        lnr, lnee = f(lnr), f(lnee)
        p = {k: f(v) for k, v in p.items()}

    shape = (cfg.nx, ny, cfg.nx)
    out = {k: np.empty(shape, np.float32) for k in ('rho', 'px', 'py', 'pz', 'e', 'tt')}
    for j in range(ny - 2 * NG):
        J = j + NG
        out['rho'][:, J, :] = np.exp(lnr[:, j, :])
        out['e'][:, J, :] = np.exp(lnr[:, j, :] + lnee[:, j, :])
        out['tt'][:, J, :] = np.exp(eos.lnT((lnr[:, j, :] + np.log(UUR)).ravel(),
                                            (lnee[:, j, :] + np.log(UUE)).ravel())).reshape(shape[0], shape[2])
        for k in ('px', 'py', 'pz'):
            out[k][:, J, :] = p[k][:, j, :]
    for a in out.values():
        _ghosts(a)
    return out
