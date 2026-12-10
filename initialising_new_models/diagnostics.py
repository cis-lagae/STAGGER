"""
Checks and figures for the new initial model.
"""
import os, io, contextlib
import numpy as np
from eos import UUR, UUE, UUP
from mesh import mesh_summary, NG
from config import REPO

# neighbouring grid models: (label, .hav file); only the 19-line header is read.
# Grid folder: $STAGGER_GRID if set, else ../../full_grid; the check is skipped if the files are missing.
GRID = os.environ.get('STAGGER_GRID', os.path.normpath(os.path.join(REPO, '..', 'full_grid')))
NEIGHBOURS = {'t45g50m00': f'{GRID}/t45g50m00_new/t45g50m0005_00473.hav',
              't45g45m00': f'{GRID}/t45g45m00_new/t45g45m0005_00324.hav',
              't40g45m00': f'{GRID}/t40g45m00/t40g45m0005_00574.hav'}


def hav_header(path):
    out = {}
    with open(path) as f:
        for line in list(f)[1:18]:
            k, v = line.split('=')
            out[k.strip()] = float(v.strip().rstrip(','))
    return out


def entropy(eos, rho_sim, ee_sim):
    """Specific entropy [erg/g/K] from the EOSrhoe table (arbitrary zero point)."""
    with contextlib.redirect_stdout(io.StringIO()):
        return eos.rhoe.lookup_entropy(np.log(np.atleast_1d(rho_sim) * UUR),
                                       np.log(np.atleast_1d(ee_sim) * UUE))


def checks(ref, new, mesh, cube, rbot, ebot, sbot, sx, eos, cfg, mesh_info=None):
    lines = []
    p = lines.append
    t = eos.rhoe
    lnr, lne = np.log(cube['rho'] * UUR), np.log(cube['e'] / cube['rho'] * UUE)
    p(f"EOS table range  ln rho [{t.lnrmin:.2f}, {t.lnrmax:.2f}], ln e [{t.lnemin:.2f}, {t.lnemax:.2f}]")
    p(f"cube             ln rho [{lnr.min():.2f}, {lnr.max():.2f}], ln e [{lne.min():.2f}, {lne.max():.2f}],"
      f" T [{cube['tt'].min():.0f}, {cube['tt'].max():.0f}] K")
    inside = (lnr.min() > t.lnrmin) and (lnr.max() < t.lnrmax) and (lne.min() > t.lnemin) and (lne.max() < t.lnemax)
    p(f"cube inside EOS table: {inside}")
    for lab, m in (('ref', ref), ('new', new)):
        p(f"{lab}: log tau_R [{m['logtau'][0]:.2f}, {m['logtau'][-1]:.2f}], y [{m['ym'][0]:.4f}, {m['ym'][-1]:.4f}] Mm,"
          f" ln(P_bot/P_top) = {np.log(m['P'][-1] / m['P'][0]):.2f}, T(tau=1) = {np.interp(0, m['logtau'], m['tt']):.0f} K")
    p(f"rbot = {rbot:.2f}, ebot = {ebot:.2f} (ee_bot = {ebot / rbot:.4f})  [reference: "
      f"rbot = {np.exp(ref['lnrbot']):.2f}, ebot = {np.exp(ref['lnrbot']) * ref['eebot']:.2f}]")

    # bottom entropy vs an estimate from neighbouring grid models
    try:
        s = {k: entropy(eos, np.exp(h['lnrbot']), h['eebot'])[0]
             for k, h in ((k, hav_header(v)) for k, v in NEIGHBOURS.items())}
        s_est = s['t40g45m00'] + (s['t45g50m00'] - s['t45g45m00'])
        p(f"s_bot [1e8 erg/g/K]: new {sbot/1e8:.4f}; estimate t40g45 + (t45g50 - t45g45) = {s_est/1e8:.4f};"
          f" neighbours {', '.join(f'{k} {v/1e8:.4f}' for k, v in s.items())}")
    except (OSError, KeyError) as err:
        p(f"s_bot [1e8 erg/g/K]: new {sbot/1e8:.4f} (neighbour check skipped: {err})")

    # mesh
    for lab, ym, dx in (('ref', ref['mesh']['ym'], ref['sx'] / np.size(ref['mesh']['xm'])),
                        (f'new ({cfg.mesh_mode})', mesh['ym'], sx / cfg.nx)):
        top, bot, mn, q = mesh_summary(ym, dx)
        p(f"mesh {lab}: dy/dx top {top:.3f}, bottom {bot:.3f}, min {mn:.3f}; max dy ratio of neighbours {q:.3f}"
          f"  (dx = {dx:.5f} Mm)")
    if mesh_info and 'yn' in mesh_info:
        p(f"mesh design: mode used {mesh_info['mode_used']}, active limit {mesh_info['active']}, "
          f"a_min {float(mesh_info['a_min'])}, a_max {mesh_info['a_max'] if mesh_info['a_max'] is not None else 'none'}, "
          f"soft {float(mesh_info['soft'])} Mm")
        p(f"  nodes y [Mm]: {np.array2string(np.asarray(mesh_info['yn']), precision=4, separator=', ')}")
        p(f"  nodes f     : {np.array2string(np.asarray(mesh_info['fn']), precision=4, separator=', ')}")
    ym = np.ravel(mesh['ym'])[NG:-NG]
    p(f"new mesh y [{ym[0]:.4f}, {ym[-1]:.4f}] Mm, <log tau>(y=0) = {np.interp(0.0, new['ym'], new['logtau']):.3f}")
    return '\n'.join(lines)


def figures(ref, new, marcs, mesh, mesh_info, cube, sx, cfg, fname):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    A, B = new['A'], new['B']
    with PdfPages(fname) as pdf:
        fig, ax = plt.subplots()
        ax.plot(marcs.x, marcs.A['temperature'], 'k-', label=f'1D MARCS {cfg.ref_sim}')
        ax.plot(marcs.x, marcs.B['temperature'], 'r-', label=f'1D MARCS {cfg.new_sim}')
        ax.plot(ref['logtau'], ref['tt'], 'b-', label=f'3D {cfg.ref_sim}')
        ax.plot(new['logtau'], new['tt'], 'm--', label=f'3D {cfg.new_sim} (new)')
        ax.axvline(cfg.logtau_match, color='grey', ls=':')
        ax.set(xlabel='log Rosseland optical depth', ylabel='Temperature [K]'); ax.legend()
        pdf.savefig(fig); plt.close(fig)

        # T vs geometric depth (1D models: y = 0 at tau = 1)
        fig, ax = plt.subplots()
        for m, y, sty, lab in ((ref, ref['ym'], 'b-', f'3D {cfg.ref_sim}'),
                               (new, new['ym'], 'm--', f'3D {cfg.new_sim} (new)'),
                               (A, A['y'] / 1e8, 'k:', '1D A (EOS table)'),
                               (B, B['y'] / 1e8, 'r:', '1D B (EOS table)')):
            T = m['tt'] if 'tt' in m else np.exp(m['lnT'])
            ax.plot(y, T, sty, label=lab)
            ax.plot(np.interp(0.0, m['logtau'], y), np.interp(0.0, m['logtau'], T), sty[0] + 'o', ms=4)
            ax.axvline(np.interp(cfg.logtau_match, m['logtau'], y), color=sty[0], ls=':', lw=0.7)
        ax.set(xlabel='geometric depth y [Mm]', ylabel='Temperature [K]',
               title=rf'dots: $\tau_{{Ross}}=1$, thin lines: log $\tau$ = {cfg.logtau_match} (match)')
        ax.legend()
        pdf.savefig(fig); plt.close(fig)

        fig, axs = plt.subplots(2, 1, sharex=True, figsize=(6.4, 7))
        for ax, key, lab in ((axs[0], 'rho', r'$\rho$ [g cm$^{-3}$]'), (axs[1], 'P', r'$P$ [dyn cm$^{-2}$]')):
            u = UUR if key == 'rho' else UUP
            ax.semilogy(ref['logtau'], ref[key] * u, 'b-', label='3D ref')
            ax.semilogy(new['logtau'], new[key] * u, 'm--', label='3D new')
            k1 = 'lnr' if key == 'rho' else 'lnP'
            ax.semilogy(A['logtau'], np.exp(A[k1]), 'k:', label='1D A (EOS table)')
            ax.semilogy(B['logtau'], np.exp(B[k1]), 'r:', label='1D B (EOS table)')
            ax.axvline(cfg.logtau_match, color='grey', ls=':'); ax.set_ylabel(lab)
        axs[0].legend(); axs[1].set_xlabel('log tau_Ross')
        pdf.savefig(fig); plt.close(fig)

        fig, ax = plt.subplots()
        ax.plot(new['logtau'], new['R_rho'], label=r'$\rho$ ratio (applied)')
        ax.plot(new['logtau'], new['R_e'], label='e ratio (applied)')
        ax.plot(new['logtau'], new['R_dy'], label='dy/dlog tau ratio (applied)')
        ax.plot(marcs.x, marcs.frho, 'k:', label=r'$\rho$ ratio MARCS')
        ax.plot(marcs.x, marcs.fT(marcs.x), 'k--', label='T ratio MARCS')
        ax.axvline(cfg.logtau_match, color='grey', ls=':')
        ax.set(xlabel='log tau_Ross', ylabel='new / ref'); ax.legend()
        pdf.savefig(fig); plt.close(fig)

        fig, ax = plt.subplots()
        for m, c, lab in ((A, 'k', 'A'), (B, 'r', 'B')):
            ax.plot(m['logtau'], m['nabla'], c + '-', label=rf'$\nabla$ 1D {lab}')
            ax.plot(m['logtau'], m['nabla_ad'], c + ':', label=rf'$\nabla_{{ad}}$ 1D {lab}')
        lnP_ref = np.log(ref['P']); ax.plot(ref['logtau'], np.gradient(np.log(ref['tt']), lnP_ref), 'b-', label=r'$\nabla$ 3D ref')
        ax.axvline(cfg.logtau_match, color='grey', ls=':')
        ax.set(xlabel='log tau_Ross', ylabel=r'$\nabla = d\ln T / d\ln P$', ylim=(0, 0.8),
               title=r'temperature gradient vs adiabatic gradient ($\nabla > \nabla_{ad}$: superadiabatic)')
        ax.legend()
        pdf.savefig(fig); plt.close(fig)

        dx_ref, dx = ref['sx'] / np.size(ref['mesh']['xm']), sx / cfg.nx
        fig, ax = plt.subplots()
        ax.plot(np.ravel(ref['mesh']['ym']), np.ravel(ref['mesh']['dym']) / dx_ref, 'b.', ms=3, label=f'ref mesh {cfg.ref_sim}')
        yh = new['ym']
        ax.plot(0.5 * (yh[1:] + yh[:-1]), np.diff(yh) / dx, 'c.', ms=2, label='homologous (scaled ref mesh)')
        ax.plot(np.ravel(mesh['ym']), np.ravel(mesh['dym']) / dx, 'm.', ms=3, label=f'new mesh ({cfg.mesh_mode})')
        ax.axhline(cfg.mesh_min_aspect, color='grey', ls=':')
        ax.set(xlabel='y [Mm]', ylabel='dy / dx'); ax.legend()
        if 'f_smooth' in mesh_info:
            from mesh_design import node_curve
            ax2 = ax.twinx()
            ax2.plot(yh, mesh_info['f_smooth'], 'g-', lw=0.8)
            yy = np.linspace(yh[0], yh[-1], 400)
            ax2.plot(yy, node_curve(mesh_info['yn'], mesh_info['fn'], float(mesh_info['soft']))(yy), 'r-', lw=0.8)
            ax2.plot(mesh_info['yn'], mesh_info['fn'], 'ro', ms=4)
            ax2.set_ylabel(r'guide f = 1/$\sqrt{\max_{xz}|d\ln\alpha_{Ross}/dy|}$ (green), nodes (red)', color='g')
            ax.set_title(f"mesh mode used: {mesh_info['mode_used']}, active limit: {mesh_info['active']}")
        pdf.savefig(fig); plt.close(fig)

        j = np.argmin(np.abs(np.interp(mesh['ym'], new['ym'], new['logtau']) - cfg.noise_logtau0))
        fig, ax = plt.subplots()
        im = ax.imshow(cube['tt'][:, j, :].T, origin='lower', cmap='inferno')
        fig.colorbar(im, label='T [K]'); ax.set_title(f'T at layer {j} (log tau ~ {cfg.noise_logtau0}), mode {cfg.mode}')
        pdf.savefig(fig); plt.close(fig)
    return fname
