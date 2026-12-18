"""
Extend the top of a relaxing model whose photosphere has moved up towards the top boundary, then
re-mesh it with the same number of points (240 = 230 physical + 2 x 5 ghost zones) and write it
as version <ver>+1.

    python extend_top.py t55g25m40 00 --snap 68 --path <run>/V00 --out <run>/V01
    python extend_top.py t55g25m40 00 --snap 68 --path <run>/V00 --out /tmp/test --mesh pot

1. Layers are added above the top physical layer, with the spacing of the top cell, until the
   mean <log tau_Ross> at the new top is at most LOGTAU_TOP. They are filled isothermally (column by
   column: T of the top layer) in hydrostatic equilibrium, with the pressure scale height
   H = <P>/(<rho> g) of the top layer. The velocities are those of the top layer (momenta scale with
   rho). e comes from the EOS (rho, T) table. g is gy from the run's input.txt.
2. The old and extended mean structure are saved as extend_preview.png in the output folder (no
   confirmation: check it, and remesh_check.png, afterwards).
3. New mesh on the extended model (Qt mesh tool by default, or --mesh pot / file) with the
   physical point count of the old run. The snapshot is interpolated onto it and version ver+1 is
   written (files as for remesh_model.py).

With the mesh tool: run with `python` in the activated env, or `conda run --no-capture-output -n condaenv python ...`.
"""
import os, sys, argparse
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import snapshot_tools as stt
from remesh_model import common_args, setup

LOGTAU_TOP = -6.0        # target: mean <log tau_Ross> at the new top at most this
K_MAX = 400              # most layers to add (top spacing)


def preview(st, k, title):
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.8))
    y = st['y']
    for a, key, lab, log in ((ax[0], 'T', r'$\langle T\rangle$ [K]', False),
                             (ax[1], 'rho', r'$\langle\rho\rangle$ [sim]', True),
                             (ax[2], 'logtau', r'$\langle\log\tau_{Ross}\rangle$', False)):
        a.plot(y[k:], st[key][k:], '-', color='0.5', lw=2.5, label='old')
        a.plot(y[:k + 1], st[key][:k + 1], 'r.', ms=4, label=f'added ({k} layers)')
        a.axvline(y[k], color='r', ls='--', lw=1, label='old top')
        a.axvline(np.interp(0.0, st['logtau'], y), color='k', ls=':', lw=0.8, label=r'$\langle\tau\rangle$ = 1')
        if log:
            a.set_yscale('log')
        a.set(xlabel='y [Mm]', ylabel=lab)
        a.legend(fontsize=8)
    ax[2].axhline(LOGTAU_TOP, color='grey', ls=':')
    fig.suptitle(title)
    fig.tight_layout()
    return fig


def save_preview(fig, out_dir):
    import matplotlib.pyplot as plt
    os.makedirs(out_dir, exist_ok=True)
    fname = os.path.join(out_dir, 'extend_preview.png')
    fig.savefig(fname, dpi=100)
    plt.close(fig)
    print(f'  figure: {fname}')


if __name__ == '__main__':
    import write_stagger as ws
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    common_args(ap)
    a = ap.parse_args()
    path, out, _ = setup(a)
    mesh, data, src = stt.load_run(a.sim, a.ver, a.snap, path, a.file)
    eos = stt.default_eos()
    gy = stt.gravity(os.path.join(path, 'input.txt'))
    n_phys = data['rho'].shape[1] - 2 * stt.NG
    sy_old = ws.mesh_size(mesh)[1]

    k, lt_top, dy, H = stt.top_logtau_after_extension(mesh, data, eos, gy, LOGTAU_TOP, K_MAX)
    if k is None:
        sys.exit(f'<log tau> at the top only reaches {lt_top[-1]:.2f} with {K_MAX} layers: raise K_MAX')
    print(f'read {src}')
    print(f'old top: y = {np.ravel(mesh["ym"])[stt.NG]:.4f} Mm, <log tau> = {lt_top[0]:.3f}, sy = {sy_old:.4f} Mm; '
          f'top spacing {dy:.4f} Mm, scale height H = {H:.4f} Mm (gy = {gy})')
    if k == 0:
        sys.exit(f'<log tau> at the top is already <= {LOGTAU_TOP}: nothing to extend (use remesh_model.py)')

    print(f'adding {k} layers ({k * dy:.3f} Mm); computing the mean structure ...', flush=True)
    while True:                                      # the full mean structure decides
        mesh_x, data_x, H = stt.extend_top(mesh, data, eos, k, gy)
        st = stt.mean_structure(mesh_x, data_x, eos)
        if st['logtau'][0] <= LOGTAU_TOP or k >= K_MAX:
            break
        k += 1
        print(f'  <log tau>_top = {st["logtau"][0]:.3f}: one more layer ({k})', flush=True)
    del data
    sy_new = ws.mesh_size(mesh_x)[1]
    change = f'top extended by {k * dy:.3f} Mm ({k} layers, isothermal, H = {H:.3f} Mm)'
    print(f'new top: y = {st["y"][0]:.4f} Mm, <log tau> = {st["logtau"][0]:.3f}, <T> = {st["T"][0]:.0f} K '
          f'(old top {st["T"][k]:.0f} K), sy = {sy_new:.4f} Mm; <tau> = 1 at y = '
          f'{np.interp(0.0, st["logtau"], st["y"]):.3f} Mm')
    fig = preview(st, k, f'{a.sim}{a.ver}: {change}; new <log tau>_top = {st["logtau"][0]:.2f}')
    save_preview(fig, out)
    stt.make_new_version(a.sim, a.ver, mesh_x, data_x, src, path, out, ntrim=0, mesh_mode=a.mesh,
                         mesh_file=a.mesh_file, eos=eos, st=st, change=change, n_phys=n_phys)
    print(f'written to {out}')
