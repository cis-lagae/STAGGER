"""
Trim top layers of a relaxing model, then re-mesh it with the same number of points
(240 = 230 physical + 2 x 5 ghost zones) and write it as version <ver>+1.

    python trim_top.py t40g50m00 00 --snap 71
    python trim_top.py t40g50m00 00 --snap 71 --ntrim 20 --mesh pot --table_to 2

1. Prints the mean structure of the physical layers from the top down to <log tau_Ross> = +1
   (--table_to): layer index, y, <log tau>, <T>, <ee>, dy/dx; the photosphere and the pot are marked.
2. Asks how many top layers to trim and shows old and trimmed <T> and <ee> against y and <log tau>
   (Qt window; without a display the figure is saved as trim_preview.png in the output folder).
3. Asks to confirm, to try another number, or to quit.
4. After confirmation: new mesh on the remaining layers (Qt mesh tool, or --mesh pot / file),
   snapshot interpolated onto it, version ver+1 written (see remesh_model.py for the files).

Interactive: run with `python` in the activated env, or `conda run --no-capture-output -n condaenv python ...`.
"""
import os, sys, argparse
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import snapshot_tools as stt
from remesh_model import common_args, setup

N_MIN_LEFT = 60          # keep at least this many of the old physical layers


def print_table(st, dx, table_to):
    y, lt = st['y'], st['logtau']
    dy = np.diff(y)
    fine = np.where(dy < 1.05 * dy.min())[0]
    j_phot = int(np.argmin(np.abs(lt)))
    j_end = int(np.searchsorted(lt, table_to)) if lt[-1] > table_to else len(y) - 1
    print(f"\n{'j':>4} {'y [Mm]':>9} {'<log tau>':>9} {'log tau_max':>11} {'<T> [K]':>9} {'<ee>':>8} {'dy/dx':>6}")
    for j in range(j_end + 1):
        mark = []
        if j == j_phot:
            mark.append('<- <tau> = 1')
        if len(fine) and j == fine[0]:
            mark.append('<- pot (finest cells) starts')
        if len(fine) and j == fine[-1]:
            mark.append('<- pot ends')
        d = f'{dy[j] / dx:6.3f}' if j < len(dy) else ''
        print(f"{j:4d} {y[j]:9.4f} {lt[j]:9.3f} {st['logtau_max'][j]:11.3f} {st['T'][j]:9.1f} {st['ee'][j]:8.4f} {d} {' '.join(mark)}")
    print(f'({len(y)} physical layers; j = number of layers to trim to make layer j the new top)\n')


def ask_int(prompt, nmax):
    while True:
        s = input(prompt).strip()
        try:
            n = int(s)
        except ValueError:
            print('  enter a whole number')
            continue
        if 0 <= n <= nmax:
            return n
        print(f'  choose between 0 and {nmax}')


def preview(st, n, sy_old, fig=None):
    import matplotlib.pyplot as plt
    if fig is None:
        fig, ax = plt.subplots(2, 2, figsize=(12, 8.5))
    else:
        ax = np.array(fig.axes).reshape(2, 2)
        for a in ax.ravel():
            a.clear()
    y, lt = st['y'], st['logtau']
    for col, (key, lab) in enumerate((('T', r'$\langle T\rangle$ [K]'), ('ee', r'$\langle e\rangle$ per mass [sim]'))):
        for row, (x, xl, x_phot) in enumerate(((y, 'y [Mm]', np.interp(0.0, lt, y)),
                                               (lt, r'$\langle\log\tau_{Ross}\rangle$', 0.0))):
            a = ax[row, col]
            a.plot(x, st[key], '-', color='0.6', lw=3, label='old')
            a.plot(x[n:], st[key][n:], 'b.', ms=3, label='kept')
            if n:
                a.plot(x[:n], st[key][:n], 'rx', ms=4, label=f'trimmed ({n})')
            a.axvline(x[n], color='r', ls='--', lw=1, label='new top')
            a.axvline(x_phot, color='k', ls=':', lw=0.8, label=r'$\langle\tau\rangle$ = 1')
            a.set(xlabel=xl, ylabel=lab)
            a.legend(fontsize=8)
    fig.suptitle(f'trim {n} layers: new top y = {y[n]:.4f} Mm, <log tau> = {lt[n]:.2f}; '
                 f'sy {sy_old:.4f} -> ~{sy_old - (y[n] - y[0]):.4f} Mm')
    fig.tight_layout()
    return fig


def choose_ntrim(st, sy_old, n0, qt, out_dir):
    import matplotlib.pyplot as plt
    nmax = len(st['y']) - N_MIN_LEFT
    n = n0 if n0 is not None else ask_int('Number of top layers to trim: ', nmax)
    fig = None
    while True:
        print(f"  {n} layers: new top y = {st['y'][n]:.4f} Mm, <log tau> = {st['logtau'][n]:.2f}, "
              f"<T> = {st['T'][n]:.0f} K, sy ~ {sy_old - (st['y'][n] - st['y'][0]):.4f} Mm")
        fig = preview(st, n, sy_old, fig)
        if qt:
            plt.show(block=False)
            plt.pause(0.3)
        else:
            os.makedirs(out_dir, exist_ok=True)
            fig.savefig(os.path.join(out_dir, 'trim_preview.png'), dpi=100)
            print(f"  figure: {os.path.join(out_dir, 'trim_preview.png')}")
        ans = input('[y] confirm / [n] another number / [q] quit: ').strip().lower()
        if ans in ('y', 'yes'):
            plt.close('all')
            return n
        if ans in ('q', 'quit'):
            plt.close('all')
            return None
        n = ask_int('Number of top layers to trim: ', nmax)


if __name__ == '__main__':
    import write_stagger as ws
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    common_args(ap)
    ap.add_argument('--ntrim', type=int, help='first guess of the number of layers to trim')
    ap.add_argument('--table_to', type=float, default=1.0, help='print the layers down to this <log tau> (default 1)')
    a = ap.parse_args()
    path, out, qt = setup(a)
    mesh, data, src = stt.load_run(a.sim, a.ver, a.snap, path, a.file)
    print(f'read {src}; computing the mean structure ...', flush=True)
    eos = stt.default_eos()
    st = stt.mean_structure(mesh, data, eos)
    dx = float(np.ravel(mesh['xm'])[1] - np.ravel(mesh['xm'])[0])
    print_table(st, dx, a.table_to)
    n = choose_ntrim(st, ws.mesh_size(mesh)[1], a.ntrim, qt, out)
    if n is None:
        sys.exit('nothing written')
    stt.make_new_version(a.sim, a.ver, mesh, data, src, path, out, ntrim=n, mesh_mode=a.mesh,
                         mesh_file=a.mesh_file, eos=eos, st=st)
    print(f'written to {out}')
