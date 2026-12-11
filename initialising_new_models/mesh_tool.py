"""
Interactive design of the vertical mesh (Qt window), in the spirit of make_ym_manual.pro.

    conda run --no-capture-output -n condaenv python mesh_tool.py output/t40g50m00/mesh_inputs.npz
    conda run --no-capture-output -n condaenv python mesh_tool.py output/t45g50m00_mesh_inputs.npz  # reference
(--no-capture-output: without it conda run holds back terminal messages until the window closes)

Top panel   : guide f = 1/sqrt(max_xz |d ln alpha_Ross/dy|) (dots: raw, green: smoothed) and the
              node curve (red). Drag the red nodes; right-click on a node deletes it, right-click
              elsewhere adds one (the end nodes stay at the top and bottom of the model).
Bottom panel: dy/dx of the resulting mesh (dy = a + b * curve, stretched so the points span the
              model with min dy/dx = a_min; optional cap max dy/dx = a_max, off at the slider's right end),
              the reference mesh, and the limits.
Sliders     : corner softness, a_min (minimum dy/dx), a_max (optional cap); 'auto inset' re-places
              the automatic nodes. The top node is placed by hand (drag it vertically).
Buttons     : Auto (automatic nodes), Save (mesh_design.npz next to the inputs), Done (close and
              return the current mesh to the pipeline).
The inputs file is written by the pipeline (mesh modes 'interactive' and 'pot') or by
mesh_design.save_inputs(mesh_design.inputs_from_scaled(cfg), ...).
"""
import os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mesh_design as md


def qt_available():
    """True if a Qt matplotlib window can be opened here."""
    if not (os.environ.get('DISPLAY') or os.environ.get('WAYLAND_DISPLAY')):
        return False
    if os.environ.get('QT_QPA_PLATFORM', '') in ('offscreen', 'minimal'):
        return False
    try:
        import matplotlib
        matplotlib.use('QtAgg', force=True)
        import matplotlib.pyplot  # noqa: F401
        return True
    except Exception:
        return False


def save_design(fname, inp, ym, info):
    np.savez(fname, ym=ym, yn=info['yn'], fn=info['fn'], soft=info['soft'], a_min=info['a_min'],
             a_max=np.nan if info['a_max'] is None else info['a_max'], dx=inp['dx'], sim=inp['sim'], active=info['active'])
    return fname


def load_design(fname):
    d = np.load(fname, allow_pickle=False)
    return {k: d[k] for k in d.files}


class MeshTool:
    AMAX_OFF = 5.0                                  # a_max slider value meaning 'no cap'

    def __init__(self, inp, out=None, a_min=0.25, a_max=None, soft=0.01, top_frac=0.4, inset=0.1, nodes=None):
        import matplotlib.pyplot as plt
        from matplotlib.widgets import Slider, Button
        self.plt, self.inp = plt, inp
        self.out = out
        self.yn, self.fn = (np.array(nodes[0], float), np.array(nodes[1], float)) if nodes is not None \
            else md.auto_nodes(inp, top_frac=top_frac, inset=inset)
        self.top_frac = top_frac                    # only used by Auto; then move the top node by hand
        self.drag = None
        self.result = None

        y = inp['y']
        f, fs = md.guide(inp)
        self.fig = fig = plt.figure(figsize=(11, 9))
        fig.canvas.manager.set_window_title(f"mesh design: {inp['sim']}")
        self.ax1 = ax1 = fig.add_axes([0.08, 0.60, 0.62, 0.36])
        self.ax2 = ax2 = fig.add_axes([0.08, 0.26, 0.62, 0.30], sharex=ax1)
        ax1.plot(y, f, 'k.', ms=2, label='f raw')
        ax1.plot(y, fs, 'g-', lw=1, label='f smoothed')
        for lt, c in ((0.0, 'b'), (inp['logtau_match'], 'c')):
            if not np.isfinite(lt):                 # no match depth (relaxed snapshot, snapshot_tools.py)
                continue
            for ax in (ax1, ax2):
                ax.axvline(np.interp(lt, inp['logtau'], y), color=c, ls=':', lw=0.8)
        self.curve, = ax1.plot([], [], 'r-', lw=1.5, label='node curve')
        self.pts, = ax1.plot([], [], 'ro', ms=7, picker=True)
        ax1.set_ylabel(r'f = 1/$\sqrt{\max_{xz}|d\ln\alpha_{Ross}/dy|}$')
        ax1.legend(loc='upper left', fontsize=8)
        ax1.set_title('drag nodes; right-click: add / delete node   (blue: <tau>=1, cyan: log tau match)', fontsize=9)

        r = inp['ref_ym'][md.NG:-md.NG]
        ax2.plot(0.5 * (r[1:] + r[:-1]), np.diff(r) / inp['ref_dx'], 'b.', ms=2, label=f"reference {inp['ref_sim']}")
        self.dyline, = ax2.plot([], [], 'm.', ms=3, label='new mesh')
        self.hmin = ax2.axhline(a_min, color='grey', ls=':')
        self.hmax = ax2.axhline(a_max or self.AMAX_OFF, color='grey', ls='--')
        ax2.set(xlabel='y [Mm]', ylabel='dy / dx')
        ax2.legend(loc='upper left', fontsize=8)
        self.txt = fig.text(0.73, 0.60, '', fontsize=9, va='bottom', family='monospace')
        self.status = fig.text(0.75, 0.025, '', fontsize=9, color='g')

        def slider(row, label, lo, hi, val):
            s = Slider(fig.add_axes([0.16, 0.17 - 0.03 * row, 0.50, 0.02]), label, lo, hi, valinit=val)
            return s
        self.s_soft = slider(0, 'soft [Mm]', 0.0, 0.05, soft)
        self.s_amin = slider(1, 'a_min (min dy/dx)', 0.15, 0.5, a_min)
        self.s_amax = slider(2, 'a_max (5 = off)', 0.8, self.AMAX_OFF, a_max or self.AMAX_OFF)
        self.s_ins = slider(3, 'auto inset', 0.0, 0.3, inset)
        for s in (self.s_soft, self.s_amin, self.s_amax):
            s.on_changed(lambda _: self.update())
        self.s_ins.on_changed(lambda _: self.auto())
        self.b_auto = Button(fig.add_axes([0.75, 0.12, 0.08, 0.04]), 'Auto')
        self.b_save = Button(fig.add_axes([0.75, 0.07, 0.08, 0.04]), 'Save')
        self.b_done = Button(fig.add_axes([0.85, 0.07, 0.08, 0.04]), 'Done')
        self.b_auto.on_clicked(lambda _: self.auto())
        self.b_save.on_clicked(lambda _: self.save())
        self.b_done.on_clicked(lambda _: plt.close(self.fig))
        fig.canvas.mpl_connect('button_press_event', self.on_press)
        fig.canvas.mpl_connect('motion_notify_event', self.on_motion)
        fig.canvas.mpl_connect('button_release_event', self.on_release)
        self.update()

    # --- model -----------------------------------------------------------------------------
    def compute(self):
        return md.design(self.inp, self.yn, self.fn, a_min=self.s_amin.val, a_max=self.a_max(),
                         soft=self.s_soft.val)

    def a_max(self):
        return None if self.s_amax.val >= self.AMAX_OFF - 1e-9 else self.s_amax.val

    def draw_curve(self):
        y = self.inp['y']
        yy = np.linspace(y[0], y[-1], 600)
        self.curve.set_data(yy, md.node_curve(self.yn, self.fn, self.s_soft.val)(yy))
        self.pts.set_data(self.yn, self.fn)

    def update(self):
        self.draw_curve()
        self.hmin.set_ydata([self.s_amin.val] * 2)
        self.hmax.set_ydata([self.s_amax.val] * 2)
        self.hmax.set_visible(self.a_max() is not None)
        try:
            ym, info = self.compute()
            self.result = (ym, info)
            dx = self.inp['dx']
            self.dyline.set_data(0.5 * (ym[1:] + ym[:-1]), np.diff(ym) / dx)
            c = md.mesh_checks(ym, dx, self.inp)
            self.txt.set_text(
                f"active limit : {info['active']}\n"
                f"dy/dx top    : {c['top']:.3f}\n"
                f"dy/dx bottom : {c['bot']:.3f}\n"
                f"dy/dx min    : {c['min']:.3f}\n"
                f"max dy ratio : {c['jump']:.3f}\n"
                f"finest cells : log tau\n  [{c['logtau_y1']:.2f}, {c['logtau_y2']:.2f}]\n"
                f"points       : {len(ym)}\n"
                f"y [{c['y0']:.4f}, {c['y1']:.4f}]\n"
                f"dx = {dx:.5f} Mm")
            self.txt.set_color('k')
            self.ax2.relim(); self.ax2.autoscale_view()
        except ValueError as err:
            self.result = None
            self.txt.set_text(f'no valid mesh:\n{err}')
            self.txt.set_color('r')
        self.fig.canvas.draw_idle()

    def auto(self):
        self.yn, self.fn = md.auto_nodes(self.inp, top_frac=self.top_frac, inset=self.s_ins.val)
        self.update()

    def save(self):
        import time
        if self.result is None:
            print('mesh tool: no valid mesh, nothing saved', flush=True)
            self.status.set_text('no valid mesh: not saved'); self.status.set_color('r')
            self.fig.canvas.draw_idle()
            return
        fname = os.path.abspath(self.out or 'mesh_design.npz')
        ym, info = self.result
        save_design(fname, self.inp, ym, info)
        c = md.mesh_checks(ym, self.inp['dx'], self.inp)
        print(f"mesh tool: saved {fname}  ({time.strftime('%H:%M:%S')})\n"
              f"  {md.fmt_checks(c)}\n"
              f"  nodes y [Mm]: {np.array2string(self.yn, precision=4, separator=', ')}\n"
              f"  nodes f     : {np.array2string(self.fn, precision=4, separator=', ')}", flush=True)
        self.status.set_text(f"saved {os.path.basename(fname)} at {time.strftime('%H:%M:%S')}")
        self.status.set_color('g')
        self.fig.canvas.draw_idle()

    # --- mouse -----------------------------------------------------------------------------
    def nearest(self, event, tol=10):
        xy = self.ax1.transData.transform(np.c_[self.yn, self.fn])
        d = np.hypot(xy[:, 0] - event.x, xy[:, 1] - event.y)
        i = int(np.argmin(d))
        return i if d[i] < tol else None

    def on_press(self, event):
        if event.inaxes is not self.ax1 or event.xdata is None:
            return
        i = self.nearest(event)
        if event.button == 3:                       # right click: delete / add
            if i is not None and 0 < i < len(self.yn) - 1 and len(self.yn) > 3:
                self.yn, self.fn = np.delete(self.yn, i), np.delete(self.fn, i)
            elif i is None and self.yn[0] < event.xdata < self.yn[-1]:
                j = np.searchsorted(self.yn, event.xdata)
                self.yn, self.fn = np.insert(self.yn, j, event.xdata), np.insert(self.fn, j, event.ydata)
            self.update()
        elif event.button == 1 and i is not None:
            self.drag = i

    def on_motion(self, event):
        if self.drag is None or event.inaxes is not self.ax1 or event.xdata is None:
            return
        i, eps = self.drag, 1e-4
        if 0 < i < len(self.yn) - 1:                # end nodes keep their y
            self.yn[i] = np.clip(event.xdata, self.yn[i - 1] + eps, self.yn[i + 1] - eps)
        self.fn[i] = max(event.ydata, 1e-6)
        self.draw_curve()
        self.fig.canvas.draw_idle()

    def on_release(self, event):
        if self.drag is not None:
            self.drag = None
            self.update()


def run_tool(inp, out=None, **kw):
    """Open the window (blocking); returns (ym, info) of the mesh shown when it was closed."""
    import matplotlib.pyplot as plt
    tool = MeshTool(inp, out=out, **kw)
    plt.show()
    if tool.result is None:
        raise RuntimeError('mesh tool closed without a valid mesh')
    return tool.result


if __name__ == '__main__':
    import argparse
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('inputs', help='mesh_inputs npz file')
    ap.add_argument('--out', help='design file to write with Save (default: mesh_design.npz next to the inputs)')
    ap.add_argument('--a_max', type=float, default=None, help='cap on dy/dx (default: none)')
    ap.add_argument('--a_min', type=float, default=0.25)
    a = ap.parse_args()
    if not qt_available():
        sys.exit('no Qt display available: use mesh mode "pot" (automatic) instead')
    inp = md.load_inputs(a.inputs)
    out = a.out or os.path.join(os.path.dirname(os.path.abspath(a.inputs)), 'mesh_design.npz')
    ym, info = run_tool(inp, out=out, a_min=a.a_min, a_max=a.a_max)
    print(md.fmt_checks(md.mesh_checks(ym, inp['dx'], inp)))
