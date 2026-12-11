"""
Re-mesh a relaxing model: new vertical mesh (same extent, same number of points) designed on a
snapshot of version <ver>, snapshot interpolated onto it, written as version <ver>+1.

    python remesh_model.py t40g50m00 00 --snap 71              # Qt mesh tool (pot falls back without Qt)
    python remesh_model.py t40g50m00 00 --snap scr --mesh pot  # from t40g50m0000.scr, automatic mesh
    python remesh_model.py t40g50m00 00 --file /some/dir/t40g50m0000_00071.dat --out /tmp/test

Input : $STAGGER_RUNS/<sim>/V<int(ver)>/ (--path): <sim><ver>.msh, input.txt and the snapshot
        (<sim><ver>_<NNNNN>.dat for --snap N, <sim><ver>.scr for --snap scr, or --file)
Output: $STAGGER_RUNS/<sim>/V<int(ver)+1>/ (--out): <sim><ver+1>.scr, .msh, .dx, input.txt,
        links to EOSrhoe.tab / kaprhoT.tab, mesh_inputs.npz, mesh_design.npz, remesh_report.txt,
        remesh_check.png. Existing files are never overwritten.
In the mesh tool the dy/dx panel shows the old mesh in blue: move the pot to the current photosphere
(blue dotted line: <tau_Ross> = 1). Run with `python` in the activated env, or with
`conda run --no-capture-output -n condaenv python ...` so the terminal messages appear.
"""
import os, sys, argparse

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mesh_tool
import snapshot_tools as stt


def common_args(ap):
    ap.add_argument('sim', help='model name, e.g. t40g50m00')
    ap.add_argument('ver', help="current version, e.g. 00 (the new one is ver + 1)")
    ap.add_argument('--snap', help="snapshot number (reads <sim><ver>_<NNNNN>.dat) or 'scr' (<sim><ver>.scr)")
    ap.add_argument('--file', help='snapshot file to read instead (one HD snapshot)')
    ap.add_argument('--path', help='folder of version ver (default $STAGGER_RUNS/<sim>/V<int(ver)>)')
    ap.add_argument('--out', help='output folder (default $STAGGER_RUNS/<sim>/V<int(ver)+1>)')
    ap.add_argument('--mesh', default='interactive', choices=['interactive', 'pot', 'file'])
    ap.add_argument('--mesh_file', help='mesh_design.npz for --mesh file')


def setup(a):
    """Paths, backend and a check of the output folder before anything heavy is done."""
    if a.snap is None and a.file is None:
        sys.exit('give --snap N, --snap scr or --file')
    if a.mesh == 'file' and not a.mesh_file:
        sys.exit('--mesh file needs --mesh_file')
    path = a.path or stt.run_dir(a.sim, a.ver)
    out = a.out or stt.run_dir(a.sim, stt.next_ver(a.ver))
    stt.check_out_dir(out, a.sim, stt.next_ver(a.ver))
    qt = mesh_tool.qt_available()            # selects the Qt backend if there is a display
    if not qt:
        import matplotlib
        matplotlib.use('Agg')
    return path, out, qt


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    common_args(ap)
    a = ap.parse_args()
    path, out, _ = setup(a)
    mesh, data, src = stt.load_run(a.sim, a.ver, a.snap, path, a.file)
    print(f'read {src}; computing the mean structure ...', flush=True)
    stt.make_new_version(a.sim, a.ver, mesh, data, src, path, out, ntrim=0,
                         mesh_mode=a.mesh, mesh_file=a.mesh_file)
    print(f'written to {out}')
