"""
Create the initial snapshot, mesh, .dx and namelist of a new Stagger model by scaling a
relaxed reference model (see README.md).

    python run_new_model.py                 # t45g50m00 -> t40g50m00, defaults in config.py (mesh: Qt tool)
    python run_new_model.py --mesh pot      # automatic mesh, no window
    python run_new_model.py --identity      # t45g50m00 -> t45g50m00, must reproduce the reference
    python run_new_model.py --mode scaled3D --mesh yixiao --match 1.5 --out output/test
"""
import os, sys, json, argparse
import numpy as np
import write_stagger as ws

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from config import Config, identity_test_config
from eos import EOS
from reference import load_reference
from marcs import MarcsRatio
import mean_model, mesh as meshmod, cube as cubemod, namelist, diagnostics


def run(cfg):
    os.makedirs(cfg.out_dir, exist_ok=True)
    eos = EOS(cfg.eos_rhoe, cfg.eos_rhot)
    ref = load_reference(cfg)
    marcs = MarcsRatio(cfg.marcs_A, cfg.marcs_B, smooth=cfg.ratio_smooth)
    if cfg.logtau_match > marcs.logtau_range[1]:
        raise ValueError('logtau_match is below the deepest MARCS point')

    new = mean_model.scale_reference(ref, marcs, eos, cfg)
    if cfg.mesh_zero_tau1:                      # <tau_Ross>(y = 0) = 1
        new['ym'] = new['ym'] - np.interp(0.0, new['logtau'], new['ym'])
    need_layers = cfg.mode == 'scaled3D' or cfg.mesh_mode in ('interactive', 'pot', 'file')
    layers = cubemod.scaled_layers(new, ref, cfg) if need_layers else None
    msh, sx, mesh_info = meshmod.build_mesh(ref, new, cfg, layers=layers, eos=eos)
    mean = meshmod.mean_on_mesh(new, msh['ym'])

    if cfg.mode == 'uniform':
        data = cubemod.cube_uniform(mean, eos, cfg)
    elif cfg.mode == 'scaled3D':
        data = cubemod.cube_scaled3D(layers, new, msh['ym'], eos, cfg)
    else:
        raise ValueError(cfg.mode)
    del layers

    rbot, ebot = mean_model.bottom_values(new, ref)
    sbot = diagnostics.entropy(eos, rbot, ebot / rbot)[0]
    t_ratio = mean_model.time_scale_ratio(new, ref, eos, 10**cfg.new_logg, 10**cfg.ref_logg)

    # --- write ------------------------------------------------------------------------------
    sim, ver, out = cfg.new_sim, cfg.new_ver, cfg.out_dir
    for f in (f'{sim}{ver}.scr', f'{sim}{ver}.msh', f'{sim}{ver}.dx'):
        if os.path.exists(os.path.join(out, f)):
            os.remove(os.path.join(out, f))
    dat = ws.writedat(data, sim, ver, 0, path=out)
    os.replace(dat, os.path.join(out, f'{sim}{ver}.scr'))
    ws.writemesh(msh, sim, ver, path=out)
    ws.writedx(msh, sim, ver, path=out)
    sy = ws.mesh_size(msh)[1]
    vals = namelist.namelist_values(cfg, sx, sy, len(msh['ym']), rbot, ebot, t_ratio,
                                    os.path.join(cfg.ref_path, 'input.txt'))
    namelist.write_namelist(os.path.join(cfg.ref_path, 'input.txt'), os.path.join(out, 'input.txt'), vals,
                            after={'ebot': f'! sbot = {sbot:.4e} erg/g/K (EOSrhoe table zero point; from rbot, ebot)'})
    np.savez(os.path.join(out, 'mean_model.npz'),
             **{k: v for k, v in new.items() if k not in ('A', 'B')},
             **{f'A_{k}': v for k, v in new['A'].items()}, **{f'B_{k}': v for k, v in new['B'].items()})

    report = diagnostics.checks(ref, new, msh, data, rbot, ebot, sbot, sx, eos, cfg, mesh_info)
    report += f"\nsx = sz = {sx} Mm, sy = {sy:.6f} Mm, time-scale ratio = {t_ratio:.4f}"
    with open(os.path.join(out, 'report.txt'), 'w') as f:
        f.write(json.dumps({k: str(v) for k, v in vars(cfg).items()}, indent=1) + '\n\n' + report + '\n')
    if cfg.make_plots:
        diagnostics.figures(ref, new, marcs, msh, mesh_info, data, sx, cfg, os.path.join(out, 'diagnostics.pdf'))
    print(report)
    print(f'written to {out}')
    return new, msh, data


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--identity', action='store_true')
    ap.add_argument('--mode', choices=['uniform', 'scaled3D'])
    ap.add_argument('--mesh', choices=['interactive', 'pot', 'file', 'yixiao', 'homologous', 'uniform'])
    ap.add_argument('--mesh_file', help="mesh_design.npz for --mesh file")
    ap.add_argument('--match', type=float)
    ap.add_argument('--out', help='output directory (default output/<new_sim>)')
    ap.add_argument('--ref_path', help='folder of the reference 3D run (default $STAGGER_RUNS/<ref_sim>)')
    a = ap.parse_args()
    kw = {k: v for k, v in (('mode', a.mode), ('mesh_mode', a.mesh), ('logtau_match', a.match),
                            ('out_dir', a.out), ('mesh_file', a.mesh_file), ('ref_path', a.ref_path))
          if v is not None}
    run(identity_test_config(**kw) if a.identity else Config(**kw))
