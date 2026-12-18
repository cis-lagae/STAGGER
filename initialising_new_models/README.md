# Initial model for a new 3D Stagger simulation by scaling a relaxed model

Creates the initial snapshot (`.scr`), mesh (`.msh`, `.dx`) and input namelist (`input.txt`) of a new
Stagger model (B, e.g. `t40g50m00`) from a relaxed reference model (A, e.g. `t45g50m00`). The scaling uses
two 1D MARCS models. It follows the plan of Yixiao Zhou's scaling pipeline (`scale/`, driven by
`test_run_scale.py`; not included here) and Magic et al. (2013, A&A 557, A26, Sect. 2.2),
without extrapolating the MARCS models below log τ = 2.

## Requirements and setup
- Python 3 with numpy, scipy, pandas and matplotlib; PyQt5 for the interactive mesh tool (without it the
  automatic `pot` mesh is used).
- The routines of this repository on `PYTHONPATH`:
  ```bash
  export PYTHONPATH=<repo>/python:<repo>/python/stagger:<repo>/python/post_processed:$PYTHONPATH
  ```
- A relaxed reference 3D run (`.msh`, `.dx`, `.scr`/`.dat`, `.hav`, `input.txt`) in `$STAGGER_RUNS/<ref_sim>/`.
  Set `STAGGER_RUNS` to the folder holding your runs, or pass `--ref_path`. Without it, `../../runs_stagger` is used.
- `grid_sbot.csv`: rbot, ebot and s_bot (EOS entropy of the inflow at the bottom) of the STAGGER grid models,
  from their namelists. Used for the s_bot/rbot check in `report.txt`: a plane through the grid models of the
  target's [Fe/H] within 1.5 grid steps (500 K, 0.5 dex). The target itself, if in the grid, is listed but not
  used (it may not be relaxed). Another table can be set with `STAGGER_SBOT_TABLE`; without one the check is skipped.
- The EOS tables come from `<repo>/convec_tables/`; the two MARCS models are in `marcs_models/`.
  For other models, add the MARCS models (from the MARCS website) and set the paths in `config.py`.

## Quick start
Below four different options to run the initialisation tool are shown. The best practice go-to option is the first, which requires the user to have PyGt5 installed to use the interactive mesh tool. If not available, the flag --mesh pot uses an alternative automated method to create the non-uniform vertical mesh. Other options are explained below.

```bash
cd initialising_new_models
conda run -n condaenv python run_new_model.py --mode scaled3D             # t45g50m00 -> t40g50m00 (opens the interactive mesh tool)
conda run -n condaenv python run_new_model.py --mode scaled3D --mesh pot  # same, automatic mesh, no window
conda run -n condaenv python run_new_model.py --identity --mode scaled3D  # reference -> reference: must reproduce it
conda run -n condaenv python run_new_model.py --mesh yixiao --match 1.5 --out output/test
```
CLI options: `--mode {uniform,scaled3D}`, `--mesh {interactive,pot,file,yixiao,homologous,uniform}`,
`--mesh_file <npz>`, `--match <log tau>`, `--out <dir>`, `--ref_path <dir>`, `--identity`. Everything else is set in `config.py` (`Config`).
A run takes about 20 s and writes about 330 MB.

## Method
1. **Reference mean** (`reference.py`): horizontal averages of the reference (`.hav` of `ref_snaps`, via
   `read_hav.get_hav`), ghost zones removed. ⟨τ_Ross⟩(y) is integrated from ⟨α_Ross⟩. Bottom-boundary inflow
   values (`lnrbot`, `eebot`) come from the `.hav` header.
2. **Two 1D models with Stagger's own EOS and opacity table** (`mean_model.build_1d`, `eos.py`):
   - A: T(τ) = ⟨T⟩_ref(τ).
   - B: T(τ) = ⟨T⟩_ref(τ) × T_MARCS,B / T_MARCS,A (`marcs.py`; the ratio is held constant outside the MARCS range).
   - Zone 1 (log τ ≤ `logtau_match`, default 2): hydrostatic equilibrium on the τ scale, dP/dτ = g/κ_R, dy = dτ/α.
   - Zone 2 (deeper): an adiabat in y, dlnρ/dy = ρg/(Γ1 P), de = (P/ρ) dlnρ.
3. **Differential scaling** (`mean_model.scale_reference`): the B/A ratios of ρ, e and dy/dlogτ are applied
   to the 3D reference mean on its own ⟨log τ⟩ layers. Differences between 1D and 3D (turbulent pressure,
   inhomogeneities) cancel. The identity case is exact.
   - Optional bottom-entropy target (`sbot_target` in `config.py`, erg/g/K on the EOSrhoe table zero point as
     in `report.txt`; default None = pure scaling). The scaling can give too low an s_bot for giants: the MARCS
     T ratio is only used down to log τ = 2, while the 3D entropy jump reaches much deeper. With a target, model B
     gets an extra entropy Δs·w(log τ) below `logtau_match`. Zone 2 is then hydrostatic with this prescribed
     entropy rise: dlnρ/dy = (ρg − (∂P/∂e)_ρ T ds/dy)/(Γ1 P), de = T ds + (P/ρ) dlnρ. Below the rise it is again
     an adiabat, at the higher entropy.
     - w is the reference's own mean entropy rise below the match, normalised from 0 to 1. If the reference
       has no rise there, a cosine ramp over `sbot_ramp` dex is used.
     - Δs is found by a secant iteration so that the new s_bot equals the target.
     - Model A, and everything above `logtau_match`, are unchanged. The ratios are applied to the 3D reference
       as before.
     - `report.txt` gives Δs and the s_bot of the pure scaling. `diagnostics.pdf` has a page with the mean
       entropy: reference, pure scaling and new model.
     - A higher s_bot gives a lower density and a deeper model: design a new mesh, because an old
       `mesh_design.npz` no longer fits.
4. **Bottom boundary** (`mean_model.bottom_values`): rbot and ebot (per volume, simulation units) come from the
   bottom layer of the new mean, with the reference's inflow/mean ratios. The bottom entropy s_bot is written as
   a comment below `ebot` in `input.txt`.
5. **Mesh** (`mesh.py`): horizontal size sx = sx_ref (Teff_B/Teff_A)(g_A/g_B), rounded to 2 significant digits.
   The 240 points in x and z are equidistant. The vertical mesh keeps the same number of points, from the top
   to the bottom of the scaled model. By default y is shifted so that ⟨τ_Ross⟩(y=0) = 1 (`mesh_zero_tau1`).
   Vertical modes (`mesh_mode`):
   - `interactive` (default), `pot` and `file` all use the method of the Stagger-grid meshes (Magic et al. 2013,
     Fig. 2; IDL `make_ym.pro` by Z. Magic, `make_ym_manual.pro`/`optim_depth_manual.pro` by R. Collet), in
     `mesh_design.py`. The steps:
     1. Guide function f = 1/√(max_xz |d ln α_Ross/dy|) of the scaled 3D cube.
     2. A curve through a few nodes on f. The segments are linear and the corners are rounded by a Gaussian of
        width `mesh_soft`. The shape is a linear top segment, a flat "pot" at the steep surface gradients, and
        a linear bottom segment.
     3. dy = a + b·curve, solved so that the points span the model exactly with min dy/dx = `mesh_min_aspect`
        (0.25, the 1:4 limit). The maximum dy/dx is unbounded by default: Stagger-grid giants reach about 3
        at the bottom. With an optional cap `mesh_max_aspect`, if the bottom would exceed it, max dy/dx is
        fixed there instead and the pot becomes coarser ("active limit: max" in the report).
     - `pot`: automatic nodes (`auto_nodes`, as in `make_ym.pro`), at these positions and values of f:

       | node | position | value |
       |---|---|---|
       | top | top of the model | `pot_top_frac`·f(bottom) |
       | top of the upper wall | the atmospheric hump of f just above its minimum | f_a |
       | two pot corners | `pot_inset` inside the walls | f_min |
       | bottom of the lower wall | where f climbs back to f_a | f_a |
       | bottom | bottom of the model | f(bottom) |

       Applied to t45g50m00 itself, this reproduces its real mesh: dy/dx top 0.57 vs 0.54, pot 0.26 vs 0.28,
       bottom 1.49 vs 1.35, the same pot position, neighbour ratio 1.033 vs 1.031.
     - `interactive`: opens `mesh_tool.py` (Qt window) with only the top and bottom node (on the smoothed f).
       You add the other nodes yourself by right-clicking (e.g. the four of the `pot` table), drag and delete
       them, and see dy/dx, the limits and the reference mesh live. Reset goes back to the two end nodes. When the window closes, the
       mesh shown is used. Without a Qt display it falls back to `pot`.
     - `file`: reuse a design saved earlier (`--mesh_file output/<sim>/mesh_design.npz`).
     - Every designed run writes `mesh_inputs.npz` (guide function) and `mesh_design.npz` (nodes + ym) to the
       output folder. The tool can be run on its own without rerunning the pipeline:
       `conda run --no-capture-output -n condaenv python mesh_tool.py output/t40g50m00/mesh_inputs.npz`, then Save, then
       `--mesh file`.
   - `yixiao`: Yixiao's `make_new_ym` applied to the scaled mesh, as in his `refine_depth`. Its arguments are
     the `yx_*` parameters; None means its own fits. A bottom mismatch of less than one cell is stretched away.
   - `homologous`: the reference mesh mapped through the dy ratio (same points per log τ). Used by the identity test.
   - `uniform`: equidistant.
6. **3D cube** (`cube.py`, `mode`):
   - `uniform`: the mean model on the mesh, momenta 0, and a spatially correlated T perturbation (`noise_*`:
     50 K rms, Gaussian envelope around log τ = 0). e is recomputed at fixed ρ.
   - `scaled3D`: reference snapshot `ref_snap_cube`, layer by layer: ln ρ + ln R_ρ, ln e + ln R_e, momenta
     × R_ρ × the sound-speed ratio, then interpolated to the new mesh. T is taken from the EOS.
7. **Namelist** (`namelist.py`): a copy of the reference `input.txt` with these changed:
   - file names, mx/my/mz, sx/sy/sz, meshfile, rbot/ebot (+ the sbot comment), gy
   - tsnap, tscr and t_bdry, scaled by the ratio of H_P/c_s at τ = 1
   - iread/iwrite = 0

   Both layouts are read: one key per line, or a whole group on one line (older runs). Text after `!` is
   ignored. tscr is optional (older namelists use nscr, a step count, left unchanged).

## Files
| file | contents |
|---|---|
| `config.py` | `Config` dataclass (all parameters), `identity_test_config` |
| `run_new_model.py` | driver and CLI |
| `eos.py` | EOS wrapper around two `CEOStab` instances (rhoe, rhot): P, T, α, Γ1, ∇_ad, inversions; unit constants |
| `reference.py` | reference mean, mesh, header values |
| `marcs.py` | MARCS models and their T ratio |
| `mean_model.py` | 1D models, differential scaling, optional s_bot target, rbot/ebot, time-scale ratio |
| `mesh.py` | horizontal size, vertical mesh modes, ghost zones |
| `mesh_design.py` | guide function (inputs from the scaled model or the reference), node curve, stretch, automatic nodes, checks |
| `mesh_tool.py` | interactive Qt mesh tool (also standalone on a `mesh_inputs.npz`) |
| `cube.py` | 3D cube (`uniform`, `scaled3D`) |
| `namelist.py` | edit the reference namelist |
| `diagnostics.py` | `report.txt` checks and `diagnostics.pdf` |
| `marcs_models/` | the 1D MARCS models A and B (`t45g50m00_marcs.mod`, `t40g50m00_marcs.mod`) |
| `read_marcs_mod.py` | MARCS `.mod` reader (copied from pystagger) |
| `make_new_ym_Lv1.py`, `smooth_boxcar_Lv0.py`, `append_ghost_Lv0.py` | Yixiao Zhou's mesh routines, copied unchanged (mesh mode `yixiao` only) |
| `remesh_model.py` | new mesh for a relaxing model, written as version ver+1 (see below) |
| `trim_top.py` | trim top layers of a relaxing model, re-mesh, write version ver+1 (see below) |
| `extend_top.py` | extend the top of a relaxing model (isothermal hydrostatic layers), re-mesh, write version ver+1 |
| `snapshot_tools.py` | shared code of the three: read, mean structure, guide inputs, mesh, PCHIP interpolation, write, checks |

Shared routines of this repository: `python/stagger/` (`read_stagger`, `read_hav`, `write_stagger`) and
`python/EOS/CEOStab.py`; EOS tables from `convec_tables/`.

Credits: the scaling plan and the `yixiao` mesh mode follow Yixiao Zhou's pipeline; the mesh method follows
Magic et al. (2013) and the IDL routines `make_ym.pro` (Z. Magic) and `make_ym_manual.pro` / `optim_depth_manual.pro`
(R. Collet).

## Output (`output/<new_sim>/`, or `--out`)
- `<sim><ver>.scr`, `.msh`, `.dx`: initial snapshot and mesh
- `mesh_inputs.npz`, `mesh_design.npz`: guide function, and the mesh nodes and ym (designed mesh modes)
- `input.txt`: namelist (the sbot comment is below ebot)
- `mean_model.npz`: scaled mean model, ratios, and the 1D models A and B
- `report.txt`: config, table-range checks, extent, rbot/ebot/s_bot versus the estimate from the grid models
  (`grid_sbot.csv`), mesh dy/dx
- `diagnostics.pdf`:
  1. T(log τ) of MARCS and 3D
  2. T(y)
  3. ρ and P(log τ)
  4. applied ratios versus the MARCS ratios
  5. ∇ versus ∇_ad
  6. mesh dy/dx (reference, homologous, new) with the guide function and nodes
  7. T slice at τ = 1

Copy the files to `runs_stagger/<new_sim>/` yourself to run them. Nothing is written there.

## Tests
- `--identity --mode scaled3D` (homologous mesh, A = B; target = `ref_sim`). For t45g50m00: the cube equals snapshot 00499 to ≤ 4e-7 in ρ, e
  and p, and 2.5e-6 in T; the mesh matches to 5e-6; rbot/ebot = 1030.19/6796.12 (reference namelist
  1030.17/6796.00).

## Continuing a relaxing model: re-mesh and trim
While a new model relaxes, the photosphere can move (the pot of fine cells should follow it), and the
top can turn out to be too high. Three scripts read a snapshot of version `ver` and write version `ver+1`
(`00` → `01`) with the same number of points (240 = 230 physical + 2 × 5 ghost zones):
```bash
python remesh_model.py t40g50m00 00 --snap 71      # new mesh, same extent
python trim_top.py     t40g50m00 00 --snap 71      # remove top layers, then new mesh
```
- **Input**: `$STAGGER_RUNS/<sim>/V<int(ver)>/` (or `--path`), which must hold `<sim><ver>.msh`, `input.txt`
  and the snapshot. That is `<sim><ver>_<NNNNN>.dat` for `--snap N`, `<sim><ver>.scr` for `--snap scr`, or any
  single HD snapshot with `--file`. Copy the snapshot from the cluster first.
- **Output**: `$STAGGER_RUNS/<sim>/V<int(ver)+1>/` (or `--out`). Existing files are never overwritten.
  - `<sim><ver+1>.scr`, `.msh` and `.dx`.
  - `input.txt`: a copy of the old one with new `from`/`file`/`meshfile`, `sy`, and a comment naming the source.
    rbot/ebot and the time scales are unchanged.
  - links to `EOSrhoe.tab`/`kaprhoT.tab` of the old run.
  - `mesh_inputs.npz` and `mesh_design.npz`.
  - `remesh_report.txt` and `remesh_check.png`: old vs new ⟨T⟩, ⟨e⟩ and dy/dx, and the change in mass and energy.
- **Mesh**: `--mesh interactive` (default; Qt tool, falls back to `pot`), `pot` or `file --mesh_file <npz>`.
  - The guide function is computed from the snapshot itself.
  - The tool's dy/dx panel shows the old mesh in blue, so you can move the pot to the current ⟨τ⟩ = 1 (blue dotted line).
  - The tool starts from the automatic nodes; the top node is placed by hand.
- **Trim**: `trim_top.py` prints the layers from the top to ⟨log τ⟩ = +1 (`--table_to`): index, y, ⟨log τ⟩,
  log of the largest τ_Ross in the layer (τ per column, as for the mean), ⟨T⟩, ⟨ee⟩ and dy/dx, with the
  photosphere and the start of the pot marked.
  - It asks for the number of layers to trim (`--ntrim` gives a first guess) and shows old and trimmed ⟨T⟩ and ⟨e⟩ against y and ⟨log τ⟩.
    Without a display, the figure is saved as `trim_preview.png` in the output folder.
  - Then `[y]` confirms, `[n]` asks for another number, `[q]` quits without writing anything.
  - The new mesh spans the old y of layer N down to the old bottom.
- **Interpolation**: PCHIP in y, which is shape-preserving and exact at the old points.
  - ln ρ, ln ee, ln T, px and pz go from ym to ym; py goes from ymdn to ymdn.
  - The ghost zones are copies of the edge layers.
  - New ghost spacing = the old ghost offsets, scaled by the ratio of the edge cells.
- **Running**: run in the activated env (`python ...`), or with `conda run --no-capture-output`. The trim dialogue
  needs the terminal: plain `conda run` does not pass input through.
- **Tests** (t45g50m00 snapshot 00499):
  - re-mesh onto its own mesh (`--mesh file`): the snapshot is reproduced to 2e-6, and sy and the mesh are identical;
  - trimming 15 layers with the `pot` mesh changes mass and energy by 4e-6 and 7e-6, and ⟨T⟩ by ≤ 2e-4.
- **Extend the top** (`extend_top.py`): when the photosphere has moved up towards the top boundary
  (e.g. a giant that expanded after a higher s_bot), layers are added on top before re-meshing:
  ```bash
  python extend_top.py t55g25m40 00 --snap 68 --path <run>/V00 --out <run>/V01
  ```
  - The layers have the top cell spacing, and as many are added as needed for a mean ⟨log τ_Ross⟩ ≤ `LOGTAU_TOP`
    (−6, a module constant) at the new top.
  - Fill: isothermal, column by column (T and velocities of the top layer). The density falls with the pressure
    scale height ⟨P⟩/(⟨ρ⟩ g) of the top layer, and e comes from the (ρ, T) EOS table. g is `gy` from `input.txt`.
  - No confirmation step: `extend_preview.png` (old and added ⟨T⟩, ⟨ρ⟩ and ⟨log τ⟩) is saved in the output folder
    for checking afterwards. The mesh is designed on the extended model with the old number of points. The rest
    is as for the re-mesh.
  - t55g25m40 (s_bot target) V00 snapshot 68: 29 layers, 37.1 Mm (H = 7.3 Mm), ⟨log τ⟩_top −3.04 → −6.00.
    Mass and energy change by 2e-5 and 4e-5 with the `pot` mesh.
- **Limits**: HD snapshots only, one snapshot per file.

## Known caveats (t40g50m00, December 2026)
- **s_bot** = −1.827e8 erg/g/K, while the estimate from neighbouring models (t40g45 + t45g50 − t45g45) is −1.668e8.
  The new model may be too cool at the bottom, giving a Teff below 4000 K.
- **Kink at `logtau_match`**: the reference is still superadiabatic at log τ = 2, so the slope of the applied
  ρ ratio changes at the match point. Sensitivity: match 0.5–2.0 gives s_bot −1.88 to −1.81e8 and
  ebot 7615–7768. There is no blending yet: test-run first.
- **Upper atmosphere**: the applied ρ ratio at log τ = −5 is 0.49, against 0.81 in MARCS. The ratio there comes
  from Stagger's opacities, not from MARCS.
- **Designed mesh for t40** (pot, no dy/dx cap): top 0.71, pot 0.25, bottom 1.92, largest neighbour step 6.2%. t40 is deeper per grid
  point than t45 (138 dx vs 125 dx over 230 points), so its bottom is coarser than the reference (1.35).
- **`yixiao` mesh**: with its own fits the top has dy/dx ≈ 2.3. The `test_run_scale` settings
  (tau_limit=3000, slope_in=0.0172) overshoot the bottom by 0.13 Mm.
- **t55g25m40** (from t55g30m40, pure scaling): s_bot = 4.93e8 relaxed to Teff ≈ 5260 K instead of 5500 K.
  Use `sbot_target`. About 6.9e8 is estimated by interpolating Teff(s_bot) at log g 2.5 between that run and
  grid t50g25m40. With 6.9e8: Δs = 1.17e8 in model B, rbot 38.3 → 25.7, and the model is 40 Mm deeper.
- Only snapshot 00499 is used. Add more to `ref_snaps` when they are available.
