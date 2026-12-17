"""
Configuration of the initial-model pipeline (run_new_model.py).

Scales the mean structure of a relaxed reference 3D model (A, e.g. t45g50m00) to the
target parameters (B, e.g. t40g50m00), using the T(tau_Ross) ratio of two 1D MARCS models
in the atmosphere and an adiabat in the convection zone. See README.md for the method.
"""
from dataclasses import dataclass, field
import os

HERE = os.path.dirname(os.path.realpath(__file__))      # this folder (initialising_new_models/)
REPO = os.path.dirname(HERE)                             # repository root (holds convec_tables/)
# Folder with the 3D runs, one subfolder per model: $STAGGER_RUNS if set, else ../../runs_stagger
RUNS = os.environ.get('STAGGER_RUNS', os.path.normpath(os.path.join(REPO, '..', 'runs_stagger')))


@dataclass
class Config:
    # --- reference 3D model (A) ----------------------------------------------------------
    ref_sim: str = 't55g30m40'
    ref_ver: str = '01'
    ref_path: str = os.path.join(RUNS, 't55g30m40')
    ref_snaps: list = field(default_factory=lambda: [298])   # .hav files averaged for the mean
    ref_snap_cube: int = 298                                  # snapshot used by mode='scaled3D'
    ref_teff: float = 5500.0
    ref_logg: float = 3.0

    # --- target model (B) ----------------------------------------------------------------
    new_sim: str = 't55g25m40'
    new_ver: str = '00'
    new_teff: float = 5500.0
    new_logg: float = 2.5

    # --- 1D MARCS models (same tau_Ross grid) --------------------------------------------
    marcs_A: str = f'{HERE}/marcs_models/t55g30m40_marcs.mod'
    marcs_B: str = f'{HERE}/marcs_models/t55g25m40_marcs.mod'

    # --- EOS tables (same composition as the reference run) ------------------------------
    eos_rhoe: str = f'{REPO}/convec_tables/EOSrhoe_AGSS09-4.00a.tab'
    eos_rhot: str = f'{REPO}/convec_tables/EOSrhot_AGSS09-4.00a.tab'

    # --- method ---------------------------------------------------------------------------
    logtau_match: float = 2.0      # above: scaled T(tau) + hydrostatic eq.; below: adiabat
    ratio_smooth: float = 0.0      # smoothing of the MARCS T-ratio spline (0 = interpolating)
    # bottom entropy: None = as given by the scaling; a value [erg/g/K, EOSrhoe table zero point, as in
    # report.txt] raises (or lowers) the entropy of 1D model B below logtau_match so that the new s_bot
    # equals it. The extra entropy follows the shape of the reference's mean entropy rise below
    # logtau_match (fallback: a cosine ramp over sbot_ramp dex). The atmosphere is unchanged.
    sbot_target: float = 6.90e8 #Use None to use automatic scaling!
    sbot_ramp: float = 1.0

    # --- grid -----------------------------------------------------------------------------
    nx: int = 240                  # horizontal points (nx = nz); vertical = reference ny
    mesh_mode: str = 'interactive' # 'interactive' | 'pot' | 'file' | 'yixiao' | 'homologous' | 'uniform'
    sx_new: float = None           # horizontal size [Mm]; None -> scaling relation
    mesh_zero_tau1: bool = True    # shift y so that <tau_Ross>(y = 0) = 1 (Magic+2013)
    # interactive / pot / file (mesh_design.py, mesh_tool.py)
    mesh_min_aspect: float = 0.25  # minimum dy/dx (1:4, Magic+2013)
    mesh_max_aspect: float = None  # optional cap on dy/dx (None = unbounded; giants reach ~3 at the bottom)
    mesh_soft: float = 0.01        # rounding of the node-curve corners [Mm]
    pot_top_frac: float = 0.4      # top node = pot_top_frac * f(bottom) (make_ym.pro: frac_yn0)
    pot_inset: float = 0.1         # pot corners inset from the walls, fraction of the wall distance
    mesh_file: str = None          # mode 'file': mesh_design.npz saved by mesh_tool.py
    # yixiao: arguments of make_new_ym (None = its own fits); yx_dym_highres in units of dx
    yx_tau_limit: float = 1000.0
    yx_dym_highres: float = None
    yx_slope_in: float = None
    yx_intercept_in: float = None
    yx_slope_out: float = None
    yx_intercept_out: float = None

    # --- 3D cube --------------------------------------------------------------------------
    mode: str = 'uniform'          # 'uniform' (mean + T noise, p=0) | 'scaled3D'
    noise_amp: float = 50.0        # [K] rms of the T perturbation at its maximum
    noise_logtau0: float = 0.0     # centre of the Gaussian envelope in log tau_Ross
    noise_width: float = 1.0       # width (sigma) of the envelope in log tau_Ross
    noise_sigma_cells: float = 3.0 # correlation length of the noise [grid cells]
    noise_seed: int = 400

    # --- checks ---------------------------------------------------------------------------
    # rbot, ebot, s_bot of the STAGGER grid models (from their namelists); used for the s_bot / rbot
    # estimate in report.txt (skipped if missing). Override with $STAGGER_SBOT_TABLE.
    sbot_table: str = os.environ.get('STAGGER_SBOT_TABLE', os.path.join(HERE, 'grid_sbot.csv'))

    # --- output ---------------------------------------------------------------------------
    out_dir: str = None            # None -> <HERE>/output/<new_sim>
    make_plots: bool = True

    def __post_init__(self):
        if self.out_dir is None:
            self.out_dir = os.path.join(HERE, 'output', self.new_sim)


def identity_test_config(**kw):
    """Reference -> reference (target = ref_sim, ref_teff, ref_logg; marcs_B = marcs_A):
    must reproduce the reference. Output in output/identity_<ref_sim> unless out_dir is given."""
    c = Config(**{'mesh_mode': 'homologous', 'mesh_zero_tau1': False, **kw})
    c.sbot_target = None
    c.new_sim, c.new_ver, c.new_teff, c.new_logg = c.ref_sim, '99', c.ref_teff, c.ref_logg
    c.marcs_B = c.marcs_A
    if kw.get('out_dir') is None:
        c.out_dir = os.path.join(HERE, 'output', f'identity_{c.ref_sim}')
    return c
