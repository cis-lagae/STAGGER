"""
New mean structure by differential scaling of the reference 3D mean.

1. Two 1D models are built with the Stagger EOS/opacity table and the SAME method:
     A: T(tau) = <T>_ref(tau)                 (reference)
     B: T(tau) = <T>_ref(tau) * T_B/T_A|MARCS (target)
   - log tau <= logtau_match: hydrostatic equilibrium on the tau_Ross scale,
         dP/dtau = g / kappa_R(rho, T),  dy = dtau / alpha_R
   - log tau >  logtau_match: adiabat in y (no 1D extrapolation),
         dln rho/dy = rho g / (Gamma1 P),  de/dy = P/rho dln rho/dy,  dtau/dy = alpha_R
2. The ratios B/A of rho, e and dy/dlog tau are applied to the reference 3D mean on its
   own log tau scale. A = B reproduces the reference exactly, and 3D effects of the
   reference (turbulent pressure, fluctuations) are carried over.
3. Optional bottom-entropy target (cfg.sbot_target): below logtau_match, model B gets an
   extra entropy ds * w(log tau), w rising from 0 at the match to 1 at the bottom. Zone 2 is
   then hydrostatic with a prescribed entropy rise (below it: an adiabat at the new entropy):
         dln rho/dy = (rho g - P_e T ds/dy) / (Gamma1 P),  de/dy = T ds/dy + P/rho dln rho/dy
   with P_e = (dP/de)_rho. ds is found by a secant iteration so that the s_bot of the new
   model equals the target. Model A and the atmosphere are unchanged.
"""
import numpy as np
from scipy.integrate import solve_ivp, cumulative_trapezoid
from scipy.interpolate import interp1d, PchipInterpolator
from eos import UUR, UUL, UUE, UUP, UUG

LN10 = np.log(10.0)
G_SUN = 2.74e4                                            # [cm/s^2]


def build_1d(T_of_logtau, eos, g, logtau_top, logtau_match, logtau_bot, lnr_guess=-20.0,
             ds=0.0, dw_dlogtau=None):
    """
    1D model on a fine log tau grid from logtau_top to logtau_bot (CGS, y [cm], y=0 at tau=1).
    T_of_logtau is used down to logtau_match; below that the model follows an adiabat, or, with
    ds != 0, an entropy rise s = s_match + ds * w(log tau) (dw_dlogtau = dw/dlog tau).
    """
    state = {'lnr': lnr_guess}

    def rho_alpha(lnP, lnT):
        lnr = eos.lnr_from_PT(lnP, lnT, state['lnr'])[0]
        state['lnr'] = lnr
        return lnr, eos.lnalpha_rT(lnr, lnT)[0]

    # --- zone 1: x = ln tau, variables [ln P, y] -------------------------------------------
    def rhs1(x, s):
        tau = np.exp(x)
        lnT = np.log(T_of_logtau(x / LN10))
        lnr, lna = rho_alpha(s[0], lnT)
        return [g * tau * np.exp(lnr - lna - s[0]), tau * np.exp(-lna)]

    x0, x1 = logtau_top * LN10, logtau_match * LN10
    lnT0 = np.log(T_of_logtau(logtau_top))
    lnP = np.log(1e3)
    for _ in range(100):                                  # P_top = g tau_top / kappa
        lnr, lna = rho_alpha(lnP, lnT0)
        lnP_new = np.log(g * np.exp(x0) * np.exp(lnr - lna))
        if abs(lnP_new - lnP) < 1e-12:
            break
        lnP = lnP_new
    z1 = solve_ivp(rhs1, (x0, x1), [lnP, 0.0], rtol=1e-10, atol=1e-12, dense_output=True,
                   max_step=0.05)
    x_1 = np.linspace(x0, x1, 2000)
    lnP_1, y_1 = z1.sol(x_1)
    lnT_1 = np.log(T_of_logtau(x_1 / LN10))
    state['lnr'] = lnr_guess
    lnr_1 = np.array([rho_alpha(p, t)[0] for p, t in zip(lnP_1, lnT_1)])
    lne_1 = eos.lne_rT(lnr_1, lnT_1)

    # --- zone 2: adiabat in y, variables [ln rho, e, tau] ----------------------------------
    def rhs2(y, s):
        lnr, e = s[0], s[1]
        lne = np.log(e)
        P = np.exp(eos.lnP(lnr, lne)[0])
        alpha = np.exp(eos.lnalpha(lnr, lne)[0])
        if ds != 0.0:                                     # prescribed entropy rise ds/dy
            dsdy = ds * dw_dlogtau(np.log10(s[2])) * alpha / (s[2] * LN10)
            TdS = np.exp(eos.lnT(lnr, lne)[0]) * dsdy                   # T ds/dy
            P_e = P / e * eos.dlnP_dlne(lnr, lne)[0]                      # (dP/de)_rho
        else:
            TdS = P_e = 0.0
        dlnr = (np.exp(lnr) * g - P_e * TdS) / (eos.gamma1(lnr, lne)[0] * P)
        return [dlnr, TdS + P * np.exp(-lnr) * dlnr, alpha]

    def reach_bottom(y, s):
        return np.log10(s[2]) - logtau_bot
    reach_bottom.terminal = True

    # depths scale with the pressure scale height ~ 1/g: span and step grow for giants (unchanged for
    # log g >= solar); the event at logtau_bot ends the integration
    scale = max(1.0, G_SUN / g)
    s0 = [lnr_1[-1], np.exp(lne_1[-1]), np.exp(x1)]
    z2 = solve_ivp(rhs2, (y_1[-1], y_1[-1] + 1e11 * scale), s0, rtol=1e-10, atol=[1e-12, 1e-2, 1e-6],
                   events=reach_bottom, dense_output=True, max_step=2e5 * scale)
    if z2.status != 1:
        raise RuntimeError(f'1D adiabat (g = {g:.4g}) stopped at log tau {np.log10(z2.y[2, -1]):.4f} before '
                           f'logtau_bot {logtau_bot:.4f} (solver: {z2.message})')
    y_2 = np.linspace(y_1[-1], z2.t[-1], 2000)[1:]
    lnr_2, e_2, tau_2 = z2.sol(y_2)
    lne_2 = np.log(e_2)

    m = {'logtau': np.concatenate([x_1 / LN10, np.log10(tau_2)]),
         'y': np.concatenate([y_1, y_2]),
         'lnr': np.concatenate([lnr_1, lnr_2]),
         'lne': np.concatenate([lne_1, lne_2])}
    m['lnT'] = eos.lnT(m['lnr'], m['lne'])
    m['lnP'] = eos.lnP(m['lnr'], m['lne'])
    m['nabla_ad'] = eos.nabla_ad(m['lnr'], m['lne'])
    m['nabla'] = np.gradient(m['lnT'], m['lnP'])
    m['y'] -= np.interp(0.0, m['logtau'], m['y'])
    m['logtau_match'] = logtau_match
    return m


def entropy_weight(ref, eos, cfg):
    """
    Shape w(log tau) of the extra entropy below logtau_match, and dw/dlog tau: the reference's
    mean entropy rise below the match, made monotonic and normalised to 0 at the match and 1 at
    the bottom. If the reference has (almost) no rise there, a cosine ramp over cfg.sbot_ramp dex.
    Returns (dw_dlogtau, w on the reference layers, kind).
    """
    lt = ref['logtau']
    s = eos.entropy(np.log(ref['rho'] * UUR), np.log(ref['ee'] * UUE))
    below = lt > cfg.logtau_match
    rise = s[-1] - np.interp(cfg.logtau_match, lt, s)
    if below.sum() >= 4 and rise > 0.05 * np.ptp(s):
        x = np.concatenate([[cfg.logtau_match], lt[below]])
        w = np.maximum.accumulate(np.concatenate([[np.interp(cfg.logtau_match, lt, s)], s[below]]))
        w = (w - w[0]) / (w[-1] - w[0])
        f = PchipInterpolator(x, w, extrapolate=False)
        df = f.derivative()
        kind = 'reference entropy shape'
        def dw(xx):
            return float(df(xx)) if x[0] <= xx <= x[-1] else 0.0
        w_ref = np.where(lt <= x[0], 0.0, np.where(lt >= x[-1], 1.0, np.nan_to_num(f(lt))))
    else:
        x0, h = cfg.logtau_match, cfg.sbot_ramp
        kind = f'cosine ramp over {h} dex'
        def dw(xx):
            return 0.5 * np.pi / h * np.sin(np.pi * (xx - x0) / h) if x0 <= xx <= x0 + h else 0.0
        w_ref = np.clip(0.5 * (1 - np.cos(np.pi * np.clip(lt - x0, 0, h) / h)), 0, 1)
    return dw, w_ref, kind


def _apply_ratios(ref, A, B, eos):
    """Apply the 1D ratios B/A to the reference 3D mean (simulation units)."""
    lt = ref['logtau']

    def on_ref(m, key):
        return interp1d(m['logtau'], m[key], kind='cubic')(lt)

    ln_Rr = on_ref(B, 'lnr') - on_ref(A, 'lnr')
    ln_Re = on_ref(B, 'lne') - on_ref(A, 'lne')
    dydx_A = np.gradient(A['y'], A['logtau'])
    dydx_B = np.gradient(B['y'], B['logtau'])
    R_dy =interp1d(B['logtau'], dydx_B, kind='linear')(lt) / interp1d(A['logtau'], dydx_A, kind='linear')(lt)

    # geometry: dy_new = dy_ref * R_dy (at layer midpoints); the position of tau = 1 is
    # scaled from the reference (which has tau = 1 close to, not exactly at, y = 0)
    dy_ref = np.diff(ref['ym'])
    R_mid = 0.5 * (R_dy[1:] + R_dy[:-1])
    ym = np.concatenate([[0.0], np.cumsum(dy_ref * R_mid)])
    ym += np.interp(0.0, lt, ref['ym']) * np.interp(0.0, lt, R_dy) - np.interp(0.0, lt, ym)

    new = {'ym': ym, 'logtau': lt,
           'rho': ref['rho'] * np.exp(ln_Rr),
           'ee': ref['ee'] * np.exp(ln_Re),
           'R_rho': np.exp(ln_Rr), 'R_e': np.exp(ln_Re), 'R_dy': R_dy,
           'A': A, 'B': B}
    lnr, lne = np.log(new['rho'] * UUR), np.log(new['ee'] * UUE)
    new['tt'] = np.exp(eos.lnT(lnr, lne))
    new['P'] = np.exp(eos.lnP(lnr, lne)) / UUP
    # reference pressure from the EOS at the same (mean) variables, for consistent ratios
    new['P_ref'] = np.exp(eos.lnP(np.log(ref['rho'] * UUR), np.log(ref['ee'] * UUE))) / UUP
    new['s'] = eos.entropy(lnr, lne)
    return new


def sbot_of(new, ref, eos):
    """Entropy of the bottom inflow (rbot, ebot of bottom_values) [erg/g/K]."""
    rbot, ebot = bottom_values(new, ref)
    return eos.entropy(np.log(rbot * UUR), np.log(ebot / rbot * UUE))[0]


def scale_reference(ref, marcs, eos, cfg, tol=1e5, itmax=20):
    """
    New mean structure on the reference layers (simulation units).
    Returns dict with ym, rho, ee, tt, logtau and the two 1D models (A, B).
    With cfg.sbot_target, model B gets the extra entropy ds below logtau_match (see module doc);
    then also ds, sbot_scaled (s_bot of the pure scaling), s_scaled, w and the iteration count.
    """
    lt = ref['logtau']
    T_ref = PchipInterpolator(lt, ref['tt'], extrapolate=True)
    g_A, g_B = 10**cfg.ref_logg, 10**cfg.new_logg
    top, bot = lt[0], lt[-1] + 0.01
    A = build_1d(lambda x: T_ref(x), eos, g_A, top, cfg.logtau_match, bot)

    def make(ds, dw=None):
        B = build_1d(lambda x: T_ref(x) * marcs.fT(x), eos, g_B, top, cfg.logtau_match, bot,
                     ds=ds, dw_dlogtau=dw)
        return _apply_ratios(ref, A, B, eos)

    new = make(0.0)
    new['s_ref'] = eos.entropy(np.log(ref['rho'] * UUR), np.log(ref['ee'] * UUE))
    if cfg.sbot_target is None:
        return new

    s0 = sbot_of(new, ref, eos)
    scaled = new
    dw, w_ref, kind = entropy_weight(ref, eos, cfg)
    # secant on ds: f(ds) = s_bot(ds) - target
    x0, f0 = 0.0, s0 - cfg.sbot_target
    x1 = -f0
    for it in range(1, itmax + 1):
        new = make(x1, dw)
        f1 = sbot_of(new, ref, eos) - cfg.sbot_target
        if abs(f1) < tol:
            break
        x0, f0, x1 = x1, f1, x1 - f1 * (x1 - x0) / (f1 - f0)
    else:
        raise RuntimeError(f's_bot target {cfg.sbot_target:.4e} not reached (last error {f1:.3e})')
    new['s_ref'] = scaled['s_ref']
    new.update(ds=x1, sbot_scaled=s0, sbot_iter=it, s_scaled=scaled['s'], w=w_ref, w_kind=kind)
    return new


def bottom_values(new, ref):
    """rbot, ebot [sim units, ebot per volume] with the reference inflow/mean ratio."""
    rbot = new['rho'][-1] * np.exp(ref['lnrbot'] - ref['lnravbot'])
    eebot = new['ee'][-1] * ref['eebot'] / ref['eeavbot']
    return rbot, eebot * rbot


def time_scale_ratio(new, ref, eos, g_new, g_ref):
    """Ratio new/ref of H_P / c_s ~ sqrt(P/rho)/g at tau = 1 (to scale tsnap, t_bdry)."""
    i = np.argmin(np.abs(new['logtau']))
    return np.sqrt((new['P'][i] / new['rho'][i]) / (new['P_ref'][i] / ref['rho'][i])) * g_ref / g_new
