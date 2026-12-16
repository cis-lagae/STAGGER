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
"""
import numpy as np
from scipy.integrate import solve_ivp, cumulative_trapezoid
from scipy.interpolate import interp1d, PchipInterpolator
from eos import UUR, UUL, UUE, UUP, UUG

LN10 = np.log(10.0)
G_SUN = 2.74e4                                            # [cm/s^2]


def build_1d(T_of_logtau, eos, g, logtau_top, logtau_match, logtau_bot, lnr_guess=-20.0):
    """
    1D model on a fine log tau grid from logtau_top to logtau_bot (CGS, y [cm], y=0 at tau=1).
    T_of_logtau is used down to logtau_match; below that the model follows an adiabat.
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
        dlnr = np.exp(lnr) * g / (eos.gamma1(lnr, lne)[0] * P)
        return [dlnr, P * np.exp(-lnr) * dlnr, np.exp(eos.lnalpha(lnr, lne)[0])]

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


def scale_reference(ref, marcs, eos, cfg):
    """
    New mean structure on the reference layers (simulation units).
    Returns dict with ym, rho, ee, tt, logtau and the two 1D models (A, B).
    """
    lt = ref['logtau']
    T_ref = PchipInterpolator(lt, ref['tt'], extrapolate=True)
    g_A, g_B = 10**cfg.ref_logg, 10**cfg.new_logg
    top, bot = lt[0], lt[-1] + 0.01
    A = build_1d(lambda x: T_ref(x), eos, g_A, top, cfg.logtau_match, bot)
    B = build_1d(lambda x: T_ref(x) * marcs.fT(x), eos, g_B, top, cfg.logtau_match, bot)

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
