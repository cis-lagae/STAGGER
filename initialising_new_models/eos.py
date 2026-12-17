"""
EOS helpers on top of CEOStab (public_grid_repo/python/EOS/CEOStab.py).

All quantities in CGS: ln rho [g/cm3], ln e [erg/g, per mass], ln T [K], ln P [dyn/cm2],
ln alpha [1/cm] (extinction coefficient, alpha = rho * kappa).

Table variables (Ntbvar = 6, checked on the AGSS09 tables):
    j = 0 ln P_tot, 1 ln alpha_Ross, 2 ln T (rhoe) / ln e (rhot), 3 ln n_e,
        4 ln alpha_Planck, 5 ln alpha_500
    i = 0 value, 1 d/d ln e (rhoe) or d/d ln T (rhot), 2 d/d ln rho
"""
import io, contextlib
import numpy as np
from EOS.CEOStab import CEOStab

# Stagger simulation units (see constants.py)
UUR, UUL, UUT = 1.0e-7, 1.0e8, 1.0e2
UUV = UUL / UUT
UUE = UUV**2                # energy per mass
UUP = UUR * UUV**2          # pressure / energy per volume
UUG = UUL / UUT**2          # gravity


class EOS:
    def __init__(self, rhoe_path, rhot_path):
        with contextlib.redirect_stdout(io.StringIO()):
            self.rhoe = CEOStab(rhoe_path, repair_deriv=False)
            self.rhot = CEOStab(rhot_path, repair_deriv=False)
        for t in (self.rhoe, self.rhot):
            if (t.ul, t.ur, t.ut) != (1.0, 1.0, 1.0):
                raise ValueError('EOS table not in CGS units')

    # ---- (rho, e) table --------------------------------------------------------------------
    def _e(self, lnr, lne, j, i=0):
        return self.rhoe.lookup_eos(np.atleast_1d(lnr), np.atleast_1d(lne), j, i)

    def lnP(self, lnr, lne):      return self._e(lnr, lne, 0)
    def lnT(self, lnr, lne):      return self._e(lnr, lne, 2)
    def lnalpha(self, lnr, lne):  return self._e(lnr, lne, 1)

    def gamma1(self, lnr, lne):
        """Gamma_1 = dlnP/dlnrho|_e + P/(rho e) dlnP/dlne|_rho."""
        lnP = self.lnP(lnr, lne)
        return self._e(lnr, lne, 0, 2) + np.exp(lnP - lnr - lne) * self._e(lnr, lne, 0, 1)

    def dlnP_dlne(self, lnr, lne):
        """(d ln P / d ln e) at constant rho, from the table derivative."""
        return self._e(lnr, lne, 0, 1)

    def entropy(self, lnr, lne):
        """Specific entropy [erg/g/K] from the EOSrhoe table (arbitrary zero point)."""
        with contextlib.redirect_stdout(io.StringIO()):
            return self.rhoe.lookup_entropy(np.atleast_1d(lnr), np.atleast_1d(lne))

    def nabla_ad(self, lnr, lne):
        """dlnT/dlnP at constant entropy (de = P/rho^2 drho)."""
        lnP = self.lnP(lnr, lne)
        f = np.exp(lnP - lnr - lne)                      # d lne / d lnrho along the adiabat
        dT = self._e(lnr, lne, 2, 2) + f * self._e(lnr, lne, 2, 1)
        dP = self._e(lnr, lne, 0, 2) + f * self._e(lnr, lne, 0, 1)
        return dT / dP

    # ---- (rho, T) table --------------------------------------------------------------------
    def _t(self, lnr, lnT, j, i=0):
        return self.rhot.lookup_eos(np.atleast_1d(lnr), np.atleast_1d(lnT), j, i)

    def lne_rT(self, lnr, lnT):     return self._t(lnr, lnT, 2)
    def lnP_rT(self, lnr, lnT):     return self._t(lnr, lnT, 0)
    def lnalpha_rT(self, lnr, lnT): return self._t(lnr, lnT, 1)

    def lnr_from_PT(self, lnP, lnT, lnr_guess, itmax=50, tol=1e-10):
        """Newton inversion of ln P(ln rho, ln T) for ln rho (vectorised)."""
        lnr = np.array(lnr_guess, dtype=float) * np.ones_like(np.atleast_1d(lnP), dtype=float)
        for _ in range(itmax):
            f = self.lnP_rT(lnr, lnT) - lnP
            step = f / self._t(lnr, lnT, 0, 2)
            lnr = lnr - np.clip(step, -1.0, 1.0)
            if np.max(np.abs(step)) < tol:
                return lnr
        raise RuntimeError('lnr_from_PT did not converge')
