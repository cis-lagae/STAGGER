"""
1D MARCS models: temperature ratio B/A on the Rosseland optical depth scale.
"""
import numpy as np
from scipy.interpolate import UnivariateSpline
from read_marcs_mod import read_marcs_model


def load_marcs(path):
    m = read_marcs_model(path)
    return {k: np.asarray(v, dtype=float) for k, v in m.items()}


class MarcsRatio:
    """
    f_T(log tau) = T_B / T_A, a spline in log tau_Ross on the common MARCS grid.
    Outside the MARCS range the ratio is held constant (nearly isothermal at the top;
    the bottom value is only used down to logtau_match <= the deepest MARCS point).
    Ratios of P and rho are kept for diagnostics.
    """
    def __init__(self, path_A, path_B, smooth=0.0):
        self.A, self.B = load_marcs(path_A), load_marcs(path_B)
        x_A, x_B = self.A['log_rosseland_optical_depth'], self.B['log_rosseland_optical_depth']
        if not np.allclose(x_A, x_B):
            raise ValueError('MARCS models are not on the same tau_Ross grid')
        self.x = x_A
        self.lnfT = np.log(self.B['temperature'] / self.A['temperature'])
        self._spl = UnivariateSpline(self.x, self.lnfT, k=3, s=smooth)
        self.fP = self.B['gas_pressure'] / self.A['gas_pressure']
        self.frho = self.B['gas_density'] / self.A['gas_density']

    @property
    def logtau_range(self):
        return self.x[0], self.x[-1]

    def fT(self, logtau):
        x = np.clip(logtau, self.x[0], self.x[-1])
        return np.exp(self._spl(x))
