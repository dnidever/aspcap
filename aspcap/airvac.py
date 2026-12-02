"""Air and vacuum wavelengths (Ciddor 1996), as in Doppler and the IDL Astronomy Library."""

import numpy as np


def _index(wave_vac):
    sigma2 = (1e4 / wave_vac) ** 2
    return 1.0 + 5.792105e-2 / (238.0185 - sigma2) + 1.67917e-3 / (57.362 - sigma2)


def vactoair(wave):
    """Vacuum to air wavelengths in Angstrom. Values below 2000 A are unchanged."""
    wave = np.asarray(wave, float)
    safe = np.where(wave >= 2000, wave, 5000.0)
    return np.where(wave >= 2000, wave / _index(safe), wave)


def airtovac(wave, iterations=3):
    """Air to vacuum wavelengths in Angstrom. Values below 2000 A are unchanged."""
    wave = np.asarray(wave, float)
    out = np.where(wave >= 2000, wave, 5000.0)
    for _ in range(iterations):
        out = np.where(wave >= 2000, wave, 5000.0) * _index(out)
    return np.where(wave >= 2000, out, wave)
