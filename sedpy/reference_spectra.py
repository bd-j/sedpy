# -*- coding: utf-8 -*-

"""reference_spectra.py  - load and store Vega and Solar reference spectra.

Units of the reference spectra are AA and erg/s/cm^2/AA
"""

import numpy as np
import os
from importlib.resources import files
try:
    import astropy.io.fits as pyfits
except ImportError:
    import pyfits

__all__ = ["vega", "solar", "sedpydir"]

# ----------
# Load useful reference spectra
# ----------

sedpydir, f = os.path.split(__file__)
sedpydir = sedpydir
try:
    # This is from stsci calspec database ("calspec_ascii_review")
    # C.f. https://ui.adsabs.harvard.edu/abs/2007ASPC..364..315B/abstract
    # C.f. https://ui.adsabs.harvard.edu/abs/2014AJ....147..127B/abstract
    data_files = files('sedpy') / 'data'
    vega_file = str(data_files / 'alpha_lyr_stis_005.fits')
except Exception:
    vega_file = os.path.join(sedpydir, 'data', 'alpha_lyr_stis_005.fits')

# This file should be in AA and erg/s/cm^2/AA
if os.path.isfile(vega_file):
    fits = pyfits.open(vega_file)
    vega = np.column_stack((fits[1].data.field('WAVELENGTH'),
                            fits[1].data.field('FLUX')))
    fits.close()
else:
    raise ValueError('Could not find Vega '
                     'spectrum at {0}'.format(vega_file))

try:
    data_files = files('sedpy') / 'data'
    solar_file = str(data_files / 'sun_kurucz93.fits')
except Exception:
    solar_file = os.path.join(sedpydir, 'data', 'sun_kurucz93.fits')

# conversion to d=10 pc from 1 AU
rat = (1.0 / (3600 * 180 / np.pi * 10))**2.0



def _fill_gaps_loglog(wave, flux, dlnlam=0.004, wave_min=1e4):
    """Add points wherever the spacing of a (positive) spectrum exceeds
    ``1.5 * dlnlam`` at wavelengths above ``wave_min``, interpolating linearly
    in log(flux) vs log(wave).  The original points are kept unchanged.
    """
    lnw = np.log(wave)
    gaps = np.where((np.diff(lnw) > 1.5 * dlnlam) & (wave[:-1] >= wave_min))[0]
    if len(gaps) == 0:
        return wave, flux
    lnw_fill = np.concatenate([np.linspace(lnw[i], lnw[i+1],
                                           int(np.ceil((lnw[i+1] - lnw[i]) / dlnlam)) + 1)[1:-1]
                               for i in gaps])
    sel = wave >= wave_min
    flux_fill = np.exp(np.interp(lnw_fill, lnw[sel], np.log(flux[sel])))
    wave = np.concatenate([wave, np.exp(lnw_fill)])
    flux = np.concatenate([flux, flux_fill])
    order = np.argsort(wave)
    return wave[order], flux[order]


# This file should be in AA and erg/s/cm^2/AA at 1AU
if os.path.isfile(solar_file):
    fits = pyfits.open(solar_file)
    swave = np.array(fits[1].data.field('WAVELENGTH'), dtype=float)
    sflux = np.array(fits[1].data.field('FLUX'), dtype=float) * rat
    fits.close()
    # The model has no flux (NaN) at <= 915AA, below the Lyman limit; treat it
    # as zero so that it cannot propagate into filter projections.
    sflux[~np.isfinite(sflux)] = 0.0
    # Beyond 100200AA the model grid jumps to 200000AA and then steps by
    # 200000AA, which linear interpolation (and trapezoidal integration)
    # cannot follow.  The spectrum there is very close to a lambda^-4 power
    # law, so fill the gaps in log-log at the spacing of the rest of the IR grid.
    swave, sflux = _fill_gaps_loglog(swave, sflux, dlnlam=0.004, wave_min=1e5)
    solar = np.column_stack((swave, sflux))
else:
    raise ValueError('Could not find Solar '
                     'spectrum at {0}'.format(solar_file))
