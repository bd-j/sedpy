.. :changelog:

v0.5.0 (2026-12-18)
----------

Filter projections
^^^^^^^^^^^^^^^^^^

* ``Filter.obj_counts`` (and so ``ab_mag``, ``vega_mag`` and ``getSED`` with a
  list of filters) now chooses the projection method by default
  (``lores=None``): the source spectrum is interpolated onto the filter curve
  when it has fewer points than the curve over the filter's wavelength range,
  and the curve onto the source otherwise.  This fixes errors of up to tens of
  percent for narrow filters on coarsely sampled spectra.  Pass
  ``lores=False`` for the previous default.
* The cached ``solar_ab_mag`` values change accordingly, by up to 0.06 mag for
  JWST narrow bands; ``ab_to_vega`` changes by at most 0.003 mag.
* New ``CoverageWarning``, issued when a source spectrum does not cover the
  wavelengths where a filter transmits (``Filter.trans_range``).  Flux beyond
  the spectrum is still treated as zero.
* ``Filter.obj_counts_lores`` accepts several sources, of shape
  ``(N_source, N_pix)``.
* ``Filter.obj_counts_hires`` is faster: it interpolates the transmission only
  at the source wavelengths within the filter.
* ``rebin`` treats its input as piecewise linear and computes cell averages
  from the cumulative integral, without an N_out by N_in matrix.  It matches
  linear interpolation where the output is finer than the input, and
  conserves the integral where it is coarser.  Output cells are centred on the
  output wavelengths, cells beyond the input are averaged with zero (no longer
  NaN), and the third argument is renamed from ``trans`` to ``flux``.
* ``FilterSet`` puts source spectra (``interp_source``) and transmission curves
  (``Filter.gridify_transmission``) on its wavelength grid with ``rebin``, so
  that features narrower than a grid cell keep their flux.  This makes
  ``get_sed_maggies`` with a ``sourcewave`` about 2x slower.

Updated Filter Curves
^^^^^^^^^^^^^^^^^^^^^

* Gaia curves updated to DR4. (E)DR3 curves are still available as ``'gaia_*_dr3')``. (h/t @pacargile)
* SPHEREX single file curves restored, all curves updated.
* NIRCam updated to v7
* MIRI uopdated to ETC4.0 (h/t @lboogaard)
* Roman per-SCA column numbering fixed
* Fixes for Hipparcos B curve
* Notes for all curves with substantial red or blue leaks, or out of band pedestals (likely noise)

New Filter Curves
^^^^^^^^^^^^^^^^^

* JWST NIRCam narrow bands
* Euclid VIS and NISP curves (h/t @stevet40)

Other Changes
^^^^^^^^^^^^^

* Fourier upsampling in smoothspec for dense output grids (h/t @Nikhil0504)
* Attenuation curves: fix slope in Chavallard attenuation, remove the broken powerlaw curve.


v0.4.1 (2025-09-05)
-------------------

* Deprecation fixes for `numpy.trapz` and `pkg_resources` (h/t @sbruto and @TheSkyentist)

New Filter Curves
^^^^^^^^^^^^^^^^^

* LSST/Rubin Baseline v1.9 *ugrizy*, h/t @stevet40

`Full Changelog <https://github.com/bd-j/sedpy/compare/v0.4.0...v0.4.1>`_


v0.4.0 (2025-03-31)
-------------------

* Add ability to specify a particular column in a transmission data file using ``trans_colname`` keyword (#33)

New Filter Curves
^^^^^^^^^^^^^^^^^

* JWST NIRISS & NIRCam double-wides
* Panstarrs (#29, h/t @awe2)
* BASS & MZLS (h/t @moustakas)
* ROMAN pre-flight as different columns for each chip along with a default signal weighted chip average (#33 h/t C. Zucker)
* SPHEREx post-flight, one transmission file for each band, with channels as different columns (h/t Matt Ashby)


Updated Filter Curves
^^^^^^^^^^^^^^^^^^^^^

* Gaia curves updated to EDR3
* VISTA updates (h/t @stevet40 and @silvanfischbacher)
* Updated NIRCam curves (dated May 2024)



`Full Changelog <https://github.com/bd-j/sedpy/compare/v0.3.2...v0.4.0>`_