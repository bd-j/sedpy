# -*- coding: utf-8 -*-

"""observate.py - Python module for storing filter information and tools for
projecting spectra onto filters.  Also includes tools for convolving spectra.

Assumed input units are erg/s/cm^2/AA and AA
"""

import numpy as np
try:
    from numpy import trapezoid
except(ImportError):
    from numpy import trapz as trapezoid

import os
import warnings
from importlib.resources import files
from .reference_spectra import vega, solar, sedpydir


__all__ = ["Filter", "FilterSet",
           "load_filters", "list_available_filters", "getSED",
           "air2vac", "vac2air", "Lbol", "rebin", "CoverageWarning"]


lightspeed = 2.998e18  # AA/s


class CoverageWarning(UserWarning):
    """Issued when a source spectrum does not cover the full wavelength range
    over which a filter transmits.  The flux outside the spectrum is then
    treated as zero, so the projection is truncated."""
    pass


class Filter(object):
    r"""This class operates on filter transmission files.  It reads simple
    2-column ascii files containing filter transmission curves. It caches a
    number of useful filter quantities.  Methods are provided to project a
    source spectrum onto the filter and return the magnitude, AB or Vega.

    Parameters
    ----------
    kname : string (default: 'sdss_r0')
        The kcorrect style name of the filter, excluing '.par',
        e.g. sdss_r0.

    nick : string (optional)
        A nickname to associate with the filter.

    directory : string (optional)
        The path to the directory containing the filter file.  If not given
        then the sedpy/data/filters/ directory will be searched.

    trans_colnum : int or None (default, None)
        Column from which to pull the transmission, starting with 1. Will attempt
        to update the filter name with the column name.

    data: None or tuple of ndarray (optional, default None)
        If provided, a 2-tuple of ndarrays giving wavelength (AA) and
        transmission (detector signal per photon).

    dlnlam : float (optional)
        If given, interpolate the transmission curve onto a grid in
        :math:`\ln(\lambda)` with this spacing (and begining at ``wmin``)

    wmin : float (optional, default 100.)
        If ``dlnlam`` is supplied then ``wmin`` gives the minimum wavelength
        (in Angstroms) for the grid.

    min_trans : float (optional, default 1e-5)
        The minimum transmission value (as fraction of the maximum transmission
        value) to consider as a useful positive value.  Useful for curves that
        have extremely low amplitude components far from the main part of the
        filter when speed is more important than accuracy.
    """
    ab_gnu = 3.631e-20  # AB reference spctrum in erg/s/cm^2/Hz
    npts = 0

    def __init__(self, kname='sdss_r0', nick=None,
                 directory=None, trans_colname=None, data=None,
                 dlnlam=None, wmin=1e2, min_trans=1e-5,  **extras):
        """Read in the filter data, calculate and cache some properties of the
        filters.
        """
        self.name = kname
        if nick is None:
            self.nick = kname
        else:
            self.nick = nick

        self.min_trans = min_trans
        self.trans_colname = trans_colname

        if directory is None:
            loc = os.path.join('data', 'filters', kname + '.par')
            try:
                data_files = files('sedpy') / 'data' / 'filters'
                self.filename = str(data_files / (kname + '.par'))
            except Exception:
                self.filename = os.path.join(sedpydir, loc)
        else:
            self.filename = os.path.join(directory, kname+'.par')

        # Load wave, trans directly from data arrays
        if data is not None:
            wave, trans = data
            self._process_filter_data(wave, trans)
            self.filename = None

        if isinstance(self.filename, str):
            if not os.path.isfile(self.filename):
                raise ValueError('Filter transmission file {0} does '
                                 'not exist!'.format(self.filename))
            self.load_filter(self.filename)
        elif isinstance(self.filename, type(None)):
            pass
        else:
            msg = "{} of type {} is not a valid transmission file name: check your string types?"
            raise TypeError(msg.format(self.filename, type(self.filename)))

        if dlnlam is not None:
            self.gridify_transmission(dlnlam, wmin=wmin)

        self.get_properties()

    def __repr__(self):
        return '{}({})'.format(self.__class__, self.name)

    def load_filter(self, filename):
        """Read a filter in simple two column ascii format and populate the
        wavelength and transmission arrays.  The first column is wavelength in
        AA and the second column is transmission (detector signal per photon)

        Parameters
        ----------
        filename : string
            The fully qualified path and filename of the file that contains the
            filter transmission.
        """
        if self.trans_colname is None:
            # basic
            wave, trans = np.genfromtxt(filename, usecols=(0, 1), unpack=True)
        else:
            # get colnum from colname
            with open(filename, "r") as f:
                line = "#"
                while (line[0] in "#\n"):
                    cols = line[1:].split()
                    line = f.readline()
            try:
                colnum = cols.index(self.trans_colname)
            except:
                print(f"{self.trans_colname} not in {cols}")
                raise
            wave, trans = np.genfromtxt(filename, usecols=(0, colnum), unpack=True)

            self.name = f"{self.name}_{self.trans_colname}"
            self.nick = f"{self.nick}_{self.trans_colname}"

        # Clean negatives, NaNs, and Infs, then sort, then store
        self._process_filter_data(wave, trans)

    @property
    def transmission(self):
        return self._transmission

    @property
    def wavelength(self):
        return self._wavelength

    def _process_filter_data(self, wave, trans):
        """Clean up transmission data and assign to attributes.

        Parameters
        ----------
        wave : ndarray of shape ``(N_wave)``
            Wavelength, in Angstroms, of the transmission curve

        trans : ndarray of shape ``(N_wave)``
            Filter transmission at the wavelengths corresponding to ``wave``
        """
        ind = np.isfinite(trans) & (trans >= 0.0)
        order = wave[ind].argsort()
        self.npts = ind.sum()
        self._wavelength = wave[ind][order]
        self._transmission = trans[ind][order]
        self._remove_extra_zeros(self.min_trans)

    def _remove_extra_zeros(self, min_trans=0):
        """Remove extra leading or trailing zero transmission points.  This
        leaves one zero before (after) the first (last) non-zero transmission
        point, if they were present in the original transmission function.

        Parameters
        ----------
        min_trans : float (optional, default: 1e-5)
            Defines zero, in terms of fraction of the maximum transmission.
        """
        v = np.argwhere(self.transmission > (self.transmission.max() * min_trans))
        inds = slice(max(v.min() - 1, 0), min(v.max() + 2, len(self.transmission)))
        self._wavelength = self._wavelength[inds]
        self._transmission = self._transmission[inds]
        self.npts = len(self.wavelength)
        self._set_trans_range()

    def _set_trans_range(self):
        """Store, as ``trans_range``, the wavelength range over which the
        transmission exceeds ``min_trans`` times its maximum.  A source
        spectrum must cover this range to fill the filter.
        """
        t = self._transmission
        v = np.flatnonzero(t > t.max() * self.min_trans)
        self.trans_range = (self._wavelength[v[0]], self._wavelength[v[-1]])

    def _band_slice(self, sourcewave):
        """Indices ``i0, i1`` such that ``sourcewave[i0:i1]`` holds every
        source point within the wavelength range of the filter curve, plus the
        nearest point beyond it on either side (where there is one).  Costs
        two binary searches.
        """
        i0 = max(np.searchsorted(sourcewave, self._wavelength[0], side="left") - 1, 0)
        i1 = min(np.searchsorted(sourcewave, self._wavelength[-1], side="right") + 1,
                 len(sourcewave))
        return i0, i1

    def _check_coverage(self, sourcewave):
        """Warn (with a `CoverageWarning`) if the source spectrum does not
        cover ``trans_range``.
        """
        lo, hi = self.trans_range
        if (sourcewave[0] > lo) or (sourcewave[-1] < hi):
            msg = (f"The source spectrum ({sourcewave[0]:.6g}-{sourcewave[-1]:.6g} AA) "
                   f"does not cover the transmission of filter {self.name} "
                   f"({lo:.6g}-{hi:.6g} AA); flux beyond the spectrum is treated as zero.")
            warnings.warn(msg, CoverageWarning, stacklevel=3)

    def gridify_transmission(self, dlnlam, wmin=1e2):
        """Place the transmission function on a regular grid in lnlam
        (angstroms) defined by a lam_min and dlnlam.  Note that only the
        non-zero values of the transmission on this grid stored.  The indices
        corresponding to these values are stored as the `inds` attribute (a
        slice object). (with possibly a zero at either end.)

        The transmission is placed on the grid with :py:func:`rebin`, so it
        is interpolated where the grid is finer than the transmission curve
        and averaged (preserving its integral) where the grid is coarser.

        Parameters
        ----------
        dlnlam : float
            The spacing in ln-lambda of the regular wavelength grid onto which
            the filter is to be placed.

        wmin : float (optional, default: 100)
            The starting wavelength (Angstroms) for the regular grid.
        """
        # find min and max of the filter in a global wavelength grid given by
        # wmin, wmax, and dlnlam
        ind_min = int(np.floor((np.log(self.wavelength.min()) - np.log(wmin)) / dlnlam))
        ind_max = int(np.ceil((np.log(self.wavelength.max()) - np.log(wmin)) / dlnlam))
        # Global grid points ind_min through ind_max *inclusive*, so that the
        # filter is bracketed and every point lies exactly on the global grid
        lnlam = np.log(wmin) + np.arange(ind_min, ind_max + 1) * dlnlam
        lam = np.exp(lnlam)
        trans = rebin(lam, self.wavelength, self.transmission)

        self.wmin = wmin
        self.dlnlam = dlnlam
        self.inds = slice(ind_min, ind_max + 1)
        self._wavelength = lam
        self._transmission = trans
        self.dwave = np.gradient(lam)
        self._set_trans_range()

    def get_properties(self):
        """Determine and store a number of properties of the filter and store
        them in the object.  These properties include several 'effective'
        wavelength definitions and several width definitions, as well as the
        in-band absolute AB solar magnitude, the Vega and AB reference
        zero-point detector signal, and the conversion between AB and Vega
        magnitudes.

        See Fukugita et al. (1996) AJ 111, 1748 for discussion and definition
        of many of these quantities.
        """
        # Calculate some useful integrals
        i0 = trapezoid(self.transmission * np.log(self.wavelength),
                      np.log(self.wavelength))
        i1 = trapezoid(self.transmission,
                      np.log(self.wavelength))
        i2 = trapezoid(self.transmission * self.wavelength,
                      self.wavelength)
        i3 = trapezoid(self.transmission,
                      self.wavelength)

        tmax = self.transmission.max()
        self.wave_effective = np.exp(i0 / i1)
        self.wave_pivot = np.sqrt(i2 / i1)
        self.wave_mean = self.wave_effective
        self.wave_average = i2 / i3
        self.rectangular_width = i3 / tmax

        wpeak = self.wavelength[np.argmax(self.transmission)]
        sel = (self.wavelength < wpeak) & (self.transmission < 0.5 * tmax)
        bind = np.argmax(self.wavelength[sel])
        self.blue_edge = self.wavelength[sel][bind]
        sel = (self.wavelength > wpeak) & (self.transmission < 0.5 * tmax)
        rind = np.argmin(self.wavelength[sel])
        self.red_edge = self.wavelength[sel][rind]

        i4 = trapezoid(self.transmission *
                      (np.log(self.wavelength / self.wave_effective))**2.0,
                      np.log(self.wavelength))
        self.gauss_width = (i4 / i1)**(0.5)
        self.effective_width = (2.0 * np.sqrt(2. * np.log(2.)) *
                                self.gauss_width *
                                self.wave_effective)
        # self.norm  = trapezoid(transmission,wavelength)

        # Get zero points and AB to Vega conversion
        self.ab_zero_counts = self.obj_counts(self.wavelength,
                                              self.ab_gnu * lightspeed /
                                              self.wavelength**2)
        # If blue enough get AB mag of vega
        if self.wave_mean < 1e6:
            self.vega_zero_counts = self.obj_counts(vega[:, 0], vega[:, 1])
            self._ab_to_vega = -2.5 * np.log10(self.ab_zero_counts /
                                               self.vega_zero_counts)
        else:
            self.vega_zero_counts = float('NaN')
            self._ab_to_vega = float('NaN')
        # If blue enough get absolute solar magnitude
        if self.wave_mean < 1e5:
            self.solar_ab_mag = self.ab_mag(solar[:,0], solar[:,1])
        else:
            self.solar_ab_mag = float('NaN')

    @property
    def ab_to_vega(self):
        """The conversion from AB to Vega systems for this filter.  It has the
        sense

        :math:`m_{Vega} = m_{AB} + Filter().ab_to_vega`
        """
        return self._ab_to_vega

    def display(self, normalize=False, ax=None):
        """Plot the filter transmission curve
        """
        if self.npts > 0:
            if ax is None:
                import matplotlib.pyplot as pl
                _, ax = pl.subplots()
                ax.set_title(self.nick)
            if normalize:
                ax.plot(self.wavelength, self.transmission / self.transmission.max())
            else:
                ax.plot(self.wavelength, self.transmission)
            return ax

    def obj_counts_hires(self, sourcewave, sourceflux, sourceflux_unc=0):
        """Project source spectrum onto filter and return the detector signal.
        The filter transmission is interpolated onto the source wavelengths,
        and the product is integrated on the source wavelength grid.  This is
        appropriate when the source is sampled more finely than the filter
        curve.

        Parameters
        ----------
        sourcewave : ndarray of shape ``(N_pix,)``
            Spectrum wavelength (in Angstroms). Must be monotonic increasing.

        sourceflux : ndarray of shape ``(N_source, N_pix)``
            Associated flux (assumed to be in erg/s/cm^2/AA)

        Returns
        -------
        counts : ndarray of shape ``(N_source,)``
            Detector signal(s).
        """
        assert sourcewave[1] > sourcewave[0], "``sourcewave`` not in ascending order."
        self._check_coverage(sourcewave)
        i0, i1 = self._band_slice(sourcewave)
        return self._counts_hires(sourcewave, sourceflux, i0, i1, sourceflux_unc)

    def _counts_hires(self, sourcewave, sourceflux, i0, i1, sourceflux_unc=0):
        """``obj_counts_hires`` for the source points ``i0:i1`` (from
        ``_band_slice``), outside of which the transmission is zero.
        """
        sw = sourcewave[i0:i1]
        # Interpolate filter transmission to source spectrum
        newtrans = np.interp(sw, self._wavelength, self._transmission,
                             left=0., right=0.)

        # Integrate lambda*f_lambda*R
        positive = np.flatnonzero(newtrans > 0.)
        if len(positive) == 0:
            return float('NaN')
        lo = max(positive[0] - 1, 0)
        hi = min(positive[-1] + 2, len(sw))
        flux = np.asarray(sourceflux)[..., i0 + lo:i0 + hi]
        counts = trapezoid(sw[lo:hi] * newtrans[lo:hi] * flux, sw[lo:hi], axis=-1)
        return np.squeeze(counts)

    def obj_counts_lores(self, sourcewave, sourceflux, sourceflux_unc=0):
        """Project source spectrum onto filter and return the detector
        signal. This method differs from ``obj_counts_hires`` in that the
        source spectrum is interpolated onto the transmission spectrum instead
        of vice-versa, which is necessary with the source spectrum does not
        adequately sample features in the transmission spectrum.

        Parameters
        ----------
        sourcewave : ndarray of shape ``(N_pix,)``
            Spectrum wavelength (in Angstroms). Must be monotonic increasing.

        sourceflux : ndarray of shape ``(N_source, N_pix)``
            Associated flux (assumed to be in erg/s/cm^2/AA)

        Returns
        -------
        counts : ndarray of shape ``(N_source,)``
            Detector signal(s).  NaN for a source whose interpolated flux is
            nowhere positive within the filter (for several sources: that has
            no positive flux at the source points that contribute).
        """
        assert sourcewave[1] > sourcewave[0], "``sourcewave`` not in ascending order."
        self._check_coverage(sourcewave)
        i0, i1 = self._band_slice(sourcewave)
        return self._counts_lores(sourcewave, sourceflux, i0, i1, sourceflux_unc)

    def _counts_lores(self, sourcewave, sourceflux, i0, i1, sourceflux_unc=0):
        """``obj_counts_lores`` for the source points ``i0:i1`` (from
        ``_band_slice``), which bracket the filter curve.
        """
        sw = sourcewave[i0:i1]
        flux = np.asarray(sourceflux)[..., i0:i1]
        fw, ft = self._wavelength, self._transmission
        if len(sw) < 2:
            # no overlap between the source and the filter
            nan = np.full(flux.shape[:-1], np.nan)
            return float('NaN') if nan.ndim == 0 else np.squeeze(nan)

        if flux.ndim == 1:
            # Interpolate source spectrum to filter transmission
            newflux = np.interp(fw, sw, flux, left=0., right=0.)
            # Integrate lambda*f_lambda*R
            if True in (newflux > 0.):
                counts = trapezoid(fw * ft * newflux, fw)
                return np.squeeze(counts)
            return float('NaN')

        # Several sources: the same interpolation and trapezoid integral,
        # folded into one weight per source point, so that the counts for all
        # sources are a single matrix-vector product.
        j = np.clip(np.searchsorted(sw, fw, side="right") - 1, 0, len(sw) - 2)
        w = (fw - sw[j]) / (sw[j + 1] - sw[j])
        dfw = np.diff(fw)
        q = np.zeros(len(fw))
        q[:-1] += 0.5 * dfw
        q[1:] += 0.5 * dfw
        c = q * fw * ft * ((fw >= sw[0]) & (fw <= sw[-1]))
        weights = (np.bincount(j, c * (1 - w), minlength=len(sw)) +
                   np.bincount(j + 1, c * w, minlength=len(sw)))
        counts = flux @ weights
        # NaN for a source with no positive flux at the points that contribute
        valid = np.any(flux[..., weights > 0] > 0., axis=-1)
        return np.squeeze(np.where(valid, counts, np.nan))

    def obj_counts_grid(self, sourceflux, source_offset=None):
        """Project source spectrum onto filter and return the detector
        signal. This method differs from ``obj_counts_*res`` in that the source
        spectrum is assumed to be interpolated onto a logarithmic grid in
        lambda with spacing and minimum wavelength given by `dlnlam` and `wmin`
        filter attributes.

        Parameters
        ----------
        sourceflux : ndarray of shape ``(N_source, N_pix)``
            Source flux (assumed to be in erg/s/cm^2/AA) assumed to be on the
            logarithmic grid defined by ``wmin`` and ``dlnlam``, with wavelength
            ascending.

        source_offset : int (optional)
            The (hypothetical) element of the sourceflux array corresponding to
            observed frame wavelength of ``wmin``.  Should be negative if the first
            element of sourcewave corresponds to a wavelength > wmin.

        Returns
        -------
        counts : ndarray of shape ``(N_source,)``
            Detector signal(s).
        """
        # Note that redshifting can also be incorporated using negative `source_offset`,
        # modulo factors of (1+z).  I think.

        if source_offset is None:
            valid = self.inds
        else:
            valid = slice(self.inds.start + source_offset,
                          self.inds.stop + source_offset)
        counts = np.sum(sourceflux[..., valid] * self.transmission *
                        self.wavelength * self.dwave, axis=-1)
        return np.squeeze(counts)

    def obj_counts(self, sourcewave, sourceflux, lores=None, gridded=False, **extras):
        """Project a spectrum onto a filter and return the detector signal.
        This method uses the keywords `lores` and `gridded` to choose between
        the various projection algorithms.  By default it chooses between
        ``obj_counts_hires`` and ``obj_counts_lores`` by which of the source
        and the filter curve is sampled more densely within the filter.

        A `CoverageWarning` is issued if the source spectrum does not cover the
        wavelength range over which the filter transmits (``trans_range``).

        Parameters
        ----------
        sourcewave : ndarray of shape ``(N_pix,)``
            Spectrum wavelength (in Angstroms). Must be monotonic increasing.

        sourceflux : ndarray of shape ``(N_source, N_pix)``
            Associated flux (assumed to be in erg/s/cm^2/AA)

        lores : bool or None (optional, default: None)
            If True, interpolate the source spectrum onto the wavelength grid
            of the filter transmission curve (``obj_counts_lores``).  If
            False, interpolate the transmission curve onto the source
            wavelengths (``obj_counts_hires``).  If None, use
            ``obj_counts_lores`` when the source has fewer points than the
            filter curve over the range of the filter curve (counting the
            nearest source point beyond each end), so that the more coarsely
            sampled of the two is always the one interpolated.

        gridded : bool (optional, default: False)
            Switch to accomplish the filter projection via simple sums.  This
            can be faster, but assumes the sourcewave and sourceflux are on a
            logarithmic wavelength grid given by the dlnlam and wmin attributes
            of the Filter object.

        Returns
        -------
        counts : ndarray of shape ``(N_source,)``
            Detector signal(s).

        """
        if gridded:
            return self.obj_counts_grid(sourceflux, **extras)

        assert sourcewave[1] > sourcewave[0], "``sourcewave`` not in ascending order."
        self._check_coverage(sourcewave)
        i0, i1 = self._band_slice(sourcewave)
        if lores is None:
            lores = (i1 - i0) < len(self._wavelength)
        if lores:
            return self._counts_lores(sourcewave, sourceflux, i0, i1, **extras)
        return self._counts_hires(sourcewave, sourceflux, i0, i1, **extras)

    def ab_mag(self, sourcewave, sourceflux, **extras):
        """Project source spectrum onto filter and return the AB magnitude.

        Parameters
        ----------
        sourcewave : ndarray of shape ``(N_pix,)``
            Spectrum wavelength (in Angstroms). Must be monotonic increasing.

        sourceflux : ndarray of shape ``(N_source, N_pix)``
            Associated flux (assumed to be in erg/s/cm^2/AA)

        Returns
        -------
        mag : float or ndarray of shape ``(N_source,)``
            AB magnitude of the source(s).
        """
        counts = self.obj_counts(sourcewave, sourceflux, **extras)
        return -2.5 * np.log10(counts / self.ab_zero_counts)

    def vega_mag(self, sourcewave, sourceflux, **extras):
        """Project source spectrum onto filter and return the Vega magnitude.

        Parameters
        ----------
        sourcewave : ndarray of shape ``(N_pix,)``
            Spectrum wavelength (in Angstroms). Must be monotonic increasing.

        sourceflux : ndarray of shape ``(N_source, N_pix)``
            Associated flux (assumed to be in erg/s/cm^2/AA)

        Returns
        -------
        mag : float or ndarray of shape ``(N_source,)``
            Vega magnitude of the source(s).
        """
        counts = self.obj_counts(sourcewave, sourceflux, **extras)
        return -2.5 * np.log10(counts / self.vega_zero_counts)


class FilterSet(object):
    """
    A class representing a set of filters, and enabling fast projections of
    sources onto these filters via pre-computation, caching, and a global
    wavelength array.
    """

    def __init__(self, filterlist, wmin=None, dlnlam=None,
                 **loading_kwargs):
        """
        Parameters
        ----------
        filterlist : list of strings
            The filters to include in this set, in order

        wmin : float
            Minimum wavelength (AA) for the wavelength grid for the FilterSet

        dlnlam : float
            logarithmic spacing for the wavelength grid of the FilterSet
        """
        self.filternames = filterlist
        native = load_filters(self.filternames, **loading_kwargs)
        self._set_filters(native, wmin=wmin, dlnlam=dlnlam, **loading_kwargs)
        self._build_super_trans()

    def __len__(self):
        return len(self.filternames)

    def _set_filters(self, native, wmin=None, wmax=None, dlnlam=None,
                     **loading_kwargs):
        """Set the filters and the wavelength grid

        native : list of Filter() instances
            The Filter objects that will be part of this FilterSet, including
            their native transmission
        """
        # get the wavelength grid parameters
        self.dlnlam_native = np.array([np.diff(np.log(f.wavelength)).min()
                                       for f in native])
        if dlnlam is None:
            dlnlam = min(self.dlnlam_native.min(), 1e-3)
        if wmin is None:
            wmin = np.min([f.wavelength.min() for f in native])
        if wmax is None:
            wmax = np.max([f.wavelength.max() for f in native])
        self.wmin = wmin
        self.wmax = np.exp(np.log(wmax) + dlnlam)
        self.dlnlam = dlnlam

        # Build the wavelength grid.  Use an explicit point count, computed
        # the same way as the last index in Filter.gridify_transmission, so
        # the grid always holds the reddest filter's last (bracketing) point.
        nlam = int(np.ceil((np.log(wmax) - np.log(self.wmin)) / self.dlnlam)) + 1
        self.lnlam = np.log(self.wmin) + np.arange(nlam) * self.dlnlam
        self.lam = np.exp(self.lnlam)

        # build the filters on that grid
        self.filters = load_filters(self.filternames, wmin=self.wmin,
                                    dlnlam=self.dlnlam, **loading_kwargs)
        # wavelength range that a source must cover to fill each filter,
        # from the native transmission curves
        self.trans_range = np.array([f.trans_range for f in native])

    def _build_super_trans(self):
        r"""Build the global gridded transmission array. Populates FilterSet.trans, which
        is an array of shape (nfilters, nlam) giving :math:`T\times \lambda \times
        d\lambda / Z` where `T` is the detector signal per photon and `Z` is the
        detector signal for a 1 maggie source
        """
        # TODO: investigate using arrays that cover different wavelength
        # intervals (but same number of elements) for each filter. Then when
        # integrating (with dot or vectorized trapezoid) the source spectrum must be
        # offset for each filter. This would remove the vast majority of zeros

        ab_counts = np.array([f.ab_zero_counts for f in self.filters])

        self.trans = np.zeros([len(self.filters), len(self.lam)])
        for j, f in enumerate(self.filters):
            dwave = np.gradient(self.lam[f.inds])
            self.trans[j, f.inds] = f.transmission[:] * f.wavelength[:] * dwave / ab_counts[j]

        # this is for the numba unequal inmplementation
        self.trans_list = [self.trans[j, f.inds] for j, f in enumerate(self.filters)]
        self.frange = np.array([(f.inds.start, f.inds.stop) for f in self.filters])

    def interp_source(self, inwave, sourceflux):
        """Rebin spectra onto the global wavelength grid, with
        :py:func:`rebin`.  Where the source is sampled more coarsely than the
        grid this is linear interpolation; where it is sampled more finely,
        each grid point gets the average of the source over its grid cell, so
        that features narrower than a cell (e.g. emission lines) keep their
        flux instead of being point-sampled.

        A `CoverageWarning` is issued if the spectrum does not cover the
        wavelength range over which any of the filters transmits.

        Parameters
        ----------
        inwave : ndarray of shape ``(N_pix,)``
            Input wavelength (Angstroms)

        sourceflux : ndarray of shape ``(N_source, N_pix)``
            Input source fluxes at the wavelengths given by `inwave`

        Returns
        -------
        flux : ndarray of shape ``(N_pix,)`` or ``(N_pix, N_source)``
           Rebinned flux. Note the transpose relative to input if ``N_source > 1``
        """
        lo, hi = self.trans_range.T
        short = (inwave[0] > lo) | (inwave[-1] < hi)
        if np.any(short):
            names = ", ".join(np.array(self.filternames)[short])
            msg = (f"The source spectrum ({inwave[0]:.6g}-{inwave[-1]:.6g} AA) does not "
                   f"cover the transmission of filter(s) {names}; flux beyond the "
                   "spectrum is treated as zero.")
            warnings.warn(msg, CoverageWarning, stacklevel=3)
        flux = rebin(self.lam, inwave, np.atleast_2d(sourceflux))
        return np.squeeze(flux.T)

    def get_sed_maggies(self, sourceflux, sourcewave=None):
        """Compute the flux in maggies of the source through the given filters.

        Parameters
        ----------
        sourceflux : ndarray of shape ``(N_source, N_pix)``
            Source flux (assumed to be in erg/s/cm^2/AA)

        sourcewave: ndarray (optional)
            If supplied, the wavelength in Angstroms.  Otherwise it is assumed
            to be on the same wavelength grid as FilterSet.lam, saving the cost
            of an interpolation.

        Returns
        -------
        maggies : ndarray of shape ``(N_filter,)`` or ``(N_source, N_filter)``
            The flux (in maggies) of the sources through the filters.
        """
        if sourcewave is not None:
            flux = self.interp_source(sourcewave, sourceflux)
        else:
            flux = sourceflux.T
            assert len(flux) == len(self.lam)
        maggies = np.dot(self.trans, flux)

        return maggies.T

    def _build_trans_chunks(self):
        # NOTE: For USE WITH vectorized TRAPZ
        ab_counts = np.array([f.ab_zero_counts for f in self.filters])
        self.fstart = np.array([f.inds.start for f in self.filters])
        self.fstop = np.array([f.inds.stop for f in self.filters])
        self.nf = self.fstop - self.fstart
        nmax = self.nf.max()

        # Build an index array in lnlam of shape (nfilter, nmax).  Each filter
        # gets a window of nmax grid points that contains the whole filter.
        # The window starts at the filter's first point, unless that would run
        # past the red end of the grid, in which case it is moved blueward.
        wstart = np.minimum(self.fstart, len(self.lam) - nmax)
        self.finds = wstart[:, None] + np.arange(nmax)

        # fill the transmission arrays, zero padding each filter within its
        # window.  Note this is T \times \lambda, but *not* times dw
        self.trans_dw = np.zeros([len(self.filters), nmax])
        for j, f in enumerate(self.filters):
            t = f.transmission[:] * f.wavelength[:] / ab_counts[j]
            offset = self.fstart[j] - wstart[j]
            self.trans_dw[j, offset:offset + self.nf[j]] = t

    def get_sed_maggies_trapz(self, sourceflux, sourcewave=None):
        """Use vectorized trapz to project filters.  This can be
        slower than the default get_sed_maggies.  Only a single source
        spectrum is supported.
        """
        # NOTE: THIS IS SLOWER THAN GET_SED_MAGGIES
        if not hasattr(self, "trans_dw"):
            self._build_trans_chunks()
        if sourcewave is not None:
            flux = self.interp_source(sourcewave, sourceflux)
        else:
            assert len(sourceflux) == len(self.lam)
            flux = sourceflux
        y = self.trans_dw * flux[self.finds]
        x = self.lam[self.finds]
        maggies = trapezoid(y, x, axis=-1)
        return maggies

    def get_sed_maggies_numba(self, sourceflux, sourcewave=None):
        if sourcewave is not None:
            source = self.interp_source(sourcewave, sourceflux)
        else:
            source = sourceflux

        # Allow for uneven transmission curve vectors
        maggies = _project_filters_fast(len(self), self.frange, self.trans_list, source)

        return maggies

try:
    import numba
    @numba.njit
    def _project_filters_fast(nfilt, filter_inds,
                              trans_list, source_vector):
        maggies = np.empty(nfilt)
        for i in range(nfilt):
            start, stop = filter_inds[i]
            source = source_vector[start:stop]
            maggies[i] = np.sum(trans_list[i] * source)
        return maggies

    #assert _project_filters_fast.nopython_signatures

except(ImportError):
    def _project_filters_fast(nfilt, filter_inds,
                              trans_list, source_vector):
        raise ImportError("Could not import numba")

# ------------
# Useful utilities
# -------------


def rebin(outwave, wave, flux):
    """Rebin a sampled function onto new wavelengths, preserving its integral.

    The input is taken to be the piecewise linear function through the points
    ``(wave, flux)``, and zero outside ``wave[0]`` to ``wave[-1]``.  Each
    output value is the average of that function over the output cell centred
    on it.  Cell edges are the midpoints between output wavelengths; the first
    and last cells are symmetric about their output wavelength.

    The averages are differences of the exact (piecewise quadratic) cumulative
    integral, so the cost is O((N_in + N_out) log N_in), with no N_out by N_in
    matrix.  Where the output is sampled more finely than the input, the
    result matches linear interpolation (exactly, at an output wavelength
    whose cell lies within one input interval); where it is sampled more
    coarsely, it is the flux-conserving average, so features narrower than an
    output cell keep their integral instead of being point-sampled.

    Parameters
    ----------
    outwave : ndarray of shape ``(N_out,)``
        Output wavelengths, ascending, with ``N_out >= 2``.

    wave : ndarray of shape ``(N_in,)``
        Input wavelengths, ascending, with ``N_in >= 2``.

    flux : ndarray of shape ``(..., N_in)``
        Input values (e.g. transmission or flux density) at ``wave``.

    Returns
    -------
    out : ndarray of shape ``(..., N_out)``
        The average of the input over each output cell.
    """
    outwave = np.asarray(outwave, dtype=float)
    wave = np.asarray(wave, dtype=float)
    flux = np.asarray(flux, dtype=float)
    assert (len(outwave) > 1) and (len(wave) > 1), "need at least two wavelengths"
    assert np.all(np.diff(wave) > 0), "``wave`` not strictly ascending"
    assert np.all(np.diff(outwave) > 0), "``outwave`` not strictly ascending"

    # output cell edges
    mid = 0.5 * (outwave[1:] + outwave[:-1])
    edges = np.concatenate([[2 * outwave[0] - mid[0]], mid,
                            [2 * outwave[-1] - mid[-1]]])

    # Position of each edge as a fractional index into ``wave``: the edge
    # lies a fraction ``u`` of the way through input interval ``k``.  Edges
    # beyond the input are moved to its ends, where the input becomes zero.
    # (np.interp finds the intervals faster than np.searchsorted does.)
    n = len(wave)
    pos = np.interp(edges, wave, np.arange(n, dtype=float))
    k = np.minimum(pos.astype(np.intp), n - 2)
    u = pos - k

    # Integral of each input interval, and its cumulative sum
    dw = np.diff(wave)
    interval = 0.5 * (flux[..., 1:] + flux[..., :-1]) * dw
    cum = np.concatenate([np.zeros(flux.shape[:-1] + (1,)),
                          np.cumsum(interval, axis=-1)], axis=-1)

    # Integral from the start of interval k to the edge: a fraction u of the
    # interval's trapezoid, less the quadratic term from the slope across it
    partial = u * interval[..., k] - 0.5 * u * (1 - u) * (np.diff(flux, axis=-1) * dw)[..., k]
    # Difference the two parts separately, so that the cumulative sums cancel
    # exactly for cells within one input interval
    integral = np.diff(cum[..., k], axis=-1) + np.diff(partial, axis=-1)

    return integral / np.diff(edges)


def load_filters(filternamelist, **kwargs):
    """Given a list of filter names, this method returns a list of Filter
    objects.

    Parameters
    ----------
    filternamelist : list of strings
        The names of the filters.

    Returns
    -------
    filterlist : list of Filter() instances
        A list of filter objects.
    """
    return [Filter(f, **kwargs) for f in filternamelist]


def getSED(sourcewave, sourceflux, filterlist=None, linear_flux=False, **kwargs):
    """Takes wavelength vector, a flux array and list of Filter objects and
    returns the SED in AB magnitudes.

    Parameters
    ----------
    sourcewave : ndarray of shape ``(N_pix,)``.
        Spectrum wavelength (in Angstroms)

    sourceflux : ndarray of shape ``(N_pix,)`` or ``(N_source, N_pix)``
        Associated flux (assumed to be in erg/s/cm^2/AA)

    filterlist : list of Filter() instances or a FilterSet() instance.
        The filters onto which to project the spectra

    linear_flux : bool, optional (default: True)
        If True return maggies, else AB mags

    Returns
    -------
    sed : ndarray of shape ``(N_source, N_filter)`` or ``(N_filter,)``
        broadband magnitudes or maggies.
    """
    if hasattr(filterlist, "get_sed_maggies"):
        maggies = filterlist.get_sed_maggies(sourceflux, sourcewave=sourcewave)
        if linear_flux:
            return maggies
        else:
            return -2.5 * np.log10(maggies)

    elif filterlist is None:
        return None

    # standard loop over filters
    sflux = np.squeeze(sourceflux)
    sedshape = sflux.shape[:-1] + (len(filterlist),)
    sed = np.zeros(sedshape)
    for i, f in enumerate(filterlist):
        sed[..., i] = f.ab_mag(sourcewave, sflux, **kwargs)
    #sed = np.atleast_1d(np.squeeze(sed))
    if linear_flux:
        return 10**(-0.4 * sed)
    else:
        return sed


def list_available_filters():
    """Return a list of filter names that are available by default, i.e. which
    have been installed in the sedpy/data/filters/ directory.
    """
    try:
        data_files = files('sedpy') / 'data' / 'filters'
        names = [f.name for f in data_files.iterdir() if f.is_file()]
    except Exception:
        names = os.listdir(os.path.join(sedpydir, 'data', 'filters'))

    parfiles = [n.replace('.par', '') for n in names if n.endswith('.par')]
    parfiles.sort()
    return parfiles


def filter_dict(filterlist):
    fdict = {}
    for i, f in enumerate(filterlist):
        fdict[f.nick] = i
    return fdict

# ------------------
# Routines for spectra
# ------------------


def Lbol(wave, spec, wave_min=90, wave_max=1e6):
    """Calculate the bolometric luminosity of a spectrum or spectra.

    Parameters
    ----------
    wave : ndarray
       The wavelength vector of length nwave.

    spec : ndarray
       The spectra, of shape (...,nsource, nwave), in F_lambda.

    wave_min : float
       Minimum wavelength for the integral.

    max_wave : float
       Maximum wavelength for the integral

    Returns
    -------
    lbol :
       The bolometric luminosity, integrated from wave_min to wave_max.  Array
       of length (...nsource)
    """
    inds = np.where(np.logical_and(wave < wave_max, wave >= wave_min))
    return trapezoid(spec[..., inds[0]], wave[inds])


def air2vac(air):
    """Convert from in-air wavelengths to vacuum wavelengths.  Based on Allen's
    Astrophysical Quantities.

    Parameters
    ----------
    air : ndarray of shape ``(N_pix,)``
        The in-air wavelengths.

    Returns
    -------
    vac: ndarray of shape ``(N_pix,)``
        The corresponding vacuum wavelengths.
    """
    ss = 1e4 / air
    vac = air * (1 + 6.4328e-5 + 2.94981e-2 / (146 - ss**2) +
                 2.5540e-4 / (41 - ss**2))
    return vac


def vac2air(vac):
    """Convert from vacuum wavelengths to in-air wavelengths.  Follows the SDSS
    statement of the IAU standard from Morton 1991 ApJS.

    vac2air(air2vac(wave)) yields wave to within 1 part in a million over the
    optical range.

    Parameters
    ----------
    vac: ndarray of shape ``(N_pix,)``
        The vacuum wavelengths.

    Returns
    -------
    air : ndarray of shape ``(N_pix,)``
        The corresponding in-air wavelengths.
    """
    conv = (1.0 + 2.735182e-4 + 131.4182 / vac**2 + 2.76249e8 / vac**4)
    return vac / conv
