# -*- coding: utf-8 -*-

import warnings
import numpy as np
from numpy.testing import assert_allclose

from sedpy import observate


def _get_all_filters():
    fnames = observate.list_available_filters()
    allfilters = observate.load_filters(fnames)
    return allfilters


def test_filter_load():
    fnames = observate.list_available_filters()
    for fn in fnames:
        try:
            f = observate.Filter(fn)
        except(IOError, ValueError, IndexError, AssertionError) as e:
            print(f"Could not build `{fn}`")
            raise(e)
        w = f.wave_effective
        assert np.isfinite(w), f"effective wavelength undefined for {fn}"


def test_gridded_filters():
    allfilters = np.array(_get_all_filters())
    w = np.array([f.wave_effective for f in allfilters])
    fnames = np.array([f.name for f in allfilters])

    good = w < 1e5
    obs = {}
    obs['filters'] = allfilters[good][0:40]

    spec = np.random.uniform(0, 1.0, 5996)
    wave = np.exp(np.linspace(np.log(90), np.log(1e6), len(spec)))
    #%timeit m = observate.getSED(wave, spec, obs['filters'])
    #3.22 ms
    m_default = observate.getSED(wave, spec, obs['filters'])

    wlo, whi, dlo = [], [], []
    for f in obs['filters']:
        dlnlam = np.gradient(f.wavelength)/f.wavelength
        wlo.append(f.wavelength.min())
        dlo.append(dlnlam.min())
        whi.append(f.wavelength.max())
    wmin = np.min(wlo)
    wmax = np.max(whi)
    dlnlam = np.min(dlo)
    obs['filters'] = observate.load_filters(fnames[good][0:40],
                                            dlnlam=dlnlam, wmin=wmin)

    # the grid must extend to the point that brackets the reddest filter
    nlam = int(np.ceil(np.log(wmax / wmin) / dlnlam)) + 1
    lnlam = np.exp(np.log(wmin) + np.arange(nlam) * dlnlam)
    lnspec = np.interp(lnlam, wave, spec)

    m_grid = observate.getSED(lnlam, lnspec, obs['filters'],
                              gridded=True)
    # make sure good to 5% (most far better, hipparcos_B is a problem)
    assert np.allclose(m_grid, m_default, atol=5e-2)


def test_filterset():
    from sedpy.observate import FilterSet
    flist = [f for f in observate.list_available_filters()
             if (("jw" in f) or ("wise" in f) or ("galex" in f)) & (f[-1] != "n")]
    filterset = FilterSet(flist, dlnlam=1e-4)
    source = observate.vega.T

    mags = observate.getSED(source[0], source[1], filterset)
    omags = observate.getSED(source[0], source[1], observate.load_filters(flist))

    good = np.isclose(mags, omags, atol=1.5e-3)
    assert np.all(good), f"filters {np.array(flist)[~good]} failed with {(mags-omags)[~good]}"


def test_filterset_grid_alignment():
    """Gridded filters must sit exactly on the FilterSet grid, so that an AB
    source projects to 1 maggie, including narrow bands on a coarse grid."""
    from sedpy.observate import FilterSet
    flist = [f for f in observate.list_available_filters()
             if f.startswith("jwst_f") and (f[-1] in "nm")]
    sw, sf = observate.vega.T
    omags = observate.getSED(sw, sf, observate.load_filters(flist))
    for dlnlam in [1e-4, 1e-3]:
        filterset = FilterSet(flist, dlnlam=dlnlam)
        for f in filterset.filters:
            assert_allclose(f.wavelength, filterset.lam[f.inds], rtol=1e-12)
        ab = observate.Filter.ab_gnu * observate.lightspeed / filterset.lam**2
        assert_allclose(filterset.get_sed_maggies(ab), 1.0, rtol=1e-6)
        mags = observate.getSED(sw, sf, filterset)
        good = np.isclose(mags, omags, atol=2e-3)
        assert np.all(good), f"dlnlam={dlnlam}: {np.array(flist)[~good]} off by {(mags-omags)[~good]}"


def test_filterset_trapz():
    """The vectorized-trapz projection matches the default projection,
    including for a filter whose integration window is shifted blueward
    because it sits at the red end of the grid."""
    from sedpy.observate import FilterSet
    sw, sf = observate.vega.T
    filterset = FilterSet(["wise_w3", "wise_w4"], dlnlam=1e-3)
    source = np.interp(filterset.lam, sw, sf)
    maggies = filterset.get_sed_maggies_trapz(source)
    assert filterset.finds[1, 0] < filterset.fstart[1], "window not shifted; test is not exercising the red end"
    assert_allclose(maggies, filterset.get_sed_maggies(source), rtol=1e-6)


def test_shapes():

    from sedpy.observate import FilterSet
    flist = [f for f in observate.list_available_filters()
             if ("jw" in f) or ("wise" in f) or ("galex" in f)]
    sw, sf0 = observate.vega.T
    assert sf0.ndim == 1

    for fl in [flist[:1], flist]:
        Nf = len(fl)
        filterset = FilterSet(fl)

        # test input flux of shape (nwave,)
        mags = observate.getSED(sw, sf0, filterset)
        assert mags.shape == (Nf,), "getSED with FilterSet gives {}, expected {}".format(mags.shape, (Nf,))
        omags = observate.getSED(sw, sf0, observate.load_filters(fl))
        assert omags.shape == (Nf,), "getSED with Filter list gives {}, expected {}".format(omags.shape, (Nf,))

        # test vector inputs, though inputs of shape (1, nwave) get turned into (nfilt,)
        for N in [1, 10]:
            if N == 1:
                truth = (Nf,)
            else:
                truth = (N, Nf)

            sf = np.tile(sf0, (N, 1))
            mags = observate.getSED(sw, sf, filterset)
            assert mags.shape == truth, "getSED with FilterSet gives {}, expected {}".format(mags.shape, truth)
            omags = observate.getSED(sw, sf, observate.load_filters(fl))
            assert omags.shape == truth, "getSED with Filter list gives {}, expected {}".format(omags.shape, truth)

            assert np.allclose(mags, omags, 5e-3), mags - omags


def test_gridded_shapes():

    from sedpy.observate import FilterSet

    # array of object spectra
    Nobj, Nwave = 100, 3000
    spec = np.ones([Nobj, Nwave], dtype=float)
    wave = np.exp(np.linspace(np.log(0.5e4), np.log(5.1e4), Nwave))

    fnames = [f"jwst_f{b}" for b in ["070w", "090w", "115w", "150w", "200w", "335m"]]
    fnames.sort()

    wmin = wave.min()
    dlnlam = np.gradient(np.log(wave))
    dlnlam_filters = dlnlam.min()
    assert np.allclose(dlnlam, dlnlam[0])

    filterset = FilterSet(fnames, dlnlam=dlnlam_filters, wmin=wmin)
    inds = np.log(wave) <= (np.log(filterset.lam.max()) + dlnlam_filters*0.1)

    maggies = filterset.get_sed_maggies(spec[:, inds])
    assert maggies.shape == (100, len(fnames))


def test_filter_cols():
    from sedpy import observate
    # filter corresponding to an average over SCAs
    filt_mean =  observate.Filter("roman_wfi_f146")
    # filter corresponding to SCA1
    filt_sca01 = observate.Filter("roman_wfi_f146", trans_colname="sca01")
    k = filt_mean.name, filt_mean.wave_effective
    j = filt_sca01.name, filt_sca01.wave_effective
    assert (filt_mean.name != filt_sca01.name)


def test_roman_sca_columns():
    """All 18 Roman SCA columns load, in SCA order. Reference pivots are
    computed directly from the GSFC Roman_effarea_v8_SCA??_20240301 tables
    (equivalently STPSF WFI?? throughputs)."""
    for band in ["f062", "f087", "f106", "f129", "f146", "f158", "f184", "f213"]:
        scas = [observate.Filter(f"roman_wfi_{band}", trans_colname=f"sca{i:02d}")
                for i in range(1, 19)]
        assert len(set(f.name for f in scas)) == 18
    ref = {"f062": {1: 6301.3, 2: 6280.3, 9: 6262.4, 18: 6274.8},
           "f213": {1: 21369.7, 2: 21356.4, 9: 21259.0, 18: 21261.8}}
    for band, pivots in ref.items():
        for sca, wp in pivots.items():
            f = observate.Filter(f"roman_wfi_{band}", trans_colname=f"sca{sca:02d}")
            assert_allclose(f.wave_pivot, wp, atol=0.1)


def test_solar_spectrum():
    """The solar reference spectrum is finite everywhere and has no gaps in
    the mid-IR, so the built-in absolute solar magnitudes are defined and do
    not depend on the projection method there."""
    from sedpy.reference_spectra import solar
    assert np.all(np.isfinite(solar))
    ir = solar[:, 0] > 1e5
    assert np.diff(np.log(solar[ir, 0])).max() < 0.01
    # hipparcos_B extends below 925AA, where the model flux was NaN
    assert np.isfinite(observate.Filter("hipparcos_B").solar_ab_mag)
    # jwst_f1000w extends past 100200AA, where the model grid jumped to 200000AA
    f = observate.Filter("jwst_f1000w")
    lores = f.ab_mag(solar[:, 0], solar[:, 1], lores=True)
    assert abs(f.solar_ab_mag - lores) < 0.01


def _reference_counts(f, sw, sf, nsub=8):
    """Projection of the piecewise linear source through the piecewise linear
    filter curve, integrated on a grid much finer than either."""
    try:
        from numpy import trapezoid
    except ImportError:
        from numpy import trapz as trapezoid
    x = np.union1d(sw, f.wavelength)
    x = x[(x >= f.wavelength[0]) & (x <= f.wavelength[-1])]
    fine = np.concatenate([np.linspace(a, b, nsub, endpoint=False)
                           for a, b in zip(x[:-1], x[1:])] + [x[-1:]])
    return trapezoid(fine * np.interp(fine, f.wavelength, f.transmission) *
                     np.interp(fine, sw, sf), fine)


def test_auto_projection():
    """By default obj_counts interpolates whichever of the source and the
    filter curve is sampled more coarsely within the filter."""
    from sedpy.reference_spectra import solar
    # coarse source, narrow band: interpolating the filter onto the source
    # (lores=False) point-samples the filter curve
    sw, sf = solar[:, 0].astype(float), solar[:, 1].astype(float)
    f = observate.Filter("jwst_f164n")
    ref = _reference_counts(f, sw, sf)
    assert abs(f.obj_counts(sw, sf) / ref - 1) < 1e-4
    assert abs(f.obj_counts(sw, sf, lores=False) / ref - 1) > 1e-2, "not exercising the coarse case"
    # the cached solar magnitude uses the default projection
    assert abs(f.solar_ab_mag + 2.5 * np.log10(ref / f.ab_zero_counts)) < 1e-4

    # high resolution source with absorption lines, filter curve tabulated at
    # ~30 points: interpolating the source onto the filter (lores=True)
    # point-samples the lines
    sw = np.exp(np.arange(np.log(3e3), np.log(1e4), 1e-4))
    rng = np.random.default_rng(1)
    lines = np.sum([np.exp(-0.5 * ((sw - c) / 0.8)**2) for c in rng.uniform(3e3, 1e4, 400)], axis=0)
    sf = (sw / 5e3)**-2 * (1 - 0.5 * lines.clip(0, 0.9))
    for name in ["subaru_suprimecam_ia484", "bessell_B"]:
        f = observate.Filter(name)
        ref = _reference_counts(f, sw, sf, nsub=4)
        assert abs(f.obj_counts(sw, sf) / ref - 1) < 1e-4, name
        assert abs(f.obj_counts(sw, sf, lores=True) / ref - 1) > 1e-2, f"{name}: not exercising the lines case"


def test_lores_multiple_sources():
    """obj_counts_lores accepts several sources, giving the same counts as one
    source at a time, with the same output shapes as obj_counts_hires."""
    from sedpy.reference_spectra import solar
    sw = solar[:, 0].astype(float)
    rng = np.random.default_rng(2)
    sf = solar[:, 1] * rng.uniform(0.5, 2.0, (6, 1))
    f = observate.Filter("jwst_f164n")
    multi = f.obj_counts_lores(sw, sf)
    assert multi.shape == (6,)
    assert_allclose(multi, [f.obj_counts_lores(sw, s) for s in sf], rtol=1e-12)
    assert np.ndim(f.obj_counts_lores(sw, sf[:1])) == 0
    mags = observate.getSED(sw, sf, observate.load_filters(["jwst_f164n", "sdss_r0"]))
    assert mags.shape == (6, 2)


def test_coverage_warning():
    """A CoverageWarning is issued when, and only when, the source spectrum
    does not cover the wavelengths where the filter transmits."""
    from sedpy.observate import CoverageWarning, FilterSet
    sw, sf = observate.vega.T
    f = observate.Filter("sdss_r0")
    cut = sw > 0.5 * (f.trans_range[0] + f.trans_range[1])
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        f.ab_mag(sw, sf)
        FilterSet(["sdss_g0", "sdss_r0"]).get_sed_maggies(sf, sourcewave=sw)
    assert not [x for x in w if issubclass(x.category, CoverageWarning)]
    for call in [lambda: f.ab_mag(sw[cut], sf[cut]),
                 lambda: f.obj_counts_hires(sw[cut], sf[cut]),
                 lambda: f.obj_counts_lores(sw[cut], sf[cut]),
                 lambda: FilterSet(["sdss_g0", "sdss_r0"]).get_sed_maggies(sf[cut], sourcewave=sw[cut])]:
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            call()
        msgs = [str(x.message) for x in w if issubclass(x.category, CoverageWarning)]
        assert len(msgs) == 1 and "sdss_r0" in msgs[0], msgs


def test_rebin():
    """rebin interpolates where the output is finer than the input, and
    preserves the integral where it is coarser."""
    from sedpy.observate import rebin
    # finer output: an output cell inside one input interval gets the value
    # of the linear interpolant at its centre (output points evenly spaced,
    # so the centres are the output points)
    x = np.linspace(1000., 2000., 11)
    y = np.sin(x / 50.) + 2
    xo = np.linspace(1000., 2000., 1001)[5:-5]
    inside = np.floor((xo - 0.5) / 100.) == np.floor((xo + 0.5) / 100.)
    assert_allclose(rebin(xo, x, y)[inside], np.interp(xo, x, y)[inside], rtol=1e-12)
    # coarser output: a line narrower than an output cell keeps its flux,
    # which interpolation does not
    xf = np.linspace(1000., 2000., 100001)
    yf = 1 + 50 * np.exp(-0.5 * ((xf - 1500.3) / 0.2)**2)
    xc = np.linspace(1000., 2000., 201)
    total = np.sum(np.diff(xf) * 0.5 * (yf[1:] + yf[:-1]))
    rc = rebin(xc, xf, yf)
    widths = np.diff(np.concatenate([[xc[0] - 2.5], 0.5 * (xc[1:] + xc[:-1]), [xc[-1] + 2.5]]))
    assert_allclose(np.sum(rc * widths), total, rtol=1e-12)
    assert abs(np.sum(np.interp(xc, xf, yf) * widths) / total - 1) > 1e-2
    # zero beyond the input, and several spectra at once
    assert_allclose(rebin([0., 10., 20.], [12., 30.], [1., 1.]), [0., 0.3, 1.])
    assert rebin(xc, xf, np.vstack([yf, 2 * yf, 3 * yf])).shape == (3, len(xc))


def test_filterset_rebin_lines():
    """A FilterSet on a coarse grid rebins a high resolution source, so that
    emission lines narrower than a grid cell keep their flux."""
    from sedpy.observate import FilterSet
    sw = np.exp(np.arange(np.log(3e3), np.log(1.1e4), 1e-4))
    sf = (sw / 5e3)**-2
    for lc in (4861.3, 5006.8, 6562.8, 6583.4, 8000.):
        sf = sf + 5 * np.exp(-0.5 * ((sw - lc) / 1.0)**2)
    names = ["sdss_g0", "sdss_r0", "sdss_i0"]
    direct = observate.getSED(sw, sf, observate.load_filters(names), linear_flux=True)
    fs = FilterSet(names, dlnlam=1e-3)
    assert_allclose(fs.get_sed_maggies(sf, sourcewave=sw), direct, rtol=1e-4)


def test_chevallard():
    """Chevallard et al. 2013 eqs. 7, 9-11: tau = tau_V (lam/0.55um)^-n with
    n = n_V + b (lam/um - 0.55), n_V = 2.8 / (1 + 3 sqrt(tau_V)) and
    b = 0.3 - 0.05 tau_V."""
    from sedpy import attenuation
    wave = np.array([4400., 5500., 8800.])
    for tau_v in [0.25, 1.0, 4.0]:
        n = 2.8 / (1 + 3 * np.sqrt(tau_v)) + (0.3 - 0.05 * tau_v) * (wave / 1e4 - 0.55)
        expected = tau_v * (wave / 5500.)**(-n)
        assert_allclose(attenuation.chevallard(wave, tau_v=tau_v), expected, rtol=1e-12)


def test_attenuation_scalar_input():
    """Scalar (and list) wavelengths give the same values as arrays, and a
    scalar wavelength gives a scalar."""
    from sedpy import attenuation
    wave = np.array([1100., 1500., 2175., 5500., 1.2e4, 4e4])
    for curve in [attenuation.conroy, attenuation.cardelli,
                  attenuation.smc, attenuation.lmc]:
        vec = curve(wave, tau_v=2.0)
        assert vec.shape == wave.shape
        for w, v in zip(wave, vec):
            s = curve(w, tau_v=2.0)
            assert np.ndim(s) == 0, f"{curve.__name__} returned shape {np.shape(s)} for a scalar"
            assert_allclose(s, v, rtol=1e-12)
        assert_allclose(curve(list(wave), tau_v=2.0), vec, rtol=1e-12)
        assert curve(wave[None, :], tau_v=2.0).shape == (1, len(wave))


def test_filter_properties():
    """Compare to the values obtained from the K-correct code
    (which uses a slightly different Vega spectrum)
    """
    filternames = ['galex_FUV',
                   'sdss_u0', 'sdss_g0', 'sdss_r0', 'sdss_i0',
                   'spitzer_irac_ch2']
    weff_kcorr = [1528.0,
                  3546.0, 4669.6, 6156.25, 7471.57,
                  44826.]
    msun_kcorr = [18.8462,
                  6.38989, 5.12388, 4.64505, 4.53257,
                  6.56205]
    ab2vega_kcorr = [2.3457,
                     0.932765, -0.0857, 0.155485, 0.369598,
                     3.2687]

    filterlist = observate.load_filters(filternames)
    for i, f in enumerate(filterlist):
        #print(filterlist[i].wave_effective, filterlist[i].solar_ab_mag,
        #      filterlist[i].ab_to_vega)
        assert (abs(f.wave_effective - weff_kcorr[i]) <
                (weff_kcorr[i] * 0.01))
        assert abs(f.solar_ab_mag - msun_kcorr[i]) < 0.05
        # the below fails because of the vega spectrum used by k_correct
        # assert abs(f.ab_to_vega+ab2vega_kcorr[i]) < 0.05
