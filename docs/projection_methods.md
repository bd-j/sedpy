# Filter projection methods

`Filter.obj_counts` computes the integral of $\lambda\, T(\lambda)\, f(\lambda)\, d\lambda$
in one of two ways:

- `obj_counts_hires` interpolates the transmission $T$ onto the source
  wavelengths, and integrates on the source grid.
- `obj_counts_lores` interpolates the source $f$ onto the wavelengths of the
  transmission curve, and integrates on that grid.

Each method samples one function only at the other's wavelengths. So
`hires` fails for a narrow filter on a coarsely sampled spectrum, and
`lores` fails for spectral lines seen through a sparsely tabulated filter
curve.

By default (`lores=None`), `obj_counts` uses `lores` when the source has fewer
points than the filter curve over the filter's wavelength range, and `hires`
otherwise. It was tested over about 390 filter curves, five spectral-library
wavelength grids, and smooth spectra and spectra with lines. Against the exact
integral (defined below), it is off by at most 5.2e-3. `hires` alone was off by
up to 34%, and `lores` alone by up to 10%.

## Possible future method: exact weights

This is not implemented. It is recorded here as a possible next step.

**The idea.** Every projection is linear in the source flux:
`counts = sourceflux[..., i0:i1] @ W`, where `i0:i1` are the source points
that bracket the filter. `hires` and `lores` differ only in `W`. Treat both
$T$ and $f$ as piecewise linear, and let $\phi_i$ be the linear "hat" function
of source point $i$. Then the exact weights are

$$W_i = \int \lambda\, T(\lambda)\, \phi_i(\lambda)\, d\lambda .$$

On each interval of the union of the two wavelength grids, the integrand is a
cubic. One Simpson step per interval is therefore exact.

**Properties and measured costs** (Apple M4, numpy 2.5, MILES and C3K grids):

- **No decision rule:** it needs no threshold or tuning parameter. It is
  right when either grid is the finer one, when they are similar, and for
  filters with long out-of-band tails.
- **Build cost:** 19–57 µs per filter, against 5–15 µs for
  `obj_counts_hires`. Rebuilding the weights on every call takes 2.5–3.2 ms
  for a 40-filter SED, against 0.55–0.67 ms with the current default.
- **Cache:**
  - `W` depends only on the source wavelengths.
  - Key the cache on the in-band source wavelengths, compared by value. Then
    a repeated grid costs only a dot product. That includes a fixed redshift
    where `wave * (1 + z)` is recreated on each call.
  - Measured: 127–136 µs for a 40-filter SED, and 209–241 µs for 100
    sources, against 5.6–7.5 ms with the current default.
- **Three-way rule, a middle ground:** use `hires` or `lores` when one grid
  is at least k times denser in the band, and exact weights in between. The
  maximum error is 1.8e-3 at k = 4 and 6.1e-4 at k = 8.
- **Possible API:**
  - `Filter.projection_weights(sourcewave, method)` returning
    `(i0, i1, W)`, with the cache.
  - `obj_counts(..., method=...)` taking `"exact"`, `"auto"`, `"hires"` or
    `"lores"`, with `lores=` kept as an alias.
  - `get_properties` could use `"exact"` for the cached solar and Vega
    quantities.
- **`FilterSet`:** it could be built on cached weights instead of a global
  wavelength grid. With the default 108k-point grid, that would take a call
  from about 2 ms to about 0.13 ms.
- **Tests it would need:**
  - agreement with a brute-force refined trapezoid (to about 1e-6), including
    filter wavelengths that coincide with source wavelengths. The prototype
    below differed from a sort-based version by 6e-7 for `jwst_f164n`;
  - cache hits and misses: equal values, changed values, in-place changes,
    different lengths.

**Prototype weight builder.** `fw`, `ft` are the filter wavelengths and
transmission; `sw` is the source wavelengths.

```python
def _weights_exact(fw, ft, sw):
    i0 = max(np.searchsorted(sw, fw[0], "right") - 1, 0)
    i1 = min(np.searchsorted(sw, fw[-1], "left") + 1, len(sw))
    s = sw[i0:i1]; n = len(s)
    k0, k1 = np.searchsorted(fw, s[0], "left"), np.searchsorted(fw, s[-1], "right")
    fwc, ftc = fw[k0:k1], ft[k0:k1]
    jf = np.searchsorted(s, fwc, "right") - 1        # source interval holding each filter point
    ps = np.arange(n) + np.searchsorted(fwc, s, "left")
    pf = np.arange(len(fwc)) + jf + 1
    x = np.empty(n + len(fwc)); t = np.empty_like(x); jx = np.empty(len(x), dtype=np.intp)
    x[ps], x[pf] = s, fwc                            # merged wavelengths, without sorting
    t[ps], t[pf] = np.interp(s, fw, ft, left=0., right=0.), ftc
    jx[ps], jx[pf] = np.arange(n), jf
    j = np.minimum(jx[:-1], n - 2)
    xa, xb, ta, tb = x[:-1], x[1:], t[:-1], t[1:]
    h, xm = xb - xa, 0.5 * (xa + xb)
    sb, ds = s[j + 1], s[j + 1] - s[j]
    ga, gm, gb = xa * ta, xm * 0.5 * (ta + tb), xb * tb          # g = lambda * T
    tot = h / 6 * (ga + 4 * gm + gb)                              # Simpson: exact for cubics
    cj = h / 6 * (ga * (sb - xa) + 4 * gm * (sb - xm) + gb * (sb - xb)) / ds   # share on phi_j
    W = np.bincount(j, cj, minlength=n) + np.bincount(j + 1, tot - cj, minlength=n)
    return i0, i1, W
```
