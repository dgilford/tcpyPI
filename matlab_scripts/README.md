# Potential intensity reference calculations

`pcmin_2016.m` is Kerry Emanuel’s routine with Daniel Gilford’s documented
2015–16 modifications. It predates the 2017 parcel-level fix (JMIN).
The header records revisions through October 3, 2016. Gilford et al. (2017,
2019) used this version, which Gilford imported as `pc_min.m` in 2020.
[Original commit](https://github.com/dgilford/tcpyPI/commit/824ae16b8af069fabf526f1fbdb393fc4eb61aaf)

`pcmin_2017.m` is Kerry Emanuel’s July 2017 `pcmin.m` from MIT.
[MIT source](https://texmex.mit.edu/pub/emanuel/TCMAX/pcmin.m) · [Emanuel’s revision note](https://texmex.mit.edu/pub/emanuel/TCMAX/Note%20on%20revision%20to%20MATLAB%20code.pdf)

| | Emanuel (2017) | Emanuel with Gilford’s modifications (2016) |
|---|---|---|
| PI outputs in native order | PMIN (hPa), VMAX (m/s), TO (K), IFL | PMIN, VMAX, TO, LNB (hPa), IFL |
| CAPE lower bound | First level with P ≤ parcel pressure | Always first sounding level |
| Retained upper levels | P > 59 hPa | P > 50 hPa |
| Pressure iteration stopping threshold | 0.2 hPa | 0.5 hPa |
| SST ≤ 5 °C | PMIN=VMAX=0, TO=230 K, IFL=0 | PMIN=VMAX=TO=LNB=0, IFL=0 |

Gilford returns the pressure at the interpolated zero-buoyancy crossing.
Some early returns leave outputs unassigned. The reference fields in
`data/sample_data.nc` were generated with the 2016 routine. The historical
`reference_calculations.m` script requires external MERRA2 files and
overwrites that dataset.

## Smoke test

From the repository root, install the locked interpreter and run the checks.

```sh
pixi install --locked -e octave
pixi run --locked -e octave pc-min-octave
```

The test reads five soundings and their 2016 reference outputs directly from
`data/sample_data.nc`. It also checks the 2017 routine’s four outputs for the September
sounding at 15°N, 50°W.
The lock contains conda-forge builds for Linux x86-64 and Intel and Apple
Silicon macOS. The Python environments also support Windows.

## Replay the PI method changes

The [methods report](reference/PI_METHODS.pdf) gives the version graph, rule
table, and equations for each patch. From the repository root, prepare
a working directory for either archived source.

```sh
work=$(mktemp -d)
git init -q "$work"
steps="$PWD/matlab_scripts/reference/patches/steps"
```

All patches act on a working file named `pcmin.m`. To replay the
full sequence, start with an LF copy of the 2017 MIT source.

```sh
tr -d '\r' < matlab_scripts/pcmin_2017.m > "$work/pcmin.m"
git -C "$work" apply --whitespace=nowarn "$steps"/*.patch
```

After patch 04, `pcmin.m` matches `pcmin_2016.m`. To replay the remaining
patches from the 2016 archive, start at patch 05.

```sh
cp matlab_scripts/pcmin_2016.m "$work/pcmin.m"
git -C "$work" apply --whitespace=nowarn \
    "$steps"/0[5-9]*.patch "$steps"/[1-9][0-9]*.patch
```

To advance a v1.5.0 working copy (stage 12) to v1.6, apply patches 13a through 20.

```sh
git -C "$work" apply --whitespace=nowarn "$steps"/1[3-9]*.patch "$steps"/20*.patch
```

Stage 01 reconstructs the pre-2015 routine. Patch 04 adds outflow pressure.
Stop after 07 for tcpyPI v1.0, 09 for v1.3, 12 for v1.5.0, or 20 for v1.6.
These stages reproduce the default PI settings on surface-first soundings and
use the 2016 output argument order.

| Patch | Change since v1.5.0 |
|---|---|
| 13a | **Refactor.** Sum signed layer work from launch to the highest buoyant level found by the existing search. |
| 13b | **Refactor.** Find crossings during the same ascent. Keep the highest eligible outflow, as in v1.5.0. |
| 14 | Interpolate buoyancy crossings in log pressure. |
| 15 | Integrate whole layers and crossing triangles over their exact log-pressure depths. |
| 16 | Start the first trapezoid at the parcel’s buoyancy at launch, interpolating the launch environment in log pressure. |
| 17 | Admit outflow in the launch layer and immediately above the first sounding level at or above launch (JMIN). |
| 18 | Select the candidate with the greatest positive work. With no positive-work candidate, return zero CAPE, missing outflow, and parcel flag 4. |
| 19 | Retain every sounding level down to 50 hPa (`P >= 50`), instead of stopping before the level nearest 50 hPa. |
| 20 | Conserve reversible specific entropy along unsaturated parcel ascents, replacing the empirical `PLCL` switch and dry-air Poisson cooling. |

The saturated parcel supplies the MATLAB outflow throughout. Removing Python’s
optional `cape_env` selector in v1.6 therefore requires no MATLAB patch.
[Log pressure (#100)](https://github.com/dgilford/tcpyPI/pull/100) · [Launch layer (#94)](https://github.com/dgilford/tcpyPI/pull/94) · [Maximum work (#96)](https://github.com/dgilford/tcpyPI/pull/96) · [Outflow selector (#104)](https://github.com/dgilford/tcpyPI/pull/104) · [Pressure cutoff (#106)](https://github.com/dgilford/tcpyPI/pull/106) · [Unsaturated entropy (#107)](https://github.com/dgilford/tcpyPI/pull/107)

Run `pixi run --locked -e octave pc-min-patches` to replay the series. The
checks cover PI at every stage, shallow and competing outflows, and an
analytic CAPE integral. On the published example, patch 20 gives 901.633493 hPa,
82.439219 m/s, and outflow at 197.130785 K and 83.761625 hPa.
