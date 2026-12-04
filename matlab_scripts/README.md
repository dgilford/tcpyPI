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

The version graph, rule table, and patch equations are in
`matlab_scripts/reference/PI_METHODS.pdf`. From the repository root, prepare
a working directory and choose one of the two starting points below.

```sh
work=$(mktemp -d)
git init -q "$work"
steps="$PWD/matlab_scripts/reference/patches/steps"
```

All twelve patches act on a working file named `pcmin.m`. To replay the
full sequence, start with an LF copy of the 2017 MIT source.

```sh
tr -d '\r' < matlab_scripts/pcmin_2017.m > "$work/pcmin.m"
git -C "$work" apply --whitespace=nowarn "$steps"/*.patch
```

After patch 04, `pcmin.m` matches `pcmin_2016.m`, so patches 05–12 can
continue from that working file or start from `pcmin_2016.m`.

```sh
cp matlab_scripts/pcmin_2016.m "$work/pcmin.m"
git -C "$work" apply --whitespace=nowarn \
    "$steps"/0[5-9]-*.patch "$steps"/1[0-2]-*.patch
```

Stage 01 reconstructs the pre-2015 routine. Patch 04 adds outflow pressure.
Stop after 07 for tcpyPI v1.0, 09 for v1.3, or 12 for v1.5.0. These stages
reproduce the default PI settings on surface-first soundings and use the
2016 output argument order.

Run `pixi run --locked -e octave pc-min-patches` to test PI and CAPE at
the starting point and after each patch.
