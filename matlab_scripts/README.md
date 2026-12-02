# Potential intensity reference calculations

`gilford_2016_pcmin.m` is the repository's `pc_min.m` under a descriptive
function name. Its header records revisions through October 3, 2016.
Gilford added it to this repository in 2020 as the routine used in
Gilford et al. (2017, 2019). [Original commit](https://github.com/dgilford/tcpyPI/commit/824ae16b8af069fabf526f1fbdb393fc4eb61aaf)

`emanuel_2017_pcmin.m` is Kerry Emanuel’s July 2017 version of `pcmin.m` from MIT.
[MIT source](https://texmex.mit.edu/pub/emanuel/TCMAX/pcmin.m) · [Emanuel’s revision note](https://texmex.mit.edu/pub/emanuel/TCMAX/Note%20on%20revision%20to%20MATLAB%20code.pdf)

| | Emanuel 2017 | Gilford 2015–16 |
|---|---|---|
| PI outputs in native order | PMIN (hPa), VMAX (m/s), TO (K), IFL | PMIN, VMAX, TO, LNB (hPa), IFL |
| CAPE lower bound | First level with P ≤ parcel pressure | Always first sounding level |
| Retained upper levels | P > 59 hPa | P > 50 hPa |
| Pressure iteration stopping threshold | 0.2 hPa | 0.5 hPa |
| SST ≤ 5 °C | PMIN=VMAX=0, TO=230 K, IFL=0 | PMIN=VMAX=TO=LNB=0, IFL=0 |

Gilford returns the pressure at the interpolated zero-buoyancy crossing.
Some early returns leave outputs unassigned. The reference fields in
`data/sample_data.nc` were generated with his routine. The historical
`reference_calculations.m` script requires external MERRA2 files and
overwrites that dataset.

## Smoke test

From the repository root, install the locked interpreter and run the checks.

```sh
pixi install --locked -e octave
pixi run --locked -e octave pc-min-octave
```

The test reads five soundings and their Gilford reference outputs directly from
`data/sample_data.nc`. It also checks Emanuel’s four outputs for the September
sounding at 15°N, 50°W.
The lock contains conda-forge builds for Linux x86-64 and Intel and Apple
Silicon macOS. The Python environments also support Windows.

## Replay the PI method changes

The version graph, rule table, and patch equations are in
`matlab_scripts/reference/PI_METHODS.pdf`. From the repository root, apply the
numbered patches in order to a working copy of `emanuel_2017_pcmin.m`.

```sh
work=$(mktemp -d)
git init -q "$work"
cp matlab_scripts/emanuel_2017_pcmin.m "$work/"
git -C "$work" apply --whitespace=nowarn "$PWD"/matlab_scripts/reference/patches/steps/*.patch
```

Stop after 01 for the pre-2015 construction or 04 for Gilford’s routine.
Patch 04 renames the working file to `gilford_2016_pcmin.m` and adds
outflow pressure. Patches 05–12 act directly on that file. Stop after 07
for tcpyPI v1.0, 09 for v1.3, or 12 for v1.5.0. These stages reproduce
the default PI settings on surface-first soundings and use Gilford’s
output argument order.

Run `pixi run --locked -e octave pc-min-patches` to test PI and CAPE at
the starting point and after each patch.
