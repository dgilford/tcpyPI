# tcpyPI to-do

Tracked work items for the v2.0 release. Durable "how this repo works" knowledge belongs in
[AGENTS.md](AGENTS.md); this file is for things that still need doing.

## v1.5.0 release (master; `fix/v1.5-jmin-outflow`)

### When the patch deploys

- **Close #70** ("how to calculate outflow temperature level", OTL = 0 hPa) with a pointer to #90
  and the v1.5.0 release notes: OTL = 0 was the zero-CAPE sentinel from `cape()`; v1.5 returns
  missing with `IFL=4` under `cape_env` and missing `TO`/`OTL` under `cape_star` when CAPE* = 0.
- Done 2026-11-18: PR #91 squash-merged (`997e365`); #70, #89 and #90 closed. Still to do:
  publish the `v1.5.0` release and post the #70 reply.
- Port by hand into max-W `cape()` on `modernize_eg` (its first slab and
  `range(jmin + 1, nlvl)` loop inherit `jmin = 0`). `security-v2` does not touch `pi.py`, so
  it gets the fix when merged with `modernize_eg`. Separately, add `IFL=4` to
  `_IFL_MEANING` in `mcp_server.py`.
- Re-measure the max-W impact numbers (AMS abstract: "~2% of profiles, up to 8 m/s") against
  the JMIN-fixed baseline.

## v2.0

### Upgrade the bundled `pc_min.m` to Kerry's 2017 version

The bundled `matlab_scripts/pc_min.m` (Gilford 2015–16 adaptation) predates the 2017 JMIN fix,
so since v1.5 the MATLAB reference in the sample data no longer matches pyPI's pcmin path.

1. Move the current file, unmodified, to `matlab_scripts/legacy/pc_min_2016.m`. It produced
   Gilford et al. (2017, 2019) and every MATLAB reference to date.
2. Get Kerry's 2017 `pcmin.m` from his official TCMAX site or from Kerry, not the
   `wcarthur/pcmin` mirror. Confirm redistribution in the planned v2.0 email.
3. Carry the Gilford additions forward as a small, clearly marked patch: the LNB output, the
   SST < 5 °C handling, and the interpolated LNB. `reference_calculations.m` expects the
   `[PMIN,VMAX,TO,LNB,IFL]` signature.
4. Regenerate the MATLAB reference (MATLAB Online) and re-run `verify_pi.ipynb`. The pcmin path
   should match again; compare max-W CAPE separately, since it diverges by design.
5. Update the README file list for both files and drop the v1.5 note in `verify_pi.ipynb`.

### Reconcile longitude conventions between `sample_data.nc` and `mdr.json`

The two tracked data files disagree on longitude convention:

- `data/sample_data.nc` is on **0–360** (250 → 320 for the North Atlantic sample)
- `data/mdr.json` basin boxes are on **−180/180** (e.g. `na` = −95 → −50)

Selecting an MDR box straight out of the JSON against the sample returns an **empty selection
with no error** (`lon` dim of size 0), silently producing all-NaN results instead of failing.
Currently documented as a caveat in AGENTS.md (Data Policy); v2.0 should actually fix it.

Options, with their costs:

1. **Convert `mdr.json` to 0–360** to match the data. Cheapest. Check first whether anything else
   consumes `mdr.json` and whether changing it muddies the Gilford et al. (2017) region-definition
   provenance.
2. **Rebuild `sample_data.nc` on −180/180.** Most invasive — requires regenerating the run_sample
   outputs and the MATLAB reference, which touches the `rtol=1e-13` regression pins.
3. **Add wrap-aware region selection** to tcpyPI so both conventions work. Check `~/doombot` for an
   existing longitude-wrapping helper before writing a new one.

Whichever is chosen, **add a test asserting that an `mdr.json` box selected against
`sample_data.nc` returns a non-empty subset**, so the silent-empty-selection failure mode cannot
regress.

*Found 2026-08-03 while building the AMS 2027 abstract figure.*
