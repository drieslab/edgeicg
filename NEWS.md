# edgeicg 0.3.3

- `edgeicg()`: the paracrine scale is calibrated by the toroidal-shift null, as the niche screen is. HC3
  treats cells as independent; with clustered cell types and smooth spatial trends in expression the
  paracrine test was anti-conservative (simulated null sections of 25,000 and 99,000 cells: 189 and 194
  false calls in about 1,900 tests, now 4 and 1). Each receiver-sender pair gets a variance inflation
  (`fit$calibration$infl_para`, `raw_para`) that multiplies the paracrine variance: paracrine `se`, `z`
  and `q`, the contact + paracrine omnibus and the region / patch paracrine standard errors change where
  the inflation is above 1. Contact results and the niche screen are unchanged. `calibrate = FALSE` gives
  the earlier paracrine results. See Details of `?edgeicg`. Run time about 1.4x.
- `edgeicg()`: a name in `...` that is not an engine setting is an error (before: silently ignored, so a
  typo such as `sigma_P` had no effect). `max_k` and `local_p` are documented and passed on.
- `options(edgeicg.gc = FALSE)` turns off the full garbage collection after every window (the switch
  existed in the code but could not be set).
- Removed unused internals (`.niche_ols`, `.shift_z`).
