# Hart cyclone phase space (CPS) for Milton

The Hart CPS diagnostics are **context** for Milton's structure near LMI and landfall. They are not an input to the ΔVmax table.

## Sources

- Source graphics, from the FSU cyclone phase-space archive (Hart 2003; cited, not deposited): `data/inputs/observations/hart_cps/`.
  - ERA5: `MILTON2024.a.era5.*.png` (−VTL vs B) and `MILTON2024.b.era5.*.png` (−VTL vs −VTU).
  - GFS: `MILTON2024.a.gfs.*.png` and `MILTON2024.b.gfs.*.png`.
  - The HTML files are animation wrappers only; the archive provides no numeric CPS tables.
- Digitized key points: `data/inputs/observations/hart_cps_milton_digitized.csv`, from `scripts/digitize_milton_cps.py`.
- Historical CPS analogs were examined as context only; nothing from them is deposited or used.

## Digitized values at the landfall-adjacent `00Z10OCT` point

| Analysis | B | −VTL | −VTU |
|---|---|---|---|
| ERA5 | 25.5 m | +123.0 | +125.4 |
| GFS | 24.2 m | +97.7 | +169.8 |

At LMI, B is about 11–15 m (moderately asymmetric), while the vortex is strongly deep warm-core.

## Interpretation

- **Milton was an asymmetric deep warm-core hurricane near landfall.** It was likely beginning extratropical transition (ET) or frontal interaction, but it was not a completed extratropical cyclone at the landfall-adjacent analysis time.
- Elevated B (> 10 m) is evidence of asymmetry, frontality and likely incipient ET, so "not transitioning" is not supported.
- The `00Z10OCT` point is not completed ET: both the lower- and upper-layer thermal-wind diagnostics remain strongly positive.

## Timing

- The final NHC Tropical Cyclone Report gives Milton's Florida landfall as `0030 UTC 10 Oct 2024` near Siesta Key, as a category 3 hurricane. ET started while Milton crossed Florida and was complete by `1800 UTC 10 Oct`.
- The cross-method landfall time is `2024-10-10 00:00 UTC` (`landfall_pre00Z`; `docs/CONVENTIONS.md`).

## Implication for PI-based attribution

- **CSI: TCs and IRIS** carry the attributable intensity from LMI to landfall through post-peak decay assumptions. The PI-sensitive question is whether the LMI attribution is valid for Milton's LMI state, not whether the landfall vortex was symmetric or PI-equilibrated.
  - CPS shows that at LMI Milton was already moderately asymmetric but strongly deep warm-core.
  - This is a caveat and a dependence on the decay transfer, not a disqualification.
- **WRF and the analog methods** are less exposed to this PI critique.
- **PI literature** supports a caveat for strongly sheared, ventilated, baroclinic or asymmetric states. Milton's LMI evidence does not support rejecting PI-based LMI attribution.
