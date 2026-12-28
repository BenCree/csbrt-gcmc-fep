# Figure Commentary: Per-Engine Permeable 8.0 A Bulk TIP3P Equilibrium Density Closure

**Caption:** Permeable `R = 8.0 A` sphere in a `30.0 x 30.0 x 30.0 A` periodic TIP3P water box at `300.0 K` (`72` runs = `3` engines x `3` conditions x `8` independent seeds, scored separately per engine). **a**, `loch_12a_switch` (`12.0 A` PME, `10` to `12 A` switch, no dispersion correction). **b**, `grand_10a_dispon` (`grand` `1.1.0`, `10.0 A` PME, no switch, analytical long-range LJ dispersion correction on). **c**, `loch_7p5a_somd2` (SOMD2 `7.5 A` PME cutoff, no switch, no dispersion correction). One coloured circle is one independent seed (`N = 8` `seed_id` per condition: blue, `empty_eq` started from `0` sphere waters at `-6.09 kcal/mol`; green, `overfilled_eq` started from `110` sphere waters at `-6.09 kcal/mol`; orange, `failing_twin_m5p5` at `-5.50 kcal/mol`). Black squares and vertical bars show the arithmetic mean and 95% percentile bootstrap confidence interval across `8` `seed_id` units (`2,000` resamples). Solid black horizontal line: standard TIP3P mass density (`0.9858 g/mL` at `V_std = 30.345 A^3`). Dashed grey horizontal lines: pre-registered bulk density equivalence band (`[0.9558, 1.0158] g/mL`).

## Per-Engine Summary

- `loch_12a_switch` `empty_eq_density_g_mL`: mean `0.9548 g/mL`, 95% CI `[0.9510, 0.9598] g/mL` (`8` `seed_id`).
- `loch_12a_switch` `overfilled_eq_density_g_mL`: mean `1.0226 g/mL`, 95% CI `[1.0199, 1.0251] g/mL` (`8` `seed_id`).
- `loch_12a_switch` `failing_twin_m5p5_density_g_mL`: mean `1.0096 g/mL`, 95% CI `[1.0054, 1.0144] g/mL` (`8` `seed_id`).
- `grand_10a_dispon` `empty_eq_density_g_mL`: mean `0.9428 g/mL`, 95% CI `[0.9376, 0.9479] g/mL` (`8` `seed_id`).
- `grand_10a_dispon` `overfilled_eq_density_g_mL`: mean `1.0168 g/mL`, 95% CI `[1.0139, 1.0196] g/mL` (`8` `seed_id`).
- `grand_10a_dispon` `failing_twin_m5p5_density_g_mL`: mean `1.0006 g/mL`, 95% CI `[0.9979, 1.0039] g/mL` (`8` `seed_id`).
- `loch_7p5a_somd2` `empty_eq_density_g_mL`: mean `0.9440 g/mL`, 95% CI `[0.9409, 0.9474] g/mL` (`8` `seed_id`).
- `loch_7p5a_somd2` `overfilled_eq_density_g_mL`: mean `1.0169 g/mL`, 95% CI `[1.0146, 1.0194] g/mL` (`8` `seed_id`).
- `loch_7p5a_somd2` `failing_twin_m5p5_density_g_mL`: mean `0.9987 g/mL`, 95% CI `[0.9965, 1.0016] g/mL` (`8` `seed_id`).
