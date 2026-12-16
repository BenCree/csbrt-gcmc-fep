# RC2_random_gaussian_does_not_track_png_bytes_CONTROL

Random control: seeded Gaussian noise has null correlation with archived PNG byte size.

spearman r = -0.025, 95% CI [-0.110, +0.057] over 577 png_id(s), p = 0.54, R² = 0.001 (on ranks); claimed range [-0.25, 0.25]: AGREES. the 95% CI [-0.110, 0.057] for r = -0.025, resampling 577 png_id(s) lies within the claimed range [-0.25, 0.25]

System gcmc_all_figures_zip_2026_12_15; 577 rows, level test_case; data png_members_audit: data/png_members_audit.csv

The canvas: x axis png_members_audit.random_gaussian (1), y axis png_members_audit.bytes (bytes). 577 points from data/png_members_audit.csv; one point is one row. 577 png_id(s), all points one colour, because more than 20 colours cannot be read. No reference line is drawn. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
