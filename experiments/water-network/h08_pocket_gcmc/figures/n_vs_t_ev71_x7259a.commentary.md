# n_vs_t_ev71_x7259a.png

The number of waters in the pocket against simulation time, for EV-A71 2A protease with ligand x7259a.
2500 frames at 4 ps per frame, 10000 ps in all.
One grey point joined by a grey line is the count at ONE FRAME. One blue circle is the mean over
ONE BLOCK of 122 consecutive frames, drawn at the centre of the time span it
averages; blocks are the unit every interval in this experiment resamples, because successive
frames are correlated and resampling frames gives an interval that measures how often the
reporter fired rather than how much independent sampling the run holds. The dashed orange
vertical line is the equilibration discard point, at 240 ps
(60 frames, 2.4% of the run): everything to its left
is discarded before any mean is quoted, and the blocks begin at it. NO ERROR BARS ARE DRAWN.
The intervals are over blocks and belong to the claims, which carry them in
`results/claims.json` and in their own claim figures under `figures/claims/`; drawing a bar on
each block mean would show the spread within a block, which is not the quantity any claim is
made on.

The quantity on the vertical axis is `n_sites`. It is a count of water molecules and
it is not interchangeable with the other counts this experiment reports: `n_sites` is how many
discovered hydration sites hold a water, bounded by the number of sites; `n_sphere` is how many
waters lie inside the GCMC sphere; `n_ghost` is how many of the sampler's ghost waters are
switched on, which is a net number inserted and not a count of waters in any region.

## What it shows

Mean over the production period: 5.6684 waters.
Range over the whole run: 2 to 7.
Statistical inefficiency g = 2.0684, so the
correlation time is 0.5342 frames
(2.137 ps) and the effective sample
size after the discard is 1180.16 from
2440 frames. Each block is 122 frames, which is
228.385428 correlation times; a block shorter than the
correlation time would give an interval that is too narrow, and that ratio is reported rather
than enforced.

The 95% interval of the mean is 0.1332 wide
resampling blocks against 0.0775 resampling frames, a
ratio of 1.72. That ratio is the reason the
resampling unit is the block and not the frame.

Sensitivity to the discard point, which Grossfield et al. (LiveCoMS 1(1):5067) ask for as
unc-14: the mean is 5.6576 from frame 0,
5.6684 from the discard point,
5.6837 from 25% and
5.7136 from 50%. A mean that moves across those four
was not a mean of anything.

## What it does not show

Whether the waters are in the right places. This is a count and its stationarity; a pocket can
hold a stationary, well-exchanged count of waters in positions that are wrong.

Whether the count is flat because the pocket has equilibrated or because nothing is being
exchanged. Those two give the same figure. The turnover claim is what separates them, and it is
adjudicated beside this one rather than read off this canvas.
