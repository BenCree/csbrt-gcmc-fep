# n_trace.png

**Caption.** Water number in the 8 A GCMC sphere against dynamics time, equilibration (grey) and
production (blue) apart, for 3 runs: panels a to c are p38, thrombin, tyk2.
One point is one GCMC/MD cycle, 2.0 ps of dynamics per equilibration cycle and 0.8 ps per
production cycle, which is why the axis is picoseconds and not cycles. The dashed red line is
pymser's t0, the start of the equilibrated region, as each run's own receipt recorded it (MSER with
an ADF stationarity test, code/equil_pymser.py). No error bars: this is the trace itself.

**How to read it.** Equilibration continued in blocks until pymser called the count stationary, so
t0 well inside the grey region is the intended outcome. What the figure cannot show is whether the
movement of the count is grand canonical exchange or water diffusing across a boundary fixed in
space: the accepted exchange count against the total variation of the production count is in
data/gcmc_cost.csv and is adjudicated by W10.

**Data.** data/runs/<target>/trace.csv and timing.json, fetched from
/work/ben/gcmc_ab_targets/runs on thira (job 107450).

