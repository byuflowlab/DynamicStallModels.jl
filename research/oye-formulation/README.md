# Øye separation-point validation

Baseline is upstream master at `6cc8a23f0362a13e7479151068515354eac4298f`. This study uses the clean baseline, independent of open [PR #38](https://github.com/byuflowlab/DynamicStallModels.jl/pull/38) and its separate base at `15f75cd`. The local working checkout's tracked contents matched upstream after normalizing line endings. Local prior Oye/Faber scripts, the WebPlotDigitizer browser archive, its exported thesis branches, the experimental trace and the NACA0015 polar were inspected. The historical December comparison bundle and its 51-point experimental source were unavailable in the locations checked. The archived browser project contains 61 upstroke and 61 downstroke points for the thesis Øye curve. The exact Øye (1991) proceedings paper and Faber's original polar table were unavailable.

## Reproduction

From the package root in Julia 1.13.1, instantiate the root project, then run:

```sh
julia --project=. research/oye-formulation/compare.jl
python research/oye-formulation/plot.py
julia --project=. test/oye_attached_limit_tests.jl
```

To regenerate the baseline results, use the comparison directory on a separate checkout of the pinned base so that `using DynamicStallModels` loads baseline source. The script writes `static.csv`, `cycles.csv`, `metrics.csv`, `convergence.csv`, `boundaries.csv` and `stress.csv`. Set `OYE_RESULTS_DIRECTORY` to capture an independent run. The figure script reads the default results directory. The evidence archive contains the full baseline and patched CSV directories and the baseline figures. Small summary CSVs are also exposed alongside this report.

## Inputs, scope and scoring

- Package input: `data/NACA_0015_Faber.csv`, whose first lift sample is numeric. The similarly named file under `polars/` starts with NaN. The study fixes the repository's fitted slope at 5.65744353 rad⁻¹ and its zero at 0.27293471° for the matched comparisons. This digitized polar is strongly asymmetric despite the symmetric airfoil designation, especially at negative angles, so the negative-stall findings describe this input. They do not validate the physical negative-stall response.
- Static-swap sensitivity: Faber Fig. 4.6(a), printed p. 36, gray dashed Steady curve sampled from the visible positive stall section of the 2400-pixel rendering of PDF page 46. The CSV is a new partial trace, with linear interpolation over its measured span. It joins the package polar across two degrees outside each edge. Reproduction calibration on the 502×380 crop starting at image pixel (248,340): α=(x−14)/24.25, lift=(361−y)/213.3. Several overlapping sections were left as package polar. No comparison assumes this is Faber's entire original table.
- Thesis reference: direct exported Fig. 4.3(a) Øye CSVs from the saved browser project's two branches. Experimental reference: 301 ordered digitized trace samples from the available CSV, ultimately based on Fig. 4.3(a). They are a resampled curve and do not represent 301 independent wind-tunnel observations. Faber §4.2, printed p. 31, identifies the measurement comparison and reports the phase and reattachment discrepancy. The projection from measurement time to angles near the turning point can be multivalued.
- The nominal motion is `10° − 6°cos(ωt)`, k=0.051, chord 0.55 m and U=37.73 m/s from the prior BYU case, with 400 steps per cycle and two cycles. The first state is equilibrium. The nondimensional lag is governed by `ωT=2kA`. Cases vary one factor at a time except where the name explicitly combines the alternate polar with measured extrema. Endpoint, midpoint and Euler cases are distinguished. The early cutoff case holds the lift slope, root and polar fixed.
- Branch scoring interpolates each simulated branch in angle and uses only their common support with both source branches. The CSV reports both the scored and total sample counts and the overlap limits. Peak error uses the full simulated and reference cycles. Area error is signed ∫(C_L,up−C_L,down)dα on the shared range, after averaging exact duplicate digitized angles within a branch only for area. Nominal motion covers 4–16°, yielding 100 of 122 model samples and 236 of 301 experimental samples. The sensitivity case covers the digitized experimental extrema, retains all samples, and does not shift phase. Its experimental error combines wider coverage and different motion, so it cannot isolate alignment on a fixed cohort.
- The baseline discrete comparison reproduces the shipped forcing, end-step exponential and upper cap, with the output evaluated on the state at its current time. It uses the same package static maps as production. The independent closures deliberately expose out-of-range attachment and polar inconsistency in the research calculations.

## Results

| Nominal 4–16° case | Published curve RMSE | Digitized experiment RMSE |
|---|---:|---:|
| Hansen static map in the common Øye lag | 0.02953 | 0.08528 |
| Faber cubic in the common Øye lag | 0.02127 | 0.08532 |
| Reconstructed Øye parabola in the common lag | 0.02126 | 0.08528 |
| Hansen with the repository’s earlier cutoff only | 0.08834 | 0.10195 |
| Faber with partial Fig. 4.6(a) polar swap | 0.02057 | 0.08600 |
| BYU discrete, baseline | undefined | undefined |
| BYU discrete with the attached-flow limit | 0.08845 | 0.10276 |

- For Faber’s cubic on the repo polar, experimental upstroke/downstroke RMSE is 0.06916/0.09845, peak lift error is −0.07454, and loop-area error is −0.12924 C_L·deg. All branch RMSEs, MAE, pointwise maxima, peak and area errors are in the metrics CSV. The two closures can reconstruct the steady polar to about 2.22e−16 algebraically while producing out-of-range attachment. Hansen’s explicit attached continuation has a max equilibrium residual of 0.03629 where the polar exceeds its attached line.
- The partial polar swap improves agreement with the thesis curve by about 0.00070 in the nominal case. Matching observed extrema has a larger effect. The Faber closure with published-curve RMSE 0.02127 nominal gives 0.00859 with adjusted extrema and unchanged polar, or 0.00829 with both adjusted extrema and the partial trace. The much closer reproduction reported in the previous work could not be independently verified without its exact polar, digitization and motion. These results do not establish a physical predictive advantage.
- At 400 steps per period, the Faber closure’s RMSE against the same model run at 12,800 midpoint steps is 1.84e−5 with midpoint, 1.79e−3 with endpoint and 1.40e−3 with midpoint Euler. Warm and cold initial conditions agree closely on the second cycle.
- The paired Hansen quarter-lift crossings occur at −1.76° and +33.68° with this input. At BYU’s +13.75° cutoff f drops abruptly; the measured effect of forcing that earlier cutoff is substantially larger than swapping the cubic for the parabola. For the as-provided polar, the cubic reaches f=1.122 and the parabola f=−0.013 to 1.123 on the sampled static interval. The 84 research checks cover finite-state stress, analytic cutoffs and AD at an interior point. Stress matrices expose out-of-range values and compare polar resolution, small/large motions, both signs, near-zero ratios and reduced frequencies. These results support further investigation of attached-line construction before introducing a new public closure.
- The production correction uses Hansen Eq. (19), C_L,static/2, when the computed static attachment is exactly 1. By comparison on the nominal cycle, baseline generated 172 nonfinite lift values out of 401, patched generated zero, and the 229 previously finite values were unchanged bit-for-bit. The other 24 scored metric rows match exactly. A clipped input where steady and attached lift disagree still has that disagreement. The original version flags, custom forcing, finite quotient and shared Risø path retain their semantics.

## Questions for Adam

1. Which polar, slope fit window and `alphasep` construction did you intend for Øye with RSP? The constructor chooses the positive lift peak, while the report calls for the quarter-lift crossing.
2. Can we recover the previous source files for the 51-point experimental trace and the complete Faber Fig. 4.6(a) digitization?
3. Should the thesis-specific closure be exposed later through a paired static strategy with explicit attached-region and negative-stall assumptions? An independently measured polar spanning both sides is needed to assess those assumptions.
4. Should `parsesolution` eventually dispatch through the supplied static separation strategy just like discrete loads? That could change finite outputs for existing callers and deserves its own validation.
