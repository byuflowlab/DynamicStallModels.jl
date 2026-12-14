# Øye review for Adam

**What changed.** PR #39’s fully attached fix is valid on the matched Hansen branch. The audit found two additional defects. Its quotient loses accuracy as attachment approaches one, and its continuous postprocessor rebuilds a different separation fraction from the one actually used in the ODE. The follow-up uses the stable Eq. (15)/(18) identity only on the verified signed RSP branch and shares load reconstruction across the two solver paths.

**What matters most.** The 0015 BYU cutoff of 13.75° is a lift peak. The quarter-lift crossing is 33.68° on the same fit. BYU attachment just inside the cutoff is 0.879. Moving only the cutoff lowered experimental RMSE from 0.0941 to 0.0809 in the recovered light-stall cohort, but worsened hysteresis area error. On nominal 0030 the pointwise benefit was much smaller. The available 4415 and Vertol polars do not extend to verified full-separation boundaries.

**What the flags mean.** Existing version flags choose the separated-lift curve. The Airfoil independently chooses the forcing. Neither flag can ensure a paired static closure. Keep one governing Øye lag. A future paired closure should specify its attached fit, both boundaries and what happens outside the polar. A distinct full model or a default cutoff change would go beyond the evidence.

**What was recovered.** The previous 51-point experimental trace and Fig. 4.3 vector and static files were in the validation tree. Fig. 4.6’s 17 published steady-curve vertices were recovered directly from the thesis PDF. Faber’s underlying static table and the original 1991 Øye paper text remain missing.

**For discussion.** Which positive and negative attached-fit interval and cutoff convention should production use? Can we get the original pitch/static tables and independent negative-stall measurements, especially for 0015 where the current polar strongly violates symmetry? Would a separately validated, explicit static strategy be preferable to changing the existing flag behavior?
