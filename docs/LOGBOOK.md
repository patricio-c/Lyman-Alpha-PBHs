# Logbook

**Append-only. Never rewrite an entry.**

This file records what was believed *at the time*, including the things that
later turned out to be wrong. Wrong turns are kept, not deleted: the reason a
test was run is often more useful later than its result, and an error that was
found once will be found again by whoever does not know it was already made.

Its companion is [`NARRATIVE.md`](NARRATIVE.md), which is **always rewritten**
to reflect current understanding, and which carries the list of what is still
open. If you catch yourself wanting to edit an old entry here, the edit
belongs in the narrative instead.

One entry per real step. Keep entries short and link to the detail: the stage
that did the work, the RESULTS document, the figure. Every stage log now
carries its own command, commit hash and input hashes (`common/prov.py`), so
an entry does not need to repeat them.

Strategy, paper scoping and authorship do **not** go in this file. It lives in
a public repository.

---

## Before 2026-09-04 — the sightlines were broken

SWIFT's own line-of-sight output for the 40 Mpc/h pair is unusable. The
parameter file carried `range_when_shooting_down = [0, 40]` in a box whose
internal length is 58.7372, so the rays sampled 46% of the transverse face
instead of all of it.

Every P1D number in this repository comes from sightlines regenerated with
`legacy/relos.py --uniform 512 --seed 12345`, which is 1536 rays at matched
positions in both runs.

**Still open:** when the pair is re-run with the LOS output fixed, the whole
chain has to be validated against SWIFT sightlines. Until then, `t12` cannot
test this pair, because both sides are `relos.py` output and the test would be
comparing a thing to itself.

The fix for the re-run is to delete the six optional `*_range_*` lines; the
bug was a unit error, `[0, 40]` in Mpc/h written where internal Mpc was
expected.

## Before 2026-09-04 — tau_eff fixes murgia and does NOT fix this pair

Recorded because it is the single thing most likely to be re-litigated.

In the murgia comparison, the large-scale deficit **was** an artefact of the
effective optical depth, and it went away once both runs were renormalised to
a common `tau_eff`.

**In the 40 Mpc/h CDM/FCT pair it does not.** Renormalised to the common target
0.42461 (giving A = 1.000011 and 1.090577), the tilt survives untouched, and no
choice of `tau_eff` can remove it: rescaling `tau` is one multiplicative
operation per pixel and cannot produce a `k`-dependent change to first order.

See section 7a of [`RESULTS_2026-09-04_qla_census.md`](RESULTS_2026-09-04_qla_census.md).

## 2026-09-04 — the gas census

Stages 06, 07 and 08. Where the gas goes under the QLA scheme.

- Converted gas becomes `PartType1`, verified by particle ID at 100.00%.
  `PartType4` is empty everywhere. Four independent confirmations: header
  arithmetic, stage 07, stage 08, and the t7 stars-back test.
- Conversion fractions of the initial baryons: murgia cdm 7.12%, M2 7.73%,
  M3 15.51%; **CDM40 14.08%, FCT40 49.83%**.
- The threshold is referenced to the mean **baryon** density, settled
  empirically: gas exists above Δ = 1000 and is exactly zero above Δ ≈ 3000 in
  all five runs. The residual population above the threshold is ~0.1% of the
  gas mass and is gas in flight between crossing the threshold and being
  converted on its next timestep.
- **The threshold does not preferentially eat forest gas in high-power
  models.** murgia z=10 → 5, fraction of initial baryons taken from Δ < 10:
  cdm 2.87%, M2 2.52%, M3 2.10%. It goes *down* with more small-scale power.

A sign bug in stage 06 inverted the murgia verdict for one decade (Δ = 1–10
reported +9.1% when it is −19.2%). Fixed in `59f2e0a`. The cause was clipping
signed differences with `dm[dm > 0]` before summing.

## 2026-09-08 — the additive difference, with error bars

Stage 10. The first falsifiable number in the analysis: until this point every
quantity had been quoted without an error.

- Bootstrap over sightlines, **paired** — both runs share LOS positions and
  Panphasia phases, so resampling the same index set from both keeps the
  correlation. Worth a factor **1.62** on every error bar.
- **ΔP1D is not a constant.** A flat fit gives χ²/dof = 168. The errors would
  have to be **12× larger** for the white-noise prediction to survive.
- A constant-fraction drain plus a constant boost gives f = 0.2696 ± 0.0076,
  c = 4.087 ± 0.134 km/s, χ²/dof = 11.5 — much better, still rejected, and the
  residual signs run `- - - + + + + + -`, which is a missing shape.
- The ratio crosses 1 at k = 0.01429 s/km = 1.094 Mpc⁻¹.
- Effective slope n_eff = −0.554, so the 3D slope is −2.554: between the
  power-law and logarithmic cases, and neither limit should be assumed.

Full record in [`RESULTS_2026-09-08_dp1d_fits.md`](RESULTS_2026-09-08_dp1d_fits.md).

## 2026-09-10 — a worry that was measured and turned out to be unfounded

The stage 10 docstring claimed that freezing the flux rescaling `A` inside the
bootstrap was harmless because `A` would move by ~0.2%. `--resample-A` measured
1.15% (CDM) and 0.87% (FCT) against a P1D scatter of 1.27%, and on that basis
the errors were declared possibly underestimated and every χ² provisional.

`--exact-boot 300`, which re-solves `A` and recomputes the spectra inside each
resample, gives an **error inflation of 1.00×**, range 0.90 to 1.09.

The criterion was wrong, not the approximation: the paired structure cancels
the effect, because a resample with more absorption moves `A` in both runs at
once and the difference does not notice. **χ²/dof = 11.5 is real.**

## 2026-09-10 — the 3D gas power, and what it explains

Stage 09 produced `P_gas`, `P_conv`, `P_dm`, `P_matter`, `P_baryon` and the
gas × converted cross spectrum for both runs at z = 3. The control against
SWIFT's own `P_matter` passes at median ratio 1.0000 (CDM) and 1.0013 (FCT).

Stage 11 then asked whether the P1D difference is just the 3D gas difference
propagated through `P1D(k) = (1/2π) ∫_k^∞ k' P3D(k') dk'`.

- **`g(k) = 1 − P_gas_FCT/P_gas_CDM` changes sign** near k ≈ 2.7 Mpc⁻¹: FCT has
  *less* gas power at large scales (ratio 0.806 at k = 0.15) and *more* at
  small scales (1.59 at k = 27).
- Replacing the assumed constant fraction with that measured shape takes
  χ²/dof from 11.5 to **2.42**, a Δχ² of 63.7 **at equal parameter count**.
  Substituting a measurement for an assumption, with no new freedom.
- The matter power ratio at those large scales is 1.0002. **The two models are
  identical in total matter and are not identical in gas.** The forest sees
  gas, which is why ΔP1D at large scale is −12.6 ± 0.7 km/s instead of zero.

## 2026-09-10 — corrections to the census, from the finer plots

Two earlier statements in this logbook's 2026-09-04 entry need context, which
is added here rather than by editing that entry.

**"Near-uniform drain" was based on coarse bins and is wrong at finer
binning.** The gas-mass ratio per Δ bin runs from 0.46 to 0.80 and rises
*above* 1 in the deepest voids (Δ < 0.2). That structure in Δ is what becomes
the scale dependence of `g(k)`.

**The census statement and the z=3 state are both true and are different
questions.** The census measured where converted particles *came from* — almost
none directly from Δ < 10. The z = 3 phase diagram shows the diffuse IGM is
depleted anyway. The link is accretion: gas leaves the diffuse phase, joins a
structure, and is converted there. Nothing converts at low Δ; the low-Δ
reservoir drains into the places that do.

The stage 08 maps make this visible. In cdm the converted particles sit only in
the knots of the cosmic web. In M3 they trace the entire filament network,
including thin filaments crossing voids. **This is where QLA's validation for
CDM stops transferring**: the scheme is justified for CDM because the gas it
removes is saturated and forest-irrelevant, and that premise fails when
conversion happens throughout the filaments.

## 2026-09-10 — three things stage 11 got wrong on its first run

Kept because each was found by a check that was written before the result.

**The fit-free bound was overstated.** P1D is a positive-kernel integral of
P3D, so the P1D ratio is a weighted average of the 3D ratio above that k and
must lie between its extremes. One bin fell outside — and the code declared the
point demonstrated. r_1D = 0.7765 against min r_3D = 0.7981 is a gap of 0.0216
with an error of 0.0118: **1.8σ**. The check never compared the violation to
the error. It now reports sigma and refuses to call anything below 3σ a
demonstration.

Also worth recording: the lowest P1D bin, which carries the deepest deficit,
**cannot be tested at all**, because the 3D band starts above it. That is a
box-size limit, and a 3D measurement reaching lower k would sharpen this test
considerably.

**The split-template fit was singular, provably.** Since g = g₊ + g₋ exactly,
span{T[g], 1} is a subspace of span{T[g₊], T[g₋], 1}, so χ²(M4) ≤ χ²(M3) must
hold as algebra. The run gave 25.03 > 16.97 with NaN errors from negative
variances. The excess template is nearly constant across the fit window and
degenerate with the free constant. Fixed with `pinv`, a reported condition
number, an explicit check of the nesting inequality, and M5 — the same split
without the redundant constant.

**The diagnostic panel could not have shown a problem.** It plotted P1D against
the round trip over eight decades of log axis, where the reconstruction looks
perfect regardless, while the result lives at the percent level. The median
closure was 1.0241 and was invisible. Now plotted as a ratio on a linear axis.

**And one proposed test that was discarded before running.** `P_death(Δ)` — the
conversion probability against overdensity — would be circular: stage 07
histograms against the SPH density, which is the very quantity the threshold
evaluates, so the curve is a step function at Δ = 1000 by construction. To be
informative it would have to use an independent density estimate, which is more
work than simply running the low-resolution leg.

## 2026-09-10 — the run suite, designed and costed

Ten runs from four sets of initial conditions, in
[`RUNS_2026-09-08_convergence_and_reionization.md`](RUNS_2026-09-08_convergence_and_reionization.md).

The design error worth remembering: the first version put the `z_reion` and
threshold variations on leg (a), the large box, which has the same particle
count as the production run. They belong on leg (c), an eighth of the
particles. Same science, roughly 145 core-hour-equivalents instead of 350.

Each leg is **one change** from the current setup: (c) is monofonIC grid
1024 → 512 with the box held at 40; (a) is box 40 → 80 with the grid held at
1024. Both give 8× the particle mass, which is what mass-matches them and makes
the splicing correction valid.

## 2026-09-11 — the suite generated, and four errors caught on the way

The ten parameter files and run scripts now come from
[`tools/make_lowres_suite.py`](../tools/make_lowres_suite.py) rather than from
copying one file ten times. All ten initial conditions resolve; the suite is
ready to submit.

The generator exists because the first parameter file, written by hand, had
four errors in it:

1. **The gravitational softening was copied unchanged from the production
   run.** This is the one that mattered. Softening must scale with the mean
   interparticle separation, and both new legs sit at exactly 2× the
   production spacing, so 0.0018 → 0.0036 and 0.0007 → 0.0014. Leaving it
   would have put a *force*-resolution change inside a run whose entire
   purpose is to isolate a *mass*-resolution change, and the two could not
   then have been separated. The generator derives it from box and grid
   rather than tabulating it.
2. An initial-conditions filename that does not exist.
3. `low-resolution` where the directory is `low_resolution` — one hyphen,
   and the run dies at startup.
4. A power-spectrum grid finer than the particle sampling supports, which is
   how the Fourier-cube corner modes got into the stage 11 analysis the first
   time.

**A bug inherited from the production `run.sh`:** `RESTART_FLAG` is computed
and then never used, because the `mpiexec` line carries a hardcoded `-r`.
Every run therefore started in restart mode, including the first one from
initial conditions. The generated scripts use the flag.

**And a bug of mine in the generator's first version.** It built the IC
filename from the gas particle count, when the filename encodes monofonIC's
`GridRes`: `masked` with `ParticleMaskType 2` puts gas on (GridRes/2)³, so
`IC_N1024B080` holds 512³ gas particles. Both facts are true and I conflated
them, so all ten runs reported `MISSING` against files that exist. Fixed, with
a glob fallback that *reports* the substitution rather than applying it
quietly, since a rename upstream should not silently produce ten parameter
files pointing at nothing.

**Three questions closed**, all of the kind that cannot be detected after the
fact: `zstart = 200` is correct and the z = 198 that stage 09 reads is the
first snapshot rather than the initial conditions; the FCT transfer function
was generated with the same convention as the production run; and all four
sets of initial conditions exist.

**Housekeeping:** the trailing "What is open" section was removed from this
file. It was a maintained status list living inside an append-only document,
which contradicted the file's own rule, and `NARRATIVE.md` already carries the
equivalent. One list instead of two stops them drifting. No entry was edited.

## 2026-09-16 — V2 against SpecWizard, and the meeting

### The extractor has an external number for the first time

`legacy/swift_extract.py` had never been compared to another code. It now has
been. Maria Marinichenko ran SpecWizard on `data/los_murgia_cdm_z5_20.hdf5` —
the 20 sightlines cut from `murgia/cdm/los_0003.hdf5` at z = 5 — and returned
tau. Our answer was already on disk in `cache/cache_murgia_cdm_z5_first100.npz`,
so the comparison needed no new extraction: her 20 line names are a subset of
those 100 and match exactly.

**Matched on tau_eff, the two codes agree to 3.5% pixel by pixel, with a
median bias of −0.5%**, over the 1087 pixels with tau < 1 in both.

That is the check `HANDOFF` has carried as pending since the beginning, and it
is a much harder test than any internal ablation.

### Why she returned 2042 pixels and not the 2048 that were asked for

Her v_box is 2730.681 km/s against our 2738.925. The cause is H(z):
SpecWizard recomputes it from Omega_m and Omega_Lambda alone and gets
554.9290 km/s/Mpc, while SWIFT's own `Cosmology/H [internal units]` in the
file header is **556.6044**, because it includes Omega_r and the massive
neutrinos. The gap is **0.3019%**, and 2730.681 / 1.337366 = 2041.84, which is
her 2042 exactly.

A 0.3% stretch of the whole k axis is small against a 19% effect and is not
small against the 0.76% error on `f`. The fix on her side is to read H from
the header. The fix on ours is that it is not needed: resampling her tau onto
our grid in **fraction of box** rather than in km/s cancels the stretch
exactly, leaving only 0.3% of the peculiar velocity, about 0.15 km/s or a
tenth of a pixel. The comparison above was done that way.

### The UVB difference behaves as a constant, and z = 5 cannot say more

Her tau_eff is 2.4459 against our 2.8877 (Gamma_HI = 4.30e-13 from
TREECOOL_HM12_G+Q). The factor that equates them is **A = 1.33507**, so if the
only difference were the ultraviolet background her table would imply
Gamma_HI = 5.74e-13 at z = 5. That number is the one to check against what the
Ploeckinger table actually gives.

Note that A = 1.335 while the raw tau_eff ratio is only 1.181. Saturation
decouples the two: at z = 5 the optical depth can be wrong by a third and
tau_eff moves by a fifth. **Matching tau_eff at z = 5 is a weak constraint**,
which is the opposite of what was assumed when this comparison was designed.

An attempt to test whether the residual carries a density dependence — which
is what would show self-shielding, dust or cosmic rays in her table acting as
something other than a rescaling — returned a slope of +0.0101 in
d ln(hers/ours) / d ln(tau). **That is not a null result, it is an
uninformative one.** The minimum tau anywhere in the file is 0.402: at z = 5
even the voids absorb. After cutting on tau < 1 in both fields the sample spans
tau from 0.65 to 0.98, a factor 1.5, and the first six bins trend upward while
the last two reverse. There is no lever arm. Worse, self-shielding acts at
Delta above ~100, which is tau far above 1, entirely inside the saturated
region the cut removes by construction. At z = 5 that question is inaccessible
in principle rather than for lack of statistics.

Three symptoms of one disease, all of which disappear at z = 3, where
tau_eff = 0.42 and tau spans orders of magnitude:

1. A moves 33.6% for 18% in tau_eff.
2. Only 2.65% of pixels are usable.
3. Those pixels cover a factor 1.5 in tau.

**What is established:** in the diffuse gas the forest actually measures at
z = 5, the two codes agree at 3.5% and the ultraviolet background difference is
a constant. What is not established is anything about the dense regime, and
z = 5 cannot establish it.

### A stale instruction, found while doing this

`HANDOFF` section 6 says to tell Maria the file is truncated when handing it
over. It is not. V1 (job 1524260) reproduced the murgia sightlines particle for
particle against regeneration from the full snapshot, and the ray positions in
the handed-over file cover 95.2% and 96.6% of the box in x and y with the
projection axis spanning all 29.521 Mpc. The `range_when_shooting_down = [0, 40]`
bug belongs to the 58.7372 Mpc box; in a 29.52 Mpc box that range clips
nothing. Her tau are physical, not merely comparable.

### The census reproduced itself from a different direction

`legacy/relosz.py --uniform 200 --seed 12345` was run on both 40 Mpc/h runs at
z = 3 to produce sightline files for the next round with Maria. Note that
`--uniform N` is rays **per axis** over three axes, so this is 600 rays, not
200 — the same convention as the `--uniform 512` that gives the production
1536.

The particle counts it printed are the conversion census, arrived at by walking
snapshots rather than by histogramming: 115318346 gas particles in CDM and
67341600 in FCT, against 512³ = 134217728 initially. That is **14.08%** and
**49.83%** converted, matching stage 06 to the decimal by an independent route.

### A risk to the small-scale half of the result

Particles per sightline: CDM median 5887, FCT median **3451**. FCT has 41%
fewer tracers per ray.

`HANDOFF` pending 1 already identified sparse SPH sampling as the leading
suspect for the residual at high k in the murgia comparison, where
`wsum_raw_med` fell from 0.924 to 0.771 and the conversion gap was 8.4 points.
Here the conversion gap is 35.7 points and the tracer gap is 41%.

Fewer tracers means a noisier SPH density, which is white noise added to the
field. White noise cannot touch low k, so **the large-scale deficit is not at
risk**. It does inflate high k, which is exactly where the other half of the
result lives — the gas ratio of 1.59 at k = 27 Mpc⁻¹ that has been read as
primordial excess.

This is not a claim that the excess is noise. It is a statement that it has not
been measured and that measuring it is cheap: the compensated-deletion test
already designed in `HANDOFF` pending 1, applied to this pair with
**f = 0.414** rather than the 0.084 written there for murgia. Delete that
fraction of gas particles from the CDM sightlines, multiply the surviving
masses by 1/(1−f) so the mean density and tau_eff do not move, and re-extract.
What comes out is the noise floor of the estimator at FCT's sampling.

### The meeting

Two objections were raised, and the tests already in this repository answer
both.

**"If the model converts 50% of the gas, that becomes stars, and the halo mass
function rules it out."** The argument does not separate the models, because it
applies to CDM with the same force: QLA-CDM converts 14.08% of the baryons
against an observed stellar mass density corresponding to a few per cent, so it
overshoots by more than the scatter as well. Reading QLA particles as stars
would invalidate the CDM Lyman-alpha literature that calibrated the
prescription. What survives is the ratio, 3.5×, which needs normalising so that
CDM matches observations before it constrains anything.

Colazo et al. (2025), A&A 702, A20, measures the halo and subhalo mass
functions for this family of models directly: the enhancement reaches a factor
of six at 10⁸–10⁹ M_sun and the high-mass end agrees with CDM and with observed
group and cluster abundances. The excess sits where there are no luminous
tracers. A follow-up paper, in preparation, performs the abundance-matching
step the objection proposes and finds that satellite stellar mass functions are
weak discriminants, because the galaxy–halo mapping reabsorbs the change in
counts; internal structure discriminates better than abundance does.

Both of those are dark-matter-only, 35 Mpc/h, at z = 0.5, with a different
blue index and PBH mass from the runs here. Same family, not the same model.
The honest statement is that the proposed test does not rule the model out, not
that it has already been run on these runs.

**"Compare against the gas spectrum and you will find the same deficit, so it
is ruled out."** The first half is this repository's 2026-09-10 result: the
deficit in P1D **is** the gas deficit, measured and propagated, Delta chi² =
63.7 at equal parameter count. The second half does not follow, because a
deficit in gas is only a prediction of the model if the model produces it. The
matter ratio at the same scale is 1.0002 while the gas ratio is 0.806, so what
differs is which particles the threshold removed, not how structure grew. And
the gas ratio is not a deficit at all: it changes sign near k ≈ 2.7 Mpc⁻¹ and
reaches 1.59 at k = 27. A physical suppression is monotonic; removing the
densest peaks is not.

What would settle it against us is the deficit surviving at threshold 3000 and
at one eighth the mass resolution. That is the suite, still unsubmitted.

### Note on this file's companion

`HANDOFF` section 0 is dated 2026-09-04 and predates stages 09, 10 and 11, the
run suite, and the error bars. Its pending 4 says nothing below k = 0.007 s/km
is quotable until the jackknife runs; it ran, and the result is in the
2026-09-08 and 2026-09-10 entries above. Its pending 6 (V2) and its pending 1
(the sampling-noise floor, with the wrong f) are likewise overtaken by this
entry. A pointer belongs at the top of that section; the section itself is not
rewritten.

## 2026-09-16 (third) — the headline corroborated, and a default that moves it

### The production numbers survive a clean re-derivation

Stage 10 on `cache/{cdm,fct}40_z3_200.npz` — 600 sightlines at ray positions
independent of the production 1536, extracted with full provenance and
`--exact-voigt`, against caches that carry no provenance at all.

    quantity   production (1536)      new (600)              agreement
    f          0.2696  +- 0.0076      0.24897 +- 0.01229     1.4 sigma
    c          4.087   +- 0.134       3.77001 +- 0.2127      1.3 sigma
    n_eff      -0.554                 -0.5545
    inflation  1.00x                  1.02x

**The reproducibility hole is closed.** Every published number for this pair
came from caches written before `common/prov.py` existed, with no record of
the flags used. They are now corroborated from a path that records everything.

Do not over-read the chi2/dof, which went from 11.5 to 3.11. That is not a
better fit: 600 sightlines against 1536 give error bars 1.6x larger, and
11.5/1.6^2 is about 4.5. M2 still fails its own sign-change test — predicted
0.01788 s/km against a measured crossing at 0.01531 — which is the same
missing shape that M3 supplies from the measured gas ratio.

### A default that silently moves a headline number

The first attempt at the above disagreed: c came out 2.96504 +- 0.186 against
the production 4.087 +- 0.134, which is **4.9 sigma**. f agreed at 1.2 sigma.

The cause was not sampling. Stage 10 defaults its common target to
`units.tau_eff_turner24`, giving 0.37187 at z = 3, while every production
number used the reference run's own raw tau_eff. Re-running with
`--tau-eff 0.42989` moved c to 3.77 and the disagreement to 1.3 sigma.

That f survives and c does not is exactly the expected signature: f is a
fraction and c is an additive amplitude in km/s, so rescaling tau by A moves
one and not the other.

`tau_eff_turner24` is the confirmed bug of the 2026-09-03 session, valid only
inside its calibration range. At z = 3 it is inside that range and is not
wrong — it is simply a **different** normalisation from the one the HANDOFF
prescribes ("the reference run's own raw value as the target, at every
redshift"). **A default that changes a headline number by 27% without saying
so is a bug even when both values are defensible.** Stage 10 should take the
reference cache's own `tau_eff_raw` as its default, or refuse to run without
an explicit `--tau-eff`. Recorded here rather than fixed, because fixing it
changes numbers and that belongs in its own step.

### Voigt is not the explanation for the SpecWizard residual

Re-extracting `data/regen_cdm_z5.0_n100.hdf5` with `--exact-voigt` and
comparing against the existing cache, which used the approximation:

    tau_eff  2.8510450 approximate   2.8510911 exact
    ln(exact/approximate) over 6234 unsaturated pixels:
        median +0.0000, sigma 0.0001  ->  0.01%

**Gap 5 of the V2 is closed.** Ours used an approximate Voigt and hers used no
profile at all, and the difference between exact and approximate on our side
is 0.01%. The 3.5% is the algorithm.

Incidentally `wsum_raw_med` on that file is 0.923, against the 0.924 the
HANDOFF records for cdm in murgia. Consistent.

### The 3.5% does not propagate into P1D where P1D is measured

Flux power ratio between the two tau fields, hers resampled onto our grid in
fraction of box and matched on tau_eff:

    k [s/km]   k [1/Mpc]   P_hers / P_ours
     0.0138       1.28         0.9998
     0.0275       2.55         1.0183
     0.0562       5.21         1.0345
     0.1101      10.22         1.0958   (5 sigma)
     0.2191      20.32         1.0217

The DESI window at z = 5 is 0.001 to 0.048 s/km. **Inside it the two codes'
P1D agree to 3%**, so the 3.5% pixel scatter does not propagate into the
measured quantity. **Gap 2 is closed where the forest is measured** and open
above it: the 9.6% at k = 0.11 s/km is a 5 sigma, non-monotonic feature that
white noise does not produce.

**The three highest-k bins are not usable, and the cause is on our side.**
Resampling with a linear interpolation is a low-pass filter whose power
attenuation is about cos^4(k dv/2): at k = 0.44 s/km that predicts 0.84 and
the bin measures 0.859. The decline at high k is the interpolation, not
SpecWizard.

This reverses an instruction given earlier the same day. It was argued that
Maria need not re-run the z = 5 file with H from the header, because
resampling cancels the grid difference. That is true for the pixel-by-pixel
comparison, which is robust to it, and false for P1D at high k, where the
interpolation sits in the middle of the measurement. The re-run is worth
asking for.

### Housekeeping that changes what path names mean

`lyman/cdm-box-40-1024` and `lyman/2-fct-box-40-1024` — the production pair —
were moved to `lyman/Old_sim/`, and the two directories previously named
`cdm-box-80-1024` and `fct-box-80-1024` were renamed to take their place, to
hold the new production runs with the line-of-sight output fixed.

**Any path in this repository or in earlier entries of this logbook that
reads `lyman/cdm-box-40-1024` refers to what is now under `lyman/Old_sim/`.**
The `relosz.py` commands in the 2026-09-16 entry above are among them. The
test runs were deliberately kept rather than deleted.

The ex-`box-80` directories are still the one thing in this analysis that was
never identified: they were named for an 80 Mpc/h box and contained a 40 Mpc/h
initial condition with production softening. They now carry production names.

### Suite checks before submitting

- **No `*_range_*` lines** in any of the ten parameter files; the generator
  documents their absence explicitly. The line-of-sight truncation bug will
  not recur.
- **Restarts are configured**: `delta_hours 3.0`, `max_run_time 11.0` under a
  12-hour wall, `resubmit_on_exit 1`. Whether a run fits in twelve hours
  stopped being a question.
- The SWIFT binary exists at the renamed path.

### Feedback: out of scope, with numbers

The binary is built `--with-subgrid=QLA`; the subgrid model is a compile-time
choice, so running with feedback is a second build with cooling and yield
tables, not a parameter change. It is out of scope for this work.

The statement that replaces it is quantitative rather than a hedge: the
threshold is a short lever, since raising it tenfold recovers only ~1.3% of
the gas; and for FCT to be consistent with the observed baryon budget at
z = 3 a model with a return channel would have to put back roughly 78% of
what QLA removed, a magnitude set by observation rather than by the subgrid
model. Both numbers are measured. Running the feedback model is not.

## 2026-09-16 (fourth) — stage 11 on the provenanced pair

Same re-derivation as the entry above, for the second headline.
`figures/drain_z3_200.txt`, from `dp1d_boot.npz` at the CDM-referenced target
and the stage 09 spectra, which are unchanged because they come from the
snapshots rather than the sightlines.

    quantity                production (1536)    new (600)
    chi2/dof M3             2.42                 0.595
    delta chi2 M2 -> M3     63.7                 17.63
    g sign change           2.7 Mpc^-1           2.725 Mpc^-1
    3D ratio range          0.806 to 1.59        0.7981 to 1.5943

The delta chi2 falls by more than the 1/1.6^2 that larger error bars predict —
24.5 expected, 17.6 measured — but M3 still beats M2 at equal parameter count
by about 4.2 sigma, and the conclusion is unchanged: the P1D difference is the
measured 3D gas difference, propagated.

### The 1.8 sigma fit-free violation was noise

The 2026-09-10 entry recorded one bin falling outside the positive-kernel
bound at 1.8 sigma, described there as suggestive rather than demonstrated.
**On independent ray positions every testable bin is inside, at n_sigma =
0.00.** It was noise. Correct this wherever the 1.8 sigma is quoted.

The lowest P1D bin still cannot be tested, because the 3D band starts at
0.1515 Mpc^-1 and that bin sits at 0.1070. Unchanged, and still a box-size
question.

**A caveat on the stage's own wording.** When every bin falls inside, the
stage prints "consistent with flux and gas changing by the same fraction".
That overstates what the bound shows. The band is [0.798, 1.594] — wide — so
falling inside is easy and is not a test of equality. The fitted amplitude is
1.88, which is 9.7 sigma from 1. Both statements are true and the sentence
invites misquoting them as one.

### No free additive constant is needed

    M3  alpha = 1.87927 +- 0.09081   c = 0.46864 +- 0.08502   chi2 = 4.16 / 7
    M5  a_sup = 1.87927 +- 0.09081   a_exc = 2.84289 +- 0.22720  chi2 = 4.16 / 7

M5 has no constant term and costs nothing against M3. **The two measured 3D
components account for the whole P1D difference on their own.** The boost c
that stage 10 fits as a free parameter — 3.77 km/s — is therefore not an extra
ingredient: it is what the measured small-scale gas excess produces. The
primordial excess does not need a parameter of its own in this fit; it is the
gas excess.

M4 remains degenerate by construction, cond(N) = 1e17, and the nesting
inequality holds exactly at 4.16 <= 4.16. Read M5.

### The two responses are different

a_sup = 1.879 +- 0.091 is the flux response to the large-scale gas deficit;
a_exc = 2.843 +- 0.227 is the response to the small-scale gas excess. They
differ by 0.964 against a combined error of 0.245: **3.9 sigma.** The forest
does not respond to the two halves of g(k) with one amplitude, which is the
whole reason the split templates exist.

That both are of order 2 is the order expected when the neutral fraction goes
as the square of the density, but the value the fluctuating Gunn-Peterson
approximation actually predicts has not been computed here. Suggestive, not a
result.

### Still a missing shape

Residual signs: M2 `---+++++-`, M3 and M5 `-++++-++-`. Better than a single
constant fraction, and still a run of four. chi2/dof of 0.595 on 9 bins is on
the low side (p about 0.76), so the error bars may be slightly generous. The
sign run is the thing to chase, not the chi2.
\n
## 2026-09-16 (fifth) — the sampling gap, what sets the drain, and two false alarms

Four things measured after the entries above, recorded together.

### The sampling gap, measured (this belongs chronologically before the third entry)

`stages/01_extract_los.py` on the 600-ray z = 3 files. The extractor's own
diagnostics say more than the particle counts did.

    wsum_raw_med       CDM 0.8548        FCT 0.5014
    frac_below_floor   CDM 0 (max 0.002) FCT 0.0024 (max 0.019)

`wsum_raw_med` is the SPH partition of unity before the Shepard correction:
how much of the kernel weight finds particles. **Half of it falls on nothing in
FCT.** The murgia case that `HANDOFF` pending 1 was written for showed
0.924 -> 0.771; this pair shows 0.855 -> 0.501. And the Shepard floor
intervened on up to 1.9% of FCT pixels against essentially never in CDM: those
are pixels with too little gas to interpolate at all. Shepard renormalisation
fixes the mean and not the variance.

**This makes the compensated-deletion test calibratable.** The criterion for
the test being correctly set up is that deleting a fraction f of the CDM gas
particles brings CDM's `wsum_raw_med` down to ~0.50. Start at f = 0.414, the
tracer gap, and tune against wsum rather than assuming it.

Two consistency checks passed. Raw tau_eff from 600 independent ray positions
is 0.42989 (CDM) and 0.40426 (FCT), against 0.42461 and 0.40350 from the
production 1536-ray caches at different positions -- 1.2% and 0.2%. Ray
placement is not biasing anything, and FCT is less opaque, as it must be if
the threshold took more of its gas.

Grid for those files, for the record and for the SpecWizard comparison:
2048 px, v_box = 4497.9099 km/s, dv = 2.196245 km/s,
H(z=3) = 306.3077 km/s/Mpc from `Cosmology/H`, Gamma_HI = 8.27580e-13 (HM12).

### Where the SpecWizard comparison stands

**Settled:** in the diffuse gas at z = 5 the two codes agree to 3.5% with a
-0.5% median bias over 1087 pixels; the 2042-vs-2048 grid difference is fully
accounted for by the H(z) convention; the flux power ratio is 1.00 to 1.03
inside the DESI window, so the pixel scatter does not propagate into what is
measured; and the Voigt profile is not the explanation, at 0.01%.

**Not settled, in order of weight:** FCT, since the check is CDM only and the
wsum numbers above say the extractor works in a different regime in each box;
z = 3, where every production number lives; and the dense regime, which z = 5
cannot reach at all.

### What sets the drain: sigma at 10^8 M_sun, not the Nyquist scale

Twelve runs in `lyman/more_power` -- six `NB` (broken primordial spectrum,
f_pbh = 0) and six `poisson` (Poisson term, no break) -- share Panphasia phases
with production and differ only in the transfer function. Conversion fractions
come from header arithmetic; the transfer functions give the linear field at
z = 200 exactly.

Binning the density field on a scale R and asking which R makes both families
fall on one curve gives **R = 0.067 Mpc/h, i.e. M = 1.05e8 M_sun/h**:

    conv(z=7) = 3.06% x (sigma_R / sigma_R,CDM)^3.19     rms 7.6%

Zero rank inversions across twelve models spanning a factor 7.4 in conversion
(2.98% to 22.16%). Two different mechanisms, one relation.

**The obvious label does not work.** Ranked by Delta^2 at the Nyquist scale the
rank correlation with conversion is only +0.46, and the failure is stark:
`poisson_1` has the most Nyquist power of all twelve (Delta^2 = 0.0500, at the
2LPT ceiling) and converts 3.41%, while `NB_1` has seven times less (0.0069)
and converts 10.12%. The three NB models with identical Delta^2 = 0.0291
convert 22.16%, 14.53% and 6.22% -- a factor 3.6 at fixed Nyquist power.

Power below ~10^8 M_sun does not convert gas, because those scales do not
collapse. That is the scale where Colazo et al. (2025) find the FCT subhalo
excess, which is a consistency rather than a derivation.

**Production is outside the grid and the relation cannot be extrapolated.** At
the same R, sigma_FCT/sigma_CDM for the production model is **6.17**, against a
grid spanning 1.00 to 1.94. In raw power, P_FCT/P_CDM is 8 at k = 10 h/Mpc,
285 at k = 40, and 1870 at k = 80. The power law predicts over 1000%
conversion there, which is the fit announcing it has left its regime. The grid
calibrates the mechanism; it does not predict production. A CDM run at the
grid's own `sc` particle load would anchor the family on a measured zero
instead of the `poisson_6` proxy used here.

### False alarm 1: the 2LPT criterion

Raised and withdrawn the same day, kept because the wrong number was quoted
first.

Production FCT (`IC_lyman_alpha/6_10^6/B40`) starts at z = 200 with
`ParticleLoad = masked` and `GridRes = 1024` in a 40 Mpc/h box. Computing
Delta^2 at the **monofonIC grid** Nyquist of 80.4 h/Mpc gives 1.63, which is
33 times the Delta^2 <= 0.05 criterion used to design the twelve-model grid.
That number was quoted as a possible invalidation of the production run.

**It is the wrong k.** With a masked load the grid is not what the simulation
represents. Gas sits on 512^3 and dark matter on 4 x 512^3, so:

    k_Nyq [h/Mpc]              Delta^2 FCT
    80.4   monofonIC grid         1.63     <- not the relevant scale
    63.8   dark matter particles  0.83
    40.2   gas particles          0.205

Four times over at the gas Nyquist and seventeen at the dark matter one, not
thirty-three. `IC_lyman_alpha/Validate_ic.py` makes exactly this argument in
its docstring and it is the standard one.

Two further points, and the second closes it. Reproducing the input P(k) --
which is what `Validate_ic.py` checks -- is necessary but not sufficient,
because a 2LPT field with Delta^2 ~ 1 still reproduces the linear P(k) at
z_start; what degrades is the higher-order displacement, which the power
spectrum cannot see. But **2LPT transients decay as a^-2**, so from z = 200 to
z = 3 the error is suppressed by (201/4)^2 ~ 2500, and at Delta^2 between 0.2
and 0.8 there is no shell crossing in the initial conditions. The concern does
not survive that.

Closed unless a direct measurement of Delta^2 from the initial-condition
particle distribution says otherwise.

### False alarm 2, and one real problem, from the same logs

Job `1534358`, reported as `FAILED` with exit code 1 after 27 seconds, was
**the dry run**, and it passed: *"Time integration ready to start. End of
dry-run."* The exit code is the usual MPI complaint at teardown. It was
briefly treated as a startup failure in a queued run.

The dry run did confirm the suite is sound: threshold 3000 applied where
intended, the correct initial conditions read, 16777216 gas and 67108864 dark
matter particles, softening 0.003600 / 0.001400 Plummer, all three output
lists read, restarts every three hours, and `--line-of-sight` and `--power`
both in the engine policies. No `*_range_*` lines anywhere in the ten
parameter files, so the line-of-sight truncation bug will not recur.

**The real problem is in the leg (a) initial conditions, and both are
affected.** `slurm-1531635.out` (FCT) and the corresponding CDM job both ended
`CANCELLED ... DUE TO TIME LIMIT` at 20:07 and 20:12. The FCT log shows all
eight ranks writing `PartType1` and **only two of eight writing `PartType0`**
before the kill. The two leg (c) jobs, eight times smaller, completed in 2:39
and ended `Done writing SWIFT IC file`.

So `IC_N1024B080_200_{cdm,fct}.hdf5` are truncated in their gas. Both were
regenerated with a longer wall time, and the SWIFT jobs waiting on them were
held. The check that they came out whole is the header `NumPart_Total`
against the actual dataset lengths, plus gas masses that are not zero.

### A note on the cosmology, settled

The dry run reports `Omega_k = 0.001389` and `N_nu = 0`. The production z = 3
line-of-sight file reports `Omega_k = 0.00138918`, `N_nu = 0`: identical, so
the resolution test is clean. The origin is exact -- the monofonIC config uses
`Omega_m = 0.306` with `m_nu1 = 0.06`, while the SWIFT parameter files declare
`Omega_cdm + Omega_b = 0.3046109` with no neutrino block, and
0.306 - 0.3046109 = 0.0013891. The initial conditions carry a massive neutrino
that the runs do not, and SWIFT puts the difference into curvature. It cancels
in every ratio; it matters only if absolute P1D is ever quoted against a
Planck baseline that includes 0.06 eV.
\n
## 2026-09-16 (sixth) — what a_exc actually measures, and why shot noise is degenerate with it

A correction to the reading of the stage 11 split, worked out while preparing
to present it. The numbers stand; the interpretation in the fourth entry --
"a_exc is the response to the small-scale gas excess" -- is too strong.

**The split is by the sign of g, not by scale.** `g_plus` is where FCT has less
gas power and `g_minus` where it has more. That these land at large and small k
is because g changes sign exactly once, at 2.725 Mpc^-1. No k cut was chosen;
the data placed it.

**a_sup is not the drain.** The drain is `g` itself -- the measured gas that is
missing. a_sup = 1.879 is how strongly the flux responds to it. That it comes
out near 2 is the order expected when the neutral fraction goes as the square
of the density, but that calculation has not been done here.

### The fit window lies almost entirely on the deficit side

The DESI window at z = 3 is 0.00100 to 0.03185 s/km, which at 76.5820 Mpc^-1
per s/km is **0.077 to 2.44 Mpc^-1**. The sign change is at **2.725**. So the
window never reaches the region where g is negative.

The excess template therefore enters the fit only through the tail of the
integral, since `T[g](k)` integrates g over all k' > k. Stage 11 already
reports this -- `T[g_minus]` is "nearly constant across the fit window", which
is why M4 is degenerate against the free constant and why M5 works at all:
**in the window, T[g_minus] IS the constant.**

So `a_exc = 2.843 +- 0.227` is well measured, at twelve sigma from zero, but
what it measures is **the integrated small-scale gas excess folded down into
the window as a near-constant offset** -- not a response resolved in scale.

### And shot noise has the same functional form

White noise in tau is constant in k. So is `T[g_minus]` inside the fit window.
**They are degenerate.** With `wsum_raw_med` at 0.855 in CDM against 0.501 in
FCT -- half the SPH kernel weight falling on nothing -- there is a concrete
reason to think some of a_exc is sampling rather than gas.

This upgrades the compensated-deletion test from a check on the side to the
measurement that decides whether a_exc is physics. It is the same test as
before: delete a fraction f of the CDM gas particles, rescale the survivors'
masses by 1/(1-f), re-extract, and tune f until CDM's partition of unity
reaches FCT's 0.50. What it returns is not just a noise floor at high k -- it
is a direct estimate of how much of the 2.84 is not gas.

**What can be said today**, and what should be said when this is presented:
the large-scale half is measured and understood; the small-scale half is
measured and not yet separated from the sampling noise, and the test that
separates them is designed and pending.

### A note on the figure

`figures/drain_z3_200.png` draws the fit-free bound as a flat band from 0.798
to 1.594, the extremes of the 3D ratio over the kept band. Every testable P1D
bin falls inside it, and the stage prints that the data are "consistent with
flux and gas changing by the same fraction". The band is wide enough that
falling inside is nearly free, and the fitted amplitude is 1.88, which is 9.7
sigma from 1. Anyone reading the figure without that caveat will read
agreement where there is none. Also, the M3 curve is invisible because M5 lies
exactly on top of it -- which is itself the result, not a plotting fault.

## 2026-09-29 — the sampling floor measured; a_exc survives, and the rise with k is physical

The compensated-deletion test designed in the `(sixth)` entry was implemented
(`--thin-frac` in stage 01, commit 8fe8d01) and run. It decides the question
that entry left open.

### Two corrections to the test as it was designed

**The 1/(1-f) mass rescale is not the default, and would have broken the
calibration.** `n_HI` and `wsum` are both linear in the particle mass, so under
Shepard normalisation the rescale cancels exactly, pixel by pixel -- including
cancelling the very `wsum` drop the test calibrates against. It survives as
`--thin-compensate`, a null test; the only place it does not cancel is where
`w_floor` bites. What preserves tau_eff is not the rescale: it is that `n_HI`
and `wsum` are both linear in the particle NUMBER too, so the Shepard-corrected
field is insensitive to tracer count in the mean.

**f = 0.414 was not tuned.** E[wsum] = (1-f) wsum_full exactly, so the
calibration is a prediction, not a fit: 5887 particles per ray in CDM against
3451 in FCT gives f = 0.4138, and 0.8548 x 0.5862 = 0.5011 against FCT's
measured 0.5014. **The FCT partition-of-unity deficit is therefore pure tracer
count.** hsml did not adapt to the sparser spacing -- if it had, the partition
of unity would have been restored -- which is why the test deliberately does
not rescale hsml either.

The run came out where predicted: `wsum_raw_med` 0.4934 (slightly past FCT's
0.5014, so the floor is if anything generous), `frac_thin` 0.4147, and
`tau_eff` 0.43081 against 0.42989 -- **0.21%**, which measures the linearity
claim instead of assuming it.

### The floor, and a_exc

Stage 10 on (cdm, cdm_thin), zero gas change by construction, DESI window:

    M0   c = 3.278e-02 +- 8.770e-03 km/s      chi2/dof = 2.081
    M2   c = -8.17e-03 +- 2.42e-02 km/s       (consistent with zero)

Stage 11 does not print `T[g_minus]`, but it follows from the model algebra:
M3 and M5 are the same fit, so 1.87927 T[g-] + 0.46864 = 2.84289 T[g-] gives
**T[g-] = 0.4863 km/s**, constant across the window. M4 gives 0.48633 by an
independent route. The small-scale term therefore contributes
a_exc x T[g-] = 1.383 km/s to DP1D.

    sampling contamination of a_exc = 0.0328 / 0.4863 = 0.067
    a_exc measured                  = 2.843 +- 0.227
    a_exc corrected                 = 2.776

**Sampling accounts for 2.4% of a_exc, a third of one error bar.** For the
conclusion to change, the correlated floor would have to be ~20x the random
one; the evidence available says ~2x (the Shepard floor bit on 0.88% of thinned
CDM pixels against 1.9% in FCT). The degeneracy identified in the `(sixth)`
entry is real in form and negligible in size. **The small-scale half of the
result is now separated from the noise**, and the `(sixth)` entry's closing
statement -- that it was measured but not separated -- no longer holds.

### Outside the fit window, the thinning does bite, and the rise still survives

Stage 10 with `--window all` on both pairs, same bins. Ratios:

    k [Mpc^-1]   real            thinning only     real corrected
      9.95       1.2759 0.0181   1.0260 0.0039     1.250
     13.64       1.1615 0.0197   1.0213 0.0042     1.140
     18.61       1.1255 0.0335   1.0035 0.0055     1.122
     25.41       1.4191 0.0925   0.9809 0.0130     1.438
     34.77       2.1661 0.3003   0.9661 0.0335     2.200
     47.50       2.1167 0.4331   0.9564 0.0566     2.160

Random deletion alone produces a 2.6% excess at 6.9 sigma near 10 Mpc^-1 --
a hump, not flat white noise, peaking near 10 and dead by 18.6. It is entirely
outside the DESI window (which ends at 2.44 Mpc^-1) so it touches no fit. It
accounts for at most 13% of the real excess, and **above 20 Mpc^-1 it runs the
other way**, so correcting for it makes the real excess larger.

The measured 3D gas ratio rises monotonically over the same range: 0.8055 at
0.15, crossing 1 at 2.725, and **1.5943 at 27.33 Mpc^-1 and still rising**
where the band is cut at the grid Nyquist of 27.3846.

### The attenuation is the result

Against the production linear matter ratio at matched k:

    k ~  6.8 Mpc^-1    linear    8     measured gas  1.14
    k ~ 27.2 Mpc^-1    linear  285     measured gas  1.59
    k ~ 54.5 Mpc^-1    linear 1870     measured P1D  ~2.16

**A factor 1870 arrives as 2.1.** The qualitative signature survives -- both
curves rise with k, and that rise is now established as physical rather than
sampling -- but three orders of magnitude of amplitude do not. That is a
sharper statement than "the P1D preserves the linear signature", and it is a
warning to anyone using a density threshold to constrain small-scale power.

**What it does not yet separate** is how much of that compression is non-linear
gravity, how much is gas physics, and how much is the threshold. That needs
`r_matter(k)` at z = 3 in the same bins; `figures/pk_z3_{CDM,FCT}.txt` are gas.
It is a Pylians run on the z = 3 snapshots and it is the missing figure: matter
and gas ratios overplotted, the gap between them being the threshold.

### One trap in that output

The M0 and M2 fits printed by the `--window all` run are meaningless --
chi2/dof of 60.8 and 63.7, and f = -0.0113. Fitting a constant fraction across
a ratio that runs from 0.76 to 2.17 has no content. That run is for the table
only; `f = 0.249 +- 0.012` from the DESI window remains the number.

## 2026-10-14 — the matter ratio was already on disk, and it says gravity did it

Open item 7 was recorded as a pending Pylians run on the z = 3 snapshots.
**It was not one.** Stage 09 deposits four fields and writes five auto
spectra, so `figures/pk_z3_{CDM,FCT}.npz` already carry `P_dm`, `P_matter`
and `P_baryon` next to `P_gas`, in the same 443 bins, from the same
snapshots — and `P_matter` was validated against SWIFT's own
`power_matter_*.txt` at the time, median ratio 1.0000 and 1.0013 over
k = 0.2567 to 13.6379. The statement in the 2026-09-29 entry that those
files "are gas" was wrong: they are seven-column files and only the first
data column is gas. The measurement was on disk for a month; what was
missing was the division. `stages/12_matter_vs_gas.py` is the division, and
it needs no cluster.

### The numbers

Ratios FCT/CDM at z = 3, paired phases, same grid, same mass assignment.
`r_dm` is PartType1 minus the converted IDs — 536,870,912 particles of the
same mass in **both** runs, so it is gravity with nothing else in it.

    k [Mpc^-1]   linear*   r_dm    r_matter   r_gas    r_baryon
      0.152         -      0.9975   1.0002    0.8055    1.0151
      1.012         -      1.0084   1.0108    0.8648    1.0236
      2.725         -      1.0656   1.0657    1.0056    1.0665
      6.792        8.1     1.2111   1.1946    1.1403    1.1091
     13.638       48.6     1.4946   1.4262    1.2153    1.1295
     19.950      129.5     1.7974   1.6556    1.3349    1.1459
     27.331      291.8     2.1437   1.8908    1.5943    1.1507

\* interpolated log-log through the three anchors logged on 2026-09-16
(8 at 10 h/Mpc, 285 at 40, 1870 at 80), **not** computed from a transfer
function. The real curve needs the production monofonIC transfer function,
which is the same input A_P and A_b need (open item 3). Quote the anchors,
not the curve.

### The verdict on the 1870 → 2.1 attenuation

In excess-above-unity terms, E = r − 1:

    E_dm / E_linear    = 3.0e-2 at k = 6.8 ;  3.9e-3 at k = 27.3
    E_gas / E_dm       = 0.67   at k = 6.8 ;  0.52   at k = 27.3

**Non-linear gravity does 99.6% of the compression at k = 27 Mpc⁻¹, and
the baryons do the remaining factor 1.9.** The threshold is not what kills
the primordial signature; mode coupling is. This is the Murgia+2019 panel-b
statement — non-linear evolution washes out the PBH signature in 3D matter —
measured on this pair, at this redshift, for a model with 36 times their
power ratio. The repository already reproduced that panel at z = 5 to 0.2
percentage points; this is the same physics at an amplitude where it costs
two and a half orders of magnitude.

The honest version of the headline therefore changes. "A factor 1870 arrives
as 2.1" is still true and is still the warning to anyone using a density
threshold to constrain small-scale power — but the threshold is the junior
partner in it. What the threshold does own is the **large-scale** half: at
k = 0.15 Mpc⁻¹ the matter ratio is 1.0002 and the gas ratio is 0.8055. There
is no gravitational excess there to attenuate. That deficit is manufactured
by the scheme, and it is the part of the signal that is a statement about
QLA rather than about the model.

### What this does NOT separate

Pressure smoothing from the density threshold. Both act only on the gas, in
the same bins, and one snapshot pair cannot tell them apart. `r_baryon` looks
like the lever and is not: the mixture is 86/14 gas-to-converted in CDM
against 51/49 in FCT, so it compares two different mixtures of two different
fields, and the converted particles have been collisionless and moving since
conversion. Stage 09's caveat stands and the stage repeats it.

The run that separates them is the threshold leg of the suite — Δ = 3000,
both models, same phases — by differencing `r_gas` at two thresholds with
everything else fixed. That makes the threshold leg a measurement rather
than only a control.

### Three things that could falsify this and what decides each

1. **The high-k matter ratio is a CIC/aliasing artefact.** Stage 09's own
   control stopped at 13.6379 Mpc⁻¹, which is 0.5 k_Nyq; everything above
   that is unvalidated and the figure shades it. Decided by re-running
   stage 09 with `--ngrid 1024` (or `--mas PCS`) and re-dividing. Note the
   verdict does not depend on it: at k = 13.6, inside the validated band,
   linear is ~49 and r_dm is 1.49, which is already 97% compression.
2. **Shot noise.** Matter shot noise is 0.21% of P_matter at the Nyquist bin
   and subtracting it moves r_matter in the fourth decimal. Gas is the one
   to watch — FCT has 1.71× CDM's gas shot noise on 41% fewer tracers, 20.7%
   of P_gas at the Nyquist bin — but subtracting it moves r_gas from 1.5943
   to 1.5633, 2%. Both are in the stage output.
3. **The linear anchors.** They are three logged numbers, interpolated. If
   the real transfer-function curve is steeper or shallower the percentages
   move. The verdict survives any plausible version of it: compression of
   two and a half orders of magnitude does not become a threshold effect
   because the linear ratio was 200 instead of 285.

### Housekeeping

`figures/matter_vs_gas_z3.{txt,npz,png,log}` written. The figure overplots
the four measured ratios, the interpolated linear curve, and the measured
P1D ratio points from the 2026-09-29 `--window all` run, which were never
written to a file and are carried in the stage with their provenance. The
M0/M2 fits from that run remain meaningless (χ²/dof 60.8, f = −0.011) and
are deliberately not carried.

## 2026-10-14 (second) — handoff: section 0 rewritten, the suite has finished

No new measurement. Recorded because the next session starts cold.

`HANDOFF` section 0 had been dated 2026-09-04 with a growing list of
"superseded" notices on top of it, which is the failure mode that file warns
about. It is now rewritten as of today and the old one is kept, unaltered,
as section 0-bis, because its Murgia cross-validation tables and its QLA
census are the provenance of numbers still in use. Its punch list is marked
dead rather than deleted.

**Pato reports the new simulations have finished running.** Nothing has been
analysed. The state as reported: the ten forest runs behind the suite, with
the deciding pair being jobs 1534768 / 1534769 (leg (c) base, z_reio 7.5,
Δ = 1000); jobs 1534772 / 1534773 for leg (a), released after its initial
conditions were regenerated whole; and the twelve `more_power` runs, last
seen crossing z ≈ 3.4. The Clementina working tree was `-dirty` over commit
`50812891`: there are uncommitted local changes there.

The three things that come next, with their commands, are in section 0. The
order is: the resolution leg (the question the suite was built for), then the
Δ = 3000 leg (which today's result promotes from control to measurement),
then a second redshift, which every new run can now supply because they all
carry the z = 5 → 2 output list.

One caveat worth repeating here because it will decide whether the new runs
can be used directly: the new parameter files carry no `*_range_*` lines, so
their line-of-sight output should be whole. If it is, the substitution that
every P1D number in this repository rests on — regenerated rays in place of
SWIFT's own — can finally be checked against the thing it replaced, which is
narrative open item 6.

## 2026-10-15 — masked vs sc: checked, not a confound

A verbal note had it that the box-40 production pair was generated with
`ParticleLoad = masked` and the low-resolution legs with plain `sc`. That
would have put a second variable into the 1/8-mass-resolution test, on top of
`GridRes`.

Checked against the `conf.conf` that generated each IC:
`IC_lyman_alpha/CDM/6_10^6/B40/`, `IC_lyman_alpha/6_10^6/B40/`,
`IC_lyman_alpha/low_resolution/{CDM,FCT}/c/`. All four: `ParticleLoad =
masked`, `ParticleMaskType = 2`, the same PANPHASIA descriptor, the same
cosmology, and `PanphasiaMinRootResolution = 1024` — which is what makes the
512³ phases the 1024³ phases. The only differences are `GridRes` (1024 vs
512, the variable under test) and `transfer_file` (the model). **No
confound.**

Naming trap found on the way: `IC_lyman_alpha/6_10^6/B40/conf.conf` is the
**FCT** config (`transfer_file = tf_200_v_fct_CLASS.csv`) but writes
`IC_N1024B040_200.hdf5`, with no suffix. The CDM sibling is
`IC_lyman_alpha/CDM/6_10^6/B40/`, which writes `..._cdm.hdf5`.

The `more_power` grid is set up differently: `ParticleLoad = sc` and transfer
functions from `tf_z/grilla12/*_camb.csv`. That matters for its CDM anchor
(next entry), not for the resolution test.

## 2026-10-18 — z = 3 across the whole suite, a first look with 768 sightlines

`scripts/run_extract_z3.sh`: stage 01 with `--max-los 768` on 22 runs on one
node, then stage 04 per group. `--max-los` takes the first 768 sightlines in
file order, not a random sample. They are the same 768 in both models of a
pair, so the ratios are fair, but noisier and less representative than the
number suggests. NB_2, NB_3 and NB_4 had not reached z = 3 at the time; all
have now.

**Native LOS, a first number.** The new CDM b40 (`lyman/cdm-box-40-1024`,
whole LOS output), all 6144 native sightlines: raw τ_eff = 0.42458, against
0.42989 from 600 regenerated rays of the old pair, −1.2%. Not yet a
validation of open item 6: different run, different sightlines, no FCT side.

**`more_power` against CDM b40: not interpretable yet.** `--norm none`, at
k = 0.003 s/km the ratios run from 0.72 (NB_1) to 0.86, and poisson_1 … 6 sit
flat at 0.80–0.84. Their raw τ_eff is 0.357–0.396 against 0.425. Two reasons
not to read it: the normalisation, and the reference — the grid runs `sc`
particle load and CAMB transfer functions, while CDM b40 is `masked` with its
own TF file. A ratio that hardly moves across six Poisson amplitudes looks like
a baseline offset, not physics. It needs a CDM anchor on the grid's own setup.

**Low resolution, and a false alarm.** Raw (`--norm none`), every
low-resolution FCT absorbs *more* than its CDM — τ_eff 0.584–0.594 against
0.456–0.468 — and FCT/CDM is above 1 at every k. That read as the drain
reversing at 1/8 the mass resolution. It is the mean flux. Renormalised to each
leg's own CDM raw τ_eff (`figures/p1d_z3_*_n768_te.txt`):

    k [s/km]      a      delta   zreio6  zreio75  zreio9  | old pair, full res (dp1d_40)
    0.0030      0.938   0.930   0.912   0.897    0.877    | 0.777 (k = 0.0028)
    0.0050      0.983   1.040   0.995   0.938    1.012    |
    0.0100      1.109   1.060   1.082   1.093    1.139    | 0.929 (0.0105)
    0.0300      1.395   1.343   1.380   1.384    1.354    | 1.134 (0.0272)
    0.0600      1.511   1.583   1.571   1.587    1.574    | 1.200 (0.0510)

The large-scale deficit survives the normalisation but is about half as deep
at 1/8 the mass resolution — 6–12% against 22% — the ratio crosses 1 between
0.005 and 0.01 s/km instead of at 0.0143, and the small-scale excess is larger.
Δ = 3000 against Δ = 1000 on the same low-resolution pair: τ_eff equal to 0.2%
in both models, ratio 0.93 against 0.90, inside the noise. The three z_reio
legs cannot be told apart at this noise.

Reading, preliminary: **the drain amplitude moves with resolution**, which is
branch B of the narrative — an upper bound, with the small-scale excess as the
signal. Not a verdict, for three reasons. The full-resolution column is the old
pair with regenerated rays and 1536 sightlines, while the low-resolution columns
are native rays and the first 768. The deciding quantities are the conversion
fraction and r_gas at matched particle mass (stages 13/09), not run yet on the
1/8 legs. And the full-resolution side should be the new pair.

**The threshold leg cannot do what it was promoted to do.** `c/delta_dif` is a
512³ leg. At that resolution the threshold barely bites, so Δ = 3000 against
1000 says little about the threshold at production resolution, which is where
the factor 1.9 of open item 7 was measured. Splitting pressure smoothing from
the threshold at 1024³ needs a 1024³ Δ = 3000 pair, which does not exist.

## 2026-10-27 — stage 13: the 2.4 was 2.65

`stages/13_initial_overdensity.py` replaces stage 07's binned medians with
exact mass-weighted medians over the particles — sort Δ, accumulate the mass,
cut at half — so the Δ = 1.4 clipping that made 2.4 a lower bound is gone. It
imports the Δ definition, the ID matching and the units from stage 07, so the
quantity is the same one. Old pair, Δ at z = 198, conversion by z = 3:

                   converted   surviving   separation
    CDM              1.02801     1.00072     0.02729
    FCT              1.06885     0.99646     0.07239
    separation FCT / CDM = 2.652

Converted by ID 14.08% / 49.83% (by mass 13.81% / 48.65%); no non-positive gas
masses. Histogram over the whole data range, Δ = 0.675–2.703, nothing outside
it. **Quote 2.65, not 2.4–2.7.** Outputs in
`figures/qla_initial_overdensity.{png,pdf,json,txt}`.

## 2026-11-18 — handoff: everything has run; the QLA criterion confirmed

No new measurement. Recorded because the next session starts after a month.

**All 24 runs are complete to z = 1.8**, checked by reading the redshift of
every LOS file: the new production pair (`lyman/cdm-box-40-1024`,
`lyman/fct-box-40-1024`, 38 LOS outputs each), the ten low-resolution runs and
the twelve `more_power` runs (17 each). The queue is empty.

**QLA converts on density alone.** In the SWIFT build used,
`src/star_formation/QLA/star_formation.h` converts when `physical_density >
mean_density_Omega_b * over_density`, with `QLAStarFormation:over_density:
1000` in the `used_parameters.yml` of both pairs. There is no temperature
condition: the `T < 10^5 K` cut of Viel et al. (2004) and of GADGET-III is not
in our runs. The entropy floor is `over_density_threshold: 10`,
`temperature_norm_K: 8000`. Any description of our scheme with a temperature
cut is wrong.

**Registry.** `common/runs.py` had `fct40 -> 2-fct-box-40-1024`, which stopped
existing at the top level when the old pair moved to `Old_sim/`, and
`cdm80`/`fct80` pointing at directories deleted since. Now `cdm40`/`fct40` are
the new pair, `cdm40_old`/`fct40_old` the old one, and the low-resolution legs
have names. Every number up to 2026-10-14 is the old pair.

**The Clementina working tree**, reported `-dirty` over `50812891`, is at
`8fe8d01` with no modified tracked file — the dirt is untracked outputs — so
it can fast-forward to `main`.

Scripts committed, all sbatch files launched from the repository root:
`scripts/run_extract_z3.sh` (the 768-sightline survey; on the cluster it ran
as `scripts/run_test_p1d_all.sh`), `scripts/run_initial_overdensity.sh`
(stage 13), and `scripts/run_new_pair_ratio.sh` (FCT/CDM with N random
sightlines, the same ones in both models; written, never launched).

## 2026-11-18 (second) — the census on the new pair, from SWIFT's own spectra

Plan for the next round written as
[`PROTOCOL_2026-11-18_validation_suite.md`](PROTOCOL_2026-11-18_validation_suite.md):
four measurements (the new pair, the threshold, extra power, z_reio), and the
track by which SpecWizard produces the flux numbers that get quoted. Every
extraction job now writes `figures/los_manifest.tsv` with the checksum of
each sightline sample.

### SWIFT's gas spectrum is normalised to the matter density

Every run since 2026-09 asked SWIFT for `gas-gas` (and the new pair and the
legs for `gas-matter`) at 38 redshifts, so the gas census needs no snapshot.
Read raw, it gives r_gg(0.15 Mpc⁻¹, z = 3) = **0.285** on the new pair,
against 0.8055 from stage 09 on the old one. The cause is in
`src/power_spectrum.c`: every species is turned into a contrast with
`meanrho = Omega_m * critical_density_0`, so P_gas,SWIFT = (M_gas/M_tot)² ×
P_δgas. A run that converts more gas has less gas power for that reason
alone. Stage 14 divides it out with M_gas/M_tot from the run's own
`statistics.txt` at the redshift of each spectrum. **Never read a SWIFT gas
spectrum ratio without that factor.**

### The new pair reproduces the old one

    new pair, z = 3          fgas = M_gas/M_tot     r_gg(0.15)   r_mm(0.15)
    cdm40                    0.1375
    fct40                    0.0819                 0.8027       1.0002
    old pair, stage 09                              0.8055

Converted by particle count at z = 3 (stage 15, headers): **14.08% and
49.83%**, the old pair's numbers to the last digit. Same phases, same
resolution, so this is the expected answer, and it is the first time it has
been measured on a second run.

D = r_gg/r_mm at k = 0.15 Mpc⁻¹ **evolves strongly**: 0.601 at z = 5, 0.803
at z = 3, 0.913 at z = 2.2. The drain is largest early and is partly erased
as the gas re-collapses onto the matter.

### Resolution, box size, threshold and z_reio, in 3D

All at k = 0.15 Mpc⁻¹, FCT/CDM within each leg:

    D(0.15)            z = 5    z = 3    z = 2.2   conv z=3 (CDM / FCT, by mass)
    full res, new      0.601    0.803    0.913     13.8% / 48.7%
    1/8 mass (c)       0.738    0.830    0.900      9.6% / 25.3%
    80 Mpc/h (a)       0.731    0.833    0.906
    c, Delta = 3000    0.749    0.829    0.893
    c, z_reio 6 / 9    0.737 / 0.738   0.830 / 0.830   0.900 / 0.900

- **Resolution.** At 1/8 the mass resolution FCT converts half as much
  (25% against 49%), yet D at z = 3 moves only from 0.80 to 0.83. The
  difference is large at z = 5 and gone by z = 2.2. That does not match the
  768-sightline flux first look (deficit half as deep), which used the first
  sightlines in file order. The random-sightline flux on both resolutions is
  queued and decides which one to believe.
- **Box size.** Leg a (80 Mpc/h, the particle mass of c) agrees with c to
  0.3% at z = 3. Nothing at k = 0.15 Mpc⁻¹ depends on the box.
- **Threshold at 512³.** Delta = 3000 against 1000: r_gg +2.3% in CDM, +2.1%
  in FCT; the FCT/CDM drain is the same to 0.2%. As expected at this
  resolution, and it says nothing about 1024³.
- **z_reio.** At k = 0.15 Mpc⁻¹ the gas power changes by less than 0.1%
  between z_reio = 6, 7.5 and 9, in both models, from z = 5 to 2.2; at
  k = 27 Mpc⁻¹ in FCT by 0.7% (z_reio 6) and 0.3% (z_reio 9). FCT/CDM is the
  same for all three to 0.1%: in the 3D gas, extra power and reionization
  redshift separate. Whether they also separate in the flux, where thermal
  broadening acts, is what the queued flux ratios measure.

### The grid is at higher gas resolution than production

`ParticleLoad = sc` at `GridRes = 1024` puts the gas on 1024³ particles
(N_gas = 1073741824 in every grid IC). `masked` puts it on 512³. The grid is
at **eight times better gas mass resolution** than the production pair, not
the same. That is the offset seen against `cdm40` on 2026-10-18:
`poisson_6`, with almost no extra power, converts 16.6% by z = 3 against
14.1%, and sits at D(0.15) = 0.935 against `cdm40`. The CDM anchor is
needed, and was started: `more_power/CDM_sc`, the grid's `conf.conf` with only
`transfer_file` changed to the CDM b40 TF (IC job 1580446, SWIFT 1580447,
the same binary, md5 f9b47a5b, as every grid run).

### Which measure of extra power orders the conversion

Stage 15, from each `input_powerspec.txt` against CDM b40. Conversion at
z = 3 is absolute per run and needs no anchor. Across the twelve grid runs:

    ordering by                                      rank inversions in conv(z=3)
    sigma at R = 0.067 Mpc/h (1e8 Msun/h)            0
    extra Delta^2 area, cut at 20 h/Mpc (common)     0
    extra Delta^2 area, cut at 80 h/Mpc (own gas Nyquist)   2  (p1/NB5, NB6/NB3)
    P1D-kernel integral at k_par = 0.003 s/km, cut 20       1  (NB1/NB4)

Conversion runs from 16.6% (`poisson_6`) to 38.7% (`NB_2`). The six poisson
runs span 16.64–16.94%, although their Δ² area to 80 h/Mpc reaches 0.70 of
CDM's: power above ~20 h/Mpc does not convert gas. The 2026-09-16 result
(sigma at 10⁸ M☉ sets the conversion) holds at z = 3 as it did at z = 7. The
quantity the forest integrates is not the one that orders the drain. The
flux response of the grid waits for the anchor.

### A mistake made, and undone

Creating the anchor's run directory, a `ln -sf $(readlink swift_mpi) …` with
an empty `readlink` replaced `more_power/NB_1/swift_mpi`, a regular file,
with a symlink. It was restored by copying the binary from `NB_2`: the
eleven other grid copies, `cdm-box-40-1024` and `fct-box-40-1024` all have
md5 f9b47a5b and 2686208 bytes, as NB_1's had. No output of NB_1 was touched.

### Queued (all sbatch, from the repository root)

Random-sightline extraction (1500, seed 1) at z = 3 on the new pair, the ten
legs and the twelve grid runs; seed 2 at z = 3 and seed 1 at z = 2.2 and 4.0
on the new pair; stage 10 ratios chained on them; stage 13 on the new pair,
c/z_reio/7.5 and c/delta_dif. Job numbers in the protocol.

## 2026-11-18 (third) — DoBaryonVrel is deliberate

Every IC in the suite — production, low-resolution legs, the twelve
`more_power` runs and the `CDM_sc` anchor — has `DoBaryonVrel = yes` with
`transfer = CAMB_file`. Asked whether that was intended: **yes, on purpose**
(Pato). Removed from HANDOFF Pending; the `CDM_sc` anchor keeps the same
setting as the grid it anchors.

## 2026-11-26 — stage 13 on the new pair and the 1/8 legs; the extractions had not run

Stage 13 (IC overdensity of the gas QLA converts, median Delta at z = 198,
converted minus surviving, conversion by z = 3):

                         CDM sep    FCT sep    FCT/CDM   FCT converted (by ID)
    old pair             0.02729    0.07239    2.652     49.83%
    new pair (new40)     0.02729    0.07239    2.653     49.83%
    1/8 mass, z_reio 7.5 0.02596    0.03478    1.340     25.84%
    1/8 mass, Delta 3000 0.02608    0.03469    1.330     25.46%

The new pair reproduces the old one exactly, as it should (same IC, same
code). At 1/8 the mass resolution the CDM separation hardly moves but the
FCT one halves: FCT converts half as much gas, and the gas it converts was
much less special in the initial conditions. The resolution dependence of
the conversion sits in FCT, not in CDM. Outputs in
`figures/qla_initial_overdensity_{new40,lr75,lrdelta}.*`.

**The random-sightline extractions queued on 2026-11-18 all failed** within
minutes: `scripts/run_extract_random.sh` converted the header `Redshift`
(an array) with `float()`. Fixed with `np.atleast_1d(...)[0]`, the same bug
already fixed in stage 15, and everything was resubmitted: extractions
1589957–1589962, ratios 1589963–1589967 chained on them. No flux number
from that round exists yet.

The `CDM_sc` anchor is running (job 1586625, resubmission of 1580447) and
was at z = 4.82 on this date.

## 2026-11-26 (second) — the SpecWizard converter, and the two primordial terms from the TFs

### `tools/specwizard_to_cache.py`

Turns SpecWizard's output (format as returned on 2026-09-16: `tau[n_los,
n_pix]`, `los_names`, `v_box_kms`, redshift in `internal_grid_metadata`) into
a stage 01 cache. It enforces the subset's lines and order and the subset's
redshift, and refuses a grid that is not ours (2048 px over BoxSize·a·H,
H from `Cosmology/H`) unless `--resample linear` is passed, which it records
in the cache. Run on her real z = 5 file against our cache of the same
lines, it reproduces the 2026-09-16 comparison: A = 1.33507, 1087 pixels with
tau < 1, median ln(SW·A/ours) = −0.0053; 68% half-width 2.8%. The cache it
writes loads with `common.cache.load` (engine `specwizard`). The protocol's
track section now documents it.

### Stage 16: A_P and the broken term, with nothing fitted

`IC_FCT_generation_CLASS_v4.ipynb` builds the FCT TF as
δ_FCT = δ_CDM·f(k), f² = R_b(k) + P_pois/P_CDM, R_b = (k/k_t)^(n_b−n_s) above
k_t = 10 Mpc⁻¹, then one σ8 constant. So P_FCT = r[R_b P_CDM + P_pois], and
the production TF pair gives both terms exactly: r = 0.998996 (k < 0.01),
residual of the decomposition 6×10⁻⁴.

- **The Poisson term is white noise:** log slope 0.003–0.007 from 0.5 to
  200 h/Mpc, 84/16 spread 1.2%. **A_P = 8.136×10⁻⁵ (Mpc/h)³ at z = 200**;
  0.190 at z = 3, 0.122 at z = 4, 0.293 at z = 2.2, 1.884 at z = 0 (linear
  growth with radiation; D(3)/D(200) = 48.3).
- **The broken term is not A_b k^n_b.** n_b = 2 is the primordial index. In
  P3D the term is P_CDM·(k/k_t)^(2−n_s), and its log slope is −0.8 (20–60),
  −1.6 (60–200), −2.0 (200–900 h/Mpc). `tests/t11_bias_bk.py` models it as
  A_b k^2, and its "k_max^4 sensitivity" follows from that. Measured, the
  broken term's linear ΔP1D grows as k_cut^1.46 between 40 and 80 h/Mpc,
  and the Poisson term's as k_cut^2.00. **t11's broken term has to be
  replaced by the tabulated ΔP_broken(k)** (`figures/bk_inputs.txt`) before
  b(k,z) is computed with it.
- **Linear ΔP1D at z = 3** (km/s, k_par = 0.003 s/km): cut at 40 h/Mpc,
  Poisson 2690, broken 18, against P1D_CDM itself 443. The Poisson term
  dominates by two orders of magnitude, and the linear prediction is six
  times CDM's own P1D. The measured flux excess is a small fraction of that,
  which is the 1870 → 2 attenuation seen from the P1D side.

k_max is still open: physically the pressure filtering scale k_F(z), which
the initial conditions do not give. Stage 14 has the gas and matter spectra
at every z, which is where to measure it.

## 2026-11-26 (third) — t11 corrected: the broken term is a table now

`tests/t11_bias_bk.py` modelled the broken term as A_b k^n_b with n_b = 2,
taking the primordial index for the 3D slope, and from that claimed a k_max^4
sensitivity. It now reads `--broken-table figures/bk_inputs_z0.txt` (stage 16,
from the production TFs, nothing fitted) and integrates
(1/2π)∫_k^{k_max} k′ΔP_b dk′ numerically; `--ab/--nb` stop with an explanation.
The table is quoted at z = 0 and scaled from z = 200 with radiation
(stage 16): `common.units.growth_factor` has none and gives D²(3)/D²(200)
6.7% too large, while between z = 0 and 4 the two agree to 0.03%. So t11 is
run with `--z-ref 0` and A_P = 1.8838 (Mpc/h)³.

Check: the table integral at z = 3, k_par = 0.003 s/km, k_max = 40 h/Mpc
gives 18.34 km/s against stage 16's 18.11. The 1.3% is stage 16 stopping at
the last grid point below the cut; t11 integrates to k_max exactly.

**First b(k), old pair, z = 3** (1536 regenerated sightlines, τ_eff 0.42989,
k_max = 40 h/Mpc, `figures/t11_oldpair_z3*`):

- the linear prediction in the window is 99.3% Poisson, 0.7% broken;
- b = +4.5×10⁻⁴ ± 0.6×10⁻⁴ (weighted mean): the linear ΔP1D is ~2000 times
  the measured one;
- b is not constant in k: χ²/dof = 20.7 for 8 dof, from −0.0047 at the
  largest scale (where ΔP1D is the gas deficit, negative) to +0.0005;
- d ln b / d ln k_max = −2.00 over 20–80 h/Mpc: the prediction is the
  Poisson term's, and b inherits its k_max².

k_max is the open input: physically the gas filtering scale, not the grid.
With b ∝ k_max⁻², quoting b means quoting k_max. Stage 14's gas and matter
spectra are where to measure it. Not yet on the new pair or at a second
redshift: those caches are queued.

## 2026-11-26 (fourth) — k_max measured from the gas; b with it

Stage 17. The Poisson term is white noise in the matter; the gas sees it
through W²(k) = (P_gas/P_matter), normalised to 1 at k < 0.5 Mpc⁻¹, same run,
same z (SWIFT spectra). For k_par ≪ k_max the white noise reaches P1D as
(A_P/4π)·2∫k W² dk, so t11's sharp cut is equivalent to
**k_max,eff² = 2∫k W²(k) dk**, with no shape assumed. The integral stops
where SWIFT's gas S/N falls below 3 (about the gas particle Nyquist); if W²
has not fallen below 0.1 there, the number is flagged as a lower bound.

    k_max,eff [Mpc^-1]        z = 5    4      3      2.2    2      W² at the S/N limit, z = 3
    cdm40                     12.6*  12.1*  10.8    9.0    8.8    0.085
    fct40                     17.8*  13.9*  10.5    8.2    7.8    0.089
    1/8 mass, CDM (z_reio 7.5) 6.8*   7.3*   7.5*   7.1*   7.0*   0.18
    1/8 mass, FCT (z_reio 7.5) 11.7*  11.0*   9.2*   7.2*   6.9*   0.22
    1/8 mass, FCT z_reio 6 / 9         9.0* / 9.2*  at z = 3
    1/8 mass, FCT Delta = 3000         10.1*        at z = 3
    (* lower bound: W² > 0.1 at the S/N limit)

In h/Mpc at z = 3: 15.8 (CDM) and 15.4 (FCT). W² is not Gaussian: it halves
at k ≈ 3–4 Mpc⁻¹ and then has a long tail, so a Gaussian fit over
0.1 < W² < 0.9 gives a different k_F (17 for CDM at z = 3); the integral is
the number t11 needs.

**What it says.** At 1/8 the mass resolution k_max,eff is a lower bound at
every z, and the three z_reio give the same value to 2%. The cut-off the
forest sees in these runs is set by the gas resolution, not by the thermal
history. The full-resolution pair is just resolved at z ≤ 3 (W² = 0.09 at the
limit), not at z ≥ 4. A physical filtering scale, and the reionization
response that should come with it, need more gas resolution than any run in
the suite has.

**b with the measured k_max** (old pair, z = 3, k_max = 15.435 h/Mpc,
`figures/t11_oldpair_z3_kmeas*`): **b = (3.07 ± 0.42)×10⁻³**, i.e. the linear
ΔP1D is ~330 times the measured one; Poisson 99.99% of the prediction, the
broken term 0.01% (k_max,eff ≈ k_t); not constant in k, χ²/dof = 20.9 for 8,
from −0.032 at the largest scale to +0.0034. A 10% error on k_max moves b by
20%. One redshift and the old pair: provisional until the new-pair caches
exist at z = 2.2, 3 and 4.

## 2026-11-27 — the suite's flux ratios at z = 3, and b on the new pair

The random-subset extractions of 2026-11-18 (resubmitted after the Redshift
array fix) and the chained stage 10 ratios finished on 2026-11-26.
1500 random sightlines per run, unpaired (stage 02: pairing gain 0.98–1.03,
the subsets are drawn per run), both rescaled to the reference CDM's raw
τ_eff. "low k" = inverse-variance mean of the first four bins,
k = 0.0014–0.0056 s/km. Tables: `figures/dp1d_<ref>__<test>_z.._n1500_s.txt`,
sightlines in `figures/los_manifest.tsv`.

**M1, the new pair reproduces the FCT deficit.**

    cdm40 / fct40     z     low k          k = 0.051    0.13 s/km   A_FCT
                      4.0   0.826 ± 0.015  2.21         4.22        1.206
                      3.0   0.809 ± 0.015  1.19         1.25        1.068   (seed 1)
                      3.0   0.776 ± 0.014  1.20         1.29        1.085   (seed 2)
                      2.2   0.755 ± 0.014  0.93         1.13        1.449

The old pair's ~19% large-scale deficit is there in the new pair (seeds 1
and 2 differ by 1.6σ). It grows toward low z, while the 3D gas deficit
D(0.15 Mpc⁻¹) shrinks (0.80 → 0.91 from z = 3 to 2.2, stage 14). That is
not explained yet; the τ_eff rescaling constant also grows (1.07 → 1.45).

**1/8 mass resolution (lr legs), z = 3.**

    FCT / CDM, z_reio 6 / 7.5 / 9      0.919 / 0.910 / 0.926   (± 0.016)
    FCT / CDM, Δ = 3000                 0.931
    FCT / CDM, 80 Mpc/h                 0.875
    z_reio 6 or 9 vs 7.5, CDM           0.971 / 0.976
    z_reio 6 or 9 vs 7.5, FCT           0.986 / 0.995
    Δ = 3000 vs 1000, CDM / FCT          0.979 / 1.004

- The deficit halves at 1/8 mass (9% vs 19%), as the FCT gas-to-star
  conversion does (25.8% vs 49.8%; stage 13 separation 1.34 vs 2.65).
- z_reio: ≤ 3% in either model and the same in both, so the FCT/CDM ratio
  does not depend on it (consistent with stage 17: the cut-off is the gas
  resolution here).
- Threshold: null in FCT, −2% (1.2σ) in CDM. At 512³ gas it does nothing.
- The 80 Mpc/h box is 2σ lower; one realisation, not followed up.

**more_power grid vs cdm40, z = 3.** Low-k ratio NB_1..6: 0.923, 0.890,
0.922, 0.859, 0.948, 0.919; poisson_1..6: 0.946, 0.931, 0.924, 0.953,
0.959, 0.964. NOT interpretable yet: the grid has 1024³ gas and cdm40 512³
(poisson_6 already gives D = 0.935 against cdm40). The anchor CDM_sc hit its
48 h limit at z = 4.77 (job 1586625); the restart, 1590062, is pending.

**b on the new pair** (t11, k_max from stage 17 for fct40 at each z,
A_P = 1.8838 at z = 0, `figures/t11_newpair_z*_kmeas.txt`):

    z     k_max [h/Mpc]   b (weighted mean)       χ²/dof of the constant
    2.2   12.02            −(0.88 ± 0.30)×10⁻³    18.5
    3.0   15.44            +(2.31 ± 0.41)×10⁻³    22.6   seed 1
    3.0   15.44            +(2.48 ± 0.42)×10⁻³    27.2   seed 2
    4.0   20.39*           +(4.12 ± 0.10)×10⁻²    48.3   (* k_max lower bound → b upper bound)

At z = 3 the two seeds agree, and both are within 1.3σ of the old pair's
3.07×10⁻³. b is not constant in k at any z, and it changes sign between
z = 3 and 2.2. A single number b(z) does not describe the response; the
k-shape is the result.

## 2026-12-15 — NB_4_masked launched; mean-flux and absorber tests; anchor done

**Negative masses (read-only count of PartType0/Masses in each IC).**

    IC                         m_gas     z_start  sd(m)/m  min/mean  N(m<=0)
    CDM_sc (sc)                8.0e5     200      2.2%     +0.86     0
    NB_4 (sc)                  8.0e5     200      5.3%     +0.67     0
    NB_2 (sc)                  8.0e5     200      5.9%     +0.63     0
    FCT (sc)                   8.0e5     400      34%      -1.12     1.57e6 (0.15%)
    FCT B80 (sc)               6.4e6     200      17%      -0.07     4
    fct40 (masked, production) 6.4e6     200      17%      +0.07     0
    cdm40 (masked)             6.4e6     200      1.8%     +0.90     0
    NB_4_masked (new)          6.4e6     200      3.4%     +0.82     0

FCT cannot go to 8e5 with monofonIC's baryon mass modulation, even from z = 400.
The grid exists for this reason. Resolution test therefore on NB_4 (n_b = 1.94,
k_t = 3, closest to FCT's slope; largest P1D deficit of the grid; same
Delta^2(k_Nyq) as NB_2): NB_4 sc vs CDM_sc at 8e5, NB_4_masked vs cdm40 at 6.4e6.
NB_4_masked: IC from cdm40's conf.conf with only the TF changed
(IC_lyman_alpha/more_power/NB_4_masked), SWIFT from cdm40's yml (cooling-table
path made absolute), job 1601794. Registry name NB_4_masked.

**CDM_sc reached z = 1.5 (2026-12-09).** Grid vs CDM_sc ratios and stage 14
queued (scripts/run_census_anchor.sh).

**Mean-flux rescaling and strong absorbers** (tools/flux_tests.py,
figures/flux_tests.txt; band-summed ratio over 0.0014-0.0056 s/km, which reads
~0.02 above stage 10's bin mean):

    z     rescaled      no rescaling   tau_eff raw FCT/CDM
    4.0   0.844±0.018   0.735±0.016    1.222/1.337
    3.0   0.833±0.017   0.790±0.016    0.406/0.422   (s1)
    3.0   0.808±0.017   0.758±0.016    0.407/0.427   (s2)
    2.2   0.748±0.019   0.511±0.013    0.146/0.189

The rescaling reduces the deficit, it does not make it; the growth to low z is
there without it. No DLA (N > 1e20) in 1500 sightlines of either model at any z
(QLA removes the Delta > 1000 gas that would make them); dropping LLS sightlines
(N > 1.6e17, 0-261 per model) moves the ratio by < 0.01.

## 2026-12-16 — grid against the resolution-matched anchor CDM_sc

Jobs 1601796 (CDM_sc z=3 extraction) and 1601797 (stage 10, ref CDM_sc) done. First-bin (k=0.0014 s/km) ratio and M2 drain fraction f, z=3, n1500 s1:

| model | ratio vs cdm40 | ratio vs CDM_sc | f vs cdm40 | f vs CDM_sc | D_0.15 vs CDM_sc |
|---|---|---|---|---|---|
| NB_1 | 0.899 | 0.982 | 0.109 | 0.062 | 0.871 |
| NB_2 | 0.829 | 0.905 | 0.153 | 0.114 | 0.803 |
| NB_3 | 0.916 | 1.000 | 0.105 | 0.062 | 0.913 |
| NB_4 | 0.825 | 0.901 | 0.205 | 0.166 | 0.834 |
| NB_5 | 0.935 | 1.023 | 0.065 | 0.012 | 0.980 |
| NB_6 | 0.898 | 0.981 | 0.088 | 0.046 | 0.956 |
| poisson_1-6 | 0.90-0.96 | 0.98-1.05 | 0.06-0.08 | 0.01-0.03 | >0.995 |

errors ~0.03 on ratios, ~0.019 on f. CDM_sc vs cdm40 = 1.094 +- 0.041 (8e5 CDM has 9% more large-scale flux power than 6.4e6 CDM).
- The old grid ratios (vs cdm40) carried that resolution offset: ratio_old ~= ratio_new / 1.094.
- Against the matched anchor only NB_2 and NB_4 keep a deficit (~10%, 3 sigma on the first bin; f at 6 and 9 sigma). Poisson-only and the low-power NB models are consistent with CDM.
- The flux deficit follows the gas deficit D: models with D_0.15 > 0.95 show none.
- NB_4_masked (1601794) is the 6.4e6 twin: at 12.5 h it is at a=0.058 (z~16).

### 2026-12-17 — correction to the 2026-12-16 table

The 2026-12-16 table quotes the FIRST k bin (0.0014 s/km). The summary statistic used everywhere else (paper, thesis) is the inverse-variance mean of the first four bins (0.0014-0.0056 s/km). With that statistic, z=3, vs CDM_sc:
NB_1 0.953, NB_2 0.919, NB_3 0.946, NB_4 0.885, NB_5 0.973, NB_6 0.945 (+-0.017);
poisson_1..6 0.974, 0.958, 0.953, 0.982, 0.991, 0.995 (+-0.018); cdm40/CDM_sc 1.029 +- 0.019; FCT/cdm40 0.809 +- 0.015.
- The resolution offset of the CDM reference is 3 per cent in the band (9 per cent only in the first bin).
- The deficit grows continuously with the extra linear power (Poisson 1.00-0.95, NB 0.97-0.885, FCT 0.81). It is not limited to NB_2/NB_4: Poisson models with D>0.995 still show up to 5 per cent.

### 2026-12-18 — resolution test with NB_4 (NB_4_masked vs cdm40, z=3)

NB_4_masked (m_gas 6.4e6, same config as fct40 apart from IC and h_max) passed z=3 in job 1601794. Extraction 1603742/3 (N=1500, seeds 1 and 2, same seeds as cdm40), stage 10 --unpaired in 1603744 with the cdm40 tau_eff.
Band ratio (first four bins, 0.0014-0.0056 s/km):
- NB_4_masked / cdm40 (6.4e6): 0.946 +- 0.017 (s1), 0.897 +- 0.016 (s2)
- NB_4 / CDM_sc (8e5): 0.885 +- 0.016 (s1)
- FCT / cdm40 (6.4e6), for reference: 0.809 +- 0.015 (s1), 0.776 +- 0.014 (s2)
- The two LOS samples differ by 0.03-0.05, more than the bootstrap error: bootstrap misses sample variance. Use ~0.03 as the error of a band ratio.
- With that error the NB_4 deficit goes from 8 +- 3 to 12 +- 3 per cent with 8x better mass resolution: consistent with no change, and if anything larger at higher resolution. Resolution does not create the deficit; the FCT 19 per cent is not an upper limit from resolution.
- h_max: cdm40 and NB_4_masked use 0.5, fct40 uses 2.0. Max SPH h on the z=3 LOS: 0.37 (cdm40), 0.43 (NB_4_masked), 0.49 (fct40, fraction 1e-6 above 0.49). The cap does not act at z=3.

### 2026-12-22 — b(k) on the grid, and the NB_4 resolution test at z = 4 and 2.2

**Stage 16 per model.** New options `--nb`, `--kt`, `--no-broken`, `--broken-from-tf`; defaults reproduce `figures/bk_inputs_z0.txt` byte for byte. `scripts/run_bk_inputs_grid.sh` writes `figures/bk_grid/`. Poisson_1..6 are clean white noise (log slope 0.003), A_P(z=0) = 5.30e-3, 2.61e-3, 1.28e-3, 6.25e-4, 3.05e-4, 1.48e-4 (Mpc/h)^3 (FCT: 1.884). For NB_1..6 the analytic R_b with the (k_piv, n_b) quoted for the grid leaves 30-100% of the excess unexplained, so the broken term is taken straight from the TFs (P_mod - r P_CDM, nothing fitted). OPEN: which (k_piv, n_b) and break shape the grid TFs were actually built with.

**k_max (stage 17, z = 3, `figures/filtering_scale_grid.json`):** resolved everywhere (W^2 < 0.04 at the S/N limit). CDM_sc 20.4 h/Mpc; NB 17.9-20.1 (lower with more power); Poisson 20.2-20.4; NB_4_masked 15.4 (cdm40 15.8, fct40 15.4).

**b(k), z = 3, seed 1, vs CDM_sc** (`scripts/run_t11_grid.sh`, job 1605854, `figures/t11_grid/`). The check line reproduces the fiducial pair, b = +(2.31 +- 0.41)e-3.

    NB_1 +0.0086 +- 0.0016   NB_2 +0.0049 +- 0.0006   NB_3 +0.0066 +- 0.0035
    NB_4 +0.0054 +- 0.0015   NB_5 -0.056 +- 0.026     NB_6 -0.016 +- 0.013
    poisson_1 -0.11 +- 0.08  poisson_2 +0.08 +- 0.16  poisson_3 -0.11 +- 0.33
    poisson_4 -0.06 +- 0.67  poisson_5 -0.55 +- 1.36  poisson_6 -0.50 +- 2.83

- b = 1 is excluded for poisson_1 (14 sigma with bootstrap errors, ~7 with the x2 sample-variance inflation), poisson_2 (5.7 / ~3) and poisson_3 (3.4 / ~1.7). Even with 350x less white noise than FCT the flux does not follow the linear prediction; b stays consistent with zero.
- The broken-only models give b ~ 5e-3 to 9e-3 where measurable, the same order as FCT.

**NB_4 resolution, band ratio, seed 1** (each vs its own-resolution CDM):

    z      NB_4_masked/cdm40 (6.4e6)   NB_4/CDM_sc (8e5)   FCT/cdm40
    4.0    0.958 +- 0.017              0.929 +- 0.017      0.826
    3.0    0.946 +- 0.017              0.885 +- 0.016      0.809
    2.2    0.909 +- 0.018              0.875 +- 0.017      0.755

- At every z the higher resolution gives the larger deficit, by 0.03-0.06. Individually each is within ~1-2 sigma of the ~0.03 sample-variance error, and the three z share runs, so this is not three independent detections; but the sign is the same everywhere. Resolution does not create the deficit; if anything the 6.4e6 numbers, FCT's included, understate it.
