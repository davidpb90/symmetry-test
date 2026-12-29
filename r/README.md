# Bootstrap tests for central and angular symmetry: a 2026 re-run in R

This folder re-implements the tests of the M.Sc. thesis *Natural bootstrap
method to test for some symmetries of a multivariate distribution*
(Universidad de los Andes, M.Sc. in Mathematics, June 2014, supervised by
Adolfo Quiroz; `../BootstrapSymmetry.pdf`) as a modern R project, and runs
its simulation study again:

- **Replication:** Tables 5.1-5.8 at the thesis's settings (100
  replications per scenario).
- **Extension:** the same tables with 1,000 replications and Monte Carlo
  standard errors, power curves over the sample size, and a comparison
  with two established tests on the same samples.

The 2016 scripts (`../SignSymmetry.R`, `../ReflectionSymmetry.R`) and the
PDF are kept as they were. The method here follows **chapter 4 of the
thesis**; where the 2016 scripts did something else, that is listed under
[Differences from the 2016 scripts](#differences-from-the-2016-scripts),
and the bivariate tests are also run with the scripts' steps so that the
effect can be measured.

## Results

**Status.** All stages are complete. Every number below comes from a CSV in
`results/` (`replication_*.csv`: 100 replications; `extension_rejections.csv`:
1,000; `power_curves.csv`; `comparison_rejections.csv`); figures are in
`results/figures/` (`*_{light,dark}.{png,svg}`). Rejection rates are at the
5% level; for a symmetric scenario the rate is the level, otherwise the
power. Monte Carlo standard errors (SE) are sqrt(p(1 - p)/R).

### Summary

- **Most of the thesis's qualitative findings hold.** Both tests keep the
  level, or are conservative, for the normal, Beta and uniform scenarios in
  most settings; power grows with the sample size; the central test is far
  more powerful than the angular test against the same alternatives (for
  example A5, d = 2, n = 100: 0.75 against 0.23); A7 is nearly undetectable
  at these sample sizes; and the angular test rejects S5 (= A8) at about the
  nominal rate in d = 2.
- **Powers are lower than in Tables 5.2 and 5.4 for most alternatives.**
  Central test, d = 2, n = 100: A2 0.68 (thesis 0.87), A3 0.28 (0.45), A5
  0.75 (0.98), A6 0.75 (0.99); in d = 5: A2 0.38 (0.65), A5 0.52 (0.90).
  With 100 replications the thesis's own SE is up to 0.05, so several of
  these gaps are larger than Monte Carlo error.
- **A1 and A4 give the same rates** (central, d = 2, n = 100: 0.84 and 0.83),
  as they must: Weibull(shape 1) is Exp(1). The thesis reports 0.92 and 1.
- **The central test over-rejects for S4 and is somewhat liberal for S1.**
  S4 (two far-apart normal components): 0.14 at n = 100 and 0.11 at n = 200,
  where the thesis reports 0. S1: 0.079 and 0.064.
- **A8, as defined, is centrally symmetric in d = 2** (see the notes below),
  and the central test rejects it at 0.13 and 0.10, not 0.87 and 1. In
  d = 5, where A8 is not centrally symmetric, the rate is 0.41 (thesis
  0.55).
- **The angular test does not hold its level for S6**, a distribution that
  is angularly symmetric about its mean but not centrally symmetric: it
  rejects 40% (n = 100) and 37% (n = 200) of the samples in d = 2. The
  bootstrap symmetrises the data centrally, so its samples come from a
  centrally symmetric distribution, while under the angular null only the
  directions are symmetric; S5 = A8 is centrally symmetric in d = 2 and
  cannot show this. In d = 5, S6 is rejected at 0.005, while S5 (A8) is
  rejected at 0.34, and with probability 0.95 at n = 100 (stage 4).
- **The 2016 script's steps do not reproduce the thesis tables either.**
  Run on the same samples, they give much lower power for most
  alternatives (central, d = 2, n = 100: A2 0.01, A5 0.04) and levels near
  0, consistent with the inflated bootstrap values of difference 4. They
  over-reject S4 for both tests (central 0.30, angular 0.93 at n = 100). For
  the angular test this follows from the median centre: in a sample from
  the two-component mixture, one component usually holds more points, so
  the coordinate-wise median falls inside that component rather than near
  the centre of symmetry.
- **Established tests** (stage 3, same samples): for central symmetry the
  Henze-Klar-Meintanis test is more powerful than the thesis test in almost
  every setting; for angular symmetry the thesis test is more powerful than
  the Dutta-Ghosh-Chaudhuri depth test, but the depth test comes much
  closer to the nominal level for S6 (0.10-0.13 against 0.36-0.38).

### Replication: Tables 5.1-5.8

"Re-run, 100 reps" uses the thesis's settings exactly; the 1,000-replication
column (stage 2, independent seeds) gives the precision. "2016 steps" is the
bivariate test run as the script does it (differences 1-9 below). S6 is the
extension scenario; it is not in the thesis.

**Central symmetry, d = 2, n = 100** (Tables 5.1 and 5.2)

| Scenario | Thesis | Re-run, 100 reps | Re-run, 1,000 reps (SE) | 2016 steps, 1,000 reps |
|---|---|---|---|---|
| S1 | .03 | .07 | .079 (.009) | .002 |
| S2 | .04 | .04 | .047 (.007) | .000 |
| S3 | .05 | .01 | .021 (.005) | .001 |
| S4 | .00 | .14 | .144 (.011) | .304 |
| A1 | .92 | .82 | .840 (.012) | .905 |
| A2 | .87 | .75 | .679 (.015) | .013 |
| A3 | .45 | .29 | .276 (.014) | .003 |
| A4 | 1.00 | .80 | .831 (.012) | .913 |
| A5 | .98 | .79 | .754 (.014) | .043 |
| A6 | .99 | .77 | .752 (.014) | .919 |
| A7 | .13 | .08 | .058 (.007) | .002 |
| A8 | .87 | .16 | .128 (.011) | .091 |
| S6 | - | - | .749 (.014) | .044 |

**Central symmetry, d = 2, n = 200** (Tables 5.1 and 5.2)

| Scenario | Thesis | Re-run, 100 reps | Re-run, 1,000 reps (SE) | 2016 steps, 1,000 reps |
|---|---|---|---|---|
| S1 | .04 | .10 | .064 (.008) | .001 |
| S2 | .05 | .03 | .037 (.006) | .000 |
| S3 | .02 | .02 | .026 (.005) | .000 |
| S4 | .00 | .07 | .109 (.010) | .287 |
| A1 | .96 | .98 | .956 (.006) | 1.000 |
| A2 | .91 | .98 | .980 (.004) | .091 |
| A3 | .81 | .62 | .620 (.015) | .004 |
| A4 | 1.00 | .98 | .964 (.006) | 1.000 |
| A5 | .99 | .98 | .965 (.006) | .338 |
| A6 | 1.00 | .88 | .893 (.010) | .982 |
| A7 | .13 | .11 | .099 (.009) | .000 |
| A8 | 1.00 | .12 | .099 (.009) | .111 |
| S6 | - | - | .979 (.005) | .163 |

**Central symmetry, d = 5, n = 50** (Tables 5.3 and 5.4)

| Scenario | Thesis | Re-run, 100 reps | Re-run, 1,000 reps (SE) | 2016 steps, 1,000 reps |
|---|---|---|---|---|
| S1 | .01 | .01 | .048 (.007) | - |
| S2 | .00 | .03 | .021 (.005) | - |
| S3 | .05 | .00 | .013 (.004) | - |
| A1 | 1.00 | .90 | .885 (.010) | - |
| A2 | .65 | .40 | .381 (.015) | - |
| A3 | .14 | .09 | .077 (.008) | - |
| A4 | 1.00 | .86 | .909 (.009) | - |
| A5 | .90 | .52 | .521 (.016) | - |
| A8 | .55 | .50 | .408 (.016) | - |
| S6 | - | - | .011 (.003) | - |

**Angular symmetry, d = 2, n = 100** (Tables 5.5 and 5.6)

| Scenario | Thesis | Re-run, 100 reps | Re-run, 1,000 reps (SE) | 2016 steps, 1,000 reps |
|---|---|---|---|---|
| S1 | .05 | .01 | .028 (.005) | .013 |
| S2 | .02 | .05 | .041 (.006) | .008 |
| S3 | .05 | .03 | .029 (.005) | .013 |
| S4 | .03 | .07 | .069 (.008) | .929 |
| S5 | .01 | .05 | .048 (.007) | .099 |
| A1 | .74 | .96 | .940 (.008) | .269 |
| A2 | .13 | .13 | .135 (.011) | .018 |
| A3 | .05 | .05 | .058 (.007) | .013 |
| A4 | .78 | .98 | .952 (.007) | .283 |
| A5 | .46 | .26 | .225 (.013) | .033 |
| A6 | .98 | .60 | .541 (.016) | .367 |
| A7 | .06 | .03 | .042 (.006) | .025 |
| S6 | - | - | .400 (.015) | .043 |

**Angular symmetry, d = 2, n = 200** (Tables 5.5 and 5.6)

| Scenario | Thesis | Re-run, 100 reps | Re-run, 1,000 reps (SE) | 2016 steps, 1,000 reps |
|---|---|---|---|---|
| S1 | .03 | .02 | .039 (.006) | .015 |
| S2 | .01 | .05 | .038 (.006) | .009 |
| S3 | .04 | .05 | .029 (.005) | .012 |
| S4 | .03 | .03 | .065 (.008) | .969 |
| S5 | .00 | .05 | .045 (.007) | .297 |
| A1 | .97 | 1.00 | 1.000 (.000) | .704 |
| A2 | .19 | .30 | .253 (.014) | .034 |
| A3 | .09 | .11 | .098 (.009) | .018 |
| A4 | .99 | 1.00 | 1.000 (.000) | .673 |
| A5 | .44 | .50 | .497 (.016) | .061 |
| A6 | 1.00 | .79 | .814 (.012) | .820 |
| A7 | .10 | .07 | .063 (.008) | .029 |
| S6 | - | - | .372 (.015) | .059 |

**Angular symmetry, d = 5, n = 50** (Tables 5.7 and 5.8)

| Scenario | Thesis | Re-run, 100 reps | Re-run, 1,000 reps (SE) | 2016 steps, 1,000 reps |
|---|---|---|---|---|
| S1 | .03 | .01 | .002 (.001) | - |
| S2 | .01 | .01 | .013 (.004) | - |
| S3 | .04 | .01 | .014 (.004) | - |
| S5 | .03 | .34 | .335 (.015) | - |
| A1 | .77 | .83 | .881 (.010) | - |
| A2 | .25 | .01 | .045 (.007) | - |
| A3 | .13 | .02 | .011 (.003) | - |
| A4 | .85 | .90 | .869 (.011) | - |
| A5 | .38 | .09 | .094 (.009) | - |
| S6 | - | - | .005 (.002) | - |

![Central symmetry test](results/figures/replication_central_light.png)

![Angular symmetry test](results/figures/replication_angular_light.png)

### Weighting of the quadratic form (sensitivity)

`extension_rejections.csv`, variants `orthonormal` and `inverse`, same
bootstrap samples:

- Scaling the Legendre polynomials to unit norm changes little in d = 2
  (central, n = 100: A2 0.66 against 0.68) but lowers the power in d = 5
  (A2 0.17 against 0.38, A5 0.26 against 0.52).
- The inverse weight nu' C^+ nu has less power than the thesis's
  nu' C nu for the central test in d = 2 (A2, n = 100: 0.25) and none in
  d = 5 (rejection rate 0 to 0.005 for every alternative): 200 bootstrap
  samples estimate a 40 x 40 covariance matrix (of rank 35) too poorly to
  invert. For the angular test in d = 2 it is more powerful (A2, n = 200:
  0.80 against 0.25; A5: 0.97 against 0.50) with levels between 0.01 and
  0.06.

### Power against sample size

`power_curves.csv`, 500 replications per point; d = 2: n = 25-400 with 500
bootstrap samples; d = 5: n = 25-200 with 200 bootstrap samples. Central
test (thesis weighting), d = 2:

| Scenario | n = 25 | 50 | 100 | 200 | 400 |
|---|---|---|---|---|---|
| A2 | .07 | .28 | .74 | .97 | 1.00 |
| A3 | .03 | .08 | .26 | .60 | .96 |
| A5 | .09 | .39 | .77 | .98 | 1.00 |
| A7 | .01 | .03 | .05 | .09 | .20 |
| A8 (symmetric) | .12 | .15 | .13 | .07 | .06 |
| S3 (symmetric) | .01 | .02 | .03 | .02 | .03 |

- The central test's power rises with n for every asymmetric scenario; the
  rate for A8, which is symmetric, falls toward 0.05 as n grows.
- The angular test on S6 (d = 2) rejects 0.18, 0.30, 0.41, 0.37 and 0.25 of
  the samples for n = 25 to 400: the excess does not disappear over this
  range.
- In d = 5 the central test reaches power 0.94 for A2 and 0.85 for A3 at
  n = 100 and 200; the angular test rejects S5 with probability 0.95 at
  n = 100 and 1 at n = 200, so the test treats A8 in d = 5 as angularly
  asymmetric about its mean.

![Power curves, d = 2](results/figures/power_curves_d2_light.png)

![Power curves, d = 5](results/figures/power_curves_d5_light.png)

### Comparison with established tests

`comparison_rejections.csv`: 200 replications per scenario (SE up to 0.035),
all four tests on the same samples; the thesis tests with their bootstrap
sizes, HKM and DGC with 200 sign-change samples each.

**d = 2, n = 100**

| Scenario | Central: thesis | Central: HKM | Angular: thesis | Angular: DGC |
|---|---|---|---|---|
| S1 | .08 | .06 | .03 | .04 |
| S2 | .04 | .08 | .04 | .03 |
| S3 | .03 | .09 | .06 | .02 |
| S4 | .16 | .09 | .07 | .09 |
| S6 | .71 | .97 | .38 | .10 |
| A1 | .83 | 1.00 | .95 | .54 |
| A2 | .70 | .85 | .12 | .06 |
| A3 | .24 | .33 | .07 | .03 |
| A4 | .85 | 1.00 | .93 | .49 |
| A5 | .73 | .95 | .27 | .07 |
| A6 | .76 | .56 | .58 | .55 |
| A7 | .07 | .07 | .04 | .04 |
| A8 = S5 | .12 | .07 | .03 | .01 |

**d = 2, n = 200**

| Scenario | Central: thesis | Central: HKM | Angular: thesis | Angular: DGC |
|---|---|---|---|---|
| S1 | .07 | .06 | .07 | .03 |
| S2 | .04 | .04 | .03 | .02 |
| S3 | .04 | .06 | .04 | .02 |
| S4 | .04 | .04 | .03 | .04 |
| S6 | .99 | 1.00 | .36 | .13 |
| A1 | .95 | 1.00 | 1.00 | .94 |
| A2 | .97 | .99 | .34 | .18 |
| A3 | .61 | .68 | .11 | .04 |
| A4 | .93 | 1.00 | 1.00 | .91 |
| A5 | .95 | 1.00 | .48 | .22 |
| A6 | .93 | .82 | .83 | .81 |
| A7 | .10 | .10 | .06 | .07 |
| A8 = S5 | .12 | .07 | .04 | .04 |

**d = 5, n = 50**

| Scenario | Central: thesis | Central: HKM | Angular: thesis | Angular: DGC |
|---|---|---|---|---|
| S1 | .06 | .03 | .01 | .04 |
| S2 | .01 | .01 | .01 | .03 |
| S3 | .02 | .02 | .01 | .03 |
| S6 | .01 | .03 | .01 | .03 |
| A1 | .90 | 1.00 | .87 | .42 |
| A2 | .36 | .38 | .04 | .03 |
| A3 | .05 | .07 | .01 | .03 |
| A4 | .91 | 1.00 | .89 | .44 |
| A5 | .56 | .68 | .12 | .04 |
| A8 = S5 | .39 | 1.00 | .30 | .03 |

- **Central symmetry: HKM is more powerful than the thesis test in almost
  every setting** (d = 2, n = 100: A2 0.85 against 0.70, A5 0.95 against
  0.73, S6 0.97 against 0.71; d = 5: A5 0.68 against 0.57). The exception
  is A6, the far-apart mixture (0.56 against 0.76 at n = 100, 0.82 against
  0.93 at n = 200). HKM's levels are between 0.06 and 0.09 in d = 2 at
  n = 100 and between 0.005 and 0.025 in d = 5 at n = 50, so it is somewhat
  liberal and somewhat conservative in those two settings. HKM rejects A8 in d = 5 in every sample.
- **Angular symmetry: the thesis test is more powerful than DGC** against
  every alternative in d = 2 except A7, where both stay near the level
  (A5, n = 200: 0.49 against 0.22), and DGC has little power in d = 5 at
  n = 50, where its depth is computed approximately (A1: 0.42 against
  0.87).
- **But DGC comes much closer to the nominal level for S6**, the
  angular-but-not-central scenario: 0.10 and 0.13 against 0.38 and 0.36 for
  the thesis test in d = 2. Both resample by central sign flips; DGC centres
  at the half-space median, the centre of angular symmetry, while the
  thesis test centres at the mean.
- The thesis-test columns are an independent check of stage 2 (different
  seeds). With z = (p3 - p2) / sqrt(p2 (1 - p2) (1/200 + 1/1000)), p2 the
  stage-2 rate, 69 of the 72 cells have |z| < 2.5; the other three are all
  at n = 200, d = 2: A2 angular (0.34 against 0.25, z = 2.6), A4 central
  (0.93 against 0.96, z = -2.7) and S4 central (0.045 against 0.109,
  z = -2.7). About one such cell would be expected by chance.

![Comparison, central symmetry](results/figures/comparison_central_light.png)

![Comparison, angular symmetry](results/figures/comparison_angular_light.png)

### Compute

| Stage | Replications | Bootstrap samples | Time (12 cores) |
|---|---|---|---|
| 1 Replication | 100 | thesis (1,000 / 200) | 7 min |
| 2 Extension | 1,000 | thesis (1,000 / 200) | 85 min |
| 3 Comparison | 200 | thesis; 200 for HKM and DGC | 2 h 15 min |
| 4 Power curves | 500 | 500 (d = 2) / 200 (d = 5); 200 for HKM | 2 h 4 min |

Stage 3 is reduced to 200 replications (a first run with 400 did not finish
within 3 hours on the shared machine) because the half-space median is
slow (about 47 ms per sample at n = 200, d = 2, against about 0.4 s for both
thesis tests with all 1,000 bootstrap samples); stage 4 uses a coarse grid
(n doubling) and leaves out the DGC test, whose cost grows quickly with n.
Seeds: stage k uses base seed k * 10^7, and replication r of cell i uses
base + 100000 i + r (`results/run.json`).

## How to run

From this folder, with R 4.4 (packages pinned in `renv.lock`; `renv`
restores them on first start):

```sh
Rscript tests/testthat.R             # unit tests
Rscript scripts/01_replication.R     # Tables 5.1-5.8, 100 replications
Rscript scripts/02_extension.R       # 1,000 replications
Rscript scripts/03_comparison.R      # HKM and DGC on the same samples
Rscript scripts/04_power_curves.R    # power against n
Rscript scripts/05_figures.R         # figures from the CSVs
```

`SYMTEST_CORES` sets the number of worker processes (default: all cores) and
`SYMTEST_REPS` overrides a stage's number of replications. Code style:
`styler::style_dir(".", exclude_dirs = "renv")`.

## Layout

- `R/basis.R`: Legendre products and spherical harmonics, vectorised.
- `R/symmetry.R`: the thesis tests (`symmetry_test()`) and the 2016-script
  variant (`code2016_test()`).
- `R/comparison.R`: the HKM and DGC tests.
- `R/scenarios.R`: S1-S6 and A1-A8.
- `R/simulate.R`, `R/thesis.R`: Monte Carlo driver and the thesis's tables.
- `R/plot.R`, `R/utils.R`: figures (`save_figure()`), CSV and `run.json`
  helpers.
- `scripts/`: the numbered stages. `tests/testthat/`: unit tests.

## Method

### Central symmetry (thesis, sections 4.1-4.2)

X has a centrally symmetric distribution about theta if X - theta and
theta - X have the same distribution. For a sample X_1, ..., X_n with mean
theta_n the test is based on the process

    xi_n(f) = n^{-1/2} sum_j [ f(Z_j) - f(-Z_j) ],   f in F_k,

where Z_j is X_j - theta_n with each coordinate divided by its maximum
absolute value over the sample, so that the points lie in [-1, 1]^d.

- **Test functions.** F_k is the class of products of Legendre polynomials
  P_{a_1}(z_1) ... P_{a_d}(z_d) (Table 4.1) of odd total degree
  a_1 + ... + a_d <= k, with k = 3 as in chapter 5. Even functions are
  left out because f(z) - f(-z) = 0 for them. This gives 6 functions for
  d = 2 and 40 for d = 5, the numbers given in section 5.1.
- **Bootstrap.** A sample from the symmetrised empirical measure P_n^S is
  drawn by resampling the data with replacement, multiplying each centred
  point by an independent Rademacher sign and adding theta_n back. The
  bootstrap process is computed from that sample exactly as xi_n is from
  the data, including its own mean and its own scaling.
- **Statistic and decision.** nu_n is the vector (xi_n(f))_f. With C the
  covariance matrix of the m bootstrap vectors nu_{n,j}, the statistic is
  Q_n = nu_n' C nu_n, and H0 is rejected at level alpha when Q_n exceeds
  the 1 - alpha quantile of Q_{n,j} = nu_{n,j}' C nu_{n,j}, j = 1, ..., m.
  The rejection rate over l simulated samples estimates the level (under
  H0) or the power.

### Angular symmetry (section 4.4)

X has an angularly symmetric distribution about theta if
(X - theta)/|X - theta| and (theta - X)/|X - theta| have the same
distribution. The test is the same with Z_j = (X_j - theta_n) /
|X_j - theta_n| on the unit sphere, and with spherical harmonics as test
functions. Only harmonics of odd degree contribute; with degrees 1 and 3
there are 4 functions for d = 2 and 35 for d = 5, the numbers given in
section 5.2. The symmetrised samples are built as for central symmetry and
then projected about their own mean.

### Choices the thesis leaves open

- **Legendre normalisation.** Section 4.2 calls the Legendre polynomials an
  orthonormal basis, but Table 4.1 lists the standard ones (P_j(1) = 1),
  whose squared L2 norm on [-1, 1] is 2/(2j + 1). The re-run uses Table
  4.1, as the 2016 scripts do. Because Q_n weights nu_n by C rather than by
  its inverse, the scaling of the functions changes the statistic, so the
  orthonormal scaling is reported as well (variant `orthonormal`).
- **Order of the polynomials.** "Up to order 3" is read as total degree at
  most 3; that reading gives the 6 and 40 functions of section 5.1.
- **Spherical harmonics.** The thesis refers to Manzotti and Quiroz (2001)
  for the formulae. The re-run builds an orthonormal basis (with respect to
  the uniform probability measure on the sphere) of the odd harmonics up to
  degree 3 for any d: on the sphere the odd polynomials of degree <= 3 span
  exactly that space, so the odd monomials of degree <= 3 are
  orthonormalised with the exact moments of the uniform measure. Q_n is the
  same for every orthonormal basis of the space, because rotating nu_n and
  every nu_{n,j} by the same orthogonal matrix leaves nu' C nu unchanged.
- **Weight matrix.** The thesis defines Q_n with the covariance matrix C
  itself, and the re-run follows it. The Mahalanobis-type form
  nu' C^+ nu (C^+ the pseudo-inverse) is computed from the same bootstrap
  samples as a sensitivity check (variant `inverse`); it does not depend on
  how the basis is scaled.
- **Decision.** Reject when Q_n is strictly above the empirical 95%
  quantile of the bootstrap values (R's default quantile, type 7).
- **Trimming.** Section 4.2 suggests trimming the data to the 5%-95%
  coordinate ranges only "if it is of upmost necessity". No scenario of
  chapter 5 has heavy tails, so the re-run does not trim. The 2016-script
  variant trims, as the script does.
- **Scale in the angular process.** Section 4.4 writes |X - theta| in the
  denominator; the re-run uses |X_j - theta_n|.

### The scenarios (section 5.1)

When the thesis gives a univariate distribution, the coordinates are
independent with that distribution.

| Scenario | Distribution | d |
|---|---|---|
| S1 | Unif(-1, 1) | 2, 5 |
| S2 | Beta(2, 2) | 2, 5 |
| S3 | N(0, Sigma0), Sigma0 = ((2, 1), (1, 1)); for d = 5 the matrix of section 5.1 (diagonal 5, 4, 3, 2, 1, off-diagonal 1) | 2, 5 |
| S4 | 50-50 mixture of N((10, 10), Sigma1) and N((-10, -10), Sigma1), Sigma1 = ((10, 3), (3, 2)) | 2 |
| A1 | Weibull, scale 1, shape 1 | 2, 5 |
| A2 | Weibull, scale 1, shape 2 | 2, 5 |
| A3 | Weibull, scale 1, shape 2.5 | 2, 5 |
| A4 | Exp(1) | 2, 5 |
| A5 | chi-square(10) | 2, 5 |
| A6 | 40-60 mixture of N((10, 10), Sigma0) and N((-10, -10), Sigma0) | 2 |
| A7 | 40-60 mixture of N((1, 1), Sigma0) and N((-1, -1), Sigma0) | 2 |
| A8 = S5 | U uniform on the unit sphere, X = (U . e1) U | 2, 5 |
| S6 (extension) | X = R (1 + c h(U)) U, U uniform on the sphere, R ~ Unif(0.5, 1.5) independent, h(u) = u1^3 - 3 u1/(d + 2), c = 0.9 (d + 2)/(d - 1) | 2, 5 |

A8 is used under the name S5 for the angular test, as in section 5.2. S6
is not in the thesis. It is added because A8, as defined, turns out not to
be the example the thesis intended (see
[Notes on the thesis text](#notes-on-the-thesis-text)): h is a degree-3
spherical harmonic, so E[h(U) U] = 0 and the mean of X is 0; the
direction X/|X| = U is uniform, so X is angularly symmetric about its
mean; and the radius profile 1 + c h(u) (between 0.1 and 1.9) differs
between u and -u, so X is not centrally symmetric.

### Comparison tests

The thesis lists a comparison with existing tests as future work (section
6.2). Two established tests with a resampling calibration like the
thesis's were run on the same samples:

- **Central symmetry: Henze, Klar and Meintanis (2003).** An affine
  invariant test based on the imaginary part of the empirical
  characteristic function of the scaled residuals
  Y_j = S_n^{-1/2}(X_j - mean):
  T_{n,a} = pi^{d/2} / (2 n a^{d/2}) sum_{i,j} [exp(-|Y_i - Y_j|^2 / (4a))
  - exp(-|Y_i + Y_j|^2 / (4a))], with a = 1. Critical values come from the
  sign-change permutation statistic of the paper (written out in Henze and
  Mayer, 2018, section 2). Implemented here; checked against the integral
  definition by Monte Carlo and for affine invariance.
- **Angular symmetry: Dutta, Ghosh and Chaudhuri (2011).** The half-space
  median has half-space (Tukey) depth 1/2 exactly when the distribution is
  angularly symmetric. The statistic is the depth of the sample half-space
  median; reference samples flip the signs of the points about that median,
  and H0 is rejected when fewer than 5% of the reference depths are at or
  below the observed one. The median and its depth come from
  `mrfDepth::hdepthmedian` (exact for d = 2; for d = 5 an approximation
  over random directions).

### References

- Dutta, S., Ghosh, A. K. and Chaudhuri, P. (2011). Some intriguing
  properties of Tukey's half-space depth. *Bernoulli*, 17(4), 1420-1434.
- Henze, N., Klar, B. and Meintanis, S. G. (2003). Invariant tests for
  symmetry about an unspecified point based on the empirical characteristic
  function. *Journal of Multivariate Analysis*, 87(2), 275-297.
- Henze, N. and Mayer, C. (2018). More good news on the (only) affine
  invariant test for multivariate reflected symmetry about an unknown
  center. arXiv:1807.06367.
- Koltchinskii, V. and Sakhanenko, L. (2000). Testing for ellipsoidal
  symmetry of a multivariate distribution. In *High Dimensional Probability
  II*, 493-510. Birkhäuser.
- Manzotti, A. and Quiroz, A. J. (2001). Spherical harmonics in quadratic
  forms for testing multivariate normality. *Test*, 10, 87-104.

## Differences from the 2016 scripts

Each item was checked against the scripts at the repository root (line
numbers refer to those files). `ReflectionSymmetry.R` holds the central
("reflection") and angular tests and the simulation loop (lines 219-338);
`SignSymmetry.R` holds a test of sign symmetry, run separately for each
combination of signs as section 4.5 describes. The scripts are written to
be run block by block, with the block for the data's dimension and one of
the example data sets chosen by hand.

1. **Angular test functions.** Both scripts evaluate the angular statistic
   with the list `polxy` of Legendre products (`ReflectionSymmetry.R` lines
   312 and 328); neither script contains spherical harmonics. Chapter 5
   uses spherical harmonics (4 functions for d = 2, 35 for d = 5).
2. **Size of the class.** In `ReflectionSymmetry.R` the two-dimensional
   block (lines 48-61) keeps the products of odd total degree up to 5 (12
   functions); the three- and five-dimensional blocks also go up to degree
   5, the four-dimensional block up to degree 3. Section 5.1 uses degree up
   to 3 (6 functions for d = 2, 40 for d = 5). In `SignSymmetry.R` the
   two-dimensional block has the odd-degree condition commented out (line
   61), so it keeps all 21 products of total degree up to 5.
3. **Two variables.** The functions are evaluated with
   `as.function(..., varorder = c('x','y'))` (`ReflectionSymmetry.R` lines
   149 and 168) and the scaling function `normal` handles columns 1 and 2
   only (lines 362-367), so the scripts as written run the bivariate case.
4. **Bootstrap samples.** The scripts multiply the standardised data by
   random signs (`ReflectionSymmetry.R` lines 255 and 307), without
   resampling with replacement and without re-centring each bootstrap
   sample at its own mean. Section 4.2 resamples from P_n, symmetrises
   about theta_n and recomputes the process with the bootstrap mean.
   One consequence: after centring at the mean, the degree-1 functions
   P_1(z_i) give exactly zero in the data (sum_j z_ij = 0) and, under the
   thesis's bootstrap, in every bootstrap sample too, so for central
   symmetry only the degree-3 functions carry information. Under the
   scripts' sign flips the degree-1 components of the bootstrap vectors are
   not zero while the observed ones are, which adds variability to the
   bootstrap values of Q only.
5. **Trimming.** The simulation loop always trims the points outside the
   5%-95% range of the first two coordinates (lines 226-230). Section 4.2
   recommends trimming only when necessary.
6. **Centre for the angular test.** The script centres at the
   coordinate-wise median (line 296); section 4.4 uses the mean theta_n.
7. **Scale of the angular statistic.** `statAng` divides by n instead of
   sqrt(n) (line 168). Q_n and its bootstrap values scale by the same
   factor, so the decision is not affected.
8. **Scaling in `SignSymmetry.R`.** Its `normal` divides each coordinate by
   its maximum (line 244-245), not its maximum absolute value as section
   4.2 and `ReflectionSymmetry.R` do.
9. **Decision.** The loop counts a non-rejection when the 95% bootstrap
   quantile is above Q_n (line 287), so it rejects when Q_n is at least the
   quantile; the thesis rejects when Q_n is above it. This matters only for
   ties.
10. **Example data.** The data in the scripts are not all those of chapter
   5: the loop draws n = 1000 points (line 177) from a Weibull with shape 2
   (line 224); the normal example uses the matrix ((10, 3), (3, 2))
   (line 174), which chapter 5 uses for S4, not S3; and the angularly
   symmetric example (lines 206-209) projects points uniform on the square
   onto the circle and then calls a function `proy` that is not defined in
   either script, so the exact A8 of the scripts cannot be reconstructed.
11. **Sign symmetry.** `SignSymmetry.R` tests each of the 2^d - 1 sign
   combinations separately (for d = 2: (1, -1), (-1, 1), (-1, -1); lines
   260-283) and reports one result per combination. Section 4.5 rejects
   sign symmetry if any combination is rejected; with each test at level
   alpha, that rule needs a multiplicity correction (for example Bonferroni,
   alpha / (2^d - 1) per combination) to keep the overall level at alpha.
   Sign symmetry is not part of chapter 5 and is not re-run here.

What the scripts and the thesis share: the statistic Q_n = nu' C nu uses the
covariance matrix C itself, not its inverse, in both.

The bivariate tests are also run with the steps of the simulation loop
(items 1, 2, 4-7 and 9: trimming, median centre for the angular test,
Legendre products of odd degree up to 5 for both tests, sign flips without
resampling; `code2016_test()` in `R/symmetry.R`), on the same samples as the
thesis method.

## Notes on the thesis text

These do not change the method but affect how the tables can be read.

- **A1 and A4 are the same distribution.** A Weibull with shape 1 and scale
  1 is the Exp(1) distribution. The thesis reports different rates for them
  (central, d = 2: 0.92 and 0.96 for A1 against 1 and 1 for A4).
- **A8 as defined is centrally symmetric in d = 2.** With U = (cos phi,
  sin phi), X = (U . e1) U = ((1 + cos 2 phi)/2, (sin 2 phi)/2): the points
  are uniform on the circle of radius 1/2 centred at (1/2, 0), which is
  centrally symmetric about its mean. Its directions from the origin all
  lie in the half-plane x1 >= 0, so the description "angularly symmetric
  but not centrally symmetric" does not fit this construction. In d = 5 the
  first coordinate U_1^2 has a Beta(1/2, 2) distribution, which is skewed,
  so there A8 is not centrally symmetric. The re-run uses A8 exactly as
  defined and adds S6 as an example with the intended properties.
- **S2** is described as elliptically symmetric; a product of independent
  Beta(2, 2) marginals is centrally symmetric but not elliptical.
- **Legendre normalisation** (see above): "orthonormal" in the text, the
  standard normalisation in Table 4.1.
- The tests here are calibrated by the bootstrap, as chapter 4 prescribes;
  nothing in the implementation uses the limit process of Theorems 4.2 and
  4.4.
