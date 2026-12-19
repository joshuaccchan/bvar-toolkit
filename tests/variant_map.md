# Variant map

For every core function: which legacy copies it canonicalizes, how identity was verified,
and — in the **never-merge** section — same-name files that must NOT be unified because they
are numerically different. Update this file with every extraction.

`core/` is a library, not a second copy of the archive, and is free to improve on the
published code. Where a function has, record BOTH: the legacy equivalence that still pins its
default path, and the test that establishes the new behavior is correct on its own terms.
The deviations are listed in the **deviations from legacy** section at the end.

## Canonicalized in step 3 (zero-risk extractions, 2026-09-01)

Verification: "diff" = byte/comment-stripped diff (differences only in comments, whitespace,
variable spelling, or a closing `end`); "unit" = exact-equivalence unit test against the
legacy copy in `tests/unit/` (stochastic functions compared draw-for-draw under a fixed seed).

| Core function | Canonical source (legacy) | Also canonicalizes | Verified |
|---|---|---|---|
| `bvar.util.surform` | chan2023_jbes_hybtvp `utility/SURform.m` | chan_jeliazkov2009_statespace `sp_code/SURform.m`, chan_eisenstat2018_jae_mltvpsv `SURform.m` | diff + unit |
| `bvar.util.surform2` | chan2023_joe_mlvarsv `utility/SURform2.m` | chan2020_springer_largebvar, chan2020_jbes_kronecker `realtime_forecasts/`, chan_koop_yu2024_jbes_oisv (dead there), chan_eisenstat2018_jae_mltvpsv `SURform2.m` | diff + unit |
| `bvar.util.vec` | chan2023_joe_mlvarsv `utility/vec.m` | chan_koop_yu2024_jbes_oisv (byte-identical) | md5 + unit |
| `bvar.util.vech` | chan2023_joe_mlvarsv `utility/vech.m` | (single copy) | unit |
| `bvar.util.ldet` | chan2023_joe_mlvarsv `utility/ldet.m` | cjz2019_ad_opthyper | diff + unit |
| `bvar.util.mgammaln` | chan2023_joe_mlvarsv `utility/mgammaln.m` | cjz2019_ad_opthyper | diff + unit |
| `bvar.util.tnormrnd` | chan2023_joe_mlvarsv `utility/tnormrnd.m` | (single copy) | unit (seeded draws); the branch for draws far in the upper tail is new (`test_tail_draws`) |
| `bvar.sv.init_approx1N` | chan2023_joe_mlvarsv `utility/getARh_approx1N.m` (live) | chan_koop_yu2024_jbes_oisv (dead there) | diff + unit |
| `bvar.forecast.realtime_loaddata` | chan2020_springer_largebvar `loaddata.m` | chan2020_jbes_kronecker `realtime_forecasts/loaddata.m` | md5 (byte-identical); real-vintage isequaln verification added in step 6 (see below) |
| `third_party/gigrnd.m` | chan2021_ijf_mahp `gigrnd.m` (Makalic-Schmidt 2015 / Devroye 2014) | chan2023_jbes_hybtvp, chan2023_joe_mlvarsv (all md5-identical) | md5 + unit (seeded draws) |
| `third_party/EvalFore.m` | chan_koop_yu2024_jbes_oisv (Roque Montero 2016) | (single copy) | copy |
| `third_party/tmult.m` | cjz2019_ad_opthyper `MatCode/tmult.m` | (single copy; needed by AD_ML's GetA) | copy |
| `third_party/heatmap_fx.m` | chan_koop_yu2024_jbes_oisv `heatmap.m` (MathWorks FX) | RENAMED: the original shadows MATLAB's built-in `heatmap` (R2017a+) | copy + rename |

New functions with no legacy counterpart (behavior fixed by unit tests only):
`bvar.util.build_lags` (codifies the inline `Z=[1, lags]` construction repeated in every
package - test reproduces the inline pattern exactly), `bvar.util.logsumexp`,
`bvar.util.diffmat` (the state-equation difference matrix that makes the precision samplers
banded), `bvar.util.igrnd`, `bvar.samplers.eq_var_oi` (2026-09-06; see the note at the end of
this file), `bvar.util.shaded_band` (2026-09-17; the book's chapter14/shaded_band.m, used
for the credible bands in the examples' figures), `bvar.models.var_sv` (2026-09-18; the
sampler ex06 used inline, moved into the library, with the prior constants of the CKY24 preset;
`test_var_sv` pins it draw for draw to a frozen copy of that inline sampler and checks the
constants against `preset.m`; its `'draws'` option, 2026-09-19, returns the parameter draws,
and its default phi step, the same day, is the truncated candidate of Deviations from legacy),
the `bvar.diag` namespace (2026-09-19; the book's chapter 6 diagnostics, see the section
at the end of this file), `bvar.forecast.predictive` (2026-09-20; the mean and standard
deviation of the h-step predictive distribution of a reduced-form VAR, one row per posterior
draw, promoted from the local helper of tutorials/shrinkage/build.m, whose numbers it leaves
unchanged; `test_forecast_predictive` checks it against a companion-form computation of the
same quantities), `bvar.util.report` (2026-09-20; writes a comparison table, or a struct
of them, to csv files and the tables with the settings behind them to a mat file, which the
tutorials' your_data.m scripts call at the end; the destination defaults to tempdir so that a
run leaves the working tree clean), and `bvar.models.var_csv` (2026-09-20; the three-block sampler of a VAR with
common stochastic volatility under the natural conjugate prior, promoted from the inline sampler
of ex05, whose printed numbers it leaves unchanged; `test_var_csv` pins its draws to a frozen
copy of that sampler), and `bvar.forecast.simulate` (2026-09-20; the h-step
forecast of a reduced-form VAR whose error covariance varies over time, one simulated path per
draw as the branches of `bvar.forecast.iterate` do, with the log predictive likelihood of the
realized value at each horizon. It exists because those branches fix their horizons and expect their
own paper's draw structure. `test_forecast_simulate` checks each specification against the
analytic Gaussian density when the volatility is switched off, and that the conditional means
average over simulated paths to the deterministic iteration `bvar.forecast.predictive` returns;
its `'tvpsv'` specification, 2026-12-19, forecasts from the draws of `bvar.models.tvpvar_sv`
and simulates the coefficients and L_t as well, which the test checks against the companion
form along the same simulated path),
`bvar.forecast.mixquantile` (2026-09-20; quantiles of a predictive distribution that is a mixture
of one normal per draw, by bisection on its cdf, which the forecasting tutorial's intervals and
event probabilities need; `test_forecast_mixquantile` checks that the result inverts the mixture
cdf to 1e-9 and reduces to the normal quantile when the components agree),
`bvar.structural.check_separable` (2026-09-20; whether a set of sign and ranking restrictions
separates every pair of shocks, which is the condition `sign_assign` needs and cannot check for
itself, running as it does once per candidate rotation. Called with the sign restrictions alone it
reports which pairs the ranking restrictions are carrying. `test_check_separable` pins it on the
35-variable restriction set of the SVAR-sign package, where 5 of the 28 pairs are separated only
by the rankings), and the mixed-frequency set of 2026-09-21: `bvar.util.select_obs` (the twin of
`ssm.select_obs` in statespace-toolkit, its body line for line apart from the error identifier;
`test_select_obs` reproduces the two illustrations in Section 2.1 of Chan, Poon and Zhu 2023),
`bvar.util.mm_constraint` and `bvar.util.dlog_gaps` (the restrictions that tie quarterly growth
rates to monthly ones, and growth rates across a gap in a series to the change over it;
`test_mm_constraint` and `test_dlog_gaps`), `bvar.samplers.missing_var` (the missing values of a
VAR in one block under those restrictions, hard or soft; `test_missing_var` checks the conditional
mean and covariance against dense conditioning on the observed values and the restrictions, of
either kind), `bvar.sv.csv_armh_block` (the accept-reject Metropolis-Hastings step of
`bvar.sv.csv_armh` applied to one block of the path at a time, which keeps a high acceptance rate
on a long sample with a few very large errors; `test_csv_armh_block` checks that chains with
blocks of length 1 and 2 and with the path as one block match a grid posterior, at two envelope
constants), `bvar.samplers.var_coef_joint` (all VAR coefficients in one draw under an independent
normal prior, with a weight per period; `test_var_coef_joint` checks the mean and covariance of
its draws against dense algebra) and `bvar.models.mfvar_csv` (the sampler of ex14;
`test_mfvar_csv` also pins its prior variances). The structural summaries of 2026-11-19 are
`bvar.structural.fevd` (the forecast error variance decomposition, from the responses that
`irf_redu` returns; `test_fevd` checks it against the forecast error covariances of the reduced
form and, at long horizons, against the stationary variances) and `bvar.structural.hist_decomp`
(the historical decomposition; `test_hist_decomp` checks that the pieces add up to the data and
equal sums of responses times shocks, also with one impact matrix per period). The functions of
2026-11-21 are `bvar.ml.ncp` (the closed-form marginal likelihood and posterior of a multivariate
regression under the natural conjugate prior, with an optional prior mean),
`bvar.models.var_soe` (independent draws of a VAR with block exogeneity, one block at a time,
with the shrinkage chosen by the marginal likelihood) and `bvar.util.soe_reduced_form` (the
reduced form of the two blocks). They were local functions of eight guides, whose printed
numbers and figures they leave unchanged; `test_ncp` and `test_var_soe` pin them, bitwise and
draw for draw, to frozen copies of those local functions. `bvar.models.var_ncp` (2026-11-22)
contains the draw loop of guides/var_forecast for a VAR without blocks, and `test_var_ncp` pins
it to that loop draw for draw. `bvar.models.var_inw` (2026-12-11) contains the Gibbs
sampler of guides/gibbs_sampler. It builds the Minnesota variances with
`bvar.priors.vtheta`, which rounds differently from `bvar.priors.minn`, so `test_var_inw` pins
it to that sampler draw for draw to 1e-12. The test also checks its prior mean and the rows that
'omit' leaves out against the same chain in dense algebra. `bvar.priors.resid_var_ar4_omit`
(2026-12-11) computes the AR(4) residual variances of `bvar.priors.resid_var_ar4` without the
omitted rows and the four rows after each; `test_resid_var_ar4_omit` checks it against
`resid_var_ar4` bitwise when nothing is omitted and against least squares otherwise.
`bvar.models.tvpvar_sv` (2026-12-18) contains the sampler of `estimate_TVPVAR.m` in the code of
Chan (2027), for the VAR with time-varying coefficients and stochastic volatility of Primiceri
(2005), with the Minnesota prior on the initial coefficients as its default. It differs from that
sampler in one respect: the draws of the paths of beta_t and l_t integrate out beta_0 and l_0,
which are then drawn given the first state as before. The level of each path then mixes well when
the innovation variances of the paths are small. Its volatility step is `bvar.sv.ksc_rw_h0`, whose
arithmetic differs from that of the book's `SVRW.m` in the last digits. `test_tvpvar_sv` pins it
draw for draw to a frozen copy of the book's sampler with the same change that calls `ksc_rw_h0`,
and to 1e-8 to the copy that calls `SVRW.m`. The test also checks the default prior against
explicit loops and the chain against dense algebra. `bvar.forecast.evaluate` (2026-12-19) runs the
recursive evaluation of tutorials/forecasting/your_data.m for any of the model functions, or for a
sampler given as a function handle. `test_forecast_evaluate` pins it draw for draw to a patched
copy of that script, and checks the other models against explicit loops over their draws. Since
2026-12-19 `bvar.models.var_csv` takes the degrees of freedom of its inverse-Wishart prior
(`'nu0'`) and returns the marginal likelihood of `bvar.ml.kron_bvar_csv` under its prior
(`'lml'`). `test_var_csv` checks that `'lml'` leaves the draws unchanged and returns what a direct
call of `kron_bvar_csv` returns. None of these is retrofitted into a legacy body: they exist for
new code, and the legacy spellings they generalize stay as they are.

Edits made during extraction, in full: provenance header prepended; function renamed where
the table says so (surform, surform2, init_approx1N, realtime_loaddata, heatmap_fx). Bodies
are otherwise verbatim from the canonical source.

## Canonicalized in step 4 (SV/prior core, 2026-09-01)

The volatility samplers and the prior constructors. Sixteen functions came out of this pass;
the rows below are the whole of it, so a reader looking for where a step-4 function came from
does not have to find it named in a later pass's table.

| Core function | Canonical source (legacy) | Also canonicalizes | Verified |
|---|---|---|---|
| `bvar.sv.ksc_rw_h0` | chan2020_springer_largebvar `SVRW.m` | chan2021_ijf_mahp `SVRW.m`, chan2020_jbes_kronecker `realtime_forecasts/SVRW.m`, chan2023_jbes_hybtvp `utility/sample_SVRW.m` (the last verified bitwise over 200 randomized inputs in step 11), chan_eisenstat2018_jae_mltvpsv `SVRW.m` (the MAHP copy's variable names with the HYB copy's `chol(Kh,'lower')'` factorization) | unit (`test_ksc_rw_h0`); the branch for periods whose seven mixture densities underflow is new (`test_tail_draws`) |
| `bvar.sv.ksc_rw_diffuse` | chan_jeliazkov2009_statespace `sp_code/SVRW.m` | none - of the four files named `SVRW.m`, this is the only diffuse-initialization one; the other three go to `ksc_rw_h0` above. NEVER merge the two: this variant takes h_1 ~ N(0,Vh) and returns `[h S]`, the other a known `h0`. See the never-merge list | unit (`test_ksc_rw_diffuse`); the branch for periods whose seven mixture densities underflow is new (`test_tail_draws`) |
| `bvar.sv.ksc_ar1_mean` | chan2023_joe_mlvarsv `utility/sample_SV.m` | chan_koop_yu2024_jbes_oisv `utility/sample_SV.m` | unit (`test_ksc_ar1_mean`); the branch for periods whose seven mixture densities underflow is new (`test_tail_draws`) |
| `bvar.sv.csv_armh` | chan2023_joe_mlvarsv `utility/sample_CSV.m` (the only file of that name) | the three `sample_h.m` copies - chan2020_jbes_kronecker `sample_h.m` and `realtime_forecasts/sample_h.m`, chan2020_springer_largebvar `sample_h.m` - and the inline h step of chan2020_jbes_kronecker `ml_BVAR_CSV.m`. `is_ForcedAccept` defaults to false, which is the legacy `sample_h` behavior | unit (`test_csv_armh`) |
| `bvar.sv.nu_studentt` | chan2020_springer_largebvar `sample_nu.m` | chan2020_jbes_kronecker `sample_nu.m` and `realtime_forecasts/sample_nu.m` | unit (`test_nu_studentt`) |
| `bvar.sv.sv_params` | chan_koop_yu2024_jbes_oisv `utility/sample_SVpara.m` | chan2023_joe_mlvarsv `utility/sample_SVpara.m` at `phi_bnd = .998` (established in step 9 - the original "never-merge" verdict here was WRONG, see the step-9 correction below) | unit (seeded draws, 3 cases: r=0, r>0, mu gated at zero; ml_varsv in `test_sv_params_mlvarsv`) |
| `bvar.sv.sv0_params` | chan_koop_yu2024_jbes_oisv `utility/sample_SV0para.m` | (single copy) | unit (seeded draws) |
| `bvar.priors.resid_var_ar4` | chan2021_ijf_mahp `get_resid_var.m` | four more copies - chan2019wp_acp, chan2022_qe_acp `utility/`, chan_koop_yu2024_jbes_oisv `utility/`, chan_matthes_yu2026_qe_svarsign `utility/` - all identical up to comments and an optional terminating `end` | unit (`test_resid_var_ar4`) + the ACP and OISV family passes |
| `bvar.priors.resid_var_allvars_ridge` | chan2023_jbes_hybtvp `utility/get_resid_var_v2.m` | (single copy) NEVER merge with `resid_var_ar4`: this one regresses on 4 lags of ALL variables plus a 1e-4 ridge, giving numerically different sig2 | unit (`test_resid_var_allvars_ridge`) |
| `bvar.priors.minnesota_C` | chan2021_ijf_mahp `get_C.m` | chan2023_jbes_hybtvp, chan2023_joe_mlvarsv and chan_koop_yu2024_jbes_oisv, all `utility/get_C.m` | unit (`test_minnesota_C`) |
| `bvar.priors.vtheta` | chan2021_ijf_mahp `getVtheta.m` | chan2023_jbes_hybtvp `utility/getVtheta.m`, which hard-codes kappa_3 = .2 and kappa_4 = 1 | unit (`test_vtheta`, both settings) |
| `bvar.priors.minn` | chan2023_joe_mlvarsv `utility/prior_Minn.m` (the superset, with U_hat) | chan2020_springer_largebvar `prior_Minn.m` at `n0pre = p` with three outputs | unit (`test_prior_minn_mlvarsv`, `test_prior_minn_largebvar`) |
| `bvar.priors.niw` | chan2023_joe_mlvarsv `utility/prior_NCP.m` (the superset, with U_hat) | three more legacy copies behind one `variant` argument - chan2020_springer_largebvar `prior_NC.m`, cjz2019_ad_opthyper `prior_NCP.m`, chan2020_jbes_kronecker `construct_prior_A.m` (a workspace script). The svarsign `utility/prior_NCP.m` is a fourth, identical to the ml_varsv copy | unit, one per variant (`test_prior_niw_largebvar_nc`, `_mlvarsv_ncp`, `_opthyper_ncp`, `_kron_script`) |
| `bvar.priors.acp_stru` | chan2022_qe_acp `utility/prior_ACP_stru.m` | chan_matthes_yu2026_qe_svarsign `utility/prior_ACP_stru.m` | unit (`test_acp_stru`) |
| `bvar.priors.acp_redu` | chan2022_qe_acp `utility/prior_ACP_redu.m` | chan_matthes_yu2026_qe_svarsign `utility/prior_ACP_redu.m`. Calls `acp_stru` internally, so keep that one frozen | unit (`test_acp_redu`) |
| `bvar.priors.impact_B0` | chan2023_joe_mlvarsv `utility/prior_B0.m` | (single copy) | unit (`test_impact_B0`) |

Edits made during extraction, in full: provenance header prepended; functions renamed
(`sample_SVpara` -> `sv_params`, `sample_SV0para` -> `sv0_params`); the hard-coded phi
MH truncation bound promoted to an optional trailing argument `phi_bnd` DEFAULTING to
the OISV value (`.999` in `sv_params`, `.99` in `sv0_params`), so default calls
reproduce the OISV copies exactly (same draws, same rand/randn/gamrnd sequence under
the same seed). Bodies otherwise verbatim, including the `if mu~=0` gate in `sv_params`.

**Superseded (step 9, 2026-09-03).** The step-4 claim "passing `phi_bnd = .998` does NOT
reproduce the ml_varsv copy - it also differs structurally (no n+r column split; mu
demeans ALL columns of h)" is refuted. Those structural differences are no-ops whenever
`numel(mu) == size(h,2)`, i.e. r = 0, and EVERY ml_varsv call site satisfies that
(`VAR_CSV.m` 61 h is T x 1 with mu = 0; `VAR_ARSV_redu.m` 84 and `VAR_ARSVO_redu.m` 91
h is T x n with mu n x 1; `VAR_FSV.m` 82 h is T x (n+r) with mu (n+r) x 1 - so r = 0
inside `sv_params` there too, the factor columns arriving as extra "series" with their
own mu). The phi bound is the only difference that changes the output: `test_sv_params_mlvarsv` forces a candidate into [.998,.999) and shows .999 accepting
where .998 and the legacy reject, and a scratch-mirror perturbation check that hard-codes .999
inside `sv_params` makes `test_mlvarsv_equivalence` fail on model 3. r > 0 remains
uncovered by the claim: there the two bodies do differ.

## Canonicalized in step 5 (MAHP flagship functionization, 2026-09-01)

| Core function | Canonical source (legacy) | Also canonicalizes | Verified |
|---|---|---|---|
| `bvar.samplers.eq_gauss` | chan2021_ijf_mahp `BVAR_MNG.m` lines 40-59 (inline "sample alp and beta" block) | the verbatim inline copies in `BVAR_NG.m` 38-57, `BVAR_Minn.m` 31-50, and `forecast_BVAR_MNG/_NG/_Minn.m` (Yt/Zt/Tt renaming only). Valp/Vbeta pre-scaling (the MNG/forecast `*2`) stays with the CALLER. | unit (`test_mahp_equivalence`: draw-for-draw isequal on all stores + terminal rng state, all three estimation models) |
| `bvar.samplers.gig_shrinkage` | variant `'mng'` = chan2021_ijf_mahp `BVAR_MNG.m` 68-81; `'ng'` = `BVAR_NG.m` 66-78; `'minn'` = `BVAR_Minn.m` 59-62 | `'mng'` with `psi_floor=1e-16` also reproduces `forecast_BVAR_MNG.m` 70-83; `'minn'` also reproduces `forecast_BVAR_Minn.m` 65-68. `forecast_BVAR_NG.m` is NOT canonicalized (never-merge, below). The three variants are numerically different - never unify. | unit (same test) |
| `bvar.samplers.nu_psi_ng` | chan2021_ijf_mahp `sample_nu_psi.m` (only copy; renamed) | all four call sites (BVAR_MNG/NG and forecast_BVAR_NG two-output - the forecast flag is captured but never accumulated - and forecast_BVAR_MNG one-output) | unit (same test) |

New replication drivers (not core): `replications/chan2021_ijf_mahp/run_all.m`
(functionized estimation pipeline, models MNG/NG/Minn) and `preset.m` (every
hard-coded legacy constant with per-line citations, plus the documented
estimation-vs-forecast divergences). The legacy clock-seed line
(`randn('seed',sum(clock*100)); rand('seed',sum(clock*1000))`) is deliberately
NOT reproduced in `run_all` - it is irreproducible by construction and switches
MATLAB to the legacy v4/v5 generators; the equivalence test removes exactly that
line from tempdir copies of the legacy scripts and runs both pipelines from
`rng(seed,'twister')`. Since 2026-09-19 it also applies the one-factor substitution to
its copy of SVRW.m (see Deviations from legacy).

Edits made during extraction, in full: provenance headers prepended; `eq_gauss`
wrapped as a function with `np = size(Z,2)-1` replacing the literal `n*p`
(identical integers) and fresh-zeros `beta`/`alp` (the legacy scripts fully
overwrite both every sweep); `gig_shrinkage` wrapped with kappa/psi state passed
in/out, the hard-coded `1e-10` psi floor promoted to the `psi_floor` argument
(estimation `1e-10`, forecast-MNG `1e-16`), and the `Psi(idx)` reassembly
(BVAR_MNG 82-83) left with the caller; `sample_nu_psi` renamed `nu_psi_ng`, body
verbatim including its dead `count` guard. The h0 and Sigh draws (identical
3-and-2-line inline blocks in all three scripts) stay inline in `run_all`.

## Canonicalized in step 6 (forecast engine, 2026-09-01)

One entry point `bvar.forecast.iterate(branch, draw, cfg)` - called once per posterior
draw - with VERBATIM named branches, plus `bvar.forecast.tables` for the accumulation /
RMSFE / ALPL table tails. Equivalence tests run the legacy forecast scripts wholesale
from tempdir copies (byte-verbatim - unlike the MAHP estimation scripts, NO forecast
script in either package carries a clock-seed line, so the step-5 seed patch is not
needed here; the tests assert that premise) and compare draw-for-draw against the
functionized pipeline (core priors/samplers/sv blocks + iterate), including the
terminal rng state. Since 2026-09-19 the copies of SVRW.m and sample_h.m carry the
one-factor substitution (see Deviations from legacy).

| Core function (branch) | Canonical source (legacy) | Also canonicalizes | Verified |
|---|---|---|---|
| `bvar.forecast.iterate('mahp_sv')` | chan2021_ijf_mahp `forecast_BVAR_MNG.m` forecast-loop body (lines 112-147) | the textually identical tails of `forecast_BVAR_NG.m` (113-148) and `forecast_BVAR_Minn.m` (92-128) | unit (`test_forecast_iterate_mahp`: full MNG pipeline at vintages t=91 and t=T-2, isequal on tmpyhat1/tmpyhat4/all stores/kappa_hat/kappaCI + terminal rng state; t=T-2 exercises the tt==4 guard-off zeros path) |
| `bvar.forecast.iterate('springer_gauss')` | chan2020_springer_largebvar `forecast_BVAR_Minn.m` lines 36-57 | `forecast_BVAR_small.m` 41-62 (caller passes `data_tpk(:,var_small)`), `forecast_BVAR_NCP.m` 40-61, `forecast_BVAR_IP.m` 45-66, `forecast_BVAR_SSVS.m` 52-73 - given caller-supplied `A`, `CSig` IN THE LEGACY STORAGE CLASS (sparse diag Minn/small, dense chol NCP/IP/SSVS) and `dSig` (`Sig_hat'` vs `diag(Sig)'`) | unit (`test_forecast_iterate_springer`, model 2 at vintages t=41 complete and t=129 missing-latest: isequal tmpyhat0/tmpyhat1 + rng state). small/NCP/IP/SSVS callers verified textually identical, not yet run end-to-end (springer family pass) |
| `bvar.forecast.iterate('springer_csv')` | `forecast_BVAR_CSV.m` lines 67-94 | (single copy) | unit (same test, model 6 at t=129) |
| `bvar.forecast.iterate('springer_csv_t')` | `forecast_BVAR_CSV_t.m` lines 77-106 | (single copy) | unit (same test, model 7 at t=129) |
| `bvar.forecast.iterate('springer_csv_t_ma')` | `forecast_BVAR_CSV_t_MA.m` lines 109-142 | (single copy) | unit (same test, model 8 at t=129, incl. the fminunc/fminbnd psi-MH estimation stage) |
| `bvar.forecast.tables('accum_row')` | chan2020_springer_largebvar `main_forecasting.m` lines 147-154 | chan2021_ijf_mahp `main_forecasting.m` lines 98-105 (same formula); storage GUARDS (t<=T-1 / t<=T-4) stay with the caller | unit (`test_forecast_tables`: legacy lines sliced from the frozen files at test time and dispatched on synthetic arrays, incl. a complex-typed zero-imag vintage locking the magnitude-max behavior) |
| `bvar.forecast.tables('springer')` | `main_forecasting.m` lines 160-172 (both the model==1 all-variable form and the model~=1 var_core form) | (single copy) | unit (same test, both forms) |
| `bvar.forecast.tables('mahp')` | chan2021_ijf_mahp `main_forecasting.m` lines 111-116 | (single copy) | unit (same test) |

Also verified in step 6: `bvar.forecast.realtime_loaddata` now has its first REAL-vintage
verification - `test_forecast_iterate_springer` loads the 20 legacy vintage files
(cached to a tempdir .mat) and asserts isequaln against the legacy `loaddata.m` copy for
every vintage t = 41..129 (the step-3 row's "no unit test yet" caveat is retired).

Deferred to family passes (NOT canonicalized by iterate): the 9
chan2020_jbes_kronecker `realtime_forecasts/forecast_*.m` blocks (tt=1:5 skeleton
evaluating tt=1,2,3,5 into tmpyhat0/1/2/4; homoskedastic-t / MA / t-CSV / t-MA /
CSV-MA / t-CSV-MA / n-variate-SV-small error families; subsetted
`[n+var_small, 2*n+1]` accumulation in its main_forecasting tail),
cjz2019_ad_opthyper `forecast_BVAR_NCP.m` (Gaussian tt=1:4 evaluating tt=1,4 on
final-vintage data, no is_last_miss step, fmincon kappa warm-starts across
vintages), and the two chan_koop_yu2024_jbes_oisv cluster fragments
`forecast_CS_MH.m` / `forecast_SVARSV_MH.m` (12-horizon monthly design,
2n+3-column rows, `get_frcst_lkhd`/EvalFore evaluation).

Edits made during extraction, in full: provenance headers; the per-draw blocks
wrapped as branch subfunctions with `tmpyhat*(isave,:)` renamed `fc(1,:)`/`fc(2,:)`
(rows returned to the caller, which stores them - unevaluated rows return
zeros(1,2n+1), matching the legacy untouched-prealloc convention); `A_id`/`A = eye(n)`
(computed once outside the legacy MAHP loop, fully overwritten every draw) moved
inside the branch; the springer-gauss `dSig = Sig_hat'` / `diag(Sig)'` assignment
replaced by `dSig = draw.dSig;` at the same loop position (the caller computes the
legacy expression once - it is constant across tt, bit-identical); everything else
byte-verbatim, including the springer `t<=T-tt` guard that skips the h=1 evaluation
at t = T-1 and the complex-typed `sum(diag(log(CS)))` joint-density path. The
`tables` actions are the legacy lines verbatim; the legacy fprintf display blocks
are not reproduced.

Step-6 verification notes:
- Perturbation check passed: a 1e-7 relative perturbation of one constant in the
  `mahp_sv` branch makes `test_forecast_iterate_mahp` FAIL on tmpyhat1.
- Path nuance (same as step 5): inside both forecast equivalence tests, the
  unqualified `gigrnd` (via `bvar.samplers.gig_shrinkage`) and `llike_CSV_MA`
  (via the model-8 psi-MH kept inline in the test pipeline) resolve to the
  tempdir LEGACY copies; the springer/realtime `llike_CSV_MA` omits the
  `-n/2*sum(h)` term of the BVAR_code root copy (see never-merge) - the
  springer family pass must keep them separate.
- The springer estimation-stage conditional draws with no core counterpart yet
  (iwishrnd Sig/A, lam/sigh2 gamrnd, rho MH with bound .999 (CSV) vs .99
  (CSV-t/CSV-t-MA), the psi MH) live VERBATIM in the test's run_core_*
  pipelines; functionizing them belongs to the springer family pass.

## Canonicalized in step 7 (OISV family pass, 2026-09-02)

Full-sample estimation pipeline of chan_koop_yu2024_jbes_oisv (Chan, Koop and Yu 2024, JBES
42(2): 825-837): main_SVAR_fullsample.m -> func_main_SVAR_v2.m -> SVARSV_MH.m ('OI') /
CS_MH.m ('CS'). Equivalence test: `tests/unit/test_oisv_equivalence.m` runs the legacy
scripts from tempdir copies at small nsim - SVARSV_MH with its ACTIVE clock-seed line
(line 24) removed (asserted exactly-one-occurrence, not commented); CS_MH without a seed
patch (its clock-seed line 49 ships commented out; asserted); since 2026-09-19 both, and
sample_SV, with the one-factor substitution (see Deviations from legacy) - OI at the
default ordering, CS at the reversed ordering, and asserts isequal on all stores, the
script-tail summaries, the six func_main outputs, and the terminal rng state.

| Core function | Canonical source (legacy) | Also canonicalizes | Verified |
|---|---|---|---|
| `bvar.util.anormrnd` | chan_koop_yu2024_jbes_oisv `utility/anormrnd.m` (single copy) | both call sites (SVARSV_MH.m line 63, forecast_SVARSV_MH.m line 57) via `b0_row_sampler`. NEVER merge into `bvar.util.tnormrnd` - different density, different rng sequence. | unit (`test_anormrnd` seeded draws + `test_oisv_equivalence`) |
| `bvar.structural.construct_Sigt` | chan_koop_yu2024_jbes_oisv `utility/construct_Sigt.m` | the private subfunction copy inside `func_main_SVAR_v2.m` lines 67-73 (comment-stripped identical, diff 2026-09-02; that copy is what the legacy func resolves at runtime) | diff + unit (`test_construct_sigt`, and end-to-end through the Sig_mean assertion in `test_oisv_equivalence`) |
| `bvar.structural.b0_row_sampler` | SVARSV_MH.m lines 49-72 (inline row-wise "sammple B0" rotation loop; caller supplies U = Y-X*A) | forecast_SVARSV_MH.m lines 43-66 (textually identical modulo Y/X/T -> Yt/Xt/Tt) | unit (`test_oisv_equivalence`) |
| `bvar.samplers.eq_svar_oi` | SVARSV_MH.m lines 76-87 (inline "sample alpha" block; caller computes tmpdV and keeps alpha = A(:)) | NOTHING else - the forecast fragment REWRITES this step (never-merge, below) | unit (same test) |
| `bvar.samplers.eq_tri_cs` | CS_MH.m lines 54-72 (inline "sample B" block; caller computes tmpdV and keeps beta = reshape(B',k_beta,1); the dead `zi` assignment kept verbatim) | forecast_CS_MH.m lines 45-63 (identical modulo Yt/Xt/Tt) | unit (same test) |
| `bvar.samplers.alp_tri_cs` | CS_MH.m lines 77-87 (inline "sample alp" count_alp loop; caller computes E = Y-XB and keeps A(A_id) = alp) | forecast_CS_MH.m lines 68-78 (identical modulo Tt); plus, from step 9, chan2023_joe_mlvarsv `VAR_ARSV_redu.m` 64-73 and `VAR_ARSVO_redu.m` 71-80 (the latter through the new optional `o` argument) | unit (same test; ml_varsv in `test_mlvarsv_equivalence`) |
| `bvar.samplers.horseshoe_kappa_psi` | SVARSV_MH.m lines 102-120 (psi -> z_psi -> kappa(1:2) -> z_kappa block, theta = alpha) | CS_MH.m lines 102-120 (theta = beta), forecast_SVARSV_MH.m lines 96-114, forecast_CS_MH.m lines 93-111 - all four textually identical modulo the coefficient vector's name. NEVER merge with `bvar.samplers.gig_shrinkage` (MAHP normal-gamma GIG block - different prior family). | unit (same test) |
| `bvar.priors.vtheta` (Vbeta output; row added, no new function) | - | chan_koop_yu2024_jbes_oisv `utility/getVbeta.m`: exactly vtheta's three Vbeta assignment lines on the same inputs; OISV callers use `[~,Vbeta] = bvar.priors.vtheta(...)` and discard Valp (NaN under the OI kappa(3) = NaN, never read) | diff + unit (same test) |

The CS block is the CORRECTED triangular algorithm of Carriero, Chan, Clark and Marcellino
(2022), the corrigendum to Carriero, Clark and Marcellino (2019, JoE 212(1): 137-154). The
original drew equation j from a conditional that omitted part of the information,
conditioning on y(1),...,y(j-1) instead of the whole of y, so it did not sample the
triangular factorization it was aiming at; the corrigendum restores the missing term at the
same complexity. In `bvar.samplers.eq_tri_cs` the correction is the stacking of rows ii:n,
where the original used equation ii alone, and the legacy package says as much - `forecast_CS_MH.m`
line 2 reads "using CCCM algorithm". Anyone porting this block to another package should
check which version they are copying from.

Reused as-is (extracted in steps 3-4, headers already list the OISV copies): `bvar.priors.resid_var_ar4`
(legacy get_resid_var), `bvar.priors.minnesota_C` (get_C), `bvar.sv.ksc_ar1_mean` (sample_SV),
`bvar.sv.sv0_params` (sample_SV0para, phi bound default .99), `bvar.sv.sv_params` (sample_SVpara,
phi bound default .999), `bvar.util.vec`, `bvar.util.build_lags` (the func_main inline lag loop),
`third_party/EvalFore.m`, `third_party/heatmap_fx.m`. `bvar.priors.impact_B0` is NOT used by OISV
(its inline Hyper.B0 = eye(n)/VB0 = ones(n) prior is a different object - see impact_B0's header).
The dead OISV utilities SURform2.m / getARh_approx1N.m stay covered by their step-3 rows
(`bvar.util.surform2`, `bvar.sv.init_approx1N`); genSV.m / gendata_SVARSV.m (simulation-study
helpers, no callers in the shipped pipeline) are left un-canonicalized in legacy/.

New replication drivers (not core): `replications/chan_koop_yu2024_jbes_oisv/run_all.m`
(functionized full-sample pipeline, `run_all(model, flip, nsim, burnin, seed)` covering the
four main_SVAR_fullsample configurations OI/CS x default/flipped) and `preset.m` (every
hard-coded legacy constant with per-line citations, plus the documented forecast-fragment
divergences under `pr.forecast`). The OI clock-seed line is deliberately NOT reproduced in
run_all (same rationale and mechanics as the step-5 MAHP note above); CS needs no seed patch.

Edits made during extraction, in full: provenance headers prepended; blocks wrapped as
functions with sizes recomputed from arguments ([T,n] = size(U)/size(Y)/size(E),
k = size(X,2), np = numel(idx_kappa1), nnp = numel(idx_kappa2) - identical integers);
Hyper.B0/VB0/beta0/Valp passed as explicit arguments; alpha/beta unified as `theta` in
`horseshoe_kappa_psi` (the four legacy copies differ only in that name) with the
rng-neutral Psi reassembly left to the caller (legacy position: between the psi and z_psi
draws; Psi is not read inside the block); `alp_tri_cs` returns alp preallocated
zeros(1,k_alp) instead of the legacy dynamic growth into the same 1 x k_alp row (fully
overwritten every sweep before any read); unqualified anormrnd/vec calls now
bvar.util.anormrnd/bvar.util.vec (code-identical). Everything else byte-verbatim, including
the OI sign fix B0(ii,:) = phii*sign(phii(ii)) and CS's dead `zi` line. The h loops
(3 lines per model), the SV-parameter calls, and the chain-init draws stay inline in
run_all. The legacy wall-clock timing displays are not reproduced.

Deferred (NOT functionized in step 7): the two forecast cluster fragments
`forecast_SVARSV_MH.m` / `forecast_CS_MH.m` and their four submain_forecasting_* drivers -
the vintage loop `for t = T0:T-1` ships commented out (submain line 52) and `t` is a
per-cluster-job input (README.txt), so the fragments are not runnable as shipped; their
goldens are the shipped `legacy/results_mat/forecasting{OI1,OI2,CS1,CS2}-cluster.mat`.
Also deferred: the evaluation/plot tails Table3_forecasting.m + get_frcst_lkhd.m +
EvalFore.m and Fig89/Fig10 plot scripts (read results_mat only). getISden_ARSS: absent
from this package (glob-verified 2026-09-02).

## Canonicalized in step 8 (Kronecker family pass, part 1: estimation + marginal likelihood, 2026-09-02)

Full-sample estimation + marginal-likelihood pipeline of chan2020_jbes_kronecker (Chan 2020,
JBES 38(1): 68-79): main_BVAR.m -> BVAR*.m (8 models) -> ml_BVAR_*.m (7 scripts; model 1's ML
is the inline cp_ml block of BVAR.m). The realtime forecasting pipeline (main_forecasting.m +
realtime_forecasts/) is part 2 - NOT canonicalized here. Equivalence test:
`tests/unit/test_kron_equivalence.m` runs the legacy cp_ml = 1 pipeline for ALL EIGHT models
from tempdir copies at small nsim - the seven MCMC estimation scripts with their ACTIVE
clock-seed lines removed (asserted exactly-one-occurrence each, not commented); llike_MA.m
and lniwpdf.m with the lower-Cholesky substitution of 2026-09-18, and the seven MCMC
scripts, ml_BVAR_CSV.m, intlike_BVAR_CSV.m, intlike_BVAR_CSV_MA.m, sample_h.m and
lniwpdf.m with the one-factor substitution of 2026-09-19 (see Deviations from legacy);
BVAR.m, the other six ml_*, the other two intlike_* and every other helper BYTE-VERBATIM
(asserted seed-line-free) - and asserts isequal on all stores, counters, script-tail
summaries, every ML piece (ML/llike/lpri/lpost/final store_lpost), and the terminal rng
state. Models 4 and 8 are compared under bugcompat (below); their corrected defaults are
additionally asserted to differ exactly where each bug lives and match everywhere else.

| Core function | Canonical source (legacy) | Also canonicalizes | Verified |
|---|---|---|---|
| `bvar.ml.lniwpdf` | chan2020_jbes_kronecker `lniwpdf.m` (single copy; since 2026-09-18 its two log-determinants take the lower Cholesky factor, and since 2026-09-19 its trace term solves with the factor of Sig, see Deviations from legacy) | all prior/posterior NIW ordinates in the 8 ML computations | unit (`test_kron_ml_densities`, bitwise against the substituted copy, + end-to-end) |
| `bvar.ml.linvgammpdf` | `linvgammpdf.m`; cjz2021_jae_ad_ml `AD_code/linvgammpdf.m` is the same one-line body, differing only by whitespace in the signature | the sigh2 ordinates (models 3/5/7/8) | unit (same tests) |
| `bvar.ml.llike_ma` | `llike_MA.m` (root; body verbatim except `chol(Sig,'lower')` in place of the transposed upper factor `chol(Sig)'` since 2026-09-18, see Deviations from legacy) | BVAR_MA.m + ml_BVAR_MA.m psi targets. realtime_forecasts/llike_MA.m is NOT canonicalized (its function line is named llike_MA1; part 2). | unit (same tests) |
| `bvar.ml.llike_csv_ma` | `llike_CSV_MA.m` (package ROOT copy WITH the -n/2*sum(h) term) | the psi targets of BVAR_t_MA/BVAR_CSV_MA/BVAR_CSV_t_MA and ml_BVAR_t_MA/ml_BVAR_CSV_MA/ml_BVAR_CSV_t_MA (with h := log(lam) / U pre-scaled by sqrt(lam) in the t models, exactly as the legacy calls do). The realtime/springer reduced copies stay never-merge (below). | unit (`test_kron_ml_densities`: bitwise vs root AND asserted to differ from the realtime copy by n/2*sum(h)) + end-to-end |
| `bvar.ml.intlike_csv` | `intlike_BVAR_CSV.m` (renamed; body verbatim except the one-factor Newton step of 2026-09-19, see Deviations from legacy) | (single copy) | unit (`test_kron_intlike` bitwise seeded, real data, + end-to-end model 3) |
| `bvar.ml.intlike_t_csv` | `intlike_BVAR_t_CSV.m` | (single copy) | unit (same, + end-to-end model 5) |
| `bvar.ml.intlike_csv_ma` | `intlike_BVAR_CSV_MA.m` | (single copy) | unit (same, + end-to-end model 7) |
| `bvar.ml.intlike_csv_t_ma` | `intlike_BVAR_CSV_t_MA.m` | (single copy; carries the first-observation scale quirk - see audit notes below) | unit (same, + end-to-end model 8) |
| `bvar.ml.kron_bvar` | BVAR.m lines 36-47 (inline cp_ml block) | (model 1; analytic, no rng) | unit (`test_kron_equivalence` model 1) |
| `bvar.ml.kron_bvar_t` | ml_BVAR_t.m | (model 2; deterministic given stores) - CLEAN BILL | unit (same, model 2) |
| `bvar.ml.kron_bvar_csv` | ml_BVAR_CSV.m | (model 3) - CLEAN BILL; chain-continuation leftovers made explicit (h/rho from last stored draws; countrho continues the ESTIMATION counter via est.state.countrho); its inline reduced-run h step = `bvar.sv.csv_armh(s2,rho,sigh2,h,n,isim==1,h_mean)` (NR start promoted, see below) | unit (same, model 3) |
| `bvar.ml.kron_bvar_ma` | ml_BVAR_MA.m | (model 4) - AFFECTED: line-17 leftover-psi llike term; `'bugcompat',true` reproduces it bitwise from est.state.psi, default corrects to psi_mean | unit (same, model 4 bugcompat bitwise + the assertion that correcting moves only llike) |
| `bvar.ml.kron_bvar_t_csv` | ml_BVAR_t_CSV.m | (model 5) - CLEAN BILL; reduced-run rho bound .999 vs estimation .9999 kept verbatim | unit (same, model 5) |
| `bvar.ml.kron_bvar_t_ma` | ml_BVAR_t_MA.m | (model 6) - CLEAN BILL; optimizer warm start est.state.psihat made explicit; tmpden(psiidx)-centered den_psi normalization kept verbatim | unit (same, model 6) |
| `bvar.ml.kron_bvar_csv_ma` | ml_BVAR_CSV_MA.m | (model 7) - CLEAN BILL; its per-draw Hpsi rebuild is the pattern model 8 violates; dead `ht = h_mean` line kept as dead assignment | unit (same, model 7) |
| `bvar.ml.kron_bvar_csv_t_ma` | ml_BVAR_CSV_t_MA.m | (model 8) - AFFECTED twice: frozen leftover Hpsi/psi ordinate loop (lines 42-44) and leftover last-draw Sig in the reduced-run psi target (line 108); `'bugcompat',true` reproduces both bitwise from est.state.psi/est.state.Sig, default corrects (per-draw Hpsi; Sig_mean) | unit (same, model 8 bugcompat bitwise + corrected-mode assertions: llike unchanged, lpost(1) moves, lpost(2:3) unchanged, ML moves) |

Core reuse inside the functionized estimation (`replications/chan2020_jbes_kronecker/run_all.m`):
`bvar.priors.niw('kron_script')` (construct_prior_A + the callers' S0/nu0), `bvar.util.build_lags`
(the inline X loop), `bvar.sv.csv_armh` (root sample_h; all estimation h steps and the ml reduced
runs of models 5/7/8), `bvar.sv.nu_studentt` (root sample_nu; normpdf-form MH ratio - decisions
verified identical, step-4 note), `bvar.ml.llike_ma`/`llike_csv_ma` (the estimation psi-MH
targets). The (Sig,A) joint draw, lam, sigh2, rho-MH and psi-MH blocks have no core counterpart
and live verbatim in run_all's per-model subfunctions (as in the step-6 note, functionizing
them further belongs to the springer family pass, which shares their structure).

Edits made during extraction, in full: provenance headers; scripts wrapped as functions with
data/priors/stores passed explicitly and sizes recomputed from arguments (identical integers);
`bvar.sv.csv_armh` gained an optional 7th argument `ht_start` (default h = previous behavior
bit-for-bit; ml_BVAR_CSV's inline reduced-run h step is its body with ht_start = h_mean and
is_ForcedAccept = (isim==1) - the only executable differences); leftover-workspace reads of
the legacy ml scripts became explicit `est.state.*` arguments (final chain draws
Sig/A/h/lam/rho/sigh2/psi/nu, final psi-MH mode psihat, counters - captured by run_all after
the last sweep; the legacy leftovers equal the last stored draws wherever both exist, and
Hpsi/Hrho are rebuilt from the corresponding scalar, bitwise identical since the legacy only
ever updates matrix and scalar together); `options = optimset('Display','off','LargeScale','off')`
reconstructed inside the ml functions (identical struct); the legacy clock-seed lines dropped
from run_all (mechanics as steps 5/7); figures and wall-clock displays not reproduced. Dead
Hrho rebuilds: `run_all` KEEPS all four estimation-side rebuilds verbatim (models 3/5/7/8,
annotated `%#ok<NASGU>`) - the fidelity-safe choice, and necessary for model 3, whose rebuild
IS consumed downstream when the coupled `cp_ml=1` pipeline hands its leftover Hrho to
ml_BVAR_CSV.m line 51; the ml-side rebuilds in models 5/7/8 (nothing reads Hrho there -
`bvar.sv.csv_armh` and `sample_h` rebuild it from rho internally) are not reproduced. The dead
`ht = h_mean` line of ml_BVAR_CSV_MA kept. R (IS
draws) and nsims2 (reduced-run length) exposed as options DEFAULTING to the legacy hard-coded
values (cited in preset.m). Everything else byte-verbatim, including the m6-specific
tmpden(psiidx)-centered psi-density normalization, model 8's +/-.999 psigrid, and the
rho-truncation zoo recorded in preset.m `pr.rho_mh_bnd_est` / `pr.rho_mh_bnd_ml`.

### Step-8 bug audit (2026-09-02) - all findings, including clean bills

Verified line-by-line from source; the two AFFECTED scripts reproduce bitwise under bugcompat
and are corrected by default (corrected = consistent evaluation point across ordinate pieces;
method quirks shared by both modes are listed as quirks, not corrected):

- **ml_BVAR_MA.m line 17 (defect, model 4)**: `-.5*(s2(1)/(1+psi^2) + sum(s2(2:end)))` uses
  the loop variable `psi` left over from BVAR_MA.m (the final chain draw = store_psi(nsims))
  where `psi_mean` is intended (lines 11/16 use psi_mean). The published BVAR-MA log-ML
  depends on the random final chain state through this one llike term.
- **ml_BVAR_CSV_t_MA.m lines 42-44 (defect, model 8)**: the (A,Sig) ordinate loop reads
  `Hpsi\X`, `Hpsi\shortY` and `1/(1+psi^2)` with Hpsi/psi left over from the estimation run
  and never rebuilds them from the stored psi draws - every conditional NIW term conditions
  on the single random final psi (ml_BVAR_CSV_MA.m lines 26-30 rebuild per draw).
- **ml_BVAR_CSV_t_MA.m line 108 (defect, model 8)**: the reduced-run psi target is
  `llike_CSV_MA(x,U_psi,Sig,h)` with `Sig` the final estimation DRAW (leftover) where
  Sig_mean is intended - the same reduced run's h/lam steps condition on Sig_mean (line 78),
  and ml_BVAR_CSV_MA.m line 83 uses Sig_mean.
- **ml_BVAR_t.m (model 2)**: CLEAN - all ordinates at (A_mean, Sig_mean, nu_mean); no
  leftover reads beyond stores/priors; no rng.
- **ml_BVAR_CSV.m (model 3)**: CLEAN - consistent starred point; leftover reads are chain
  continuation (h/rho/Hrho from the final state, which equals the last stored draws) plus the
  countrho counter continuation; reduced-run h step NR-starts at h_mean with first-sweep
  forced accept (unlike the later scripts, which call sample_h = NR start at current h).
- **ml_BVAR_t_CSV.m (model 5)**: CLEAN on evaluation points. Quirk: reduced-run rho MH bound
  .999 vs estimation .9999.
- **ml_BVAR_t_MA.m (model 6)**: CLEAN - its llike line 19 applies s2(1)/(1+psi_mean^2)
  correctly (the exact term model 4 gets wrong). Leftover psihat/options are optimizer
  continuation. Quirk: den_psi normalization centered at tmpden(psiidx) instead of max.
- **ml_BVAR_CSV_MA.m (model 7)**: CLEAN - per-draw Hpsi rebuild present; Sig_mean used in the
  psi target. Quirk: dead `ht = h_mean;` line 61 (vestige of model 3's inline h step).
- **intlike_BVAR_CSV_t_MA.m (QUIRK, both modes)**: deny_h receives the transformed Utld and
  applies NO (1+psi^2) scale and NO -n/2*log(1+psi^2) constant to the first observation,
  though the Gibbs sampler gives it variance (1+psi^2)exp(h_1)lam_1*Sig and the Gaussian
  intlike_BVAR_CSV_MA applies both. One-observation model/ordinate mismatch inside the
  published model-8 log-ML; a likelihood-formula property shared by both modes (documented,
  not silently changed).
- **BVAR_CSV_t_MA.m lam step (QUIRK, estimation + its ml reduced run)**: no (1+psi^2)
  first-observation correction in the lam_1 draw (model 6 corrects its lam step; model 8's h
  step corrects). Estimation and reduced run are mutually consistent; kept verbatim.
- **rho truncation zoo (VERIFIED variance of the audit's ".999 vs .99" note)**: estimation
  .9999 (models 3/5/7) vs .99 (model 8, BVAR_CSV_t_MA.m line 92); ml reduced runs .9999
  (models 3/7) vs .999 (models 5/8). All rho ordinate grids span (-.999,.999) regardless.
- **model-8 psigrid (QUIRK)**: (-.999,.999) where every other MA model uses (-.99,.99); the
  prior truncates at +/-.99, so the extra grid points carry the -1e10 penalty (~zero mass).
- **grid normalization (QUIRK, family-wide)**: inserting the starred value into a sorted
  uniform grid and normalizing by nugrid(2)-nugrid(1) treats the grid as uniform though one
  interval is split - inherent to the published method, shared by both modes everywhere.

New replication drivers (not core): `replications/chan2020_jbes_kronecker/run_all.m`
(functionized estimation, models 1-8), `run_ml.m` (estimation + ML on one stream, exposing
'bugcompat'), and `preset.m` (every hard-coded constant with per-line citations, including
the truncation-bound tables and the llike_CSV_MA path-hazard record).

## Canonicalized in step 9 (ml_varsv family pass, estimation only, 2026-09-03)

Estimation pipeline of chan2023_joe_mlvarsv (Chan 2023, JoE 235(2): 1419-1446):
main_varsv.m -> VAR_NCP.m / VAR_CSV.m / VAR_ARSV_redu.m / VAR_FSV.m / VAR_ARSVO_redu.m.
The marginal-likelihood routines `utility/ml_var_*.m` are a SEPARATE phase and are not
touched here; model 1 is the exception, its log-ML being inline and analytic in VAR_NCP.m.
Equivalence test: `tests/unit/test_mlvarsv_equivalence.m` runs all five legacy scripts from
tempdir copies at nsim/burnin = 60/20 over 15 configurations - every model at every switch
setting it reads, plus models 3/4/5 repeated at the paper's active n = 15 selection - and
asserts isequal on all stores, counters, script-tail summaries and the terminal rng state.
The four MCMC scripts' clock-seed lines are removed (asserted exactly-one-occurrence and
active, per file); VAR_NCP.m carries none (asserted). Since 2026-09-19 all five scripts,
sample_SV.m and sample_CSV.m carry the one-factor substitution (see Deviations from
legacy). cp_ml = 0 for models 2-5 so no ml_var_* routine is entered.

| Core function | Canonical source (legacy) | Also canonicalizes | Verified |
|---|---|---|---|
| `bvar.samplers.eq_var_redu_tri` | chan2023_joe_mlvarsv `VAR_ARSV_redu.m` lines 44-57 (the reduced-form column-at-a-time coefficient draw) | `VAR_ARSVO_redu.m` 51-64 through the optional `o` argument - the two blocks' only textual difference is the Lambda line's `.*repmat(o,1,n-ii+1)`, mechanically diffed. NOT merged into `bvar.samplers.eq_svar_oi` (below) | unit (`test_mlvarsv_equivalence` models 3 and 5) |
| `bvar.samplers.factor_fsv` | `VAR_FSV.m` lines 38-44 (joint precision-sampler draw of the whole T x r factor path) | (single copy in the repo) | unit (same test, model 4) |
| `bvar.samplers.eq_fsv_load` | `VAR_FSV.m` lines 48-71 (per-equation joint draw of A and the free loadings L) | (single copy in the repo) | unit (same test, model 4) |
| `bvar.sv.svo_outlier` | `VAR_ARSVO_redu.m` lines 112-124 (grid draw of the outlier scales o_t, then the beta draw of po) | (single copy in the repo) | unit (same test, model 5; the test asserts at least one o_t > 1 is drawn) |
| `bvar.samplers.alp_tri_cs` (row added; optional `o` argument added) | - | `VAR_ARSV_redu.m` 64-73 and `VAR_ARSVO_redu.m` 71-80: the step-7 OISV body verbatim modulo naming (beta/Hyper.Vbeta for alp/Hyper.Valp), the SVO copy differing only by the iD line's `./o.^2` | unit (same test, models 3 and 5) |
| `bvar.sv.sv_params` (row amended; no code change) | - | chan2023_joe_mlvarsv `utility/sample_SVpara.m` at `phi_bnd = .998` - see the step-4 correction above | unit (`test_sv_params_mlvarsv`, all three ml_varsv shapes + the bound assertions; end-to-end in `test_mlvarsv_equivalence`) |

Reused as-is: `bvar.priors.niw('mlvarsv_ncp')` (legacy prior_NCP), `bvar.priors.minn` with
n0pre = 4 (prior_Minn), `bvar.priors.impact_B0` (prior_B0), `bvar.priors.minnesota_C` (get_C),
`bvar.sv.init_approx1N` (getARh_approx1N), `bvar.sv.csv_armh` (sample_CSV), `bvar.sv.ksc_ar1_mean`
(sample_SV), `bvar.util.build_lags` / `vec` / `vech` / `ldet` / `mgammaln`,
`third_party/gigrnd.m`. Not reached by the estimation scripts: `utility/getISden_ARSS.m`
(read only by the ml_var_* routines), `SURform2.m` and `tnormrnd.m` (no caller in the five
scripts; both already covered by their step-3 rows).

New replication drivers (not core): `replications/chan2023_joe_mlvarsv/run_all.m`
(`run_all(model, is_kappafixed, is_kappasym, nsim, burnin, seed, varid)` over the five models,
honouring both main_varsv switches) and `preset.m` (every hard-coded constant with per-line
citations). The four clock-seed lines are deliberately not reproduced in run_all (same
rationale and mechanics as steps 5/7/8); VAR_NCP needs no patch.

Edits made during extraction, in full: provenance headers; blocks wrapped as functions with
sizes recomputed from arguments (`[T,n] = size(Y)`, `k = size(X,2)`, `r = size(L,2)`/`size(F,2)`,
`ngrid = numel(o_grid)-1` - identical integers); `Hyper.*` passed explicitly; unqualified `vec`
now `bvar.util.vec`; `o` preallocated in `svo_outlier` instead of updated in place (every element
is overwritten before any read). The `o` arguments of `eq_var_redu_tri` and `alp_tri_cs` default
to `ones(T,1)`, which leaves the non-SVO path bit-for-bit unchanged - multiplication and
division by exactly 1.0 are identity in IEEE-754, and `test_oisv_equivalence` re-verifies the
`alp_tri_cs` default path end-to-end. Everything else byte-verbatim, including the dead
`U = zeros(T,n)` and `Hphi` assignments (kept in run_all with `%#ok<NASGU>`), the dead
`E = Y-X*A` of VAR_FSV.m 21, VAR_FSV's `store_A` running-sum convention, and the legacy
`if isim < 20` forced-accept window of the VAR-CSV h step. The wall-clock timing displays,
VAR_CSV.m's exp(h/2) figure, and main_varsv.m's dead `y = reshape(Y',n*T,1)` are not reproduced.

Deferred (NOT functionized in step 9): the VAR-CSV natural-conjugate (Sig,A) joint draw
(VAR_CSV.m 37-46) - the same block chan2020_jbes_kronecker/run_all.m keeps inline, held for
the springer family pass, which shares its structure - and the four `ml_var_*` routines with
their importance-sampling machinery (`getISden_ARSS.m`, `M`, `flag_marg`). The `ml_var_*`
routines were extracted in step 10 (below); the (Sig,A) draw is still deferred.

### Step-9 verification notes (2026-09-03)

- Perturbation checks (scratch mirror of `core/`, prepended to the path; the real tree was never
  perturbed, and the mirror's reverted run passes): a 1e-7 relative perturbation of
  `eq_var_redu_tri` fails on model 3's store_alp, of `factor_fsv` and of `eq_fsv_load` on
  model 4's store_l, of `alp_tri_cs`'s `./o.^2` on model 5 only (model 3 unaffected, as the
  o == 1 identity predicts), and of `alp_tri_cs`'s shared `X_alpi'*iD*X_alpi` on BOTH `test_mlvarsv_equivalence` (model 3) and `test_oisv_equivalence` (CS), which proves
  that both packages call the same block. Hard-coding .999
  inside a mirrored `sv_params` fails on model 3.
- **Sensitivity floor of the outlier block.** `svo_outlier`'s o_t draw is discrete (a 32-point
  grid), so small perturbations are absorbed: 1e-7, 1e-6 and 1e-4 relative changes to its
  log-likelihood constant are NOT detected, while 2e-2 is (and so is a 2% change to the
  `-n*log(o_grid)` term). This is a property of the block, not a gap in the test - the
  surrounding continuous draws are detected at 1e-7 - but a future refactor of `svo_outlier`
  must not rely on the equivalence test to catch sub-1e-3 arithmetic drift there.
- Path nuance (same shape as steps 5-8): inside `test_mlvarsv_equivalence` the legacy side
  resolves the tempdir copies of prior_Minn/prior_NCP/prior_B0/sample_SV/sample_SVpara/
  sample_CSV/get_C/getARh_approx1N/vec/vech/ldet/mgammaln, and run_all's ONE unqualified name
  (`gigrnd`) resolves to the tempdir legacy copy too. The test now ASSERTS that the legacy
  gigrnd.m and `third_party/gigrnd.m` are code-identical (comment-stripped), converting the
  step-5 silent dependency into a checked one. Four packages define `run_all`; resolution is
  pinned with a `which` assertion, and `preset` by run_all's own cd guard.
- `test_sv_params_mlvarsv` asserts `sample_SVpara` resolves from the ml_varsv legacy copy, not
  the same-name OISV one.
- Data note: the shipped `macrodata_Q_2019Q4.csv` is 242 x 248, so T = 234 - the
  `linspace(1961,2019.75,T)` axis in VAR_CSV.m's figure implies 236, so its dates are off by
  two quarters. Display only; no estimate depends on it.
- There is NO constant named `nuub` (or `nu_ub`/`nub`) anywhere in this legacy package
  (grep-verified). A lead carried into this step that does not correspond to these files.

## Canonicalized in step 10 (ml_varsv family pass, part 2: marginal likelihoods, 2026-09-03)

The marginal-likelihood phase of chan2023_joe_mlvarsv: `utility/ml_var_csv.m`,
`ml_var_arsv_redu.m`, `ml_var_fsv.m`, `ml_var_arsvo_redu.m`, dispatched by each estimation
script's `if cp_ml` tail. **The method is adaptive importance sampling, not the Chib
decomposition of the Kronecker family**: for each model a small set of blocks is integrated
out analytically (always the VAR coefficients; also Sig for VAR-CSV, the latent factors for
VAR-FSV, and the log-volatility variances under `flag_marg = 2`), everything else is drawn
from importance densities fitted to the posterior draws - the log-volatility paths from
`getISden_ARSS` (a Gaussian state space fit, rho by `fminbnd` on the concentrated likelihood),
phi truncated normal, mu normal, the loadings/impact elements multivariate normal, kappa gamma
(`gamfit`), po beta (`betafit`) - and the M log weights are averaged in 50 batches, which is
also where the reported numerical standard error comes from. There is no starred point and no
posterior-ordinate telescoping, so the step-8 audit categories (evaluation point, leftover
workspace) mostly do not apply: these are functions, not workspace scripts, and everything
they read is an argument.

Equivalence test: `tests/unit/test_mlvarsv_ml.m` runs each legacy estimation script with
`cp_ml = 1` from tempdir copies (so the legacy ML routine executes inside it, on the
estimation's own stream) at nsim/burnin = 40/10, M = 100, n = 4, over 11 configurations -
every model at every switch setting its cprior/gIS branch reads - and asserts `isequal` on the
stored draws, on `lml` and `lmlstd`, on `store_w` where the legacy script keeps it (VAR-FSV),
and on the terminal rng state. The four ml routines and every density utility run BYTE-VERBATIM
(asserted seed-line-free), except that since 2026-09-19 ml_var_csv.m and ml_var_fsv.m carry
the one-factor substitution (see Deviations from legacy); the estimation scripts carry the
same patches as step
9. VAR-SVO is compared under `'bugcompat', true`. T = 234 (the full sample) is deliberate: the
`o_hat` linear-index defect only takes its published form when T >= 32.

| Core function | Canonical source (legacy) | Also canonicalizes | Verified |
|---|---|---|---|
| `bvar.ml.lgampdf` | chan2023_joe_mlvarsv `utility/lgampdf.m` (single copy) | the kappa prior/IS ordinates of ml_var_csv (its only caller) | unit (`test_mlvarsv_ml_densities` bitwise + end-to-end) |
| `bvar.ml.ltnormpdf` | `utility/ltnormpdf.m` (single copy) | the phi prior/IS ordinates of ml_var_csv (its only caller) | unit (same) |
| `bvar.ml.lmvnpdf_pcn` | `utility/lmvnpdf_pcn.m` (single copy) | the h IS ordinate of ml_var_csv (its only caller) | unit (same) |
| `bvar.ml.isden_arss` | `utility/getISden_ARSS.m` (renamed; body and its `concen_like_h` subfunction verbatim; the only copy in the repo) | all four ml routines, once per series | unit (all five outputs bitwise) + end-to-end |
| `bvar.ml.mlvarsv_csv` | `utility/ml_var_csv.m` (incl. its `like_VAR_CSV` subfunction) | (model 2) - CLEAN BILL | unit (`test_mlvarsv_ml`, both kappa settings) |
| `bvar.ml.mlvarsv_arsv_redu` | `utility/ml_var_arsv_redu.m` | (model 3) - CLEAN BILL | unit (same, all three switch settings) |
| `bvar.ml.mlvarsv_fsv` | `utility/ml_var_fsv.m` (incl. its `deny_fsv` subfunction) | (model 4) - CLEAN BILL; the only routine implementing `flag_marg = 1` | unit (same, all three settings; `store_w` bitwise) |
| `bvar.ml.mlvarsv_arsvo_redu` | `utility/ml_var_arsvo_redu.m` | (model 5) - AFFECTED three times, all in the outlier block; `'bugcompat',true` reproduces the legacy bitwise, the default corrects | unit (same, all three settings, bugcompat bitwise + corrected-mode assertions) |

Reused from earlier steps: `bvar.priors.niw('mlvarsv_ncp')` (legacy prior_NCP, called per
IS draw to refresh VA from the drawn kappa), `bvar.priors.minn` with n0pre = 4 (prior_Minn),
`bvar.priors.impact_B0` (prior_B0), `bvar.util.tnormrnd`, `bvar.util.vec`, `bvar.util.ldet`,
`bvar.util.mgammaln`, `bvar.util.surform2` (SURform2 - `deny_fsv` is the first CORE function to
call it; the springer/kronecker forecast scripts call the legacy copies). Not extracted:
`utility/ligampdf.m`, which is CODE-IDENTICAL to the step-8
`bvar.ml.linvgammpdf` (asserted in `test_mlvarsv_ml_densities`) and has no caller in this
package, and `utility/lmvnpdf.m`, which has no caller anywhere in the package. Both stay in
legacy/.

New replication driver (not core): `replications/chan2023_joe_mlvarsv/run_ml.m` -
`run_ml(model, is_kappafixed, is_kappasym, nsim, burnin, seed, varid, 'M',.., 'flag_marg',..,
'bugcompat',..)`, the legacy `cp_ml = 1` pipeline: run_all followed by the ML routine on one
continuous rng stream, as the legacy script tails do. `run_all` gained three output fields
(`out.Y`, `out.X`, `out.Y0`) so run_ml need not rebuild the design.

Both drivers take two more options (2026-09-19): `'data'`, a data matrix used in place of the
package's file, and `'r'`, the number of VAR-FSV factors. On the package's own data, with
`'r'` = 2, they reproduce the default calls bitwise for all five models
(`tests/unit/test_mlvarsv_options.m`). On other data, run_ml leaves out its notice that the
corrected VAR-SVO value differs from the published one; the `'bugcompat'` notice prints
either way.

Edits made during extraction, in full: provenance headers; the four routines renamed
`ml_var_*` -> `mlvarsv_*` with the legacy positional outputs `[lml,lmlstd]` kept and the third
output promoted from the bare `store_w` to a detail struct (`out.store_w`, `out.bigml`, the
fitted IS parameters, and for VAR-SVO `out.store_lr_o` / `out.store_lJ_o`); helper calls
redirected to the core names above; an explicit `assert` on `flag_marg` (the legacy switch
leaves `prior`/`gIS` undefined for unimplemented values, so this converts a confusing
undefined-handle error into a clear one and changes no arithmetic); the VAR-SVO corrections
below behind `'bugcompat'`. Everything else byte-verbatim, including the dead `gamfit` block
over `1./sig2` and its commented-out consumers, the commented-out `big_sig2` blocks of the two
Cholesky-SV routines, `M = 50*ceil(M/50)`, the 50-batch reshape, and `kappa3 = 100`
re-hard-coded inside each routine.

### Step-10 bug audit (2026-09-03) - all findings, including clean bills

Verified line-by-line from source. The three defects are confined to VAR-SVO's outlier block
and are exactly the o-specific lines the routine gained when it was copied from
`ml_var_arsv_redu.m` (a comment-stripped diff of the two files returns only the o/po additions; `c1`, which the o
patch should have touched, is not among them).

- **`ml_var_arsvo_redu.m` line 12 with line 180 (defect 1, prior mass):** line 12 sets
  `ngrid = size(o_grid,1)` = **32**, the number of ATOMS in `o_grid = [1;linspace(2,20,31)']`;
  line 180 then builds `o_lpri = log([1-po; repmat(po/ngrid,ngrid,1)])`. The sampler's own
  `ngrid` (VAR_ARSVO_redu.m line 8) is **31**, the number of OUTLIER atoms, and its line 112
  builds the same expression with it. So the ML charges every outlier draw `log(po/32)` where
  the model gives it `log(po/31)` - 0.0317487 too little per outlier period - and produces a
  33-entry vector whose last entry is never indexed (`o_idx <= 32`). The ML's implied prior
  sums to `1 - po/32 = 0.998047` over the atoms the sampler can produce. Correct value: po/31.
- **`ml_var_arsvo_redu.m` line 181 (defect 2, indexing):**
  `lr_o = sum(o_lpri(o_idx) - log(o_hat(o_idx)));`. `o_hat` is T x 32 (line 68) and `o_idx` is
  T x 1 with values in 1..32, so `o_hat(o_idx)` is a LINEAR index into a T-row matrix: for
  T >= 32 (T = 234 published) every index lands in column 1. It reads the smoothed probability
  of the atom o = 1 at PERIOD `o_idx(t)` instead of the probability of the drawn atom at period t, so the importance density's ordinate
is evaluated at the wrong entry. Correct:
  `o_hat(sub2ind(size(o_hat),(1:T)',o_idx))`. (Below T = 32 the linear indices spill into
  column 2 and the behavior changes; the test therefore runs at the full T.)
- **`ml_var_arsvo_redu.m` line 153 (defect 3, missing Jacobian):**
  `c1 = -n*T/2*log(2*pi) -.5*sum(sum(h)) -.5*sum(log(Hyper.Valp));` is byte-identical to
  ml_var_arsv_redu.m line 135, but line 155 scales the residuals by the outlier size -
  `diag_sqrt_D = vec(exp(h/2).*repmat(o,1,n))`. The o scaling enters the quadratic form and
  its log-determinant, `-n*sum(log(o))`, never enters the normalizing constant. The model is
  unambiguous: the sampler's own o step carries the term
  (`lliket = -n*log(o_grid) -.5*U(tt,:)*U(tt,:)'./o_grid.^2;`, VAR_ARSVO_redu.m 115). Since
  `log(o_t) >= 0`, the omission inflates the weight of every draw that contains an outlier
  (and leaves an all-ones draw alone). It is the largest of the three.
- **`ml_var_csv.m` (model 2): CLEAN.** `like_VAR_CSV` is the correct matric-t ordinate
  (`pi^{-nT/2}`, `|Omega|^{-n/2} = -n/2*sum(h)`, both `|V_A|` and `|K_A|` at power -n/2, the
  IW constants via `mgammaln`); the sigh2 integration on lines 50-52 carries its full
  normalizer including `-T/2*log(2*pi)` and `.5*log(1-phi^2)`; `Hyper.VA` is refreshed from
  each kappa draw (line 45) before every read; mu is fixed at 0 throughout, matching
  VAR_CSV.m's `sample_SVpara(h,0,phi,Hyper)`.
- **`ml_var_arsv_redu.m` (model 3): CLEAN.** Every parameter is accounted for exactly once
  (alp and sigh2 analytically, beta/h/mu/phi/kappa by importance sampling); `c1` carries the
  full Jacobian `-.5*sum(sum(h))` (|det B0| = 1); `lh_pri` and `lh_g` both carry their
  `-T*n/2*log(2*pi)`; `lr_beta` is prior-minus-IS with the two `(2*pi)^{-k_beta/2}` constants
  correctly cancelled; Valp/Vbeta are refreshed from the drawn kappas (lines 127-128) before
  every read.
- **`ml_var_fsv.m` (model 4): CLEAN.** `deny_fsv` marginalizes the factors through
  `Sy = (I kron L) Omega (I kron L') + Sig` with row-major stacking consistent with
  `SURform2(X,n)` and `reshape(Y',T*n,1)`; the free-loading index set matches the sampler's.
  **The constant that cancels between `c_hi` and `lh_prior`:** `c_hi = .5*ldet(Kh_hat)` (line 125)
  omits the `-T*(n+r)/2*log(2*pi)` of the h importance density, and `lh_prior` (lines 156-161)
  omits exactly the same constant, once per series, in BOTH `flag_marg` branches - the two
  omissions cancel in `llike + lh_prior - lh_g`, so the level is right. (The VAR-SV routine
  carries the constant on both sides instead; the two routines agree.)
- **Family-wide quirk, phi truncation:** the samplers accept a phi candidate only when
  `abs(phic) < .998` (sample_SVpara.m line 22), so the posterior they target is truncated at
  .998, while every ML routine scores the phi prior AND draws its importance density on
  (-1,1). The IS estimator remains a valid estimate of the marginal likelihood under the
  (-1,1)-truncated prior (the IS support contains the integrand's), but that prior is not
  quite the one the MCMC targets. At the published hyperparameters the two prior normalizers
  differ by log(0.6554/0.6406) = 0.0229 per log-volatility series - about 0.02 for VAR-CSV,
  0.34 for VAR-SV/VAR-SVO, 0.39 for VAR-FSV. Shared by all five models and left unchanged: it
  is a prior-definition choice, not an implementation slip.
- **Quirk, `flag_marg`:** only `ml_var_fsv` implements `flag_marg = 1`. In the other three the
  `switch flag_marg case 2` block is the only place `prior`/`gIS` are defined, so any other
  value fails later with an undefined-function error. The extractions assert on it instead.
- **Quirk, dead work:** `ml_var_arsv_redu`/`ml_var_arsvo_redu` fit a gamma to `1./sig2` for
  every series (lines 47-50) whose only consumers are commented out (line 51); `ml_var_fsv`
  draws `big_sig2` (M x (n+r) `gamrnd`) even under `flag_marg = 2`, where nothing reads it -
  rng-consuming but numerically inert. Both kept verbatim.
- **Quirk, is_kappasym prior rows:** ml_var_arsv_redu/arsvo_redu score the symmetric-kappa
  prior with `Hyper.c0(2:3,:)` while the estimation draws kappa1 from row 1. Rows 1 and 2 of
  `c0` are both `[1, 1/.2^2]`, so this is numerically a no-op - but it would stop being one if
  the two rows were ever given different hyperparameters.
- **Quirk, gamma scale round trip:** `ml_var_csv` draws `gamrnd(ckappa_hat(1),1./ckappa_hat(2),...)`
  where `ckappa_hat(2) = 1/tmp_hat(2)`, while the other three pass `tmp_hat(2)` straight
  through. Mathematically the same scale, up to one ulp different in floating point. A future
  consolidation of the four kappa blocks must not silently pick one form.

### Step-10 verification notes (2026-09-03)

- Perturbation checks, all seven FAILED as required (scratch mirror of `core/` appended AFTER the real
  core so the mirror wins - `addpath` prepends, so the order matters; the real tree was never
  perturbed and the suite is green): a 1e-7 relative perturbation of the `-T/2*log(2*pi)` in
  `mlvarsv_csv` fails on model 2's lml, of `c1` in `mlvarsv_arsv_redu` on model 3, of `c_hi` in
  `mlvarsv_fsv` on model 4, of the `isden_arss` rho bound (.99 -> .98) on model 2. Applying any
  ONE of the three corrections inside the bugcompat path fails on model 5, which is what proves
  the three are materially separate: at the test scale (n = 4, T = 234, nsim = 40, M = 100) the
  legacy lml is -2044.06 and becomes -2040.88 with defect 1 alone corrected (+3.2), -1671.77
  with defect 2 alone (+372.3) and -2926.41 with defect 3 alone (-882.3).
- Corrected-mode assertions INSIDE the test: the corrected VAR-SVO run is asserted to leave the
  terminal rng state bitwise unchanged (none of the three corrections touches the stream), to
  use 31 prior atoms where bugcompat uses 32, to apply a strictly negative o Jacobian on at
  least one draw, and to move each weight by exactly `store_lJ_o + (lr_o_corrected -
  lr_o_legacy)` to 1e-6 (the residual is the re-association of `c1`).
- Path nuance (same shape as steps 5-9): inside `test_mlvarsv_ml` the legacy side resolves the
  tempdir copies of the four ml routines and every helper (asserted by `which` for the script
  and its ml routine); the core side resolves only qualified `bvar.*` names plus the package's
  run_all/run_ml/preset, with run_all's one unqualified `gigrnd` again asserted code-identical
  to `third_party/gigrnd.m`.
- Toolbox note: the ML phase needs the Statistics and Machine Learning Toolbox beyond what the
  samplers need - `gamfit` (all four routines), `betafit`/`betarnd`/`betapdf` (VAR-SVO),
  `normcdf`/`norminv` (via tnormrnd and the truncation normalizers). `fminbnd` is base MATLAB.
- Fragility worth knowing: `o_hat` is built with `sum(store_o == o_grid(ii))`, exact
  floating-point equality against the grid. It is safe because the chain assigned those values
  FROM the same array and `run_ml` hands the estimation's own `out.o_grid` back - but a
  recomputed grid with different endpoints would silently make every count zero and leave
  `o_hat` uniform at 1/(nsim+32).
- Do not read the test-scale VAR-SVO numbers as indicative. At nsim = 40 the smoothed `o_hat`
  puts ~1.6% on each outlier atom (50% outlier probability per period), so the importance
  draws are wildly over-dispersed relative to the posterior and the corrected weights - which,
  unlike the legacy ones, actually penalise implausible o - collapse. The published
  configuration (nsim = 10000) is the one that matters; see the adjudication below.

## Canonicalized in step 11 (HYB family pass, 2026-09-05)

`chan2023_jbes_hybtvp` (Chan 2023, JBES 41(3): 890-905) is the hybrid TVP-VAR: each
equation has its own indicators for whether its VAR coefficients and its impact-matrix
elements are time-varying, so the four (gam^beta, gam^alpha) configurations are compared on
marginal likelihoods with the states integrated out. Of its nine utilities, five were
already core before this pass and two more are extracted here; `gigrnd.m` is the third-party
copy, and `initialize.m` is not extracted for the reason given below the table.

| core | legacy source | status | test |
|---|---|---|---|
| `bvar.samplers.eq_hyb_tvp` | `utility/sample_gam_thetai_ver2.m` (only copy) | body verbatim; the four `SURform` calls routed to `bvar.util.surform`, whose body is byte-identical (this package is its canonical source) | unit (whole-chain, draw-for-draw) |
| `bvar.util.gam_mode` | `utility/get_gammode.m` (only copy) | body verbatim; renamed | unit (same) |
| `bvar.util.surform` | `utility/SURform.m` | ALREADY canonical from this package (step 3) | - |
| `bvar.priors.minnesota_C` | `utility/get_C.m` | already core (step 4); comment-stripped diff identical | - |
| `bvar.priors.resid_var_allvars_ridge` | `utility/get_resid_var_v2.m` | already core (step 4); this package is the only copy | - |
| `bvar.priors.vtheta` | `utility/getVtheta.m` | already core (step 4). HYB hard-codes kappa_3 = .2 and kappa_4 = 1 and reads only kappa(1:2); `run_all` supplies them as kappa(3:4) | unit (both settings) |
| `bvar.sv.ksc_rw_h0` | `utility/sample_SVRW.m` | already core (step 4). Same algorithm spelled differently - legacy `chol(Kh,'lower')'\randn`, core `chol(Ph)\randn` until 2026-09-18 and `chol(Ph,'lower')'\randn` since, bitwise identical either way, and `sparse(...)` vs `spdiags(...)` for the difference matrix. Verified BITWISE over 200 randomized (T, ystar, h, sig2, h0) | unit (whole-chain) |
| `third_party/gigrnd.m` | `utility/gigrnd.m` | md5-identical to the other copies (step 3) | - |

`initialize.m` is not extracted: it is a script, not a function, and what it does -
equation-wise least squares for beta0/alp0, then one volatility path per equation - is
inlined in `run_all` where it belongs to that driver's setup.

- Functionized: `run_all.m` (the whole of main_HYB_TVPSV.m, estimation and the
  Savage-Dickey post-processing) and `preset.m` (every constant, tagged with its legacy
  line).
- **Seeding order matters here.** main_HYB_TVPSV.m runs `initialize` - which itself draws
  n volatility paths - at line 82, BEFORE the clock seeding at line 85. With the clock line
  removed there is one continuous stream covering initialization and the loop, and
  `run_all` reproduces exactly that: `rng(seed)` once, then initialization, then sweeps.
  Seeding after initialization instead would produce a different chain from the same seed.
- **The data must be read with `xlsread`, not `readmatrix`.** On
  `macrodata_Q_2018Q4.csv` the two disagree in the last bit of some cells (max absolute
  difference 6.9e-18 across the 238 x 248 block - a few decimal strings parse to adjacent
  doubles). The difference is numerically negligible but breaks draw-for-draw equivalence. `run_all`
  keeps the legacy `xlsread` call for that reason, deprecation notwithstanding.
- Equivalence test `test_hybtvp_equivalence` runs the legacy script wholesale from a
  tempdir copy at n = 3, nsim = 25, and asserts isequal on all thirteen store arrays, on
  lBF / gam_hat / gam_mode, and on the terminal rng state. It also asserts that the run
  visits both time-varying and constant configurations, so `eq_hyb_tvp`'s branches are
  actually entered. Four patches to the legacy copy, each asserted to occur exactly once:
  the clock-seed line, `nsim`, `burnin`, and the opening `clear; clc;` (which would wipe
  the harness's own bookkeeping when the script is run from a function). None touches an
  arithmetic line. Since 2026-09-19 the copy and `utility/sample_SVRW.m` also carry the
  one-factor substitution (see Deviations from legacy). Runtime ~10 s.
- Perturbation check: a 1e-9 relative change to the `c1` constant in a scratch mirror of
  `eq_hyb_tvp` makes the test fail on `store_lpostgam`. The real tree was never modified.
- Dead line kept: main 40 computes `[Valp,Vbeta]` before the loop, and line 91 recomputes
  them as the first act of every sweep, so the line-40 values are never read. `run_all`
  omits the dead call (it consumes no randomness); recorded in `preset.notes`.

## Ranking adjudication (step 10, 2026-09-03)

Full-length runs at the published configuration (n = 15) comparing the two modes are
complete on two seeds, with a VAR-SV control; the bugcompat path reproduces the published
values within Monte Carlo error, on an affected and an unaffected model - the full-scale
end-to-end check the small-nsim equivalence test cannot give. The adjudication is complete,
at every model dimension.

- Runtime: test_mlvarsv_ml is ~16 s for its 11 configurations (both sides), and
  test_mlvarsv_ml_densities ~1 s.
- Cost warning for anyone re-running the published configuration: at n = 15, M = 10000 the
  ML phase dominates the estimation - the golden logs record 7 s (VAR-CSV), 563 s (VAR-SV),
  1769 s (VAR-FSV) and 464 s (VAR-SVO) against 11-113 s for the corresponding chains.

## Canonicalized in step 12 (ACP family pass, 2026-09-07)

`chan2022_qe_acp` (Chan 2022, QE 13(3): 1145-1169) is the asymmetric conjugate prior: a
conjugate prior for the STRUCTURAL form that permits different shrinkage on own and other
lags, which the natural conjugate prior rules out, and whose marginal likelihood is
therefore still available in closed form. Three of its utilities were already core; seven
more are extracted here, and this pass adds the toolkit's first identification machinery.

| core | legacy source | status | test |
|---|---|---|---|
| `bvar.samplers.acp_theta_sig` | `utility/sample_ThetaSig.m` | body verbatim; renamed. Draws all nsim posterior draws in one call - the prior is conjugate, so there is no chain | unit (draw-for-draw) |
| `bvar.structural.reduced_form` | `utility/getReducedForm.m` | body verbatim; renamed | unit (same) |
| `bvar.structural.irf_redu` | `utility/IRredu.m` | body verbatim; renamed. **This is the corrected copy** - see the note below | unit (same) |
| `bvar.structural.qr_sign` | `utility/QR.m` | body verbatim; renamed QR -> qr_sign, which also stops the legacy name shadowing MATLAB's built-in `qr` whenever the utility folder is on the path | unit (same) |
| `bvar.structural.sign_restrict` | the inline block, `main_ACP_apps.m` 103-131 | body verbatim; wrapped as a function, with the two counters compared to m and nR inside and returned as one flag | unit (same) |
| `bvar.ml.acp` | `utility/ml_VAR_ACP.m` | body verbatim; renamed, and the file's four-space blanket indentation removed. The SVAR-sign package holds a second copy that adds a ridge - see step 13 | unit (same) |
| `bvar.priors.acp_opt_kappa` | `utility/get_OptKappa.m` and `utility/get_OptSymKappa.m` | both bodies verbatim behind one name, `'symmetric', true` selecting the second. They are NOT the same optimization: the asymmetric branch runs fminsearch over (log kappa1, log kappa2), the symmetric one fminbnd over kappa1 in (0,1) with kappa1 = kappa2 | unit (both branches) |
| `bvar.priors.resid_var_ar4` | `utility/get_resid_var.m` | already core (step 4); differs from this copy only by the optional function-terminating `end`, and reproduces it exactly on this package's data | verified in the pass |
| `bvar.priors.acp_redu` / `acp_stru` | `utility/prior_ACP_redu.m` / `prior_ACP_stru.m` | already core (step 4, R1 canonical); all six fields of each reproduce exactly on this package's settings | verified in the pass |

`plotCI.m` is not extracted: it is four lines of `fill` with no statistical content, and the
drivers here return arrays and draw no figures.

- Functionized: `run_all.m` (main_ACP_apps.m, the sign-restricted impulse responses) and
  `run_jointden.m` (main_ACP_jointden.m, the marginal-likelihood surface over the two
  shrinkage hyperparameters), plus `preset.m`.
- **The impulse-response copy here is the fixed one.** Two other copies of this routine in
  the wider codebase start the response loop at the wrong index and report every horizon
  shifted by one period. The BVAR_ACP_R1 zip of 2026-08-27, which this repository archives,
  carries the correction, which is why it is the canonical copy. Anyone
  comparing figures against an older run should establish which copy produced them.
- **`run_all` must not stop mid-batch.** The legacy rejection loop has no `count_sat < nsim`
  guard inside the batch, so the final batch runs to its end and `store_response` finishes
  with MORE rows than nsim. The median and the 16/84 percentiles are taken over all of them.
  Truncating at nsim would change the reported responses, so the driver reproduces the
  overshoot deliberately.
- **The data must be read with `xlsread` here too.** On
  `database_2019Q4.xlsx`, `readmatrix` returns a 141 x 16 array where `xlsread` returns
  140 x 15: it keeps a header row and an index column that the legacy numeric read drops.
  This is a shape difference, not a last-bit difference as in the hybtvp package.
- Neither legacy driver seeds the generator, so a run of either is irreproducible as
  shipped and the equivalence test has no clock-seed line to remove. `run_all` takes a seed
  argument, which is the only way to get a repeatable answer out of this exercise.
- Equivalence test `test_acp_equivalence` runs main_ACP_apps.m wholesale from a tempdir copy
  at nsim = 30, nbatch = 400, and asserts isequal on store_response, the median and
  percentile summaries, `count_total` (which pins the rejection loop's arithmetic, not just
  its output), the accepted-draw count and the terminal rng state; it then checks
  `acp_opt_kappa` against both legacy optimizers and `bvar.ml.acp` against `ml_VAR_ACP`.
  Four patches, each asserted to occur exactly once: `clear; clc;`, nsim, nbatch, and the
  trailing figure block. None touches an arithmetic line. Runtime ~24 s, including the
  dataset-2 comparison below.
- Perturbation check: a 1e-9 change to the impact response in a scratch mirror of
  `irf_redu` makes the test fail on `store_response`. The real tree was never modified.
- Equivalence test `test_run_jointden` (2026-09-17) runs main_ACP_jointden.m from a tempdir
  copy on a 20 x 12 grid with the paper's endpoints (steps .01 and .001, against .001 and
  .0002; the grid is not square, so a transposed index fails) and asserts isequal on the
  grid, `store_lml`, `store_ml`, `ml_Sym` and `kappa_Sym`. Three patches, each asserted to
  occur exactly once: `clear; clc;`, the grid line, and the trailing figure block. The two
  preset.m settings the run cannot reach are checked against the legacy text: the default
  grid and `pr.jd.subjective`. Runtime ~5 s.
- Perturbation check, in a scratch mirror: kappa4 in `pr.jd.kappa` changed from 100 to 101
  fails on `store_lml`; the default kappa1 grid extended to .21 fails the grid check;
  `pr.jd.subjective` changed to [.04,.0017] fails the marker check; and swapping the
  meshgrid arguments in run_jointden fails on the shape of `store_lml`. The real tree was
  never modified.
- On the paper's full 56 x 191 grid, run_jointden reproduces the numeric golden
  `tests/golden/chan2022_qe_acp/main_ACP_jointden_savegolden_20260917_0835/` exactly: all
  10,696 values of `store_lml`, and `ml_Sym` and `kappa_Sym` (checked 2026-09-17).
- Dataset 2 (n = 15): `test_acp_equivalence` compares the setup on every run (since
  2026-09-17). With nsim = 0, so that no draws are taken, `run_all(2, 0)` and
  main_ACP_apps.m at dataset = 2 give identical data, lag matrix, residual variances,
  reduced-form prior, sign restrictions and row inequalities, and the same optimized kappa,
  [0.05809671686, 0.004269572696, 1, 100], with log marginal likelihood 4341.550489. The
  test also checks the nsim and nbatch defaults in preset.m, which both runs override,
  against the legacy values. No test runs the rejection loop at n = 15.
- Perturbation check, in a scratch mirror: flipping one sign in `pr.d2.S`, dropping 15 from
  `pr.d2.idx_ns`, changing a row of `pr.d2.Rineq`, or moving `pr.d2.kappa_init` to
  [.05,.0016] each fails the test on that field (the last on `kappa`, since fminsearch then
  stops at a different point), and changing the `pr.nbatch` or `pr.d2.nsim` default fails
  the defaults check. The real tree was never modified.
- The as-shipped run at dataset 2 (`tests/golden/chan2022_qe_acp/main_ACP_apps_15var_20260908/`)
  took 147.3 hours: 1000 accepted draws out of about 3,783.5 million examined, 1 in 3.78
  million, at about 7,100 draws per second. If the rate is constant, its 95% interval is 1 in
  3.56 to 1 in 4.03 million. The log records no impulse responses and no kappa, and the
  script sets no seed, so the run cannot be reproduced draw for draw. It anchors run_all at
  dataset 2 through the acceptance rate alone, and only statistically: 100 accepted draws
  from run_all, about 15 hours, would give a 95% interval of roughly 0.81 to 1.23 for the
  ratio of the two rates.
- The rate rose over the run. By quarter of the draws examined it was 1 in 4.36, 3.83, 3.70
  and 3.39 million, and a test for a linear trend in the per-million counts gives p = 0.004.
  The draws are independent by construction; the trend test was chosen after the quarterly
  rates were seen.
- **None of the four sources above is the only copy in the repository**, which is why the
  "(only copy)" tags they used to carry have been dropped. `chan_matthes_yu2026_qe_svarsign`
  holds `sample_ThetaSig.m`, `getReducedForm.m`, `IRredu.m` and `QR.m`, every one identical to
  the ACP copy after comment stripping, so these same core functions stand in for them (step
  13). `chan2019wp_acp` holds a third `sample_ThetaSig.m` and `getReducedForm.m`, but those are
  the working-paper versions and are NOT canonicalized: they carry different signatures, and
  `getReducedForm.m` writes `store_Btilde(isim,:) = Btilde(:)` where the R1 copy writes
  `reshape(Btilde,n^2*p+n,1)`.

## Canonicalized in step 13 (SVAR sign restrictions, 2026-09-08)

`chan_matthes_yu2026_qe_svarsign` (Chan, Matthes and Yu 2026, QE 17(3): 709-740) shares its
`utility/` folder with the ACP package almost exactly: ten of its eleven common files are
byte-identical after comment stripping, `IRredu.m` included, so step 12 already covers them.
Only the paper's own contribution is extracted here.

| core | legacy source | status | test |
|---|---|---|---|
| `bvar.structural.sign_assign` | the inline block at `proposed_15var.m` 72-113 | body verbatim; wrapped as a function, with m and n taken from the arguments and the acceptance test returned as a flag | unit (draw-for-draw, 400 draws) |

- Example `examples/ex11_sign_restrictions.m` runs both acceptance rules over one batch of
  posterior draws, so the comparison isolates the rules: the sampling is common to both. At n = 6
  with five sign-restricted shocks and three row inequalities, 50000 rotations yield 7
  acceptances under the strict rule and 2544 under `sign_assign`. The batch is that large
  because the strict rule needs it: its rate is 0.01%, so 10000 draws would expect a single
  acceptance and can easily return none, leaving nothing to form a ratio from.
- **`ml_VAR_ACP.m` differs from the ACP copy**: this package adds `1e-6*speye(ki)` to the
  posterior precision. On this package's 35-variable data the factorization also succeeds
  without it, and the log marginal likelihood at the optimum moves by 0.036. `bvar.ml.acp` now
  takes an optional `ridge` argument covering both copies. The default of zero reproduces
  the ACP copy and is asserted in `test_acp_equivalence`; `'ridge', 1e-6` reproduces this
  one and is asserted in `test_sign_assign`, which also asserts that the default does NOT
  reproduce it, so the option cannot quietly become a no-op. On the ACP package's 15-variable data at its own kappa = (.04, .0016, 1, 100) the two
  differ by 1.99 in the log marginal likelihood, so a model comparison must hold it fixed
  across the models compared.
- `auxFunctions/` is third-party (Read 2022, copied from that paper's code) and is not a
  consolidation candidate. `provenance.md` and `NOTICE.md` record it.
- Not functionized: the five main programs, `RWZ_15var.m`, `proposed_15var.m` and
  `Application_Uhlig2005.m`. They depend on `auxFunctions`, so a driver could not be a
  core-only entry point, and their output is figures, with no reusable computation.
- Five `utility/` files have no ACP counterpart and are not extracted: `FEVD`,
  `get_OptKappa_ver2`, `sample_BSig_NCP`, `sample_ThetaSig_NCP`, `plotCI_othercolor`. Note
  that `sample_ThetaSig_NCP.m` and `sample_BSig_NCP.m` are the same 26 lines and both declare
  `function sample_BSig_NCP`, so the first file's name disagrees with the function inside it.
- `prior_NCP.m` is a sixth file with no ACP counterpart, but it needs no extraction: it is identical after comment stripping to the chan2023_joe_mlvarsv copy, so
  `bvar.priors.niw('mlvarsv_ncp')` already covers it. Recording which family it belongs to
  matters here, because the never-merge list keeps two incompatible `prior_NCP` signatures
  apart: this one is the ml_varsv signature, not the cjz2019 one.

## NEVER MERGE - same name, numerically different

A future deduplication must not unify any of these; doing so silently changes published results.

- **`sign_restrict` / `sign_assign`**: two correct algorithms for the same job, with very
  different acceptance rates. `sign_restrict` (chan2022_qe_acp) requires column i to satisfy
  shock i and rejects at the first failure; `sign_assign` (chan_matthes_yu2026_qe_svarsign)
  accepts whenever every shock has an admissible column and then draws an assignment.
  Proposition 1 of the 2026 paper shows the second still targets a uniform rotation, so
  neither is wrong, but they consume the rng differently and reproduce different published
  code. `sign_assign` also requires the paper's separability condition on the restrictions,
  which `sign_restrict` does not. Keep both.
  **They also differ on an empty ranking set**, and this difference is unintended:
  `sign_restrict` tests `Rineq*L < 0` strictly, so a row of zeros rejects every candidate and
  returns an empty identified set with no error; `sign_assign` tests `<= 0`, where a zero row
  imposes nothing. To use `sign_restrict` with sign restrictions only, pass an EMPTY `Ridx`
  and a `0 x n` `Rineq`. Both headers now say so. `examples/ex12_dynamic_sign_restrictions.m`
  calls both functions side by side and shows the two spellings.

- **`SVRW.m`**: sp_code's variant uses a DIFFUSE initial condition h_1 ~ N(0,Vh), lower-Cholesky,
  returns `[h S]`; the large_BVAR/BVAR_code/MAHP variant takes a KNOWN h0, upper-Cholesky.
  The two implement different models under the same file name.
- **`sample_SV` / `sample_SVRW`**: OISV/ml_varsv stationary AR(1)-with-mean vs HYB random-walk -
  different state equations.
- **`llike_CSV_MA.m`**: the BVAR_code ROOT copy includes the `-n/2*sum(h)` term; the large_BVAR
  and realtime_forecasts copies omit it. Interchangeable inside the psi-MH at fixed h, WRONG to
  swap for marginal-likelihood ordinates (ml_BVAR_CSV_MA depends on the root version). Step 8
  canonicalized the ROOT copy as `bvar.ml.llike_csv_ma` (test_kron_ml_densities asserts the
  n/2*sum(h) gap against the realtime copy); the legacy resolution is cwd/path-order-dependent
  after main_forecasting.m's addpath('./realtime_forecasts') - recorded in the kronecker
  preset.m (`pr.llike_csv_ma_root_has_sumh`). The realtime/springer reduced copies stay
  un-canonicalized for the part-2/springer forecast passes.
- **`prior_NCP.m`**: two incompatible signatures - AD_OptHyper's 5-kappa version with lag-decay
  exponent `l^kappa2` vs ml_varsv's `(p,c1,c2,Y0,Y)` with fixed `l^2` decay.
- **`prior_Minn.m`**: large_BVAR uses `Y0(end-p+1:end,:)`, ml_varsv uses `Y0(end-4+1:end,:)` -
  different data enter the AR(4) fits when p differs from 4; ml_varsv adds a U_hat output.
- **`get_resid_var.m` vs `get_resid_var_v2.m`**: the `_v2` (HYB) regresses on 4 lags of ALL
  variables plus a 1e-4 ridge - numerically different sig2, hence different Minnesota scalings.
- **`getVtheta.m`**: HYB copy hard-codes kappa3=.2, kappa4=1 inside the body; MAHP copy takes
  them from the kappa vector.
- **`sample_SVpara.m`** (DELISTED 2026-09-03, step 9 - kept here only so the earlier verdict is
  not re-derived): the ml_varsv and OISV copies differ in (i) phi truncation bound .998
  (ml_varsv) vs .999 (OISV); (ii) OISV takes h with n+r columns and demeans only the first n,
  ml_varsv demeans all columns; (iii) OISV's mu block indexes phi(1:n)/sig2(1:n), ml_varsv uses
  full vectors. BOTH copies carry the `if mu ~= 0` vectorized gate (2026-09-01 correction). Differences (ii) and (iii) are no-ops at r = 0, which is what
  every ml_varsv call site passes, so `bvar.sv.sv_params(h,mu,phi,Hyper,.998)` reproduces the
  ml_varsv copy draw-for-draw (`test_sv_params_mlvarsv`, plus end-to-end in
  `test_mlvarsv_equivalence`). Only difference (i) is real in practice, and the shared function takes the bound as an
  argument. OISV additionally splits the zero-mean case into `sample_SV0para.m` with bound .99
  (`bvar.sv.sv0_params`) - that one is a separate function. Do NOT merge the .998 and
  .999 DEFAULTS: the bound changes draws (confirmed by perturbation).
- **`macrodata_Q_2018Q4.csv`**: byte-identical between MAHP and HYB but a DIFFERENT file in
  BVAR_ACP (md5-verified). Never key a shared data folder by this filename.
- **MAHP `forecast_BVAR_NG.m` kappa/psi block**: NOT reproduced by
  `bvar.samplers.gig_shrinkage('ng',...)` at any psi_floor - its conditionals carry an extra
  factor 2 (`tmpc_j = sum(beta_j.^2./(2*psi_j))`, `tmpv_j = beta_j.^2/(2*kappa)`, lines
  72-78) pairing with its doubled Valp/Vbeta (line 43), which estimation `BVAR_NG.m` does
  NOT double. A different parameterization of the NG prior - functionize separately if the
  MAHP forecast pipeline is ever consolidated. Further estimation-vs-forecast divergences
  (psi floors 1e-10 vs 1e-16, halved psi_kappa1 init scale, Minn kappa init [.04,.04,1,100]
  vs [.4,.001,1,100]) are recorded field-by-field in
  `replications/chan2021_ijf_mahp/preset.m` under `pr.forecast`.
- **`Min_Prior.m`** (AD packages): dual-number `{.v,.d}` builders; AD_VAR fits AR via the System
  Identification Toolbox `ar()` (different residual variances than OLS AR(4) in AD_ML). Not
  interchangeable with each other or with the plain Minnesota builders.
- **OISV OI alpha step, estimation vs forecast**: `bvar.samplers.eq_svar_oi` reproduces ONLY
  SVARSV_MH.m lines 76-87 (yi = vec((Y-X*A)*B0')./Lambda, Wi = kron(B0(:,ii),X)./Lambda -
  equation-stacked, row-scaled). forecast_SVARSV_MH.m lines 69-81 REWRITE the same
  conditional: zi = reshape(B0*(Yt-[XA cols, zeroed ii])',Tt*n,1), Wi = kron(Xt,B0(:,ii))
  (time-interleaved stacking) with an explicit exp(-reshape(h',Tt*n,1)) weighting matrix.
  Same posterior, different floating-point path and stacking order - functionize separately
  if the OISV forecast fragments are ever consolidated (see
  replications/chan_koop_yu2024_jbes_oisv/preset.m `pr.forecast.oi_alpha_rewritten`).
- **OISV CS h step, estimation vs forecast**: CS_MH.m line 94 passes `mu(ii)` to sample_SV;
  forecast_CS_MH.m line 85 passes `0` - the forecast h path is drawn zero-mean while
  sample_SVpara keeps updating mu and the predictive recursion uses muh (preset
  `pr.forecast.cs_h_mu_zero`). A forecast functionization must NOT reuse the estimation
  call as-is.
- **`eq_var_redu_tri` vs `eq_svar_oi`**: not interchangeable. `eq_svar_oi` (OISV
  SVARSV_MH.m 76-87) stacks ALL n rows of the rotated system - `yi = vec((Y-X*A)*B0')`,
  `Wi = kron(B0(:,ii),X)` - and has no prior-mean term. `eq_var_redu_tri` (ml_varsv
  VAR_ARSV_redu.m 44-57) stacks only rows `ii:n` (valid because B0 is unit lower triangular,
  so rows 1..ii-1 carry B0(j,ii) = 0 and contribute nothing) and adds `iValpi*alpi0`. Same
  conditional posterior in the triangular case, different dimensions and floating-point path;
  and the OISV B0 is NOT triangular, so its truncation would be wrong there. Keep separate.
- **`eq_var_oi` vs `eq_svar_oi`**: the SAME conditional, deliberately kept as two functions.
  `eq_svar_oi` is the verbatim CKY24 block and the bitwise anchor of the OISV replication -
  it must never be edited for speed. `eq_var_oi` (new 2026-09-06) computes the same draw
  with the same rng consumption in `O(T k^2 + k^3)` per equation instead of
  `O(T n k^2 + k^3)`, by summing the per-equation precision weights, where the published
  block stacks `kron(B0(:,ii),X)`; the `k^3` Cholesky is common to both. Use
  `eq_var_oi` in new code, `eq_svar_oi` when reproducing CKY24 draw-for-draw. Equivalence
  and the speed ratio: `tests/unit/test_eq_var_oi.m`.
- **`anormrnd.m` vs `tnormrnd.m`**: anormrnd is the OISV bimodal two-component draw for the
  first B0 rotation coordinate (one rand + one randn); tnormrnd is an inverse-cdf truncated
  normal. Same "restricted normal draw" vibe, entirely different densities and rng
  sequences - never unify.
- **`horseshoe_kappa_psi` vs `gig_shrinkage`**: the OISV horseshoe block (inverse-gamma /
  auxiliary z draws, kappa(1:2) global scales) and the MAHP normal-gamma (GIG) block are
  different prior families with different draw sequences - never unify.
- **`bvar.ml.kron_*` vs `bvar.ml.mlvarsv_*`**: two different ESTIMATORS sharing one package
  folder. `kron_*` is Chib's method (a starred point, prior and posterior ordinates, an
  integrated likelihood by importance sampling, no standard error); `mlvarsv_*` is adaptive
  importance sampling over the whole parameter vector with densities fitted to the posterior
  draws, reporting a 50-batch standard error. They share only scalar densities. Do not unify
  them behind one interface or one options struct - `'bugcompat'` denotes different defects in
  each (kron: leftover-workspace evaluation points; mlvarsv: the VAR-SVO outlier block).
- **`lmvnpdf_pcn` vs `lmvnpdf`**: precision vs covariance parameterization of the same
  Gaussian. Only the precision form is extracted (`bvar.ml.lmvnpdf_pcn`, which is what
  `getISden_ARSS` hands it); the legacy `utility/lmvnpdf.m` has no caller anywhere. If it is
  ever extracted, keep both names - handing a covariance to the precision form silently
  returns a different number.

## Verification notes (step 8 self-check, 2026-09-02)

- Perturbation check passed: a +1e-7 perturbation of the flat-nu lpri constant in a scratch-mirror
  copy of `bvar.ml.kron_bvar_t` makes `test_kron_equivalence` FAIL with "model 2: ml lpri
  differs"; the real tree was never perturbed and its suite is green.
- All EIGHT models are covered end-to-end bitwise (estimation + ML on one stream, terminal
  rng state included) - the fallback subset (affected paths + models 1/3/8) was not needed:
  measured runtimes m8 ~34 s/side and m7 ~26 s/side put the whole test at ~137 s, inside the
  ~4-minute budget (test_kron_intlike + test_kron_ml_densities add ~5 s).
- Corrected-mode assertions INSIDE the test: model 4 corrected moves ONLY llike (lpri/lpost/
  den_psi bitwise unchanged; llike and ML move); model 8 corrected leaves llike (the
  intlike, drawn first at the same stream position) and lpost(2:3) bitwise unchanged while
  lpost(1) and ML move. At the test size the model-8 ML moves -8492.1 -> -8495.8; the
  golden-manifest published-run reference -8468.4 is the bugcompat path (manifest row:
  "Do NOT fix in the golden run").
- rng-decision nuance carried from step 4: the root sample_nu uses the normpdf-form MH
  ratio while `bvar.sv.nu_studentt` uses the log-form - mathematically identical, bitwise
  different in the acceptance scalar; decisions (and hence all draws) verified identical at
  the test seed here and over test_nu_studentt's 500 sweeps, but a knife-edge flip at some
  other seed is not provably impossible. Any future failure of test_kron_equivalence on
  nu-bearing stores (models 2/5/6/8) should suspect this first.
- Path nuance (same shape as steps 5-7): inside test_kron_equivalence the legacy side
  resolves tempdir copies (construct_prior_A, sample_h, sample_nu, llike_MA, the ROOT
  llike_CSV_MA - asserted - lniwpdf, linvgammpdf, intlike_*); the functionized side
  resolves only qualified bvar.* names plus the package's run_all/run_ml/preset (resolution
  pinned by a `which` assertion against the two other packages that define run_all).

## Verification notes (step 5 adversarial review, 2026-09-01)

- Perturbation check passed: altering a single preset constant (sv_offset) in a
  scratch mirror makes test_mahp_equivalence FAIL on the stored draws - the equivalence test
  detects one-constant deviations.
- Path nuance in test_mahp_equivalence: inside the test, the unqualified gigrnd call in
  bvar.samplers.gig_shrinkage resolves to the tempdir copy of the LEGACY gigrnd.m, not
  third_party/gigrnd.m. The two differ only by the provenance header (test_gigrnd covers the
  third_party copy separately), but the guarantee silently depends on those files staying
  code-identical - never edit one without the other.
- The step-2 golden .mat for MAHP stores alp_hat/beta_hat/h_hat/kappa_hat only; the golden
  nu_psi mean (0.214989) lives in the golden run log, not the .mat.

## Verification notes (step 6 adversarial review, 2026-09-01)

- Verdict EQUIVALENT. Perturbation checks: a horizon-index perturbation and a 1e-7 constant
  perturbation in scratch mirrors both fail the forecast tests; suite green on revert.
- Of the 11 canonicalized blocks, 6 rest on independent byte-diffs, without end-to-end
  tests: the MAHP NG/Minn forecast tails (byte-identical to the tested MNG canonical, so
  effectively covered) and the springer small/NCP/IP/SSVS bodies (verbatim modulo the
  declared caller-supplied pieces). The CALLER contract for those four springer models
  (A reshape, CSig storage class - sparse diag for Minn/small vs dense chol for NCP/IP/SSVS -
  dSig expression, model-1 var_small subsetting) is untested until the springer family pass.
- Byte-level audit expectation: forecast_BVAR_IP.m lines 56/61 and forecast_BVAR_SSVS.m
  lines 63/68 write "-.5*(...)" where the canonical Minn body has "- .5*(...)" - same
  parse, numerically identical.
- The springer guard-off vintage path (t = T-1/T skipping the h=1 evaluation) is not
  exercised end-to-end; the guard expression is byte-verbatim, the analogous MAHP
  guard-off path IS tested end-to-end (t = T-2), and the accumulation-side guard is
  covered on synthetic arrays including t = T.
- Complex-typing nuance (headers corrected): on R2025b diag() demotes the zero-imag
  complex diagonal to real, so real-data rows stay real on both sides; older MATLABs may
  retain the complex attribute - equivalence holds either way (byte-identical expression).

## Verification notes (step 7 adversarial review, 2026-09-02)

- Perturbation check passed: a 1e-7 relative perturbation of one hierarchical-shrinkage constant in
  `bvar.samplers.horseshoe_kappa_psi` makes `test_oisv_equivalence` FAIL on store_kappa;
  suite green on revert.
- The six "textually identical modulo renaming" claims of the step-7 table (B0 block,
  CS B block, CS alp block, and the hierarchical shrinkage block across all four scripts) were verified
  mechanically: comment-stripped, whitespace-normalized diffs with Yt/Xt/Tt -> Y/X/T and
  alpha/beta -> theta come back empty; the OI alpha estimation-vs-forecast diff is
  NON-empty, confirming the never-merge entry's direction.
- Record corrected in `bvar.sv.sv_params`'s header: the step-4 note "in the OISV CS_MH run
  mu is initialized at zero, so mu is never updated there" was WRONG - CS_MH.m lines 34-37
  initialize mu(ii) = mean(log(s2i)) from the data (almost surely all-nonzero), so the
  `if mu~=0` gate passes and mu IS updated every sweep. The equivalence test's store_hpara
  comparison (columns 1:n are the mu draws) covers it draw-for-draw.
- Path nuance in test_oisv_equivalence (same shape as steps 5-6): the legacy side resolves
  the tempdir copies of anormrnd/vec/sample_SV*/get_*/getVbeta/construct_Sigt, the core
  side resolves only qualified bvar.* names - no unqualified name in any step-7 core
  function can be shadowed by the tempdir. Both packages define a `run_all`; the test
  pins resolution to the OISV package with a `which` assertion.
- CS shape quirks reproduced by construction: legacy `alp` is a 1 x k_alp ROW (dynamic
  growth) and `alp_tri_cs` returns the same row shape; `z_kappa` enters sweep 1 as a 2x1
  column and leaves every call to the hierarchical shrinkage block as a 1x2 row - kept verbatim. The equivalence
  test's isequal locks the STORES and terminal rng state (values); these internal
  orientations are draw-irrelevant (orientation-agnostic indexing) and are not
  independently asserted. Also: the test pairs OI-with-default and CS-with-flipped
  ordering; the cross pairings are unexercised end-to-end (flip only reverses var_id
  upstream of the model switch - negligible risk, swap the pairings once if paranoid).

## Verification notes (step 8 adversarial review, 2026-09-02)

- Verdict EQUIVALENT. The verifier independently re-derived the bug audit from the legacy
  sources (all 7 ml_* scripts, 7 estimation scripts, 4 intlike evaluators, both
  llike_CSV_MA copies): all three defects confirmed at the cited lines, all six clean
  bills confirmed, no additional defects found. Its perturbation check perturbed a DIFFERENT
  constant than the builder's (the bugcompat leftover-Sig consumption) and the equivalence
  test failed on exactly `model 8: ml lpost differs` - proving defect 3 is materially
  separate from defect 1.
- **What "corrected" does and does not mean.** The legacy ordinate decomposition mixes
  full-run marginal ordinates (e.g. p(sigh2*|Y), p(nu*|Y)) with reduced-run conditional
  ordinates, and models 7/8 take den_rho and den_psi from ONE joint reduced run rather
  than a conditional telescoping - so it is not an exact Chib decomposition. That
  structural approximation is shared bitwise by legacy, bugcompat AND corrected modes in
  all six multi-block models; correcting it was out of scope. "Corrected" here means the
  three evaluation-point/leftover-workspace defects are fixed, not that the estimator is
  the exact Chib construction.
- The four intlike evaluators are executably verbatim, not byte-verbatim: differences are
  trailing whitespace, one stray semicolon after `while errh> 10^(-3);`, and `[T n]` ->
  `[T, n]`. Bitwise outputs and terminal rng state are asserted by `test_kron_intlike`.
  Since 2026-09-19 `intlike_csv` and `intlike_csv_ma` also differ in the Newton step, by
  the one-factor substitution (see Deviations from legacy).
- Toolbox note: models 4/6/7/8 need the Optimization Toolbox for `fminunc` (on every
  optimizer path); `fminbnd` is base MATLAB.
- Grid sizes (preset `pr.ml.ngrid`): 700-point psi grids for models 2/3/4/5, 300 for
  models 6/7, 299 for model 8.

## Ranking adjudication (step 8, 2026-09-02)

Full-length runs (nsims = 30000, burnin = 5000, full sample), both marginal likelihoods
computed from the SAME chain (rng state saved after estimation and restored before each ML
call), two seeds per affected model; log
`tests/golden/chan2020_jbes_kronecker/ml_bugcompat_comparison_20260902/`.

| Model | seed | bugcompat | corrected | delta |
|---|---|---|---|---|
| BVAR-MA (4) | 20260902 | -8703.3074 | -8703.4840 | -0.1766 |
| BVAR-MA (4) | 8177 | -8703.5934 | -8703.4922 | +0.1013 |
| BVAR-CSV-t-MA (8) | 20260902 | -8469.1532 | -8471.6073 | -2.4542 |
| BVAR-CSV-t-MA (8) | 8177 | -8473.3639 | -8473.2296 | +0.1344 |
| BVAR-CSV-MA (7), control | 20260902 | -8484.8318 | -8484.8318 | 0.0000 (bitwise) |

**The published ranking is unaffected.** The corrections are at most 2.45 log points and
straddle zero across seeds, while BVAR-CSV-t-MA leads the second-best model (BVAR-CSV-MA)
by ~17.5 points and BVAR-MA sits ~24 points above BVAR and ~161 below BVAR-t. Both
corrections are also smaller than the estimator's own seed-to-seed Monte Carlo spread
(model 8's bugcompat ML varies by 4.2 points across the two seeds). The
model-7 control confirms the flag is a bitwise no-op where no defect exists.

## New core function (2026-09-06): `bvar.samplers.eq_var_oi`

Canonicalizes no legacy file; it is new code, and `eq_svar_oi` is untouched.

**What it is.** The equation-by-equation draw of the reduced-form VAR coefficients `A` in
the order-invariant VAR-SV model - the same conditional as `bvar.samplers.eq_svar_oi`, the
same rng consumption (`randn(k,1)` per equation, equations in order), hence the same draw
under a common seed.

**Why it exists.** Column `ii` of `A` enters structural equation `j` with the coefficient
`B0(j,ii)`, so its conditional precision collapses to a single weighted cross-product,
`X' diag(w) X` with `w_t = sum_j B0(j,ii)^2 exp(-h_jt)` - `O(T k^2)`. The legacy block
`eq_svar_oi` reproduces instead writes the system as a generic stacked SUR,
`Wi = kron(B0(:,ii),X)./Lambda`, a dense `(T n) x k` matrix, and forms `Wi'*Wi` - `O(T n k^2)`,
the factor `n` being the redundancy of stacking the same `X` once per structural equation.
Both then factor the same `k x k` precision, so the per-equation cost is `O(T k^2 + k^3)`
against `O(T n k^2 + k^3)`.

**Measured** on R2025b (Windows 11), median of repeated warm sweeps over the `n` equations,
on an otherwise loaded machine:

| n | T | p | k | `eq_svar_oi` | `eq_var_oi` | ratio |
|---|---|---|---|---|---|---|
| 6 | 500 | 1 | 7 | 0.0007 s | 0.0002 s | 2.8x |
| 20 | 300 | 4 | 81 | 0.0522 s | 0.0045 s | 11.5x |
| 24 | 241 | 4 | 97 | 0.0737 s | 0.0057 s | 12.9x |
| 30 | 241 | 12 | 361 | 0.8157 s | 0.0681 s | 12.0x |

Treat these as an order of magnitude, not as constants: repeated runs of the unit test on
the same machine give ratios between 9x and 20x at the `n = 24` row, depending on load, and
absolute times vary with it. The ratio does not approach the nominal `n`, and is not
monotone in `n`, because both functions pay the same `O(k^3)` Cholesky per equation, which
the change does not touch and which grows relative to the rest as `k` rises against `T` -
at the last row `k^3` already exceeds `T k^2`. The unit test asserts only that the ratio
stays above 3x, which is a floor the stacked form cannot reach.

**Naming.** "svar" in `eq_svar_oi` is inherited from the legacy file `SVARSV_MH.m` and
refers to the structural parameterization of the error covariance, not to what is drawn:
both functions draw the reduced-form coefficients `A`. The new name follows
`eq_var_redu_tri`.

**Verified.** `tests/unit/test_eq_var_oi.m`: seeded agreement with `eq_svar_oi` to
`< 1e-12` relative across four shapes (`n` = 3, 6, 10, 24) with non-diagonal `B0`,
heterogeneous log-variances and heterogeneous prior variances (measured 4e-16 to 2e-15),
plus identical terminal rng state, a guard that every column is redrawn, an exactness check
on the prior-mean reparameterization the header documents, the three input guards, and the
3x speed floor. Mutation-checked: `B0(ii,:)` for `B0(:,ii)`, a dropped prior term, a
missing `A(:,ii) = 0`, a reversed equation order, a transposed `B0`, a wrong `tmpdV` block,
a wrong Cholesky solve, and an extra `randn` are each killed at the first shape.
First consumer: an out-of-tree clustered stochastic volatility VAR sampler.

## Deviations from legacy (2026-09-10 onwards)

`core/` began as extraction and is now allowed to improve on the published code. The archive
under `replications/*/legacy/` is untouched either way, and the replication drivers still
reproduce the published numbers, because every deviation keeps a default that reproduces the
legacy behavior bit for bit. The exceptions are three of the rows below: the lower
Cholesky factor in two log densities and one Cholesky factor per matrix, which change the last
bits, and the default phi candidate of `bvar.models.var_sv`, which changes its draws but not
the distribution they target. What changes is the
standard of proof: legacy equivalence pins the default path, and the new behavior needs a
test of the property that makes it correct, argued directly, since no legacy file has
it to compare against.

For a sampler that property is usually an INVARIANCE. A new option may change how long a step
takes or how often it accepts, and must leave the distribution the step targets alone; the
test has to demonstrate that at settings away from the default, since the default is already
covered by the equivalence test.

| core function | deviation | default reproducing legacy | correctness test |
|---|---|---|---|
| `bvar.sv.csv_armh` | the accept-reject envelope constant, hard-coded `log(3)`, is the option `c_reject`; both unbounded `while` loops are capped by `MaxIterMode` (500) and `MaxIterAR` (1000) and raise a named error when reached, so every draw returned is from the target; every exposed option is validated. The mode-search tolerance stays hard-coded and is deliberately NOT an option: convergence to the mode is what makes the proposal state-independent, hence the MH ratio correct, so exposing it would trade correctness for speed silently | `c_reject = 3`, caps never reached | `c_reject` is efficiency-only by an exact argument, not just empirically: the AR loop draws from `min(pi, c*q)`, the MH ratio for that proposal is `exp(max(b,0) - max(a,0))` which is what the three-way branch computes, and `logc` cancels on both sides of detailed balance. Checked numerically at machine precision (residual 1.4e-14) and by a mixing-free one-step invariance test on 300,000 draws from the exact target. Both extremes are live - at `c_reject` = 1e-4 the envelope is violated essentially always, and at 300 on a heavy-tailed target it still fails - so the MH repair is never idle. In the suite: `tests/unit/test_csv_armh.m`, a Geweke joint-distribution test, since `s2_t \| h_t = exp(h_t)*chi2(n)` makes both conditionals exact. The invariant distribution is unchanged for `c_reject` in 0.2 to 20 (max\|z\| 2.2) while a kernel given the wrong `n` scores 115; forced accept is exact at a valid envelope and fails below it, which is what the MH step is for; both caps fire; the values that used to fail silently (`c_reject` 0 or negative) are rejected |
| `bvar.ml.kron_bvar_t_csv` | two dead assignments dropped - `h_mean` (computed, never read, and never in `out` despite the header claiming it) and an `s2` overwritten before any read | neither consumed randomness, so the draws are unchanged | `tests/unit/test_kron_equivalence.m` (unchanged, still bitwise) |
| `bvar.ml.llike_ma`, `bvar.ml.lniwpdf` | take the lower Cholesky factor, `chol(Sig,'lower')` in `llike_ma` and `chol(iVA0,'lower')`, `chol(S0,'lower')` in the log-determinants of `lniwpdf`, where the legacy copies take the upper one (2026-09-18), so that the library uses one convention throughout. Sparse factorizations, as in the `ksc_*` samplers, agree bitwise either way; dense ones need not: under MKL 2024.1 in R2025b the lower factor and the transposed upper factor differed in the last bits for every size from 6 to 1000 tried (five random matrices each, by up to about 1e-14) and agreed for sizes 1 to 5 | none; the log densities agreed exactly with the unmodified legacy copies at the test points, which is not guaranteed in general | `tests/unit/test_kron_ml_densities.m`: within 1e-12 relative of the unmodified legacy copies at n = 4 and n = 20, and bitwise against copies carrying the same three substitutions; `tests/unit/test_kron_equivalence.m` runs the legacy pipeline with those copies, so it remains a bitwise comparison |
| `bvar.sv.ksc_rw_h0`, `ksc_rw_diffuse`, `ksc_ar1_mean`, `csv_armh`; `bvar.ml.intlike_csv`, `intlike_csv_ma`, `lniwpdf`, `mlvarsv_csv`, `mlvarsv_fsv`, `mlvarsv_arsv_redu`, `mlvarsv_arsvo_redu`, `kron_bvar_t_ma`, `intlike_tvp`, `intlike_tvpsv`, `intlike_cvarsv`, `mltvpsv_*`; `bvar.samplers.alp_tri_cs`, `factor_fsv`; `bvar.structural.b0_row_sampler`; the `run_all.m` drivers of the Kronecker, ml_varsv, HYB and ml_tvpsv packages | each function factors each matrix once (2026-09-19). The factor `C = chol(K,'lower')` serves the solves, as `(C')\(C\b)`, the draw, as `C'\z`, and the log determinant, as `2*sum(log(diag(C)))`. The legacy code solves with `K\b` (or `b'/K`), which factors `K` a second time. In the mode searches of `csv_armh`, `intlike_csv` and `intlike_csv_ma` each Newton step factors its matrix with `chol`, and the factor of the last step serves the proposal. The solves differ from `K\b` in the last bits (by about 1e-15 for the banded precision matrices of the samplers, for T from 50 to 10,000) and are no faster. Where a sampler compares a uniform with a probability computed from them, a long chain eventually takes the other branch and from then on is a different realization of the same sampler. Reusing a factor for a log determinant (`mlvarsv_arsv_redu`, `mlvarsv_arsvo_redu`, `mlvarsv_fsv`) and dropping the second `chol(Sig_mean)` of `kron_bvar_t_ma` change no bits. `intlike_t_csv` and `intlike_csv_t_ma` are unchanged: the matrix they factor after the mode search, the negative Hessian at the mode, is never solved during the search. In the `mltvpsv_*` routines the precision of each Gaussian importance density is formed from the Cholesky factor its draws use, where the legacy code inverts the covariance with backslash. Diagonal matrices (`Kh0` in the MAHP and HYB drivers and examples, and the precisions of the initial states in the ml_tvpsv driver) are unchanged too, since backslash divides by the diagonal without factoring | none | `tests/unit/private/one_factor_patch.m` declares the substitution for each legacy copy, each asserted to occur exactly once, and the bitwise tests that run these copies apply it (`test_ksc_rw_h0`, `test_ksc_rw_diffuse`, `test_ksc_ar1_mean`, `test_csv_armh`, `test_kron_intlike`, `test_kron_ml_densities`, `test_kron_equivalence`, `test_mahp_equivalence`, `test_forecast_iterate_mahp`, `test_forecast_iterate_springer`, `test_hybtvp_equivalence`, `test_mlvarsv_equivalence`, `test_mlvarsv_ml`, `test_oisv_equivalence`, `test_mltvpsv_equivalence`, `test_mltvpsv_ml`, `test_mltvpsv_ml_equivalence`), so they remain bitwise comparisons |
| `bvar.sv.sv0_params`, `bvar.models.var_sv` | the option `'proposal', 'truncated'` of `sv0_params` draws the phi candidate from the normal part of its conditional, N(phi_hat, 1/Kphi), truncated to (-phi_bnd, phi_bnd), and accepts it with probability min{1, exp(g(phic) - g(phi))}, g the part of the density of h(1) that depends on phi; the target is unchanged. The package's step draws the candidate from the untruncated normal and rejects it outside the bound. The truncated draw is an inverse transform on the side of the interval nearest the mean, and beyond about 37 standard deviations, where the normal cdf underflows, the exponential rejection sampler of Robert (1995). `var_sv` uses the truncated candidate by default, and its option `'phi_proposal', 'untruncated'` restores the package's step (2026-09-19) | `sv0_params`: the default `'untruncated'` is the package's step, bitwise (`test_sv0_params`, `test_oisv_equivalence`); `var_sv`: only with `'phi_proposal', 'untruncated'` (`test_var_sv`) | `tests/unit/test_sv0_params.m`: 20,000 draws of the step against the posterior of phi given h, with sig2 integrated out, on a fine grid, for a path whose posterior sits against the bound, one with an interior mode and one against the negative bound: means within 1.3 Monte Carlo standard errors of the exact ones and standard deviations within 1%; the draw stays inside the bound for a normal centered 50,000 standard deviations beyond it, in either direction. `tests/unit/test_var_sv.m`: under the default every phi moves within 30 draws |
| `bvar.ml.mlvarsv_arsv_redu`, `mlvarsv_arsvo_redu`, `mlvarsv_fsv` | the option `'gram', 'blocks'` forms the weighted Gram matrix of the regressors in the posterior precision of the VAR coefficients from its k x k blocks (2026-09-19). For the two Cholesky-SV routines that matrix is the sum over i of `B0(i,j)*B0(i,l)*X'*diag(exp(-h(:,i)))*X`, computed by the new `bvar.util.kron_gram`; for VAR-FSV it is the sum over t of `kron(P_t, x_t'*x_t)`, with `P_t` the inverse of the tth n x n block of `Sy` (the local `deny_fsv_blocks`). The published code multiplies out the Tn x nk matrix `kron(B0,X)` divided by the volatilities, and for VAR-FSV solves with the Tn x Tn matrix `Sy`; the operation count of the Gram matrix falls from O(T n^3 k^2) to O(n T k^2 + n^3 k^2). At n = 25, T = 255, p = 4 one importance-sampling draw takes about 1.4 s against about 0.3 s under the two Cholesky-SV routines, and 4.5 s against 0.25 s under VAR-FSV; what remains is dominated by the nk x nk Cholesky factorization, which both paths do. Neither path draws random numbers, so the two consume the identical stream | `'full'`, the published computation, bitwise (`test_mlvarsv_ml` and `test_mlvarsv_equivalence`, unchanged) | `tests/unit/test_mlvarsv_gram.m`: `bvar.util.kron_gram` against the products it replaces, within 1e-12 relative; each of the three routines run through `run_ml` at n = 5 under both settings, with the identical terminal rng state, identical fitted importance densities and log weights within 1e-6. At n = 25 the largest gap between log weights of about 1,000 in absolute value is 1.5e-7, and the estimates differ by 1.6e-10 (VAR-SV) and 1.1e-8 (VAR-FSV), against numerical standard errors of about 1 |
| `bvar.ml.kron_bvar_csv` | the option `'rho_bnd'` sets one bound b on \|rho\| in the three places where ml_BVAR_CSV.m bounds rho (2026-12-19): the prior of rho is normalized over (-b, b), the reduced run accepts a candidate only inside it, and the grid of the rho ordinate spans it. ml_BVAR_CSV.m uses (-1, 1), .9999 and .999. `bvar.models.var_csv` passes .99, the bound of `bvar.sv.sv0_params`, so that the marginal likelihood is that of the prior its sampler draws from | without the option, the constants of ml_BVAR_CSV.m, bitwise (`test_kron_equivalence`, unchanged) | `tests/unit/test_kron_bvar_csv.m`: the log prior changes by the log of the ratio of the prior masses of (-1, 1) and (-.9, .9), and the likelihood and the ordinates of (A, Sig) and sigh2 do not change; as the variance of the log-volatility goes to zero, the log marginal likelihood with and without a bound of .9 is within .2 of that of `var_ncp` under the same prior on (A, Sig); at that bound the reduced run accepts fewer than half the candidates; invalid bounds raise a named error |

Header convention for these: state what the function does and how to call it. The legacy
correspondence belongs here, not in eighty headers - a header that opens with which legacy
file it was copied from, and which other copies it stands in for, is archaeology the caller
did not ask for.

## rng consumption of the stochastic core blocks

Moved out of the function headers on 2026-09-11: a caller writing new code does not
need it, but anyone splicing a block into a seeded stream to reproduce a published
result does, and the draw-for-draw equivalence tests depend on these counts staying
exactly as they are. Change one and the corresponding test fails, which is the point.

| core function | draws per call, in order |
|---|---|
| `bvar.forecast.iterate` | a branch consumes the same randn/rand/gamrnd sequence, in the same order and count, whether or not a given step is evaluated, so a caller splicing iterate into a seeded stream gets a reproducible sequence. |
| `bvar.ml.intlike_csv` | R*T randn calls (one CKh'\randn(T,1) per draw). |
| `bvar.ml.intlike_csv_ma` | R*T randn calls. |
| `bvar.ml.intlike_csv_t_ma` | R*T randn calls. |
| `bvar.ml.intlike_t_csv` | R*T randn calls. |
| `bvar.ml.isden_arss` | none. |
| `bvar.ml.kron_bvar_csv` | R*T randn in the intlike, then the reduced run's AR-MH h draws and rho MH draws. |
| `bvar.ml.kron_bvar_csv_ma` | R*T randn in the intlike, then the reduced run's draws. |
| `bvar.ml.kron_bvar_csv_t_ma` | R*T randn in the intlike, then the reduced run's draws. |
| `bvar.ml.kron_bvar_t_csv` | R*T randn in the intlike, then the reduced run's draws. |
| `bvar.ml.kron_bvar_t_ma` | the reduced run only (gamrnd, randn, rand); fminunc/fminbnd are deterministic. |
| `bvar.ml.mlvarsv_arsv_redu` | all of it inside the importance-sampling loops - gamrnd(M,1) per kappa block and randn(M,n) for mu while fitting the IS density, then randn(T*n,1) for the log-volatility path and randn(k_beta,1) for the coefficients per draw. A top-level estimator, used outside any Gibbs sweep. |
| `bvar.ml.mlvarsv_arsvo_redu` | as bvar.ml.mlvarsv_arsv_redu, plus betarnd(M,1) for the outlier probability while fitting the IS density and one rand(T,1) per draw for the outlier-scale grid. A top-level estimator, used outside any Gibbs sweep. |
| `bvar.ml.mlvarsv_csv` | all of it inside the importance-sampling loops - gamrnd(M,1) per kappa block, then one randn(T,1) per draw for h. This is a top-level estimator; it does not belong inside a seeded Gibbs sweep. |
| `bvar.ml.mlvarsv_fsv` | big_sig2 is drawn even under flag_marg = 2, where nothing reads it; the draw shifts the rng stream without changing any value. |
| `bvar.samplers.alp_tri_cs` | randn(ii-1,1) per equation, equations in order ii = 2:n. |
| `bvar.samplers.eq_fsv_load` | randn(k+min(ii-1,r),1) per equation, ii = 1:n. The caller keeps alp = A(:). |
| `bvar.samplers.eq_gauss` | exactly one randn(ki,1) per equation, ki = n*p+ii - nothing else. |
| `bvar.samplers.eq_svar_oi` | randn(k,1) per equation, equations in order ii = 1:n. The caller keeps `alpha = A(:)`. |
| `bvar.samplers.eq_tri_cs` | randn(k,1) per equation, equations in order ii = 1:n. The caller keeps `beta = reshape(B',k_beta,1)`. |
| `bvar.samplers.eq_var_oi` | randn(k,1) per equation, equations in order ii = 1:n - identical to eq_svar_oi, so under a common seed the two functions return the same draw to floating-point precision (tests/unit/test_eq_var_oi.m). |
| `bvar.samplers.eq_var_redu_tri` | randn(k,1) per equation, ii = 1:n. The caller keeps alp = reshape(A,k_alp,1). |
| `bvar.samplers.factor_fsv` | one randn(T*r,1) per call. |
| `bvar.samplers.nu_psi_ng` | one randn always, then one rand IFF the candidate is positive (Newton/fminbnd are deterministic). |
| `bvar.sv.csv_armh` | randn(T,1) and one rand per accept-reject proposal until one is accepted, so the count is data-dependent, then one rand for the MH step. |
| `bvar.sv.ksc_ar1_mean` | rand(T,1) then randn(T,1), one of each per call. |
| `bvar.sv.ksc_rw_diffuse` | rand(T,1) then randn(T,1), one of each per call. |
| `bvar.sv.ksc_rw_h0` | rand(T,1) then randn(T,1), one of each per call. |
| `bvar.sv.nu_studentt` | one randn for the candidate, then one rand only if that candidate falls in (2, nu_ub). |
| `bvar.sv.sv0_params` | one gamrnd for sig2, one randn(n,1) for the phi candidates, then one rand per candidate falling inside phi_bnd - so that count is data-dependent. With `'proposal', 'truncated'`: one gamrnd, then for each series one rand for the candidate (a variable number beyond about 37 standard deviations into the tail) and one rand for the Metropolis-Hastings step. |
| `bvar.sv.sv_params` | one gamrnd for sig2, one randn(n+r,1) for the phi candidates, then one rand per candidate falling inside phi_bnd - so that count is data-dependent - and finally randn(n,1) for mu when the gate above passes. |
| `bvar.sv.svo_outlier` | rand once per period t = 1:T, then one betarnd. |
| `bvar.util.anormrnd` | exactly one rand THEN one randn per call. |
| `bvar.util.igrnd` | implemented as 1./gamrnd(nu, 1./S), the same expression the samplers write inline, so a seeded call here advances the random stream identically (asserted in tests/unit/test_igrnd.m). |
| `bvar.util.tnormrnd` | one rand(N,1) per call. |

## ml_tvpsv against the rest of the repository (2026-09-17)

`chan_eisenstat2018_jae_mltvpsv` was imported verbatim on 2026-09-15; its estimation and
marginal likelihoods are functionized in the next two sections. Every one of its 40 `.m`
files was compared with every other `.m` file in the repository, ignoring comments,
whitespace and function names. Two have a code twin:

- `SURform.m` is `bvar.util.surform`, as are the HYB and sp_code copies.
- `SURform2.m` is `bvar.util.surform2`, as are the ml_varsv and Springer copies.

`SVRW.m` has no textual twin but computes the same draw as `bvar.sv.ksc_rw_h0`: it uses the
MAHP copy's variable names and the HYB copy's `chol(Kh,'lower')'` factorization, and both
spellings are already bitwise equal to the core function. `test_ksc_rw_h0`, `test_surform`
and `test_surform2` now run this package's copies, and all three agree bitwise.

The other 37 files have no code twin: the driver `main_tvpsv.m`, the ten model samplers
(TVP-SV, TVP, the three restricted TVP variants, VAR-SV, VAR and three regime-switching VARs),
their integrated-likelihood, marginal-likelihood and DIC routines, `constructX` and
`constructX_RS`, and the Dirichlet helpers `dirifit`, `dirirnd` and `ldiripdf`. The comparison
is textual, so a functionization pass starts from these files, and any equivalence with
existing core, of the kind `SVRW.m` has, needs a test to establish it. The package reads its
data with `xlsread` and a range argument, so such tests stay local.

## ml_tvpsv functionized: estimation (2026-09-22)

`replications/chan_eisenstat2018_jae_mltvpsv/run_all.m` runs the estimation of all ten models
of `main_tvpsv.m`, with the constants of the ten model scripts in `preset.m`, each cited to its
legacy lines. It names the models as the paper does: models 6 and 7, which the scripts print as
VAR-SV and VAR, are CVAR-SV and CVAR, and models 9 and 10, RS-VAR-1 and RS-VAR-2 in the
driver's comment, are RS-VAR-R1 and RS-VAR-R2. The legacy spellings are accepted too.

`test_mltvpsv_equivalence` runs the ten scripts from tempdir copies beside `run_all` and
requires identical stored draws, script-tail summaries, design matrices, log prior at the last
draw and terminal rng state at 22 settings: every model at the legacy default p = 2 (r = 2),
p = 1 and p = 4 on a model of each design, and the three RS models at r = 3 and r = 12. It takes
12 seconds. The package reads its data with `xlsread` and a range, so CI skips it;
`test_mltvpsv_options` runs `run_all` on generated data on CI (every model, the sizes of the
stored draws, repetition under a seed, the labels and the bad inputs).

From core, `SVRW.m` is `bvar.sv.ksc_rw_h0`, `SURform.m` and `SURform2.m` are
`bvar.util.surform` and `surform2`, the lag loop every script writes is
`bvar.util.build_lags`, and `dirirnd.m` and `ldiripdf.m` are `bvar.util.dirirnd` and
`bvar.ml.ldiripdf` (next section). `constructX.m` is a local function of `run_all.m`,
copied verbatim. `constructX_RS.m` is dead: it uses `T` and `n` without defining them, and nothing
calls it.

The deviations are those of the other drivers. The clock-seed lines are dropped, the fourteen
solves with a non-diagonal precision matrix factor it once (`one_factor_patch` declares the
substitutions for the legacy copies), and the timing displays are not reproduced. Three quirks
are reproduced as published:

- `TVP_R3_SV.m` line 100 draws mu_0 with the current mu_0 as its prior mean; the script defines
  the prior mean `amu = 0` at line 15 and never uses it.
- In `VAR_RS_R2.m` a regime with no observations redraws the common error variances from their
  prior inside the regime loop (line 77), so the coefficient draws of the later regimes in that
  sweep use the prior draw. The variances are drawn from their conditional after the loop.
- Every RS script starts the filter from p(s_1) = 1/3, whatever r is. The filter normalizes each
  step, so the draws do not depend on it.

At r = 12 and p = 1 all three RS models visit empty regimes (in 40 sweeps, RS-VAR-R1 10 times and
RS-VAR-R2 153; at r = 6 neither did), so the prior-draw branches, the RS-VAR-R2 quirk among
them, are compared bitwise.

In a scratch mirror, each of these changes makes the test fail: 1e-9 on the prior variance, on
the scale of the log-volatility innovations, or on a mixture mean in `bvar.sv.ksc_rw_h0`; the
TVP-SV mean solved with backslash; and either quirk corrected. The starting transition matrix
of the RS models enters the draws only through the first draw of the regimes, which compares a
uniform with a probability, so 1e-9 on it leaves every draw unchanged. Its off-diagonal from .2
to .4, or its diagonal from .8 to .6, makes the test fail.

## ml_tvpsv functionized: marginal likelihoods (2026-09-22)

`replications/chan_eisenstat2018_jae_mltvpsv/run_ml.m` runs the `cp_ml` pipeline of
`main_tvpsv.m`: `run_all`, then the model's marginal-likelihood routine on the same rng
stream, with the legacy displays. The routines are in core:

| Core function | Canonical source (legacy) | Also canonicalizes | Verified |
|---|---|---|---|
| `bvar.util.dirirnd` | chan_eisenstat2018_jae_mltvpsv `dirirnd.m` | (single copy) | unit (`test_dirichlet`, draws bitwise) |
| `bvar.ml.ldiripdf` | `ldiripdf.m` (the unused output `n` of `size` is `~`) | (single copy) | unit (same, + closed form) |
| `bvar.ml.dirifit` | `dirifit.m` (the unused output `k` of `size` is `~`) | (single copy) | unit (same, + recovery of known parameters) |
| `bvar.ml.intlike_tvp` | `intlike_tvp.m` (one factor, see Deviations from legacy) | (single copy) | unit (`test_mltvpsv_ml`) |
| `bvar.ml.intlike_tvpsv` | `intlike_tvpsv.m` (one factor; the fallback's `sparse(1:T*m,1:T*n,...)` reads `1:T*n`, see the audit) | the integrated likelihood of TVP-SV, TVP-R1-SV, TVP-R2-SV and TVP-R3-SV | unit (same, both draw-count paths) |
| `bvar.ml.intlike_cvarsv` | `intlike_varsv.m` (renamed; one factor in the Newton steps) | (single copy) | unit (same, both draw-count paths) |
| `bvar.ml.intlike_rsvar` | `intlike_var_rs.m` (renamed; the first-period probability is the argument `p1`, default 1/r) | the likelihood of the three RS models | unit (same, at r = 3) |
| `bvar.ml.mltvpsv_tvpsv`, `mltvpsv_tvp`, `mltvpsv_tvp_r1_sv`, `mltvpsv_tvp_r2_sv`, `mltvpsv_tvp_r3_sv`, `mltvpsv_cvarsv`, `mltvpsv_cvar` | `ml_tvpsv.m`, `ml_tvp.m`, `ml_tvp_r1_sv.m`, `ml_tvp_r2_sv.m`, `ml_tvp_r3_sv.m`, `ml_varsv.m`, `ml_var.m` (renamed; the `disp` line moved to `run_ml`; the importance precisions from their factors; a third output with the log weights and the 20 batch estimates) | (models 1-7) | unit (`test_mltvpsv_ml`) + end-to-end (`test_mltvpsv_ml_equivalence`) |
| `bvar.ml.mltvpsv_rs`, `mltvpsv_rs_r1`, `mltvpsv_rs_r2` | `ml_var_rs.m`, `ml_var_rs_r1.m`, `ml_var_rs_r2.m` (as above, and the argument `bugcompat`) | (models 8-10) - AFFECTED through `intlike_var_rs.m`; `'bugcompat',true` reproduces the legacy bitwise, the default corrects | unit (same, bugcompat bitwise + the corrected estimate equals the published one plus log(3/r)) + end-to-end |

`test_mltvpsv_ml` runs on CI: it compares the routines with the patched legacy copies on the
draws `run_all` gives on generated data, and the integrated likelihoods directly at three
parameter points, one of which makes `intlike_tvpsv` increase its draws. It takes 8 seconds.
`test_mltvpsv_ml_equivalence` compares `run_ml` with the legacy pipeline on the package's data
at 13 settings (every model at p = 2 and r = 2, the RS models at r = 3); it reads the data with
`xlsread`, so it is local, and takes 61 seconds.

In a scratch mirror, each of these changes makes a test fail: 1e-9 on the gradient of the EM
algorithm's Newton step in `bvar.ml.intlike_tvpsv`, on the prior constant of
`intlike_cvarsv`, on the importance constants of `mltvpsv_cvar` and `mltvpsv_tvp_r3_sv`, on
the score of `dirifit` and on the constant of `ldiripdf`; the default first-period probability
of `intlike_rsvar` at 1/(r+1); and `run_ml` passing the opposite `bugcompat` to RS-VAR. Two
changes leave every output unchanged on the test's data, so no test can see them: a
tolerance of 1e-5 in `dirifit`, where its Newton steps fall from about 1e-3 to 1e-7 in one
iteration and stop at the same step, and the inverse by backslash in place of the factor
for the 12 x 12 importance covariance of TVP-R3-SV, where the two give the same bits.

### ml_tvpsv bug audit, marginal likelihoods (2026-09-22) - all findings, including clean bills

- `intlike_var_rs.m` line 15 starts the Hamilton filter from p(s_1 = j) = 1/3 for every j,
  whatever r is. The log likelihood adds log(sum(p(s_1) .* like)) at t = 1, so every value it
  returns is shifted by log(r/3): nothing at r = 3, and the three RS marginal likelihoods move
  by the same constant at any other r. The draws of the samplers do not depend on it, since the
  filter there normalizes each step. `bvar.ml.intlike_rsvar` takes the first-period
  probability as an argument, defaulting to 1/r; the RS routines and `run_ml` pass 1/3 under
  `'bugcompat', true`.
- `intlike_tvpsv.m` line 63, in the branch taken when the EM algorithm has not converged after
  100 iterations, builds `sparse(1:T*m,1:T*n,einvhttzhat)` with m = n(n-1)/2. At n = 3, the
  package's dimension, m = n and the line is correct; at any other n the branch raises an error.
  The core reads `1:T*n`, identical wherever the published line runs. No test reaches the branch.
- `dirifit.m` tests the vector `abs(err) > 1e-4` as its `while` condition, which MATLAB treats as
  true only while every element holds, so the Newton iteration stops once any element of the
  step is at most 1e-4. Kept verbatim; the importance density it fits remains valid.
- `ml_tvp_r3_sv.m`: its prior gives mu_0 the mean zero. The sampler's quirk at `TVP_R3_SV.m`
  line 100 changes only the draws the importance density is fitted to, and an importance
  sampling estimator is consistent for any density that covers the posterior. Clean bill.
- Clean bills after reading every line against the model: `ml_tvpsv.m`, `ml_tvp.m`,
  `ml_tvp_r1_sv.m`, `ml_tvp_r2_sv.m`, `ml_varsv.m`, `ml_var.m`, `ml_var_rs.m`,
  `ml_var_rs_r1.m`, `ml_var_rs_r2.m` (apart from the likelihood they call), `intlike_tvp.m`,
  `intlike_varsv.m`, and the rest of `intlike_tvpsv.m`, including its normalizing constants
  (the log determinant of the random-walk prior of h is -T times the sum of log Sigh, and that
  of the TVP prior of the states -T times the sum of log Sigtheta).

## The AD packages against the rest of the repository (2026-09-18)

`cjz2018_ad_var` (16 `.m` files) and `cjz2021_jae_ad_ml` (87) were imported verbatim and are
not functionized. Every one of their `.m` files was compared with every `.m` file in the
repository outside `tests/`, as for ml_tvpsv above: ignoring comments, whitespace and function
names. One has a code twin in core: `AD_code/linvgammpdf.m` of cjz2021_jae_ad_ml is
`bvar.ml.linvgammpdf` (step 8). The other twins lie within the three AD packages, which share a
library of helpers for dual numbers, structs carrying a value in `.v` and its derivative in `.d`:

- in all three: `commutation_matrix.m`, `d_dotproduct.m`;
- in cjz2018_ad_var and cjz2021_jae_ad_ml: `d_prod.m`, `d_trans.m`;
- in cjz2021_jae_ad_ml and cjz2019_ad_opthyper: `GetA.m`, `GettheL.m`, `d_Cov.m`, `d_Sigma.m`,
  `d_Sigma2.m`, `d_beta.m`, `d_det.m`, `d_dotinv.m`, `d_kron.m`, `d_trace.m`, `dmatrix.m`,
  `elimination_matrix.m`.

Sixteen names recur with different code:

- `d_dotinv.m` of cjz2018_ad_var differs from the other two only in the name of its first
  argument, and its `elimination_matrix.m` builds in a loop, as a dense matrix, the matrix the
  other two build as a sparse one (equal for n = 1, ..., 12).
- `d_cholasky.m`, `d_diag.m`, `d_kron.m` and `d_minverse.m` of cjz2018_ad_var are dense; the
  cjz2021_jae_ad_ml copies wrap the same products in `sparse` and `speye`, and the
  cjz2021_jae_ad_ml `d_cholasky.m` also replaces `inv(M)*E_n` with `M\E_n`.
- `d_Gamma.m` has three versions. The cjz2018_ad_var one, `(g, alpha)`, integrates against
  `gampdf`; the cjz2021_jae_ad_ml one computes the same derivative with an explicit gamma kernel
  and falls back on a Meijer G function when the integral is infinite; the cjz2019_ad_opthyper
  one, `(alpha, delta, dim, dim1)`, draws `g` itself and returns the dual number of `g/delta`.
- In cjz2021_jae_ad_ml, `Maddition.m`, `Msubtraction.m`, `MtimeScalar.m` and `Mtimes.m` also
  accept one argument without a derivative, `Cholasky.m` and `Mtrans.m` take optional
  precomputed matrices, and `Minverse.m` computes its dimension; the cjz2019_ad_opthyper
  versions require two dual numbers, build the matrices on each call and take the dimension
  as an argument. The cjz2019_ad_opthyper `Mtrans.m` sets the derivative to `K_nq * X.v`,
  the value, where the cjz2021_jae_ad_ml copy has `K_nq * X.d`; no file in
  cjz2019_ad_opthyper calls it.
- `Min_Prior.m` differs between cjz2018_ad_var and cjz2021_jae_ad_ml (NEVER MERGE, above).
- `AD_code/lmvnpdf.m` of cjz2021_jae_ad_ml and `utility/lmvnpdf.m` of ml_varsv compute the same
  log density by different code, a sparse solve with `log(det(...))` in the first and a
  Cholesky factor in the second.

The remaining files have neither a twin nor a namesake. In cjz2018_ad_var they are the driver
`main_AD_VAR.m`, `forecastVAR.m`, `plotforecast.m` and `d_normal.m`. In cjz2021_jae_ad_ml they
are 57: the three drivers; 19 files in `utility/`, which hold the marginal-likelihood routines
`VAR_CE_AD`, `VAR_Chib_AD`, `VAR_t_CE_AD`, `VAR_t_Chibs_AD`, `SF_CE_AD` and `SF_Chib_AD`, the
samplers `Sample_*`, and the prior, importance-sampling and integrated-likelihood helpers; and
35 in `AD_code/`, dual-number densities such as `lmvnpdfAD`, `logmvtpdfAD` and `linvwishpdfAD`,
their plain counterparts, and further derivative and matrix helpers. No core function handles
dual numbers, so functionizing these packages needs new core for them, with one copy of each
shared helper above.

## The `bvar.diag` Namespace (2026-09-19)

The four functions of the book's MCMC diagnostics (*Bayesian Macroeconometrics*, Section 6.5),
taken from `code/matlab/chapter06/` of
[bayesian-macroeconometrics](https://github.com/joshuaccchan/bayesian-macroeconometrics) at
commit `92bcf76`. Each column is computed with the book's arithmetic, so the results are
bitwise the same. `tests/unit/test_diag.m` holds the book's four files verbatim and checks this
on a five-column chain at L = 0, 1, 7 and 50 and for five settings of `geweke`.

| core function | book file | deviations | test |
|---|---|---|---|
| `bvar.diag.specvar0` | `specvar0.m` | a matrix is one series per column, where the book's copy stacks the columns into one series; L must be a nonnegative integer below the number of draws (`bvar:diag:specvar0:badLag`) | unit (`test_diag`): bitwise per column; a row vector is one series |
| `bvar.diag.inefficiency_factor` | `inefficiency_factor.m` | a vector of either orientation is one chain, where the book's copy reads a row vector as one draw of many summaries | unit: bitwise; 1 at L = 0; an AR(1) chain with coefficient .9 and 200,000 draws gives 19.0 at L = 200, against the windowed value 18.1 |
| `bvar.diag.mcse` | `mcse.m` | as `inefficiency_factor` | unit: bitwise; MCSE^2 = IF*var/R |
| `bvar.diag.geweke` | `geweke_diag.m`, renamed | as `inefficiency_factor`, and named errors for a segment too short for its lag (`bvar:diag:geweke:shortChain`) and an unknown lag rule (`bvar:diag:geweke:badLag`) | unit: bitwise, `info` included; rejects 6.0% of 2,000 chains of 1,000 independent draws at the 5% level; Z = -8.5 on a mean shift of half a standard deviation |

`bvar.models.var_sv` gained the option `'draws'`, which returns the parameter draws for these
diagnostics. It uses no random numbers, and `test_var_sv` checks that the chain and every other
output are unchanged and that the draws average to the returned posterior means.
