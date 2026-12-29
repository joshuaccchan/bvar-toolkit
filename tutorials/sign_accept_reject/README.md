# How Do I Use Sign Restrictions to Identify Structural Shocks?

*Code: [`build.m`](build.m) and [`your_data.m`](your_data.m), which call
[`bvar.models.var_ncp`](../../core/+bvar/+models/var_ncp.m),
[`bvar.structural.qr_sign`](../../core/+bvar/+structural/qr_sign.m),
[`bvar.structural.sign_restrict`](../../core/+bvar/+structural/sign_restrict.m),
[`bvar.structural.irf_redu`](../../core/+bvar/+structural/irf_redu.m),
[`bvar.structural.fevd`](../../core/+bvar/+structural/fevd.m) and
[`bvar.util.shaded_band`](../../core/+bvar/+util/shaded_band.m).\
Method: sign restrictions imposed as in [Furlanetto, Ravazzolo and Sarferaz
(2019)](../../CITING.md#furlanetto-ravazzolo-and-sarferaz-2019); implemented using the
accept-reject algorithm of [Rubio-Ramírez, Waggoner and Zha
(2010)](../../CITING.md#rubio-ramírez-waggoner-and-zha-2010).\
Data: [`financial_Q.csv`](financial_Q.csv), built by [`make_data.m`](make_data.m).*

To identify a shock by sign restrictions, start with the direction of its effects: which variables
rise and which fall when the shock hits? This tutorial identifies a financial shock in the US
economy. Following Furlanetto, Ravazzolo and Sarferaz (2019), we assume that a favorable financial
shock raises output, prices, the interest rate and stock prices on impact, and that it raises
investment more than output. The restrictions on investment and stock prices separate it from two
similar shocks: demand shocks raise output more than investment, and investment shocks lower stock
prices. We leave the spread between corporate bond yields and the federal funds rate unrestricted.

Using quarterly US data through 2019, we show how we can impose the restrictions with the
accept-reject algorithm of Rubio-Ramírez, Waggoner and Zha (2010) and trace the effects of the
financial shock. We also measure its contribution to forecast uncertainty. A
one-standard-deviation shock raises GDP by 0.28 percent and investment by 1.6 percent after a
year. The spread falls by 0.23 percentage points after three quarters. Five quarters ahead,
financial shocks account for 13.4 percent of the forecast error variance of GDP and 28.8 percent
of that of investment. The credible bands of these shares are wide.

## Try It Now

Open a script in MATLAB and click Run, or type its command in the Command Window from the root of
the repository:

| Command | What it produces | Time |
|---|---|---|
| `run tutorials/sign_accept_reject/your_data.m` | the responses to shocks identified by sign and ranking restrictions, on your own data | about half a minute |
| `run tutorials/sign_accept_reject/build.m` | every number and the figure on this page | about five minutes |
| `run tutorials/sign_accept_reject/make_data.m` | the data file, downloaded again from its sources | about ten seconds |

This workflow needs MATLAB with the Statistics and Machine Learning Toolbox, and `make_data.m`
needs an internet connection.

![Responses to a financial shock](fig_responses.png)

*Figure 1: Responses to a one-standard-deviation financial shock over 20 quarters. The solid line
is the posterior median and the shaded area the pointwise 90 percent credible band, over 1,000
accepted draws. GDP, the deflator, investment and the real S&P 500 are in percent, and the bill
rate and the spread in percentage points.*

## The Model and the Restrictions

The VAR has six quarterly variables in levels. Four are 100 times the logs of real GDP, the GDP
deflator, real investment and the real S&P 500, which is the index divided by the GDP deflator.
The other two are the 3-month Treasury bill rate and the spread between Baa corporate bond yields
and the federal funds rate. The VAR has five lags, as in Furlanetto, Ravazzolo and Sarferaz
(2019). Its reduced-form errors $`\mathbf{u}_t`$ have covariance matrix
$`\boldsymbol{\Sigma}`$, and we write them as

```math
\mathbf{u}_t = \mathbf{L}\boldsymbol{\varepsilon}_t, \qquad \mathbf{L} = \mathbf{C}\mathbf{Q},
```

where $`\mathbf{C}`$ is the lower triangular Cholesky factor of $`\boldsymbol{\Sigma}`$,
$`\mathbf{Q}`$ is an orthogonal matrix, and the shocks $`\boldsymbol{\varepsilon}_t`$ are
independent with unit variances. Every orthogonal $`\mathbf{Q}`$ gives
$`\mathbf{L}\mathbf{L}' = \boldsymbol{\Sigma}`$, so the likelihood is the same for all these
impact matrices. Sign restrictions keep the impact matrices whose columns have the signs of
Table 1.

*Table 1: The restrictions on the impact responses, from Table 1 of Furlanetto, Ravazzolo and
Sarferaz (2019). A blank entry is free. The investment row restricts the response of investment
less that of GDP, the change in the ratio of investment to output.*

| Response | Supply | Demand | Monetary | Investment | Financial |
|---|---|---|---|---|---|
| GDP | + | + | + | + | + |
| Deflator | − | + | + | + | + |
| Bill rate | | + | − | + | + |
| Investment relative to GDP | | − | | + | + |
| Real S&P 500 | + | | | − | + |
| Spread | | | | | |

The restrictions hold on impact only, and the response of the spread is free for every shock.
The sixth shock is a residual, and we leave it free. Furlanetto, Ravazzolo and Sarferaz (2019)
describe it as a supply shock that moves output and stock prices in opposite directions.

Unlike a recursive identification scheme, sign restrictions do not determine a unique impact
matrix. Even if $`\boldsymbol{\Sigma}`$ were known, many orthogonal matrices $`\mathbf{Q}`$ would
give impact responses that satisfy the restrictions in Table 1, so the shocks are only set
identified, but not point identified. The credible bands below therefore reflect two sources of
uncertainty: the VAR parameters, and the choice among the impact matrices that satisfy the
restrictions. The algorithm below draws $`\mathbf{Q}`$ from the uniform distribution over the
orthogonal matrices, which acts as a prior on that choice.

We estimate the VAR under the natural conjugate prior and choose its shrinkage by the marginal
likelihood, as [a how-to guide](../../guides/natural_conjugate_ml/) shows. All six variables enter
in levels, so their own first lags have a prior mean of one. The chosen shrinkage $`c_1`$ is
0.0238.

## The Accept-Reject Algorithm

Rubio-Ramírez, Waggoner and Zha (2010) propose drawing $`\mathbf{Q}`$ uniformly over the
orthogonal group and keeping the draws whose impact matrices satisfy the restrictions. For each
posterior draw of the VAR parameters, they draw new matrices $`\mathbf{Q}`$ until one is kept. We
use a common variant of their algorithm, which pairs each $`\mathbf{Q}`$ with a new posterior draw
(Chan 2022). It builds each candidate in three steps:

1. Take a draw of the VAR coefficients and of $`\boldsymbol{\Sigma}`$ from the posterior. Under
   the natural conjugate prior these draws are independent.
2. Draw a matrix of independent standard normal variables and take $`\mathbf{Q}`$, the
   orthogonal factor of its QR decomposition. The diagonal of the triangular factor is made
   positive, and $`\mathbf{Q}`$ is then uniformly distributed over the orthogonal matrices.
3. Keep the candidate if column $`i`$ of $`\mathbf{L}`$ satisfies the restrictions of shock
   $`i`$, after flipping its sign if that makes it satisfy them. Otherwise, discard both the
   posterior draw and $`\mathbf{Q}`$.

Steps 2 and 3 are two lines of `build.m`:

```matlab
[Q, ~] = bvar.structural.qr_sign(randn(n));
[ok, L] = bvar.structural.sign_restrict(chol(Sig, 'lower')*Q, S, Rineq, Ridx);
```

`S` holds the signs of Table 1, one column per shock. Each row of `Rineq` times the column of the
shock in `Ridx` must be negative, which imposes the investment row of Table 1.

The build accepts 1,000 out of 8.9 million candidates, about one in 9,000, and the search takes
about four minutes. Furlanetto, Ravazzolo and Sarferaz (2019) report that their implementation
takes almost a week for models with six identified shocks.

## The Data

[`financial_Q.csv`](financial_Q.csv) holds six quarterly US series from 1983Q4 to 2019Q4.
[`make_data.m`](make_data.m) builds it from FRED and FRED-MD (McCracken and Ng 2016).

| Series | Units |
|---|---|
| Real GDP and the GDP deflator | 100 times the log |
| 3-month Treasury bill rate | percent |
| Real gross private domestic investment | 100 times the log |
| S&P 500 index divided by the GDP deflator | 100 times the log, zero in 1983Q4 |
| Baa corporate bond yield less the federal funds rate | percentage points |

The bill rate, the S&P 500 and the spread are averages over the quarter. As in the paper, the
S&P 500 is then divided by the GDP deflator. The first five quarters serve as initial values, so
the likelihood starts in 1985Q1, as in the paper. Furlanetto, Ravazzolo and Sarferaz (2019) use
data to 2013Q2, and their output series is real GNP before 1991. The data here use real GDP
throughout and end in 2019, before the pandemic. Running `make_data.m` again downloads the current
vintage, so the results change.

## The Responses to a Financial Shock

The responses in Figure 1 have the features that Furlanetto, Ravazzolo and Sarferaz (2019)
describe. Output rises in a hump and prices rise a little. Investment and stock prices rise
persistently, and the spread falls. GDP rises by 0.14 percent on impact and by 0.28 percent after
four quarters. Its 90 percent credible band excludes zero on impact and in the next two quarters.
Investment rises by 1.67 percent after three quarters, and the ratio of investment to output by
1.41 percent. The band of investment excludes zero through the sixth quarter after the shock. The
real S&P 500 rises by 2.46 percent on impact, with a band from 0.39 to 4.55 percent, and by 2.77
percent after four quarters.

The deflator rises by 0.12 percent after eight quarters, and the bill rate by 0.18 percentage
points after two to four. The spread, which is unrestricted, falls by 0.16 percentage points on
impact and by 0.23 after three quarters. Its band excludes zero four to six quarters after the
shock.

## How Much of the Variation Financial Shocks Explain

*Table 2: Share of the forecast error variance due to the financial shock, in percent, at the
horizons of Table 2 of the paper. Each entry is the posterior median with the 90 percent credible
band.*

| Variable | 1 quarter ahead | 5 quarters ahead | 20 quarters ahead |
|---|---|---|---|
| GDP | 9.3 [0.1, 52.8] | 13.4 [0.4, 54.3] | 9.9 [0.7, 47.3] |
| Deflator | 7.5 [0.1, 53.5] | 13.2 [0.8, 58.2] | 13.4 [1.5, 53.9] |
| Bill rate | 14.9 [0.1, 66.0] | 17.1 [0.5, 63.8] | 16.5 [1.6, 55.9] |
| Investment | 21.9 [1.0, 70.1] | 28.8 [3.7, 67.4] | 21.2 [3.5, 55.5] |
| Real S&P 500 | 21.5 [0.6, 69.6] | 21.8 [0.9, 64.5] | 23.4 [1.9, 61.2] |
| Spread | 15.7 [0.2, 70.8] | 19.4 [1.1, 65.9] | 20.0 [2.3, 59.6] |

The bands are wide because many impact matrices satisfy the restrictions. Supply shocks account
for the largest share of the variance of GDP, 33.5 percent five quarters ahead and 38.1 percent at
20 quarters.

Furlanetto, Ravazzolo and Sarferaz (2019) report larger shares for the financial shock: five
quarters ahead, 29 percent for GDP and 44 percent for investment. The difference is mainly due to
how the shares are computed. They use the median responses, and we take the median of the shares
over the draws.

[How Does Recursive Identification Work in a Structural VAR?](../recursive_identification/)
identifies a shock to the excess bond premium by a timing assumption. Two years ahead, that shock
accounts for 14 percent of the forecast error variance of GDP and 28 percent of that of business
investment. The shares of the financial shock are similar, 13 percent for GDP and 27 percent for
total investment. Here the credible bands are more than twice as wide, because the sign
restrictions admit many impact matrices and the recursive order only one.

## Applying the Method to Your Data

[`your_data.m`](your_data.m) runs the same analysis on any csv. The settings block holds the
columns, the signs of the impact responses and the ranking restrictions:

```matlab
cols    = ["GDPC1" "GDPDEF" "TB3MS" "GPDIC1" "SP500" "BAAFFM"];
shock   = ["supply" "demand" "monetary" "investment" "financial"];
S       = [ 1 -1 NaN NaN  1 NaN;         % one row per shock, one entry per column: the sign of
            1  1   1 NaN NaN NaN;        % its impact response, +1 or -1, or NaN for free
            1  1  -1 NaN NaN NaN;
            1  1   1 NaN  -1 NaN;
            1  1   1 NaN   1 NaN]';      % transposed: S has one column per shock
Rineq   = [-1 0 0 1 0 0; 1 0 0 -1 0 0; 1 0 0 -1 0 0];   % ranking restrictions: row j times the
Ridx    = [2; 4; 5];     % impact column of shock Ridx(j) must be negative; [] for none
```

The script prints the acceptance rate, the responses to the shock `plotshock` and its variance
shares, and plots the responses. It writes the responses to every identified shock to `outdir`,
which defaults to `tempdir`. Its defaults are the VAR of this page with 100 accepted draws, and
they take about half a minute. Each restriction lowers the acceptance rate, and the search stops
after `maxcand` candidates. For a large VAR with many restrictions, see [Can I Use Many Sign
Restrictions in My Large VAR?](../sign_restrictions/)

## How We Check It

`build.m` asserts four checks. The impact matrices reproduce the error covariance matrices to
within 2.8e-14. The responses of `bvar.structural.irf_redu` equal those of the VAR run forward
from each shock to within 1.6e-15, and the variance shares sum to one. None of the 1,000 accepted
draws breaks a restriction of Table 1. The unit test `test_var_ncp` checks the draws of
`bvar.models.var_ncp`.

The edges of the credible bands are estimated from 1,000 draws. `build.m` therefore resamples the
draws 1,000 times, and this page says that a band excludes zero in a quarter only if it does so in
at least 95 percent of the resamples.

## Reproducing the Results

To reproduce all results on this page, open the build script and click Run, or type in the Command
Window from the root of the repository:

```matlab
run tutorials/sign_accept_reject/build.m
```

The computation takes about five minutes using MATLAB R2025b on a computer with an Intel Core
Ultra 7 255U processor and 32 GB of RAM. The script prints every number on this page and saves the
figure in the same folder.

## References

Chan, J. C. C. (2022). Asymmetric Conjugate Priors for Large Bayesian VARs. *Quantitative
Economics*, 13(3): 1145-1169. [doi:10.3982/QE1381](https://doi.org/10.3982/QE1381)

Furlanetto, F., Ravazzolo, F. and Sarferaz, S. (2019). Identification of Financial Factors in
Economic Fluctuations. *Economic Journal*, 129(617): 311-337.
[doi:10.1111/ecoj.12520](https://doi.org/10.1111/ecoj.12520)

McCracken, M. W. and Ng, S. (2016). FRED-MD: A Monthly Database for Macroeconomic Research.
*Journal of Business and Economic Statistics*, 34(4): 574-589.
[doi:10.1080/07350015.2015.1086655](https://doi.org/10.1080/07350015.2015.1086655)

Rubio-Ramírez, J. F., Waggoner, D. F. and Zha, T. (2010). Structural Vector Autoregressions:
Theory of Identification and Algorithms for Inference. *Review of Economic Studies*, 77(2):
665-696. [doi:10.1111/j.1467-937X.2009.00578.x](https://doi.org/10.1111/j.1467-937X.2009.00578.x)
