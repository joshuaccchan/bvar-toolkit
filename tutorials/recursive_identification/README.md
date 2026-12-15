# How Does Recursive Identification Work in a Structural VAR?

*Code: [`build.m`](build.m) and [`your_data.m`](your_data.m), which call [`bvar.models.var_ncp`](../../core/+bvar/+models/var_ncp.m), [`bvar.structural.irf_redu`](../../core/+bvar/+structural/irf_redu.m), [`bvar.structural.fevd`](../../core/+bvar/+structural/fevd.m), [`bvar.structural.hist_decomp`](../../core/+bvar/+structural/hist_decomp.m) and [`bvar.util.shaded_band`](../../core/+bvar/+util/shaded_band.m). Method: recursive identification, as in [Gilchrist and Zakrajšek (2012)](../../CITING.md#gilchrist-and-zakrajšek-2012). Data: [`ebp_Q.csv`](ebp_Q.csv), built by [`make_data.m`](make_data.m).*

To identify a shock recursively, start with a timing assumption: which variables can respond to the shock within the quarter? This tutorial uses the US excess bond premium, the part of corporate bond spreads not explained by expected defaults. Following Gilchrist and Zakrajšek (2012), we place consumption, investment, GDP and inflation before the premium. We assume they respond to its shock only with a lag. Stock returns and interest rates come after the premium because they can respond within the quarter. For the premium shock, the order within either group does not matter.

Using quarterly US data through 2019, we show how to recover the premium shock with a Cholesky decomposition and trace its effects. We also measure its contribution to forecast uncertainty and past recessions. A one-standard-deviation shock raises the premium by 26 basis points on impact. GDP reaches its trough six quarters later, about 0.45 percent below baseline. In the Great Recession, GDP and investment fall short of the model's no-shock path. At the posterior median, premium shocks account for 57 percent of this shortfall for GDP and 64 percent for investment.

## Try It Now

Open a script in MATLAB and click Run, or type its command in the Command Window from the root of the repository:

| Command | What it produces | Time |
|---|---|---|
| `run tutorials/recursive_identification/your_data.m` | the responses to one shock identified recursively and a historical decomposition, on your own data | about ten seconds |
| `run tutorials/recursive_identification/build.m` | every number and figure on this page | about 20 seconds |
| `run tutorials/recursive_identification/make_data.m` | the data file, downloaded again from its sources | about ten seconds |

This workflow needs MATLAB with the Statistics and Machine Learning Toolbox, and `make_data.m` needs an internet connection.

![Responses to a shock to the excess bond premium](fig_responses.png)

*Figure 1: Responses to a one-standard-deviation shock to the excess bond premium over 20 quarters. The solid line is the posterior median and the shaded area the pointwise 90 percent credible band. Consumption, investment, GDP and the excess return are cumulated, as 100 times the log change of their levels. Inflation (at an annual rate), the premium and the two interest rates are in percentage points.*

## The Model and the Identification

The VAR has eight quarterly variables. In order, they are the growth of real consumption, real business investment and real GDP, GDP deflator inflation and the excess bond premium. Then come the excess return on stocks, the 10-year Treasury yield and the federal funds rate. The VAR has two lags, as in Gilchrist and Zakrajšek (2012). Its reduced-form errors $`\mathbf{u}_t`$ have covariance matrix $`\boldsymbol{\Sigma}`$, and we write them as

```math
\mathbf{u}_t = \mathbf{L}\boldsymbol{\varepsilon}_t, \qquad \mathbf{L}\mathbf{L}' = \boldsymbol{\Sigma},
```

where $`\mathbf{L}`$ is lower triangular, the Cholesky factor of $`\boldsymbol{\Sigma}`$, and the shocks $`\boldsymbol{\varepsilon}_t`$ are independent with unit variances. The premium is fifth. Its shock can move the premium, the stock return and the two interest rates within the quarter. It moves consumption, investment, GDP and inflation only from the next quarter on.

The recursive order identifies all eight shocks, and we interpret only the premium shock. The other seven change with the order within each block. The responses to the premium shock depend only on which variables come before the premium. Reversing the order of the four variables before it, and of the three after it, leaves these responses unchanged.

Consumption, investment, GDP and the deflator enter at an annual rate, 400 times their log changes. The responses of the first three are summed over the quarters and divided by 4. This gives 100 times the log change of their levels, which is close to the percent change when the change is small. The excess return is cumulated in the same way, so its response is the cumulative return. Inflation is not cumulated. As in the paper, the shock is one standard deviation.

We estimate the VAR under the natural conjugate prior and choose its shrinkage by the marginal likelihood, as [a how-to guide](../../guides/natural_conjugate_ml/) shows. The premium and the two interest rates enter in levels, so their own first lags have a prior mean of one. Gilchrist and Zakrajšek (2012) report bootstrap confidence intervals. Here we construct the credible intervals from 10,000 independent posterior draws. The chosen shrinkage $`c_1`$ is 0.0301.

## The Data

[`ebp_Q.csv`](ebp_Q.csv) holds eight quarterly US series from 1973Q1 to 2019Q4. [`make_data.m`](make_data.m) builds it from FRED, FRED-MD (McCracken and Ng 2016) and the Federal Reserve Board, which publishes the excess bond premium with the note of Favara, Gilchrist, Lewis and Zakrajšek (2016).

| Series | Units |
|---|---|
| Real consumption, real business investment and real GDP | annualized quarterly growth, percent |
| GDP deflator inflation | annualized quarterly rate, percent |
| Excess bond premium | percentage points |
| Excess stock return: the S&P 500 less the 3-month Treasury bill rate | annualized quarterly rate, percent |
| 10-year Treasury yield and federal funds rate | percent |

The premium and the interest rates are averages over the quarter. The first four quarters serve as initial values. Gilchrist and Zakrajšek (2012) use data from 1973Q1 to 2010Q3 and the CRSP stock return, which includes dividends. The data here end in 2019, before the pandemic. Running `make_data.m` again downloads the current vintage, so the results change.

## The Responses

A one-standard-deviation shock raises the premium by 0.26 percentage points, and the response is close to zero after two years. Stock prices fall at once. The cumulative excess return is 3.5 percent lower in the quarter of the shock and 5.3 percent lower after three quarters. Consumption, investment and GDP fall from the next quarter on. GDP bottoms out 0.45 percent below its path after six quarters, with a 90 percent credible band from -0.71 to -0.22. Investment falls by 2.24 percent after eight quarters, and consumption by 0.30 percent after five.

Inflation falls by 0.19 percentage points after seven quarters. The funds rate falls from the second quarter, by 0.33 points after seven quarters. The 10-year yield falls by 0.19 points after 18 quarters.

*Table 1: Share of the forecast error variance due to the premium shock, in percent. Each entry is the posterior median with the 90 percent credible band. For the variables cumulated into levels, the shares refer to the levels.*

| Variable | 4 quarters ahead | 8 quarters ahead | 20 quarters ahead |
|---|---|---|---|
| Consumption | 7.1 [2.4, 14.4] | 10.7 [2.6, 23.6] | 7.5 [1.3, 24.7] |
| Investment | 13.7 [7.2, 22.2] | 28.1 [14.7, 43.7] | 31.5 [13.7, 53.1] |
| GDP | 8.4 [3.3, 15.9] | 14.3 [4.7, 28.3] | 11.3 [2.3, 30.0] |
| Inflation | 1.7 [0.1, 6.4] | 5.2 [0.4, 16.4] | 9.8 [0.9, 27.5] |
| Excess bond premium | 87.0 [77.4, 93.7] | 83.3 [71.7, 91.6] | 79.9 [66.1, 89.6] |
| Excess return | 36.9 [24.8, 49.2] | 38.1 [22.7, 54.4] | 32.1 [13.2, 55.2] |
| 10-year yield | 3.1 [0.3, 9.8] | 4.3 [0.3, 14.7] | 8.4 [0.6, 26.7] |
| Funds rate | 2.7 [0.8, 7.2] | 8.4 [1.6, 20.7] | 13.2 [2.0, 32.5] |

Two years ahead, premium shocks account for 14 percent of the forecast error variance of GDP and 28 percent of that of investment. They account for 38 percent of that of the excess return.

## Premium Shocks in the Recessions since 1973

The historical decomposition splits each variable into a base path and the contributions of the eight shocks. The base path is the path of the VAR from the two quarters before the likelihood starts, with every shock set to zero. Figure 2 shows the part of the four-quarter growth of GDP and investment that premium shocks account for.

![The historical decomposition of GDP and investment](fig_decomposition.png)

*Figure 2: The part of the four-quarter growth of GDP and investment due to premium shocks, 1974Q4 to 2019Q4, as 100 times the log change. The solid line is the posterior median and the gray area the pointwise 90 percent credible band, over 2,000 posterior draws. The gray line is the four-quarter growth less that of the base path. The shaded columns mark NBER recessions.*

Table 2 splits the change of GDP and investment from the peak of each recession to its trough. The shortfall is the change less that of the base path. It equals the sum of the contributions of all eight shocks. The contributions include the effects of shocks before the peak.

*Table 2: The change of GDP and investment from the NBER peak to the trough, its shortfall and the part due to premium shocks. All are 100 times the log change of the level. The entries for premium shocks are the posterior median with the 90 percent credible band.*

| Recession | GDP | Shortfall | Premium shocks | Investment | Shortfall | Premium shocks |
|---|---|---|---|---|---|---|
| 1973Q4 to 1975Q1 | -3.2 | -3.2 | -0.6 [-1.2, -0.0] | -9.8 | -8.7 | -1.9 [-4.1, 0.1] |
| 1980Q1 to 1980Q3 | -2.2 | -3.7 | 0.4 [0.0, 0.8] | -4.1 | -6.3 | 1.6 [0.2, 3.2] |
| 1981Q3 to 1982Q4 | -2.5 | -6.2 | -0.2 [-1.2, 0.7] | -7.6 | -13.3 | -0.9 [-5.2, 3.5] |
| 1990Q3 to 1991Q1 | -1.4 | -2.7 | 0.5 [0.2, 0.9] | -3.6 | -5.9 | 1.3 [0.2, 2.4] |
| 2001Q1 to 2001Q4 | 0.5 | -1.5 | -0.9 [-1.9, -0.1] | -6.2 | -9.5 | -6.0 [-9.3, -3.4] |
| 2007Q4 to 2009Q2 | -3.9 | -7.8 | -4.4 [-6.5, -2.7] | -18.2 | -24.8 | -15.8 [-21.5, -10.7] |

In the Great Recession, premium shocks account for 57 percent of the shortfall of GDP, with a 90 percent credible band from 35 to 88 percent. They account for 64 percent of the shortfall of investment, with a band from 43 to 89 percent. In 2001 they account for 64 percent of the shortfall of investment. In 1980 and 1990-91 they offset part of the fall. In 1973-75 and 1981-82 they account for 22 percent or less of each shortfall.

## Applying the Method to Your Data

[`your_data.m`](your_data.m) runs the same analysis on any csv. The columns enter the VAR in the order given. The shock to the column `shock` is identified recursively, so only the set of columns before it matters. The settings block also sets the variables in levels and the variables in growth rates:

```matlab
cols    = ["PCECC96" "A008RA3Q086SBEA" "GDPC1" "GDPDEF" "EBP" "SP500" "GS10" "FEDFUNDS"];
shock   = 5;             % the column whose shock is identified: a rise in this column
lev     = [5 7 8];       % columns in levels: prior mean one on the own first lag
cum     = [1 2 3 6];     % columns in growth rates, whose responses are cumulated into levels
cumdiv  = 4;             % the cumulated responses are divided by cumdiv: 4 for quarterly growth
                         % at an annual rate, 12 for monthly, 1 for growth that is not annualized
```

The script does not transform the data, so each column enters the VAR as it is in the file. Set `cumdiv` to match the growth rates. The selected columns must have no missing values inside the sample.

The script prints the shrinkage, the responses at four horizons and the variance shares, and plots the responses. It writes the responses, the variance shares and the historical decomposition of one column to `outdir`, which defaults to `tempdir`. The decomposition is in the units of that column, quarterly growth at an annual rate under the defaults. Its defaults are the VAR of this page with 2,000 draws, and they take about ten seconds.

[How to Trace a Foreign Shock through a Small Open Economy](../../guides/soe_foreign_shock/) identifies the same shock in a VAR of US and Australian variables. It traces the shock through the Australian economy.

## How We Check It

`build.m` asserts five identities. The impact matrix reproduces the error covariance matrix to within 3.6e-15. The responses of `bvar.structural.irf_redu` equal those of the VAR run forward from each shock to within 9.0e-16. The base path and the eight contributions add up to the data to within 1.5e-12, and the variance shares sum to one. The build also reverses the order of the variables within each block. The responses to the premium shock then agree with those of the original order to within 1.8e-15. The unit test `test_var_ncp` checks the draws of `bvar.models.var_ncp`.

## Reproducing the Results

To reproduce all results on this page, open the build script and click Run, or type in the Command Window from the root of the repository:

```matlab
run tutorials/recursive_identification/build.m
```

The computation takes about 20 seconds using MATLAB R2025b on a computer with an Intel Core Ultra 7 255U processor and 32 GB of RAM. The script prints every number on this page and saves the figures in the same folder.

## References

Favara, G., Gilchrist, S., Lewis, K. F. and Zakrajšek, E. (2016). Updating the Recession Risk and the Excess Bond Premium. *FEDS Notes*, Board of Governors of the Federal Reserve System, October 2016. [doi:10.17016/2380-7172.1836](https://doi.org/10.17016/2380-7172.1836)

Gilchrist, S. and Zakrajšek, E. (2012). Credit Spreads and Business Cycle Fluctuations. *American Economic Review*, 102(4): 1692-1720. [doi:10.1257/aer.102.4.1692](https://doi.org/10.1257/aer.102.4.1692)

McCracken, M. W. and Ng, S. (2016). FRED-MD: A Monthly Database for Macroeconomic Research. *Journal of Business and Economic Statistics*, 34(4): 574-589. [doi:10.1080/07350015.2015.1086655](https://doi.org/10.1080/07350015.2015.1086655)
