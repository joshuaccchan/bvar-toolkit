# Tutorials

Each tutorial takes a question that arises in applied work with Bayesian VARs and answers it
using real macroeconomic data. It explains the methods in the papers linked below and
illustrates how the modeling choices affect the results.

Each tutorial comes with two main MATLAB scripts. Run `build.m` to reproduce every number and
figure on the page, or use `your_data.m` to apply the methods to your own data.

| Tutorial | Code | Paper |
|---|---|---|
| [Does the Order of the Variables Change My VAR Results?](variable_ordering/) | `bvar.models.var_sv` | [Chan, Koop and Yu (2024)](https://doi.org/10.1080/07350015.2023.2252039) |
| [How Should I Choose the Shrinkage Hyperparameters of My BVAR?](shrinkage/) | `bvar.priors.acp_opt_kappa`, `bvar.ml.acp` | [Chan (2022)](https://doi.org/10.3982/QE1381) |
| [Which Stochastic Volatility Specification Should My VAR Use?](sv_specification/) | `replications/chan2023_joe_mlvarsv`, `bvar.ml.mlvarsv_*`, `bvar.diag` | [Chan (2023a)](https://doi.org/10.1016/j.jeconom.2022.11.003) |
| [Does Modeling the Volatility Improve My Forecasts?](forecasting/) | `bvar.models.var_csv`, `bvar.models.var_sv`, `bvar.forecast.simulate` | [Carriero, Clark and Marcellino (2016)](https://doi.org/10.1080/07350015.2015.1040116); [Chan, Koop and Yu (2024)](https://doi.org/10.1080/07350015.2023.2252039) |
| [Can I Use Many Sign Restrictions in My Large VAR?](sign_restrictions/) | `bvar.structural.sign_assign`, `bvar.structural.sign_restrict`, `bvar.priors.acp_opt_kappa` | [Chan, Matthes and Yu (2026)](https://doi.org/10.3982/QE2529); [Chan (2022)](https://doi.org/10.3982/QE1381) |
| [How Do I Handle Missing and Mixed-Frequency Data in My VAR?](mixed_frequency/) | `bvar.models.mfvar_csv`, `bvar.samplers.missing_var`, `bvar.util.mm_constraint` | [Chan, Poon and Zhu (2023)](https://doi.org/10.1016/j.jeconom.2023.05.005); [Schorfheide and Song (2015)](https://doi.org/10.1080/07350015.2014.954707); [Chan (2020a)](https://doi.org/10.1080/07350015.2018.1451336) |
| [How Does Recursive Identification Work in a Structural VAR?](recursive_identification/) | `bvar.models.var_ncp`, `bvar.structural.hist_decomp` | [Gilchrist and Zakrajšek (2012)](https://doi.org/10.1257/aer.102.4.1692) |
| [How Do I Use Sign Restrictions to Identify Structural Shocks?](sign_accept_reject/) | `bvar.models.var_ncp`, `bvar.structural.qr_sign`, `bvar.structural.sign_restrict` | [Furlanetto, Ravazzolo and Sarferaz (2019)](https://doi.org/10.1111/ecoj.12520); [Rubio-Ramírez, Waggoner and Zha (2010)](https://doi.org/10.1111/j.1467-937X.2009.00578.x) |

If you use these methods in your research, please cite the relevant papers.
[`CITING.md`](../CITING.md) provides full references, BibTeX entries and links to working
papers and replication packages where available.

The tutorials of this repository and of
[statespace-toolkit](https://github.com/joshuaccchan/statespace-toolkit/tree/main/tutorials) are
listed together, grouped by topic, at [joshuachan.org/tutorials](https://joshuachan.org/tutorials/).
