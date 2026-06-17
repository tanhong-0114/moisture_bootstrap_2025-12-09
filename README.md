## 📖 Master's Thesis
My full master's thesis, titled **"The associations between soil properties and aphid abundance in soybean agroecosystem"**, is officially published and available for download here:
* [NTU Theses and Dissertations Repository (臺灣大學碩博士論文典藏系統)](http://hdl.handle.net/2462/NTU202600178)
* **Permanent DOI**: [https://doi.org/10.6342/NTU202600178](https://doi.org/10.6342/NTU202600178)

# 🌲 Bootstrap Robustness Profile for Soil Moisture Associations (圖五)

This repository hosts the advanced resampling framework and `ggplot2` forest plot pipeline used to validate the biostatistical limits of **Soybean Aphid Abundance vs. Soil Moisture Indices** across various temporal lags (**Daily, Prev. 1-D, 3-D, 5-D, and 7-D Means**). 

The pipeline uses non-parametric bootstrapping to compute robust confidence intervals for raw correlations and partial correlation residuals.

---

## 📌 Statistical Framework & Optimization

### 🔹 2,000-Iteration BCa Bootstrap
Instead of relying on standard asymptotic assumptions, this script executes **$R = 2,000$ bootstrap replications** paired with **BCa (Bias-Corrected and Accelerated) Non-Parametric Confidence Intervals** via the `boot` and `boot.ci` libraries. BCa accounts for both skewness and bias in the resampling distribution of correlation coefficients ($r$).

### 🔹 Prevention of Level-Deficiency Bugs
A major technical highlight within the customized `boot_cor_stats_mois_FIXED` function is the integration of sub-level controls:
```r
d_raw$week_f <- droplevels(factor(d_raw$week))
d_raw$MAP_f <- droplevels(factor(d_raw$MAP))
