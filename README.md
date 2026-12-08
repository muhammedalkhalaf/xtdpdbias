# xtdpdbias

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24960377.svg)](https://doi.org/10.5281/zenodo.24960377)

Bias-corrected and likelihood-based estimators for dynamic panel data
models with fixed effects and a short time dimension:

| Function | Estimator |
|---|---|
| `xtlsdvc()` | Bias-corrected LSDV (Kiviet 1995; Bun and Kiviet 2003; Bruno 2005) |
| `xtdpdbc()` | Bias-corrected method of moments (Breitung, Kripfganz and Hayakawa 2022) |
| `xtdpdqml()` | Quasi-maximum likelihood (Bhargava and Sargan 1983; Hsiao, Pesaran and Tahmiscioglu 2002) |
| `xtspj()` | Split-panel jackknife (Dhaene and Jochmans 2015; Sun and Dhaene 2019) |

```r
library(xtdpdbias)
data(abdata)
xtlsdvc(n ~ w + k, abdata, index = c("id", "year"), initial = "ab", bias = 3)
xtdpdbc(n ~ w + k, abdata, index = c("id", "year"), vce = "robust")
xtdpdqml(n ~ w + k, abdata, index = c("id", "year"))
```
