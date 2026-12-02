# Cn-chart
Multivariate Control Chart using Copulas 

This repository is related to the proposed methodology $C_n$-Chart, which proposes a new control chart based on the combination of marginal densities with a copula density for multivariate tolerance region estimation.

This study proposes a purely data-driven alternative to a traditional control tolerance region that also generalizes to the multidimensional setting ($d \geq 2$). The developed methodology adopted the joint distribution estimated by combining the process marginal distributions linked with a copula function. This approach allows visual change detection, e.g., in the process mean vector in multivariate contexts; although the application of the $c_n$ multivariate control chart (or simply, $C_n$-Chart) is not restricted to only two-dimensional problems, its result will always be a projection on a two-dimensional (2D) graph. 

## Tolerance region and alarm rule

Consider, as the tolerance region, the level set of the density $h$ with prespecified probability content $1-\alpha$, $`\lbrace \boldsymbol{x} \in \mathbb{R}^{d} \mid h(\boldsymbol{x}) \geq c_{\alpha} \rbrace`$ (hereafter, simply $`\lbrace h(\boldsymbol{x}) \geq c_{\alpha} \rbrace`$). Since $h$ is unknown, it is replaced by a plug-in estimator $`\hat{h}_n`$. Therefore, an "out-of-control" alarm is triggered whenever $`\boldsymbol{X}_{n+k} \notin \lbrace \hat{h}_n(\boldsymbol{x}) \geq \hat{c}_n \rbrace`$, for $k \geq 1$, so that, while the process is in control, a false alarm occurs with probability approximately $\alpha$, where $`\hat{c}_n`$ is the estimated value of $`c_{\alpha}`$ satisfying (Verdier, 2013):

```math
\int_{\lbrace \hat{h}_n(\boldsymbol{x}) \geq \hat{c}_n \rbrace} \hat{h}_n(\boldsymbol{x}) \, d\boldsymbol{x} = 1 - \alpha .
```

In other words, $`\hat{c}_n`$ is the $\alpha$-th quantile of the random variable $`\hat{h}_n(\boldsymbol{X})`$, with $`\boldsymbol{X} \sim \hat{h}_n`$, and its run-length theory derived from the proposed $C_n$-Chart. For instance, the brass-steel thermostats monitoring results:

<img width="2947" height="2248" alt="Cn-chart2" src="https://github.com/user-attachments/assets/27877d85-47c5-49b9-a3bb-ab3d80befa23" />


The R script associated with the SUPPLEMENTARY MATERIAL (Regression Extensions) includes two case studies: 

      (i) water quality control, measuring the relationship between the potential of hydrogen (pH) levels and the phosphate (PO4) concentration; File water1.csv is related to a water quality test and consists of 30 observations (Phase I), and water2.csv contains 25 observations (Phase II).

      (ii) brass-steel thermostats monitoring, considering three response variables: deflection, curvature, and resistivity; File bimetal1.csv is a data set that has 28 records (Phase I), and bimetal2.csv contains 28 records (Phase II). 
      
The `script_copula.R` is related to the Water Quality Control Case, and the `script_copula2.R` to the Brass-Steel Thermostat Monitoring study.

** Verdier, G. (2013), “Application of Copulas to Multivariate Control Charts,” Journal of Statistical Planning and Inference,143, 2151–2159.
