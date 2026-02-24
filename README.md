# microarrayGLM

Lightweight R package for gene-wise generalized linear modeling (GLM)  
in microarray expression data with parametric filtering.

---

## Overview

`microarrayGLM` provides:

- Intensity-based gene filtering  
- Variance-based gene selection  
- Gene-by-gene binomial GLM  
- Gene-by-gene multinomial GLM  
- FDR adjustment (Benjamini-Hochberg)  
- Robust intersection of significant genes  
- Simulated reproducible example dataset  

This package is designed for reproducible statistical workflows  
and educational applications in differential expression analysis.

---

## Installation

Install the development version from GitHub:

```r
# install.packages("devtools")
devtools::install_github("javieramaldonado/microarrayGLM")
```

---

## Example

```r
library(microarrayGLM)

# Load example dataset
data(microarray_example)

# Run binomial GLM workflow
res <- run_microarray_glm(
  expr_matrix = microarray_example$expr_matrix,
  group = microarray_example$group_bin,
  model_type = "binomial",
  intensity_cut = 5,
  prop_muestras = 0.5,
  top_var = 50
)

# View results
head(res$results)
```

---

## Workflow

The function `run_microarray_glm()` performs:

1. Gene filtering by intensity threshold  
2. Filtering by minimum proportion of expressed samples  
3. Selection of top variable genes  
4. Gene-wise GLM fitting (binomial or multinomial)  
5. Multiple testing correction using Benjamini-Hochberg FDR  

---

## Output

The function returns a list containing:

- `filtered_matrix`: Filtered expression matrix  
- `results`: Data frame with coefficients, p-values, and adjusted p-values  

---

## License

MIT License

---

## Author

Javiera Maldonado  


