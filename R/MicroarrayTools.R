
#' Filtrado por intensidad y varianza
#' @importFrom stats var
#' @param expr_matrix Matriz normalizada (log2)
#' @param intensity_cut Umbral minimo de expresion
#' @param prop_muestras Proporcion minima de muestras
#' @param top_var Numero de genes por varianza
#'
#' @return Matriz filtrada
#' @export
filter_genes <- function(expr_matrix,
                         intensity_cut = 5,
                         prop_muestras = 0.5,
                         top_var = 3000) {
  if (nrow(expr_f) == 0)
    stop("No genes passed the intensity filter.")

  if (!is.matrix(expr_matrix))
    stop("expr_matrix debe ser una matriz")

  if (!is.numeric(expr_matrix))
    stop("expr_matrix debe ser numerica")

  keep_expr <- rowSums(expr_matrix > intensity_cut) >=
    prop_muestras * ncol(expr_matrix)

  expr_f <- expr_matrix[keep_expr, ]

  vars <- apply(expr_f, 1, var)
  keep_var <- order(vars, decreasing = TRUE)[
    seq_len(min(top_var, length(vars)))
  ]

  expr_f[keep_var, ]
}

#' GLM binomial gen a gen
#' @importFrom stats glm binomial p.adjust
#' @param expr_matrix Matriz filtrada
#' @param group_bin Factor binario
#' @param link Funcion de enlace
#'
#' @return Data.frame resultados
#' @export
fit_binomial_glm <- function(expr_matrix,
                             group_bin,
                             link = "logit") {
  group_bin <- as.factor(group_bin)

  if (length(unique(group_bin)) != 2)
    stop("group_bin debe tener exactamente 2 niveles")

  y <- as.numeric(group_bin == levels(group_bin)[2])

  ajustar_glm <- function(x) {

    fit <- tryCatch(
      glm(y ~ x, family = binomial(link = link)),
      error = function(e) NULL
    )

    if (is.null(fit)) return(c(beta = NA, pval = NA))

    s <- summary(fit)$coefficients
    if (!"x" %in% rownames(s)) return(c(beta = NA, pval = NA))

    c(
      beta = s["x", "Estimate"],
      pval = s["x", "Pr(>|z|)"]
    )
  }

  res <- t(apply(expr_matrix, 1, ajustar_glm))
  res <- as.data.frame(res)

  res$p_adj <- p.adjust(res$pval, method = "BH")
  res$gene <- rownames(expr_matrix)
  res$modelo <- link

  res$n_group1 <- sum(y == 0)
  res$n_group2 <- sum(y == 1)

  res
}

#' Modelo multinomial gen a gen
#' @importFrom stats p.adjust pnorm
#' @param expr_matrix Matriz filtrada
#' @param group_multi Factor multinivel
#'
#' @return Data.frame resultados
#' @export
fit_multinomial_glm <- function(expr_matrix, group_multi) {

  group_multi <- as.factor(group_multi)

  if (!requireNamespace("nnet", quietly = TRUE)) {
    stop("Package 'nnet' requerido.")
  }

  if (length(unique(group_multi)) < 3)
    stop("group_multi debe tener al menos 3 niveles")

  ajustar_multi <- function(gen) {

    x <- as.numeric(scale(gen))

    modelo <- tryCatch(
      nnet::multinom(group_multi ~ x, trace = FALSE),
      error = function(e) NULL
    )

    if (is.null(modelo))
      return(rep(NA, 4))

    s <- summary(modelo)

    coef_mat <- s$coefficients
    se_mat   <- s$standard.errors

    z <- coef_mat / se_mat
    p <- 2 * (1 - pnorm(abs(z)))

    c(
      beta_1 = coef_mat[1, "x"],
      p_1 = p[1, "x"],
      beta_2 = coef_mat[2, "x"],
      p_2 = p[2, "x"]
    )
  }

  res <- t(apply(expr_matrix, 1, ajustar_multi))
  res <- as.data.frame(res)

  res$p_adj_1 <- p.adjust(res$p_1, "BH")
  res$p_adj_2 <- p.adjust(res$p_2, "BH")
  res$gene <- rownames(expr_matrix)

  res
}

#' Interseccion robusta de genes significativos
#'
#' @param lista_modelos Lista de data.frames con columna gene
#' @param alpha Umbral FDR
#'
#' @return Vector genes comunes
#' @export
robust_intersection <- function(lista_modelos, alpha = 0.05) {

  genes_list <- lapply(lista_modelos, function(df) {

    p_cols <- grep("^p_adj", names(df), value = TRUE)

    if (length(p_cols) == 0)
      stop("No se encontraron columnas p_adj en el modelo.")

    sig <- apply(df[, p_cols, drop = FALSE], 1,
                 function(x) any(x < alpha, na.rm = TRUE))

    df$gene[sig]
  })

  Reduce(intersect, genes_list)
}

##' Complete microarray GLM workflow
#'
#' Performs filtering and gene-wise GLM modeling.
#'
#' @param expr_matrix Numeric expression matrix (genes x samples).
#' @param group Factor indicating sample groups.
#' @param model_type Character string: "binomial" or "multinomial".
#' @param intensity_cut Minimum expression threshold.
#' @param prop_muestras Minimum proportion of samples above threshold.
#' @param top_var Number of genes selected by variance.
#'
#' @return A list containing:
#' \describe{
#'   \item{filtered_matrix}{Filtered expression matrix}
#'   \item{results}{GLM results table}
#' }
#'
#' @export

run_microarray_glm <- function(expr_matrix,
                               group,
                               model_type = c("binomial", "multinomial"),
                               intensity_cut = 5,
                               prop_muestras = 0.5,
                               top_var = 3000) {

  model_type <- match.arg(model_type)

  filtered <- filter_genes(expr_matrix,
                           intensity_cut = intensity_cut,
                           prop_muestras = prop_muestras,
                           top_var = top_var)

    if (model_type == "binomial") {
      results <- fit_binomial_glm(filtered, group)
    } else {
      results <- fit_multinomial_glm(filtered, group)
    }

    list(
      filtered_matrix = filtered,
      results = results
    )
}





