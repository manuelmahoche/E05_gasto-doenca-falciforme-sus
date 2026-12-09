# =============================================================================
# E05 - Doença falciforme: gasto do SUS com internações (SIH)
# 00_config.R - caminhos, pacotes e funções auxiliares
# =============================================================================

# Raiz do projeto: no Windows do Ministério fica em OneDrive/02_Research_Projects.
# Pode ser sobreposta pela variável de ambiente E05_ROOT.
RAIZ <- Sys.getenv(
  "E05_ROOT",
  unset = "."
)
DIR_DATASUS <- Sys.getenv("DATASUS_DIR", unset = "D:/Data_all/2.DataSus")

D_RAW  <- file.path(RAIZ, "1.data", "raw")
D_PROC <- file.path(RAIZ, "1.data", "processed")
O_TAB  <- file.path(RAIZ, "3.output", "tables")
O_FIG  <- file.path(RAIZ, "3.output", "figures")
O_MOD  <- file.path(RAIZ, "3.output", "models")
O_LOG  <- file.path(RAIZ, "3.output", "logs")
for (d in c(D_RAW, D_PROC, O_TAB, O_FIG, O_MOD, O_LOG)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

if (.Platform$OS.type == "unix") invisible(Sys.setlocale("LC_CTYPE", "C.UTF-8"))

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(readr)
  library(lme4); library(marginaleffects); library(quantreg)
  library(mice); library(splines); library(broom.mixed)
})

set.seed(20261119)
ANOS_ANALISE <- 2015:2025   # anos completos; 2026 (jan-jul) fica fora das análises principais

# Leitura de parquet: usa arrow se existir; caso contrário lê a cópia .csv
ler_pq <- function(caminho) {
  if (requireNamespace("arrow", quietly = TRUE)) {
    as.data.frame(arrow::read_parquet(caminho))
  } else {
    readr::read_csv(sub("\\.parquet$", ".csv", caminho), col_types = readr::cols(.default = "c"),
                    show_col_types = FALSE, progress = FALSE)
  }
}

# Região a partir do 1º dígito do código IBGE do município
regiao_ibge <- function(cod) {
  r <- substr(as.character(cod), 1, 1)
  factor(dplyr::recode(r, "1" = "Norte", "2" = "Nordeste", "3" = "Sudeste", "4" = "Sul", "5" = "Centro-Oeste",
                       .default = NA_character_),
         levels = c("Sudeste", "Nordeste", "Norte", "Sul", "Centro-Oeste"))
}

# Natureza jurídica (CONCLA): 1xxx administração pública; 2xxx empresarial; 3xxx sem fins lucrativos
nat_jur_grupo <- function(x) {
  x <- as.character(x)
  dplyr::case_when(
    is.na(x) ~ NA_character_,
    grepl("^1", x) | grepl("Órgão Público|Autarquia|Fundação (Estadual|Municipal|Federal)|Fundo Público|Associação Pública|Empresa Pública|Economia Mista", x) ~ "Público",
    grepl("^3", x) | grepl("Associação Privada|Fundação Privada|Serviço Social|Sindical", x) ~ "Privado sem fins lucrativos",
    TRUE ~ "Privado com fins lucrativos"
  )
}

# Mediana de odds ratio (MOR) a partir da variância do intercepto aleatório
mor <- function(v) exp(sqrt(2 * v) * qnorm(0.75))
icc_logit <- function(v) v / (v + pi^2 / 3)

# Padronização marginal (g-computation) para modelos glmmTMB, com efeito aleatório = 0.
# Cada indivíduo recebe cada nível de `var`; média das probabilidades previstas.
# IC95% por simulação dos coeficientes fixos ~ N(beta, V) (nsim sorteios).
gcomp <- function(m, data, var, by = NULL, nsim = 500, invlink = plogis, escala = 100) {
  ff <- lme4::nobars(formula(m))
  ff <- update(ff, NULL ~ .)
  beta <- glmmTMB::fixef(m)$cond; V <- vcov(m)$cond
  B <- MASS::mvrnorm(nsim, beta, V)
  niveis <- levels(data[[var]])
  vf <- intersect(all.vars(ff), names(data)); vf <- vf[sapply(data[vf], is.factor)]
  xl <- lapply(data[vf], levels)
  grupos <- if (is.null(by)) list(tudo = seq_len(nrow(data))) else split(seq_len(nrow(data)), data[[by]], drop = TRUE)
  res <- list()
  for (g in names(grupos)) {
    d <- data[grupos[[g]], , drop = FALSE]
    sims <- sapply(niveis, function(l) {
      d[[var]] <- factor(l, levels = niveis)
      X <- model.matrix(ff, model.frame(ff, d, xlev = xl))
      X <- X[, names(beta), drop = FALSE]
      c(est = mean(invlink(X %*% beta)), apply(B, 1, function(b) mean(invlink(X %*% b))))
    })
    est <- sims[1, ]; dr <- sims[-1, , drop = FALSE]
    res[[g]] <- bind_rows(
      tibble(grupo = g, tipo = "risco", nivel = niveis, estimate = escala * est,
             conf.low = escala * apply(dr, 2, quantile, .025), conf.high = escala * apply(dr, 2, quantile, .975)),
      tibble(grupo = g, tipo = "diferenca_vs_ref", nivel = niveis[-1],
             estimate = escala * (est[-1] - est[1]),
             conf.low = escala * apply(dr[, -1, drop = FALSE] - dr[, 1], 2, quantile, .025),
             conf.high = escala * apply(dr[, -1, drop = FALSE] - dr[, 1], 2, quantile, .975)))
  }
  bind_rows(res)
}

salvar_tab <- function(df, nome) readr::write_csv(df, file.path(O_TAB, paste0(nome, ".csv")))
fmt <- function(x, d = 2) formatC(x, format = "f", digits = d, big.mark = ".", decimal.mark = ",")
