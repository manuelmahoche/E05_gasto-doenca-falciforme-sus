# v06.R - convergência dos modelos gama e Tweedie (modelo A), deflação mensal pelo IPCA
# Uso: como v01-v05, numa cópia do projeto (ver LEIA-ME.txt), depois de 2.code/01_preparar_dados.R:
#   E05_ROOT=/caminho/da/copia Rscript 2.code/verificacao/v06.R
# Demora: o ajuste gama leva poucos minutos; o Tweedie, bastante mais.
source(file.path(Sys.getenv("E05_ROOT", "."), "2.code", "00_config.R"))
b <- readRDS(file.path(D_PROC, "sih_df_gasto.rds")) |>
  filter(!is.na(nat_grupo), !is.na(hosp_porte)) |>
  mutate(ano_f = factor(ano), CNES = factor(CNES), log_perm = log1p(dias_perm))
cc <- b |> filter(!is.na(raca4)) |> droplevels()
fA <- val_tot_r ~ raca4 + ns(idade, df = 4) + sexo + ano_f + subcod + urgencia + desloc + regiao +
  nat_grupo + hosp_porte + hosp_tem_uti + vol_df_cat + (1 | CNES)
for (f in list(Gamma(link = "log"), glmmTMB::tweedie(link = "log"))) {
  m <- glmmTMB::glmmTMB(fA, data = cc, family = f)
  cat("FAMILY", f$family, "N", nrow(cc), "AIC", AIC(m), "conv", m$fit$convergence, m$fit$message,
      "iter", m$fit$iterations, "evals", m$fit$evaluations[1], "pdHess", m$sdr$pdHess, "\n")
  print(exp(glmmTMB::fixef(m)$cond[c("raca4Parda", "raca4Preta", "hosp_tem_uti", "vol_df_cat>=150/ano")]))
}
