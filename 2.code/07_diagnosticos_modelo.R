# 07_diagnosticos_modelo.R - diagnóstico do GLMM gama (modelo A), família alternativa (Tweedie) e imputação múltipla de raça/cor
source(file.path(Sys.getenv("E05_ROOT", "."), "2.code", "00_config.R"))
library(DHARMa)
sink(file.path(O_LOG, "07_diagnosticos_modelo.log"), split = TRUE)
b <- readRDS(file.path(D_PROC, "sih_df_gasto.rds")) |>
  filter(!is.na(nat_grupo), !is.na(hosp_porte)) |>
  mutate(ano_f = factor(ano), CNES = factor(CNES), log_perm = log1p(dias_perm))
cc <- b |> filter(!is.na(raca4)) |> droplevels()
fA <- val_tot_r ~ raca4 + ns(idade, df = 4) + sexo + ano_f + subcod + urgencia + desloc + regiao +
  nat_grupo + hosp_porte + hosp_tem_uti + vol_df_cat + (1 | CNES)
t0 <- Sys.time()
mA <- glmmTMB::glmmTMB(fA, data = cc, family = Gamma(link = "log")); cat("ajuste gama:", format(Sys.time() - t0), "\n")
cat("AIC gama:", AIC(mA), " BIC:", BIC(mA), "\n")
# (1) resíduos simulados
set.seed(20261121)
sr <- simulateResiduals(mA, n = 250, seed = 20261121)
tu <- testUniformity(sr, plot = FALSE); td <- testDispersion(sr, plot = FALSE); to <- testOutliers(sr, plot = FALSE)
dg <- tibble(teste = c("Uniformidade (KS)", "Dispersão", "Valores extremos"),
             estatistica = c(tu$statistic, td$statistic, to$statistic), p = c(tu$p.value, td$p.value, to$p.value))
print(dg); salvar_tab(dg, "tab21_diagnostico_residuos_dharma")
png(file.path(O_FIG, "figS_dharma_modeloA.png"), 1600, 800, res = 150); plot(sr); dev.off()
# (2) multicolinearidade
cl <- performance::check_collinearity(mA); print(cl); salvar_tab(as_tibble(as.data.frame(cl)), "tab22_colinearidade_vif")
# (3) família alternativa
t0 <- Sys.time()
mT <- try(glmmTMB::glmmTMB(fA, data = cc, family = glmmTMB::tweedie(link = "log")), silent = TRUE)
cat("ajuste tweedie:", format(Sys.time() - t0), "\n")
if (!inherits(mT, "try-error")) {
  cat("AIC tweedie:", AIC(mT), " power:", glmmTMB::sigma(mT), "\n"); print(summary(mT)$coefficients$cond[2:5, ])
  cmp <- tibble(familia = c("Gama (log)", "Tweedie (log)"), AIC = c(AIC(mA), AIC(mT)), BIC = c(BIC(mA), BIC(mT)),
                raca_parda = c(exp(fixef(mA)$cond["raca4Parda"]), exp(fixef(mT)$cond["raca4Parda"])),
                raca_preta = c(exp(fixef(mA)$cond["raca4Preta"]), exp(fixef(mT)$cond["raca4Preta"])),
                uti_hosp = c(exp(fixef(mA)$cond["hosp_tem_uti"]), exp(fixef(mT)$cond["hosp_tem_uti"])),
                vol150 = c(exp(fixef(mA)$cond["vol_df_cat>=150/ano"]), exp(fixef(mT)$cond["vol_df_cat>=150/ano"])))
  print(cmp, width = Inf); salvar_tab(cmp, "tab23_comparacao_familias")
} else cat("Tweedie falhou:", mT, "\n")
# (4) imputação múltipla de raça/cor (m = 5)
library(mice)
d <- b |> transmute(raca4, idade, sexo, ano, subcod, regiao, nat_grupo, urgencia, desloc, uti, log_perm, lv = log(val_tot_r),
                    hosp_porte, hosp_tem_uti, vol_df_cat)
ini <- mice(d, maxit = 0); me <- ini$method; me[] <- ""; me["raca4"] <- "polyreg"
pm <- ini$predictorMatrix
t0 <- Sys.time(); imp <- mice(d, m = 5, maxit = 5, method = me, predictorMatrix = pm, seed = 20261121, printFlag = FALSE)
cat("mice:", format(Sys.time() - t0), "\n")
fits <- lapply(1:5, function(i) { di <- b; di$raca4 <- complete(imp, i)$raca4
  m <- glmmTMB::glmmTMB(fA, data = di, family = Gamma(link = "log"))
  s <- summary(m)$coefficients$cond; s[grepl("raca4", rownames(s)), 1:2, drop = FALSE] })
nm <- rownames(fits[[1]]); Q <- sapply(fits, function(x) x[, 1]); U <- sapply(fits, function(x) x[, 2]^2)
qb <- rowMeans(Q); ub <- rowMeans(U); bv <- apply(Q, 1, var); tv <- ub + (1 + 1/5) * bv; se <- sqrt(tv)
mi <- tibble(term = nm, razao = exp(qb), lo = exp(qb - 1.96 * se), hi = exp(qb + 1.96 * se))
print(mi); salvar_tab(mi, "tab24_imputacao_multipla_raca")
sink()
