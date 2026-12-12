# =============================================================================
# 04_determinantes.R - fatores associados ao gasto real por internação
#   Teste de Park modificado para a família do GLM
#   Principal: GLM gama, ligação log, intercepto aleatório de hospital (glmmTMB)
#     Modelo A (diferença total) e Modelo B (+ UTI e permanência: parte que passa por elas)
#   Sensibilidade: GLM gama marginal com EP robustos por hospital; regressão quantílica (mediana)
# =============================================================================
source(file.path(Sys.getenv("E05_ROOT", "."), "2.code", "00_config.R"))
library(sandwich); library(lmtest)
sink(file.path(O_LOG, "04_determinantes.log"), split = TRUE)
b <- readRDS(file.path(D_PROC, "sih_df_gasto.rds")) |>
  filter(!is.na(nat_grupo), !is.na(hosp_porte)) |>
  mutate(ano_f = factor(ano), CNES = factor(CNES), log_perm = log1p(dias_perm),
         raca5 = forcats::fct_na_value_to_level(raca4, "Ignorada"))
cc <- b |> filter(!is.na(raca4)) |> droplevels()

# Teste de Park modificado (GLM gama sem efeito aleatório)
fx <- val_tot_r ~ raca4 + ns(idade, df = 4) + sexo + ano_f + subcod + urgencia + desloc + regiao +
  nat_grupo + hosp_porte + hosp_tem_uti + vol_df_cat
g0 <- glm(fx, family = Gamma(link = "log"), data = cc)
park <- lm(log((cc$val_tot_r - fitted(g0))^2) ~ log(fitted(g0)))
tab_park <- tibble(lambda = coef(park)[2], lo = confint(park)[2, 1], hi = confint(park)[2, 2],
                   leitura = "≈1 Poisson; ≈2 gama; ≈3 inverso-gaussiano")
print(tab_park); salvar_tab(tab_park, "tab07_teste_park")

fA <- update(fx, . ~ . + (1 | CNES))
fB <- update(fA, . ~ . + uti + log_perm)
mA <- glmmTMB::glmmTMB(fA, data = cc, family = Gamma(link = "log"))
mB <- glmmTMB::glmmTMB(fB, data = cc, family = Gamma(link = "log"))
saveRDS(list(A = mA, B = mB), file.path(O_MOD, "glmm_gama_A_B.rds"))
tab_rm <- bind_rows(
  broom.mixed::tidy(mA, effects = "fixed", conf.int = TRUE, exponentiate = TRUE) |> mutate(modelo = "A"),
  broom.mixed::tidy(mB, effects = "fixed", conf.int = TRUE, exponentiate = TRUE) |> mutate(modelo = "B")) |>
  filter(!grepl("Intercept|ns\\(idade|ano_f", term)) |> select(modelo, term, estimate, conf.low, conf.high, p.value)
salvar_tab(tab_rm, "tab08_razao_medias_glmm_gama"); print(tab_rm, n = 80)
vh <- sapply(list(A = mA, B = mB), function(m) as.numeric(glmmTMB::VarCorr(m)$cond$CNES[1]))
salvar_tab(tibble(modelo = names(vh), var_hosp = vh, razao_mediana_hosp = exp(sqrt(2 * vh) * qnorm(.75))), "tab08b_variancia_hospital")
print(vh)

# Gasto médio ajustado por raça/cor e por volume do hospital (g-computation, R$ de 2025)
pr_raca <- gcomp(mA, cc, "raca4", nsim = 500, invlink = exp, escala = 1)
pr_vol  <- gcomp(mA, cc, "vol_df_cat", nsim = 500, invlink = exp, escala = 1)
pr_nat  <- gcomp(mA, cc, "nat_grupo", nsim = 500, invlink = exp, escala = 1)
salvar_tab(bind_rows(pr_raca |> mutate(var = "raca4"), pr_vol |> mutate(var = "vol_df_cat"), pr_nat |> mutate(var = "nat_grupo")),
           "tab09_gasto_ajustado_gcomp")
print(pr_raca); print(pr_vol); print(pr_nat)

# Sensibilidade 1: raça/cor ignorada como categoria (todas as AIH)
mA6 <- glmmTMB::glmmTMB(update(fA, . ~ . - raca4 + raca5), data = b, family = Gamma(link = "log"))
s1 <- broom.mixed::tidy(mA6, effects = "fixed", conf.int = TRUE, exponentiate = TRUE) |> filter(grepl("raca5", term)) |>
  mutate(analise = "Ignorada como categoria (GLMM gama)")
# Sensibilidade 2: GLM gama sem efeito aleatório (média populacional), EP robustos por hospital.
# (O inverso-gaussiano, sugerido pelo lambda de Park, não convergiu nesta base.)
ct <- coeftest(g0, vcov = vcovCL(g0, cluster = ~ CNES))
s2 <- tibble(term = rownames(ct), estimate = exp(ct[, 1]), conf.low = exp(ct[, 1] - 1.96 * ct[, 2]),
             conf.high = exp(ct[, 1] + 1.96 * ct[, 2]), p.value = ct[, 4]) |> filter(grepl("raca4", term)) |>
  mutate(analise = "GLM gama marginal, EP robusto por hospital")
# Sensibilidade 3: mediana (regressão quantílica), diferença em R$
qr <- rq(update(fx, . ~ . - hosp_porte), tau = .5, data = cc)
sq <- summary(qr, se = "nid"); co <- as.data.frame(sq$coefficients); co$term <- rownames(co)
s3 <- tibble(term = co$term, estimate = co$Value, conf.low = co$Value - 1.96 * co$`Std. Error`,
             conf.high = co$Value + 1.96 * co$`Std. Error`, p.value = co$`Pr(>|t|)`) |> filter(grepl("raca4", term)) |>
  mutate(analise = "Regressão quantílica, mediana (diferença em R$)")
tab_s <- bind_rows(s1 |> select(analise, term, estimate, conf.low, conf.high, p.value), s2, s3)
print(tab_s); salvar_tab(tab_s, "tab10_sensibilidade_raca")
sink()
