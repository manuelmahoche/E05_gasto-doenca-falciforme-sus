# =============================================================================
# 05_territorio_concentracao.R
#   (a) Gasto por UF e contribuição de cada região/UF para o aumento do gasto
#   (b) Modelo C: GLMM gama com novos preditores e níveis cruzados
#       (1|CNES) + (1|região de saúde) + (1|UF); razões de gasto por UF
#   (c) Concentração do gasto entre pseudo-pessoas (curva de Lorenz, Gini, top 1/5/10%)
# =============================================================================
source(file.path(Sys.getenv("E05_ROOT", "."), "2.code", "00_config.R"))
sink(file.path(O_LOG, "05_territorio_concentracao.log"), split = TRUE)
b <- readRDS(file.path(D_PROC, "sih_df_gasto.rds"))
siglas <- c("11"="RO","12"="AC","13"="AM","14"="RR","15"="PA","16"="AP","17"="TO","21"="MA","22"="PI","23"="CE",
            "24"="RN","25"="PB","26"="PE","27"="AL","28"="SE","29"="BA","31"="MG","32"="ES","33"="RJ","35"="SP",
            "41"="PR","42"="SC","43"="RS","50"="MS","51"="MT","52"="GO","53"="DF")

# (a) UF
uf <- b |> group_by(uf_res) |>
  summarise(internacoes = n(), gasto_real = sum(val_tot_r), medio = mean(val_tot_r), mediano = median(val_tot_r),
            pct_uti = 100 * mean(uti), pct_fora_uf = 100 * mean(fora_uf, na.rm = TRUE), .groups = "drop") |>
  mutate(sigla = siglas[uf_res], pct_gasto = 100 * gasto_real / sum(gasto_real)) |> arrange(desc(gasto_real))
salvar_tab(uf, "tab11_gasto_por_uf"); print(uf, n = 30)

contrib <- function(var) {
  b |> mutate(per = case_when(ano %in% 2015:2016 ~ "P0", ano %in% 2024:2025 ~ "P1")) |> filter(!is.na(per)) |>
    group_by(grupo = .data[[var]], per) |> summarise(g = sum(val_tot_r) / 2, n = n() / 2, .groups = "drop") |>
    pivot_wider(names_from = per, values_from = c(g, n), values_fill = 0) |>
    mutate(delta = g_P1 - g_P0, pct_do_aumento = 100 * delta / sum(delta), var_n_pct = 100 * (n_P1 / n_P0 - 1)) |>
    arrange(desc(delta))
}
salvar_tab(contrib("regiao"), "tab12_contribuicao_regiao_aumento")
cu <- contrib("uf_res") |> mutate(sigla = siglas[grupo]); salvar_tab(cu, "tab12b_contribuicao_uf_aumento")
print(contrib("regiao")); print(cu |> slice_head(n = 8))

# (b) Modelo C
d <- b |> filter(!is.na(raca4), !is.na(nat_grupo), !is.na(hosp_porte), !is.na(dist_cat), !is.na(reg_saude)) |>
  mutate(ano_f = factor(ano), CNES = factor(CNES), reg_saude = factor(reg_saude), uf_res = factor(uf_res),
         gestao = droplevels(gestao))
fC <- val_tot_r ~ raca4 + ns(idade, df = 4) + sexo + ano_f + subcod + urgencia + int_prev_cat + estacao + dist_cat +
  fora_uf + dx_sec_algum + dx_sec_resp + dx_sec_infec + nat_grupo + hosp_porte + hosp_tem_uti + vol_df_cat +
  hosp_altacomp + gestao + (1 | CNES) + (1 | reg_saude) + (1 | uf_res)
mC <- glmmTMB::glmmTMB(fC, data = d, family = Gamma(link = "log"),
                       control = glmmTMB::glmmTMBControl(optCtrl = list(iter.max = 1e4, eval.max = 1e4)))
saveRDS(mC, file.path(O_MOD, "glmm_gama_C_territorio.rds"))
tC <- broom.mixed::tidy(mC, effects = "fixed", conf.int = TRUE, exponentiate = TRUE) |>
  filter(!grepl("Intercept|ns\\(idade|ano_f", term)) |> select(term, estimate, conf.low, conf.high, p.value)
salvar_tab(tC, "tab13_razao_medias_modelo_C"); print(tC, n = 60)
v <- glmmTMB::VarCorr(mC)$cond; vv <- sapply(v, function(z) as.numeric(z[1]))
salvar_tab(tibble(nivel = names(vv), variancia = vv, razao_mediana = exp(sqrt(2 * vv) * qnorm(.75))), "tab13b_variancia_niveis_modelo_C")
print(vv)
re <- glmmTMB::ranef(mC, condVar = TRUE)$cond$uf_res; se <- sqrt(as.numeric(attr(re, "condVar")))
ufr <- tibble(uf_res = rownames(re), razao = exp(re[, 1]), lo = exp(re[, 1] - 1.96 * se), hi = exp(re[, 1] + 1.96 * se)) |>
  mutate(sigla = siglas[uf_res]) |> arrange(razao)
salvar_tab(ufr, "tab14_razao_gasto_uf_modelo_C"); print(ufr, n = 30)
g <- ggplot(ufr, aes(razao, reorder(sigla, razao))) + geom_vline(xintercept = 1, linetype = 2) +
  geom_pointrange(aes(xmin = lo, xmax = hi), size = .3) + scale_x_log10() +
  labs(x = "Razão do gasto por internação em relação à média nacional (modelo C)", y = NULL) + theme_minimal(base_size = 10)
ggsave(file.path(O_FIG, "fig03_razao_gasto_uf.png"), g, width = 6, height = 6.5, dpi = 300)

# (c) Concentração entre pseudo-pessoas
pp <- b |> group_by(pessoa_id) |> summarise(gasto = sum(val_tot_r), aih = n(), .groups = "drop") |> arrange(desc(gasto))
tot <- sum(pp$gasto); n <- nrow(pp)
top <- function(p) 100 * sum(pp$gasto[seq_len(ceiling(n * p))]) / tot
gini <- function(x) { x <- sort(x); m <- length(x); sum((2 * seq_len(m) - m - 1) * x) / (m * sum(x)) }
conc <- tibble(pseudo_pessoas = n, gasto_medio_pessoa = mean(pp$gasto), gasto_mediano_pessoa = median(pp$gasto),
               top1 = top(.01), top5 = top(.05), top10 = top(.10), top20 = top(.20), gini = gini(pp$gasto),
               aih_medias_top5 = mean(pp$aih[seq_len(ceiling(n * .05))]), aih_medias_resto = mean(pp$aih[-seq_len(ceiling(n * .05))]))
salvar_tab(conc, "tab15_concentracao_gasto_pessoas"); print(conc)
lz <- tibble(p = c(0, seq_len(n) / n), l = c(0, cumsum(sort(pp$gasto)) / tot))
g2 <- ggplot(lz, aes(p, l)) + geom_line() + geom_abline(linetype = 2) + coord_equal() +
  labs(x = "Proporção acumulada de pseudo-pessoas", y = "Proporção acumulada do gasto") + theme_minimal(base_size = 11)
ggsave(file.path(O_FIG, "fig04_lorenz_gasto_pessoas.png"), g2, width = 5, height = 5, dpi = 300)
sink()
