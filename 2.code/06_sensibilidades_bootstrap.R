# 06_sensibilidades_bootstrap.R
#  (a) IC95% por bootstrap (reamostragem de hospitais) da decomposição e da concentração
#  (b) sem o hospital CNES 0000809 (salto em PE em 2017): tendência, decomposição e contribuição regional
#  (c) pseudo-identificação alternativa (sem município): concentração
source(file.path(Sys.getenv("E05_ROOT", "."), "2.code", "00_config.R"))
library(nlme)
sink(file.path(O_LOG, "06_sensibilidades_bootstrap.log"), split = TRUE)
b <- readRDS(file.path(D_PROC, "sih_df_gasto.rds"))
set.seed(20261121)
decomp <- function(d) {
  d <- d |> mutate(periodo = case_when(ano %in% 2015:2016 ~ "P0", ano %in% 2024:2025 ~ "P1")) |> filter(!is.na(periodo))
  ag <- d |> group_by(periodo) |> summarise(N = n() / 2, g = sum(val_tot_r) / 2, m = g / N, .groups = "drop")
  vol <- (ag$N[2] - ag$N[1]) * (ag$m[1] + ag$m[2]) / 2; med <- (ag$m[2] - ag$m[1]) * (ag$N[1] + ag$N[2]) / 2
  e <- d |> mutate(es = interaction(faixa, uti, regiao, drop = TRUE)) |> group_by(periodo, es) |>
    summarise(n = n(), c = mean(val_tot_r), .groups = "drop") |> group_by(periodo) |> mutate(s = n / sum(n)) |> ungroup() |>
    select(periodo, es, s, c) |> pivot_wider(names_from = periodo, values_from = c(s, c)) |> filter(!is.na(c_P0), !is.na(c_P1))
  e <- e |> mutate(s_P0 = s_P0 / sum(s_P0), s_P1 = s_P1 / sum(s_P1))
  comp <- sum((e$s_P1 - e$s_P0) * (e$c_P0 + e$c_P1) / 2); taxa <- sum((e$c_P1 - e$c_P0) * (e$s_P0 + e$s_P1) / 2)
  dT <- ag$g[2] - ag$g[1]
  c(delta_total = dT, pct_volume = 100 * vol / dT, pct_valor_medio = 100 * med / dT, comp = comp, dentro = taxa,
    pct_comp = 100 * comp / (comp + taxa), pct_dentro = 100 * taxa / (comp + taxa))
}
gini <- function(x) { x <- sort(x); m <- length(x); sum((2 * seq_len(m) - m - 1) * x) / (m * sum(x)) }
conc <- function(d, id = "pessoa_id") {
  pp <- d |> group_by(.data[[id]]) |> summarise(g = sum(val_tot_r), .groups = "drop") |> arrange(desc(g))
  n <- nrow(pp); tp <- function(p) 100 * sum(pp$g[seq_len(ceiling(n * p))]) / sum(pp$g)
  c(pessoas = n, top1 = tp(.01), top5 = tp(.05), top10 = tp(.10), gini = gini(pp$g))
}
# (a) bootstrap por hospital
B <- 500; hs <- split(b, b$CNES); nh <- length(hs)
bs <- t(replicate(B, { d <- bind_rows(hs[sample.int(nh, nh, replace = TRUE)]); c(decomp(d), conc(d)[-1]) }))
est <- c(decomp(b), conc(b)[-1])
tab_bs <- tibble(medida = names(est), estimativa = est, lo = apply(bs, 2, quantile, .025, na.rm = TRUE),
                 hi = apply(bs, 2, quantile, .975, na.rm = TRUE))
print(tab_bs, n = 30); salvar_tab(tab_bs, "tab16_bootstrap_decomposicao_concentracao")
# (b) sem o hospital 0000809
b2 <- b |> filter(CNES != "0000809")
cat("AIH retiradas:", nrow(b) - nrow(b2), "\n")
ser <- function(d) d |> group_by(ano) |> summarise(gasto = sum(val_tot_r), n = n(), .groups = "drop")
vpa <- function(y, ano) { m <- gls(log(y) ~ ano, correlation = corAR1(form = ~ ano), method = "ML")
  ci <- intervals(m, which = "coef")$coef["ano", ]; 100 * (exp(ci[c(2, 1, 3)]) - 1) }
s1 <- ser(b); s2 <- ser(b2)
tr <- bind_rows(lapply(list(Todos = s1, `Sem CNES 0000809` = s2), function(s) bind_rows(
  tibble(serie = "Gasto real total", vpa = vpa(s$gasto, s$ano)[1], lo = vpa(s$gasto, s$ano)[2], hi = vpa(s$gasto, s$ano)[3]),
  tibble(serie = "Número de internações", vpa = vpa(s$n, s$ano)[1], lo = vpa(s$n, s$ano)[2], hi = vpa(s$n, s$ano)[3])
)), .id = "base")
print(tr); salvar_tab(tr, "tab17_tendencia_sem_hospital_PE")
dd <- bind_rows(Todos = decomp(b), `Sem CNES 0000809` = decomp(b2), .id = "base") 
print(tibble(base = c("Todos", "Sem CNES 0000809"), bind_rows(decomp(b), decomp(b2)))); 
salvar_tab(tibble(base = c("Todos", "Sem CNES 0000809"), bind_rows(decomp(b), decomp(b2))), "tab18_decomposicao_sem_hospital_PE")
cr <- b2 |> mutate(per = case_when(ano %in% 2015:2016 ~ "P0", ano %in% 2024:2025 ~ "P1")) |> filter(!is.na(per)) |>
  group_by(regiao, per) |> summarise(g = sum(val_tot_r) / 2, n = n() / 2, .groups = "drop") |>
  pivot_wider(names_from = per, values_from = c(g, n)) |> mutate(delta = g_P1 - g_P0, pct = 100 * delta / sum(delta), var_n = 100 * (n_P1 / n_P0 - 1))
print(cr); salvar_tab(cr, "tab19_contribuicao_regiao_sem_hospital_PE")
# (c) pseudo-ID sem município
b3 <- b |> mutate(pid2 = paste(NASC, SEXO))
cc <- bind_rows(tibble(chave = "Nascimento+sexo+município (principal)", pessoas = conc(b)[1], top1 = conc(b)[2], top5 = conc(b)[3], top10 = conc(b)[4], gini = conc(b)[5]),
                tibble(chave = "Nascimento+sexo", pessoas = conc(b3, "pid2")[1], top1 = conc(b3, "pid2")[2], top5 = conc(b3, "pid2")[3], top10 = conc(b3, "pid2")[4], gini = conc(b3, "pid2")[5]))
print(cc); salvar_tab(cc, "tab20_concentracao_chave_alternativa")
sink()
