# 08_pendencias_robustez.R
#  (a) perfil do hospital CNES 0000809 (salto em PE)   (b) duplo agrupamento hospital x pessoa (EP robustos) e efeito aleatório de pessoa
#  (c) decomposição por regressão (contrafactual gama, simétrica) com bootstrap por hospital
#  (d) tendência com degrau 2020-2021   (e) deflator IPCA-Saúde   (f) taxas por 100 mil habitantes (SIDRA 6579)
source(file.path(Sys.getenv("E05_ROOT", "."), "2.code", "00_config.R"))
library(nlme); library(sandwich); library(arrow)
sink(file.path(O_LOG, "08_pendencias_robustez.log"), split = TRUE)
b <- readRDS(file.path(D_PROC, "sih_df_gasto.rds")); set.seed(20261121)
# (a) hospital 0000809
raw <- read_parquet(file.path(D_RAW, "sih_d57_2015_2026.parquet"), as_data_frame = TRUE) |> filter(CNES == "0000809")
hos <- read_parquet(file.path(D_RAW, "sih_hospitais_ano.parquet")) |> filter(CNES == "0000809") |> arrange(ANO_CMPT)
print(as.data.frame(hos))
mens <- raw |> mutate(ano = as.integer(ANO_CMPT), mes = as.integer(MES_CMPT)) |> filter(ano %in% 2016:2018) |> count(ano, mes) |> pivot_wider(names_from = ano, values_from = n)
print(as.data.frame(mens))
h <- b |> filter(CNES == "0000809") |> group_by(ano) |> summarise(aih_d57 = n(), gasto_real = sum(val_tot_r), medio = mean(val_tot_r),
        pct_uti = 100 * mean(uti), pct_ped = 100 * mean(idade < 15), proc_principal = names(which.max(table(PROC_REA))), .groups = "drop")
print(h); salvar_tab(h, "tab25_hospital_0000809_perfil")
salvar_tab(hos, "tab25b_hospital_0000809_todas_aih")
# (b) duplo agrupamento
bb <- b |> filter(!is.na(nat_grupo), !is.na(hosp_porte), !is.na(raca4)) |> mutate(ano_f = factor(ano), CNES = factor(CNES)) |> droplevels()
fx <- val_tot_r ~ raca4 + ns(idade, df = 4) + sexo + ano_f + subcod + urgencia + desloc + regiao + nat_grupo + hosp_porte + hosp_tem_uti + vol_df_cat
g0 <- glm(fx, family = Gamma(link = "log"), data = bb)
vc <- list(`Ingênuo` = vcov(g0), `Hospital` = vcovCL(g0, cluster = bb$CNES), `Pessoa` = vcovCL(g0, cluster = bb$pessoa_id),
           `Hospital e pessoa` = vcovCL(g0, cluster = data.frame(bb$CNES, bb$pessoa_id)))
chave <- c("raca4Parda", "raca4Preta", "raca4Amarela/Indígena", "deslocTRUE", "nat_grupoPrivado com fins lucrativos", "hosp_tem_uti", "vol_df_cat>=150/ano")
tb <- bind_rows(lapply(names(vc), function(n) tibble(agrupamento = n, term = chave, razao = exp(coef(g0)[chave]),
        lo = exp(coef(g0)[chave] - 1.96 * sqrt(diag(vc[[n]])[chave])), hi = exp(coef(g0)[chave] + 1.96 * sqrt(diag(vc[[n]])[chave])))))
print(tb, n = 40); salvar_tab(tb, "tab26_duplo_agrupamento")
t0 <- Sys.time()
mP <- try(glmmTMB::glmmTMB(update(fx, . ~ . + (1 | CNES) + (1 | pessoa_id)), data = bb, family = Gamma(link = "log")), silent = TRUE)
cat("GLMM hospital+pessoa:", format(Sys.time() - t0), "\n")
if (!inherits(mP, "try-error")) {
  ci <- confint(mP, parm = chave, method = "wald")
  vP <- glmmTMB::VarCorr(mP)$cond
  salvar_tab(tibble(term = chave, razao = exp(glmmTMB::fixef(mP)$cond[chave]), lo = exp(ci[chave, 1]), hi = exp(ci[chave, 2])), "tab27_glmm_hospital_pessoa")
  salvar_tab(tibble(nivel = names(vP), variancia = sapply(vP, function(z) as.numeric(z[1]))), "tab27b_variancia_hospital_pessoa")
  print(tibble(term = chave, razao = exp(glmmTMB::fixef(mP)$cond[chave]), lo = exp(ci[chave, 1]), hi = exp(ci[chave, 2]))); print(sapply(vP, function(z) as.numeric(z[1])))
} else cat("falhou:", mP, "\n")
# (c) decomposição por regressão
b$per <- case_when(b$ano %in% 2015:2016 ~ "P0", b$ano %in% 2024:2025 ~ "P1")
bp <- b |> filter(!is.na(per), !is.na(nat_grupo), !is.na(hosp_porte))
kn <- quantile(bp$idade, c(.25, .5, .75)); bk <- range(bp$idade)
fz <- val_tot_r ~ splines::ns(idade, knots = kn, Boundary.knots = bk) + sexo + subcod + urgencia + desloc + regiao + nat_grupo + hosp_porte + hosp_tem_uti + vol_df_cat + uti
dec_reg <- function(d) {
  d0 <- d[d$per == "P0", ]; d1 <- d[d$per == "P1", ]
  g0 <- glm(fz, family = Gamma(link = "log"), data = d0); g1 <- glm(fz, family = Gamma(link = "log"), data = d1)
  M <- function(g, X) mean(predict(g, newdata = X, type = "response"))
  m00 <- M(g0, d0); m10 <- M(g0, d1); m01 <- M(g1, d0); m11 <- M(g1, d1)
  comp <- .5 * ((m10 - m00) + (m11 - m01)); coef <- .5 * ((m01 - m00) + (m11 - m10))
  c(m0_prev = m00, m1_prev = m11, dif = m11 - m00, composicao = comp, coeficientes = coef, pct_comp = 100 * comp / (m11 - m00))
}
est <- dec_reg(bp)
hs <- split(bp, bp$CNES); nh <- length(hs)
bs <- t(replicate(200, { d <- bind_rows(hs[sample.int(nh, nh, replace = TRUE)]); tryCatch(dec_reg(d), error = function(e) rep(NA_real_, 6)) }))
tab_dr <- tibble(medida = names(est), estimativa = est, lo = apply(bs, 2, quantile, .025, na.rm = TRUE), hi = apply(bs, 2, quantile, .975, na.rm = TRUE))
print(tab_dr); salvar_tab(tab_dr, "tab28_decomposicao_regressao")
# (d) tendência com degrau
s <- b |> group_by(ano) |> summarise(gasto = sum(val_tot_r), n = n(), .groups = "drop") |> mutate(covid = as.integer(ano %in% 2020:2021))
ff <- function(y, nome) { m <- gls(log(y) ~ ano + covid, data = data.frame(ano = s$ano, covid = s$covid, y = y), correlation = corAR1(form = ~ ano), method = "ML"); ci <- intervals(m, which = "coef")$coef
  tibble(serie = nome, vpa = 100 * (exp(ci["ano", 2]) - 1), lo = 100 * (exp(ci["ano", 1]) - 1), hi = 100 * (exp(ci["ano", 3]) - 1),
         degrau_pct = 100 * (exp(ci["covid", 2]) - 1), degrau_lo = 100 * (exp(ci["covid", 1]) - 1), degrau_hi = 100 * (exp(ci["covid", 3]) - 1)) }
tdeg <- bind_rows(ff(s$gasto, "Gasto real total"), ff(s$n, "Número de internações")); print(tdeg); salvar_tab(tdeg, "tab29_tendencia_degrau_covid")
# (e) deflator IPCA-Saúde (SIDRA 1419 e 7060, grupo 6 Saúde e cuidados pessoais, dez/dez)
isa <- c(`2015` = 9.23, `2016` = 11.04, `2017` = 6.52, `2018` = 3.95, `2019` = 5.41, `2020` = 1.50, `2021` = 3.70, `2022` = 11.43, `2023` = 6.58, `2024` = 6.09, `2025` = 5.59)
fat <- sapply(2015:2025, function(y) if (y == 2025) 1 else sqrt(1 + isa[as.character(y)] / 100) * (if (y >= 2024) 1 else prod(1 + isa[as.character((y + 1):2024)] / 100)) * sqrt(1 + isa["2025"] / 100))
names(fat) <- 2015:2025; print(round(fat, 4))
b$val_s <- b$val_tot_n * fat[as.character(b$ano)]
ss <- b |> group_by(ano) |> summarise(gasto = sum(val_s), n = n(), medio = mean(val_s), mediana = median(val_s), .groups = "drop")
vp <- function(y) { m <- gls(log(y) ~ ano, data = data.frame(ano = ss$ano, y = y), correlation = corAR1(form = ~ ano), method = "ML"); ci <- intervals(m, which = "coef")$coef["ano", ]; 100 * (exp(ci[c(2, 1, 3)]) - 1) }
tis <- bind_rows(lapply(c("gasto", "medio", "mediana"), function(v) { x <- vp(ss[[v]]); tibble(serie = v, vpa = x[1], lo = x[2], hi = x[3]) }))
ag <- b |> mutate(per = case_when(ano %in% 2015:2016 ~ "P0", ano %in% 2024:2025 ~ "P1")) |> filter(!is.na(per)) |> group_by(per) |> summarise(g = sum(val_s) / 2, N = n() / 2, m = g / N)
tis <- bind_rows(tis, tibble(serie = "Decomposição IPCA-Saúde: % volume", vpa = 100 * (ag$N[2] - ag$N[1]) * (ag$m[1] + ag$m[2]) / 2 / (ag$g[2] - ag$g[1]), lo = NA, hi = NA),
                 tibble(serie = "Mediana 2015 (R$ IPCA-Saúde)", vpa = ss$mediana[1], lo = NA, hi = NA), tibble(serie = "Mediana 2025", vpa = ss$mediana[11], lo = NA, hi = NA))
print(tis); salvar_tab(tis, "tab30_sensibilidade_ipca_saude")
# (f) taxas por 100 mil habitantes
pop <- readr::read_csv(file.path(D_RAW, "externo", "populacao_uf_sidra6579.csv"), show_col_types = FALSE) |> mutate(uf_res = as.character(uf_cod))
tx <- b |> mutate(per = case_when(ano %in% 2015:2016 ~ "P0", ano %in% 2024:2025 ~ "P1"), uf_res = as.character(uf_res)) |> filter(!is.na(per)) |>
  group_by(uf_res, per) |> summarise(aih = n() / 2, .groups = "drop") |>
  left_join(pop |> mutate(per = case_when(ano %in% 2015:2016 ~ "P0", ano %in% 2024:2025 ~ "P1")) |> filter(!is.na(per)) |> group_by(uf_res, per) |> summarise(pop = mean(pop), .groups = "drop"), by = c("uf_res", "per")) |>
  mutate(taxa = 1e5 * aih / pop) |> pivot_wider(names_from = per, values_from = c(aih, pop, taxa)) |> mutate(var_taxa_pct = 100 * (taxa_P1 / taxa_P0 - 1), regiao = regiao_ibge(uf_res))
reg <- tx |> group_by(regiao) |> summarise(aih_P0 = sum(aih_P0), aih_P1 = sum(aih_P1), pop_P0 = sum(pop_P0), pop_P1 = sum(pop_P1), .groups = "drop") |>
  mutate(taxa_P0 = 1e5 * aih_P0 / pop_P0, taxa_P1 = 1e5 * aih_P1 / pop_P1, var_taxa_pct = 100 * (taxa_P1 / taxa_P0 - 1))
nac <- tibble(regiao = "Brasil", aih_P0 = sum(tx$aih_P0), aih_P1 = sum(tx$aih_P1), pop_P0 = sum(tx$pop_P0), pop_P1 = sum(tx$pop_P1)) |>
  mutate(taxa_P0 = 1e5 * aih_P0 / pop_P0, taxa_P1 = 1e5 * aih_P1 / pop_P1, var_taxa_pct = 100 * (taxa_P1 / taxa_P0 - 1))
print(bind_rows(reg, nac)); print(tx |> arrange(desc(taxa_P1)) |> select(uf_res, taxa_P0, taxa_P1, var_taxa_pct) |> as.data.frame())
salvar_tab(bind_rows(reg, nac), "tab31_taxa_internacao_regiao"); salvar_tab(tx, "tab31b_taxa_internacao_uf")
sink()
