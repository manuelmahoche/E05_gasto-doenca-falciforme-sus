# =============================================================================
# 02_gasto_tendencia.R - gasto anual, composição e tendência (valores reais, 2025)
# =============================================================================
source(file.path(Sys.getenv("E05_ROOT", "."), "2.code", "00_config.R"))
library(nlme)
sink(file.path(O_LOG, "02_gasto_tendencia.log"), split = TRUE)
b <- readRDS(file.path(D_PROC, "sih_df_gasto.rds"))

serie <- b |> group_by(ano) |>
  summarise(internacoes = n(), gasto_nominal = sum(val_tot_n), gasto_real = sum(val_tot_r),
            medio_real = mean(val_tot_r), mediano_real = median(val_tot_r),
            p90_real = quantile(val_tot_r, .9),
            pct_sh = 100 * sum(val_sh_r) / sum(val_tot_r), pct_sp = 100 * sum(val_sp_r) / sum(val_tot_r),
            pct_uti = 100 * sum(val_uti_r) / sum(val_tot_r), gasto_uti_real = sum(val_uti_r),
            pct_aih_uti = 100 * mean(uti), perm_media = mean(dias_perm, na.rm = TRUE),
            gestor_local = sum(val_ges_r), .groups = "drop")
salvar_tab(serie, "tab01_serie_gasto_anual"); print(serie, width = Inf)

tot <- b |> summarise(internacoes = n(), gasto_real = sum(val_tot_r), gasto_nominal = sum(val_tot_n),
                      medio = mean(val_tot_r), mediano = median(val_tot_r),
                      top10_pct_gasto = 100 * sum(sort(val_tot_r, decreasing = TRUE)[1:ceiling(n() * .1)]) / sum(val_tot_r),
                      uti_pct_aih = 100 * mean(uti), uti_pct_gasto = 100 * sum(val_tot_r[uti == 1]) / sum(val_tot_r))
salvar_tab(tot, "tab02_totais_periodo"); print(tot)

# Valor nominal do procedimento principal (tabela SIGTAP), para mostrar o congelamento
proc <- b |> filter(PROC_REA == "0303020040") |> group_by(ano) |>
  summarise(n = n(), mediano_nominal = median(val_tot_n), medio_nominal = mean(val_tot_n),
            mediano_real = median(val_tot_r), .groups = "drop")
salvar_tab(proc, "tab03_procedimento_0303020040"); print(proc)

# Gasto por categoria (período todo)
por_cat <- bind_rows(lapply(c("raca4", "faixa", "regiao", "subcod", "nat_grupo", "uti"), function(v)
  b |> mutate(cat = forcats::fct_na_value_to_level(factor(.data[[v]]), "Ignorada")) |> group_by(cat) |>
    summarise(internacoes = n(), gasto_real = sum(val_tot_r), pct_gasto = NA_real_,
              medio = mean(val_tot_r), mediano = median(val_tot_r), .groups = "drop") |>
    mutate(pct_gasto = 100 * gasto_real / sum(gasto_real), variavel = v)))
salvar_tab(por_cat, "tab04_gasto_por_categoria"); print(por_cat, n = 50)

# Tendência: log(gasto real anual) com erro AR(1) (análogo a Prais-Winsten)
tend <- function(y, anos, rotulo, excl = integer(0)) {
  d <- tibble(ano = anos, y = log(y)) |> filter(!ano %in% excl)
  m <- gls(y ~ ano, data = d, correlation = corAR1(form = ~ ano), method = "ML")
  co <- summary(m)$tTable["ano", ]; ic <- intervals(m, which = "coef")$coef["ano", ]
  tibble(serie = rotulo, excluidos = paste(excl, collapse = ","), vpa = 100 * (exp(co["Value"]) - 1),
         lo = 100 * (exp(ic["lower"]) - 1), hi = 100 * (exp(ic["upper"]) - 1), p = co["p-value"],
         phi = as.numeric(coef(m$modelStruct$corStruct, unconstrained = FALSE)))
}
tab_t <- bind_rows(
  tend(serie$gasto_real, serie$ano, "Gasto real total"),
  tend(serie$internacoes, serie$ano, "Número de internações"),
  tend(serie$medio_real, serie$ano, "Gasto real médio por internação"),
  tend(serie$mediano_real, serie$ano, "Gasto real mediano por internação"),
  tend(serie$gasto_uti_real, serie$ano, "Gasto real em UTI"),
  tend(serie$gasto_real, serie$ano, "Gasto real total", excl = 2020:2021),
  tend(serie$internacoes, serie$ano, "Número de internações", excl = 2020:2021))
salvar_tab(tab_t, "tab05_tendencia_vpa"); print(tab_t)

# Figuras
tema <- theme_minimal(base_size = 11) + theme(legend.position = "bottom", panel.grid.minor = element_blank())
g1 <- serie |> transmute(ano, `Serviços hospitalares (sem UTI)` = (gasto_real * (pct_sh - pct_uti) / 100) / 1e6,
                         `UTI` = gasto_uti_real / 1e6, `Serviços profissionais` = gasto_real * pct_sp / 100 / 1e6) |>
  pivot_longer(-ano) |>
  ggplot(aes(ano, value, fill = name)) + geom_col() +
  scale_fill_grey(start = .8, end = .3) + scale_x_continuous(breaks = ANOS_ANALISE) +
  labs(x = NULL, y = "Gasto real (R$ milhões, preços de 2025)", fill = NULL) + tema
ggsave(file.path(O_FIG, "fig01_gasto_real_composicao.png"), g1, width = 7.5, height = 4.2, dpi = 300)
g2 <- serie |> select(ano, Média = medio_real, Mediana = mediano_real) |> pivot_longer(-ano) |>
  ggplot(aes(ano, value, linetype = name)) + geom_line() + geom_point() +
  scale_x_continuous(breaks = ANOS_ANALISE) + labs(x = NULL, y = "R$ por internação (preços de 2025)", linetype = NULL) + tema
ggsave(file.path(O_FIG, "fig02_gasto_medio_mediano.png"), g2, width = 6.8, height = 3.8, dpi = 300)
sink()
