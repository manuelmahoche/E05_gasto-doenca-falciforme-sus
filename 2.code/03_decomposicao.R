# =============================================================================
# 03_decomposicao.R - de onde veio o aumento do gasto real?
#   (a) Gasto total = N x valor médio: efeito volume e efeito valor médio (decomposição simétrica)
#   (b) Valor médio: composição (idade x UTI x região) e valor dentro do estrato (Kitagawa/Das Gupta)
#   Períodos comparados: 2015-2016 (média anual) vs 2024-2025 (média anual)
# =============================================================================
source(file.path(Sys.getenv("E05_ROOT", "."), "2.code", "00_config.R"))
sink(file.path(O_LOG, "03_decomposicao.log"), split = TRUE)
b <- readRDS(file.path(D_PROC, "sih_df_gasto.rds")) |>
  mutate(periodo = case_when(ano %in% 2015:2016 ~ "P0", ano %in% 2024:2025 ~ "P1", TRUE ~ NA_character_)) |>
  filter(!is.na(periodo))

agg <- b |> group_by(periodo) |> summarise(N = n() / 2, gasto = sum(val_tot_r) / 2, media = gasto / N, .groups = "drop")
N0 <- agg$N[1]; N1 <- agg$N[2]; m0 <- agg$media[1]; m1 <- agg$media[2]
dT <- agg$gasto[2] - agg$gasto[1]
ef_vol <- (N1 - N0) * (m0 + m1) / 2
ef_med <- (m1 - m0) * (N0 + N1) / 2

# Valor médio decomposto por estratos: faixa etária x UTI x região
estr <- b |> mutate(estrato = interaction(faixa, uti, regiao, drop = TRUE)) |>
  group_by(periodo, estrato) |> summarise(n = n(), c = mean(val_tot_r), .groups = "drop") |>
  group_by(periodo) |> mutate(s = n / sum(n)) |> ungroup() |>
  select(periodo, estrato, s, c) |> pivot_wider(names_from = periodo, values_from = c(s, c))
estr_ok <- estr |> filter(!is.na(c_P0), !is.na(c_P1))
cat("Peso dos estratos sem par nos dois períodos (P0, P1):",
    sum(estr$s_P0[is.na(estr$c_P1)], na.rm = TRUE), sum(estr$s_P1[is.na(estr$c_P0)], na.rm = TRUE), "\n")
estr_ok <- estr_ok |> mutate(s_P0 = s_P0 / sum(s_P0), s_P1 = s_P1 / sum(s_P1))
ef_comp <- sum((estr_ok$s_P1 - estr_ok$s_P0) * (estr_ok$c_P0 + estr_ok$c_P1) / 2)
ef_taxa <- sum((estr_ok$c_P1 - estr_ok$c_P0) * (estr_ok$s_P0 + estr_ok$s_P1) / 2)
dm_estr <- ef_comp + ef_taxa

# Contribuição só da mudança na proporção de AIH com UTI (estratos = UTI sim/não)
u <- b |> group_by(periodo, uti) |> summarise(n = n(), c = mean(val_tot_r), .groups = "drop") |>
  group_by(periodo) |> mutate(s = n / sum(n)) |> ungroup() |> select(periodo, uti, s, c) |>
  pivot_wider(names_from = periodo, values_from = c(s, c))
ef_comp_uti <- sum((u$s_P1 - u$s_P0) * (u$c_P0 + u$c_P1) / 2)

tab <- tibble(
  componente = c("Gasto real anual P0 (2015-2016)", "Gasto real anual P1 (2024-2025)", "Variação total",
                 "  Efeito volume (n.º de internações)", "  Efeito valor médio por internação",
                 "Valor médio P0", "Valor médio P1", "Variação do valor médio (estratos comuns)",
                 "  Composição (idade x UTI x região)", "  Valor dentro do estrato",
                 "  Composição só por UTI (sim/não)"),
  valor = c(agg$gasto[1], agg$gasto[2], dT, ef_vol, ef_med, m0, m1, dm_estr, ef_comp, ef_taxa, ef_comp_uti)) |>
  mutate(pct_da_variacao = case_when(
    componente %in% c("  Efeito volume (n.º de internações)", "  Efeito valor médio por internação") ~ 100 * valor / dT,
    componente %in% c("  Composição (idade x UTI x região)", "  Valor dentro do estrato", "  Composição só por UTI (sim/não)") ~ 100 * valor / dm_estr,
    TRUE ~ NA_real_))
print(tab, width = Inf); salvar_tab(tab, "tab06_decomposicao")
salvar_tab(tibble(N0, N1, m0, m1), "tab06b_decomposicao_insumos")
sink()
