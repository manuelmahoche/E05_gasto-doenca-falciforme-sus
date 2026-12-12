# =============================================================================
# 10_uti_e_tendencia_sem_transplante.R
#   (a) APC da série MENSAL do gasto com e sem AIH de transplante (SIGTAP 0505)
#   (b) Componentes do crescimento do gasto em UTI
# Uso: Rscript 2.code/10_uti_e_tendencia_sem_transplante.R  (depois de 01_preparar_dados.R)
# =============================================================================
source(file.path(Sys.getenv("E05_ROOT", "."), "2.code", "00_config.R"))
suppressPackageStartupMessages(library(nlme))
sink(file.path(O_LOG, "10_uti_tendencia.log"), split = TRUE)
b <- readRDS(file.path(D_PROC, "sih_df_gasto.rds")) |> mutate(tmo = substr(PROC_REA, 1, 4) == "0505")

# (a) GLS do log do total mensal, meses como indicadores, erro escolhido pelo AIC (como na análise principal)
apc_mensal <- function(x, nome) {
  m <- x |> group_by(ano, mes) |> summarise(g = sum(val_tot_r), .groups = "drop") |> arrange(ano, mes)
  d <- data.frame(y = log(m$g), t = seq_len(nrow(m)), mes = factor(m$mes))
  erros <- list(AR1 = corARMA(p = 1, q = 0, form = ~t), AR2 = corARMA(p = 2, q = 0, form = ~t),
                ARMA11 = corARMA(p = 1, q = 1, form = ~t), MA1 = corARMA(p = 0, q = 1, form = ~t))
  aj <- lapply(erros, function(e) tryCatch(gls(y ~ t + mes, data = d, correlation = e, method = "ML"),
                                           error = function(err) NULL))
  aj <- Filter(Negate(is.null), aj)
  melhor <- names(which.min(sapply(aj, AIC)))
  co <- summary(aj[[melhor]])$tTable["t", ]
  v <- 100 * (exp(12 * (co[1] + c(0, -1.96, 1.96) * co[2])) - 1)
  tibble(serie = nome, erro = melhor, apc = v[1], lo = v[2], hi = v[3])
}
tend <- bind_rows(apc_mensal(b, "Gasto total"), apc_mensal(filter(b, !tmo), "Sem transplantes"))
salvar_tab(tend, "tab33_apc_mensal_sem_transplante"); print(tend)

# (b) UTI: número de AIH, dias por AIH, valor por dia, hospitais
uti_ano <- b |> mutate(dias = as.numeric(UTI_MES_TO)) |> group_by(ano) |>
  summarise(aih = n(), aih_uti = sum(uti == 1), pct_uti = 100 * mean(uti == 1), dias_uti = sum(dias[uti == 1]),
            gasto_uti_real = sum(val_uti_r), gasto_uti_nominal = sum(as.numeric(VAL_UTI)),
            gasto_uti_transplante = sum(val_uti_r[tmo]), hospitais_com_uti_df = n_distinct(CNES[uti == 1]),
            hospitais_df = n_distinct(CNES),
            pct_resp_na_uti = 100 * mean(dx_sec_resp[uti == 1]), .groups = "drop") |>
  mutate(dias_por_aih_uti = dias_uti / aih_uti, real_por_dia = gasto_uti_real / dias_uti,
         nominal_por_dia = gasto_uti_nominal / dias_uti)
salvar_tab(uti_ano, "tab34_uti_componentes"); print(as.data.frame(uti_ano), digits = 4)
periodos <- b |> mutate(per = case_when(ano %in% 2015:2016 ~ "2015-2016", ano %in% 2024:2025 ~ "2024-2025")) |>
  filter(!is.na(per)) |> mutate(dias = as.numeric(UTI_MES_TO)) |> group_by(per) |>
  summarise(aih_uti_ano = sum(uti == 1) / 2, dias_por_aih_uti = sum(dias[uti == 1]) / sum(uti == 1),
            real_por_dia = sum(val_uti_r) / sum(dias[uti == 1]), pct_resp_na_uti = 100 * mean(dx_sec_resp[uti == 1]),
            .groups = "drop")
salvar_tab(periodos, "tab34b_uti_periodos"); print(as.data.frame(periodos), digits = 4)
idade <- b |> mutate(faixa = cut(idade, c(-1, 9, 19, 39, 59, 200), labels = c("0-9", "10-19", "20-39", "40-59", "60+")),
                     per = case_when(ano %in% 2015:2016 ~ "P0", ano %in% 2024:2025 ~ "P1")) |>
  filter(!is.na(per)) |> group_by(per, faixa) |> summarise(pct_uti = 100 * mean(uti == 1), .groups = "drop") |>
  tidyr::pivot_wider(names_from = per, values_from = pct_uti)
salvar_tab(idade, "tab34c_uti_por_idade"); print(as.data.frame(idade), digits = 3)
sink()
