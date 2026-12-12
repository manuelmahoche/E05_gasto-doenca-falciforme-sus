# =============================================================================
# 01_preparar_dados.R - base analítica de internações por doença falciforme (SIH) e deflação
# =============================================================================
source(file.path(Sys.getenv("E05_ROOT", "."), "2.code", "00_config.R"))
sink(file.path(O_LOG, "01_preparar_dados.log"), split = TRUE)

sih  <- ler_pq(file.path(D_RAW, "sih_d57_2015_2026.parquet"))
hosp <- ler_pq(file.path(D_RAW, "sih_hospitais_ano.parquet"))
num <- function(x) suppressWarnings(as.numeric(x))

fluxo <- tibble(etapa = "AIH com D57 em qualquer diagnóstico (2015 a jul/2026)", n = nrow(sih))

# 1. Remover AIH duplicadas (reapresentadas em mais de uma competência): fica a última
sih <- sih |> arrange(N_AIH, arquivo) |> group_by(N_AIH) |> slice_tail(n = 1) |> ungroup()
fluxo <- add_row(fluxo, etapa = "Após remover N_AIH duplicadas", n = nrow(sih))

sec_cols <- c("DIAG_SECUN", paste0("DIAGSEC", 1:9))
d57_ok <- function(x) grepl("^D57", x) & !grepl("^D573", x)
sec_d57 <- Reduce(`|`, lapply(sec_cols, function(cc) d57_ok(sih[[cc]])))

sih <- sih |>
  mutate(
    d57_principal = d57_ok(DIAG_PRINC),
    d573_principal = grepl("^D573", DIAG_PRINC),
    d57_secundario = !d57_principal & sec_d57,
    ano = as.integer(ANO_CMPT),
    mes = as.integer(MES_CMPT),
    idade = case_when(
      COD_IDADE == "Anos" ~ num(IDADE),
      COD_IDADE == "Meses" ~ num(IDADE) / 12,
      COD_IDADE == "Dias" ~ num(IDADE) / 365.25,
      grepl("Centena", COD_IDADE) ~ 100 + num(IDADE),
      TRUE ~ NA_real_),
    faixa = cut(idade, c(-Inf, 5, 10, 15, 20, 30, 40, 50, Inf), right = FALSE,
                labels = c("0-4", "5-9", "10-14", "15-19", "20-29", "30-39", "40-49", "50+")),
    sexo = factor(SEXO, levels = c("Feminino", "Masculino")),
    raca = factor(recode(RACA_COR, "01" = "Branca", "02" = "Preta", "03" = "Parda",
                         "04" = "Amarela", "05" = "Indígena", .default = NA_character_),
                  levels = c("Branca", "Parda", "Preta", "Amarela", "Indígena")),
    raca4 = factor(case_when(raca %in% c("Amarela", "Indígena") ~ "Amarela/Indígena", TRUE ~ as.character(raca)),
                   levels = c("Branca", "Parda", "Preta", "Amarela/Indígena")),
    raca_ign = is.na(raca),
    subcod = factor(case_when(
      grepl("^D570", DIAG_PRINC) ~ "D57.0 com crise",
      grepl("^D571", DIAG_PRINC) ~ "D57.1 sem crise",
      grepl("^D572", DIAG_PRINC) ~ "D57.2 dupla heterozigose",
      TRUE ~ "D57.8/D57 outros"),
      levels = c("D57.0 com crise", "D57.1 sem crise", "D57.2 dupla heterozigose", "D57.8/D57 outros")),
    urgencia = CAR_INT == "02",
    desloc = MUNIC_RES != MUNIC_MOV,
    regiao = regiao_ibge(MUNIC_RES),
    uf_res = substr(MUNIC_RES, 1, 2),
    obito = as.integer(MORTE == "Sim"),
    uti = as.integer(num(UTI_MES_TO) > 0 | !(MARCA_UTI %in% c("00", "", NA))),
    dias_perm = num(DIAS_PERM),
    val_tot = num(VAL_TOT),
    nat_grupo = factor(nat_jur_grupo(NAT_JUR), levels = c("Público", "Privado sem fins lucrativos", "Privado com fins lucrativos")),
    gestao = factor(GESTAO),
    pessoa_id = paste(NASC, SEXO, MUNIC_RES, sep = "_")
  )

# 2. Características do hospital no ano (todas as AIH do SIH, não só D57)
hosp <- hosp |>
  mutate(ano = as.integer(ANO_CMPT), n_aih = num(n_aih), n_uti = num(n_uti)) |>
  mutate(n_altacomp = num(n_altacomp)) |>
  group_by(CNES, ano) |> summarise(n_aih = sum(n_aih), n_uti = sum(n_uti), n_altacomp = sum(n_altacomp), .groups = "drop") |>
  mutate(hosp_tem_uti = as.integer(n_uti > 0),
         hosp_pct_altacomp = 100 * n_altacomp / n_aih,
         hosp_altacomp = factor(cut(hosp_pct_altacomp, c(-Inf, 5, 20, Inf), right = FALSE,
                                    labels = c("<5%", "5-19%", ">=20%"))),
         hosp_porte = cut(n_aih, c(-Inf, 1000, 5000, 15000, Inf), right = FALSE,
                          labels = c("<1.000", "1.000-4.999", "5.000-14.999", ">=15.000")))
sih <- sih |> left_join(hosp |> select(CNES, ano, n_aih, hosp_tem_uti, hosp_porte, hosp_altacomp), by = c("CNES", "ano"))

# 3. Experiência do hospital com doença falciforme: internações D57 principais no ano
vol <- sih |> filter(d57_principal) |> count(CNES, ano, name = "vol_df")
sih <- sih |> left_join(vol, by = c("CNES", "ano")) |>
  mutate(vol_df = coalesce(vol_df, 0L),
         vol_df_cat = cut(vol_df, c(-Inf, 12, 50, 150, Inf), right = FALSE,
                          labels = c("<12/ano", "12-49/ano", "50-149/ano", ">=150/ano")))

# 4. Ordem da internação da pseudo-pessoa (data de nascimento + sexo + município)
#    e número de internações D57 da mesma pseudo-pessoa nos 365 dias anteriores
sih <- sih |> mutate(dt_inter = as.Date(DT_INTER)) |>
  arrange(pessoa_id, dt_inter, N_AIH) |> group_by(pessoa_id) |>
  mutate(ordem_pessoa = row_number(), n_pessoa = n(),
         int_prev_365 = sapply(seq_along(dt_inter), function(i)
           sum(dt_inter[seq_len(i - 1)] >= dt_inter[i] - 365, na.rm = TRUE))) |> ungroup() |>
  mutate(int_prev_cat = factor(cut(int_prev_365, c(-Inf, 0, 1, 3, Inf), labels = c("0", "1", "2-3", "4+")),
                               levels = c("0", "1", "2-3", "4+")))

# 5. Território: UF, região de saúde e macrorregião de saúde (residência e hospital), distância
terr <- readr::read_delim(file.path(D_RAW, "territorial", "rl_municip_regsaud.csv"), delim = ";",
                          col_types = "cc", show_col_types = FALSE) |> distinct(CO_MUNICIP, .keep_all = TRUE)
nomes_rs <- readr::read_csv(file.path(D_RAW, "territorial", "tb_regsaud.csv"), col_types = readr::cols(.default = "c"),
                            show_col_types = FALSE) |> select(CO_REGSAUD, nome_rs = DS_NOME) |> distinct(CO_REGSAUD, .keep_all = TRUE)
macro <- readr::read_delim(file.path(D_RAW, "territorial", "rl_regsaud_macsaud.csv"), delim = ";",
                           col_types = "cc", show_col_types = FALSE) |> distinct(CO_REGSAUD, .keep_all = TRUE)
coord <- readr::read_csv(file.path(D_RAW, "territorial", "municipios_coord.csv"), show_col_types = FALSE,
                         col_types = readr::cols(cod_mun = "c", nome = "c", uf = "c", lat = "d", lon = "d")) |>
  mutate(cod_mun = stringr::str_pad(cod_mun, 6, pad = "0")) |> distinct(cod_mun, .keep_all = TRUE)
n_antes <- nrow(sih)
haversine <- function(la1, lo1, la2, lo2) {
  r <- pi / 180; a <- sin((la2 - la1) * r / 2)^2 + cos(la1 * r) * cos(la2 * r) * sin((lo2 - lo1) * r / 2)^2
  2 * 6371 * asin(pmin(1, sqrt(a)))
}
sih <- sih |>
  left_join(terr |> rename(MUNIC_RES = CO_MUNICIP, reg_saude = CO_REGSAUD), by = "MUNIC_RES") |>
  left_join(macro |> rename(reg_saude = CO_REGSAUD, macro_saude = CO_MACRORREGIONAL), by = "reg_saude") |>
  left_join(nomes_rs |> rename(reg_saude = CO_REGSAUD), by = "reg_saude") |>
  left_join(terr |> rename(MUNIC_MOV = CO_MUNICIP, reg_saude_hosp = CO_REGSAUD), by = "MUNIC_MOV") |>
  left_join(coord |> select(MUNIC_RES = cod_mun, lat_r = lat, lon_r = lon, uf_nome = uf), by = "MUNIC_RES") |>
  left_join(coord |> select(MUNIC_MOV = cod_mun, lat_h = lat, lon_h = lon), by = "MUNIC_MOV") |>
  mutate(uf_hosp = substr(MUNIC_MOV, 1, 2),
         dist_km = ifelse(MUNIC_RES == MUNIC_MOV, 0, haversine(lat_r, lon_r, lat_h, lon_h)),
         dist_cat = factor(cut(dist_km, c(-Inf, 0, 50, 150, 300, Inf),
                               labels = c("Mesmo município", "<50 km", "50-149 km", "150-299 km", ">=300 km")),
                           levels = c("Mesmo município", "<50 km", "50-149 km", "150-299 km", ">=300 km")),
         fora_reg_saude = reg_saude != reg_saude_hosp,
         fora_uf = uf_res != uf_hosp)
stopifnot(nrow(sih) == n_antes)

# 6. Estação do ano (hemisfério sul) e diagnósticos secundários (campo pouco preenchido: ~8% das AIH)
sec_txt <- do.call(paste, c(lapply(sec_cols, function(cc) ifelse(is.na(sih[[cc]]), "", sih[[cc]])), sep = "|"))
sih <- sih |> mutate(
  estacao = factor(case_when(mes %in% c(12, 1, 2) ~ "Verão", mes %in% 3:5 ~ "Outono",
                             mes %in% 6:8 ~ "Inverno", TRUE ~ "Primavera"),
                   levels = c("Verão", "Outono", "Inverno", "Primavera")),
  dx_sec_algum = grepl("[A-Z]", gsub("D57[0-9]?", "", sec_txt)),
  dx_sec_resp  = grepl("(^|\\|)(J1[2-8]|J80|J96|J98)", sec_txt),
  dx_sec_infec = grepl("(^|\\|)(A[0-9]|B[0-9]|R50|N39)", sec_txt),
  dx_sec_renal = grepl("(^|\\|)N1[7-9]", sec_txt))

# 5. Base principal: D57 principal (sem D57.3), AIH do tipo principal, 2015-2025
base <- sih |> filter(d57_principal)
fluxo <- add_row(fluxo, etapa = "D57 como diagnóstico principal (exclui D57.3)", n = nrow(base))
base <- base |> filter(ano %in% ANOS_ANALISE)
fluxo <- add_row(fluxo, etapa = "Competências 2015-2025", n = nrow(base))
base <- base |> filter(!is.na(idade), !is.na(sexo), !is.na(regiao))
cat("Sem região de saúde de residência:", sum(is.na(base$reg_saude)), " sem distância:", sum(is.na(base$dist_km)), "\n")
fluxo <- add_row(fluxo, etapa = "Com idade, sexo e região válidos (base analítica)", n = nrow(base))

fluxo <- add_row(fluxo, etapa = "  das quais AIH de longa permanência (entram no gasto, não na contagem)", n = sum(base$IDENT != "Principal"))

# 6. Deflação pelo IPCA (IBGE), a preços médios de 2025
# Variação anual dez/dez do IPCA. Conferir na tabela SIDRA 1737 antes da submissão.
# Se existir 1.data/raw/ipca_mensal.csv (colunas: ano, mes, indice = número-índice IPCA),
# a deflação passa a ser mensal, com base na média de 2025.
ipca_anual <- c(`2015` = 10.67, `2016` = 6.29, `2017` = 2.95, `2018` = 3.75, `2019` = 4.31, `2020` = 4.52,
                `2021` = 10.06, `2022` = 5.79, `2023` = 4.62, `2024` = 4.83, `2025` = 4.26)
arq_ipca <- file.path(D_RAW, "ipca_mensal.csv")
if (file.exists(arq_ipca)) {
  ip <- readr::read_csv(arq_ipca, show_col_types = FALSE)
  ref <- mean(ip$indice[ip$ano == 2025])
  base <- base |> left_join(ip |> transmute(ano, mes, fator = ref / indice), by = c("ano", "mes"))
  metodo_defl <- "mensal (número-índice IPCA, média de 2025 = referência)"
} else {
  # Índice de fim de ano (dez/2014 = 1) e aproximação de meio de ano: I_t,meio = I_(t-1),dez * (1 + pi_t)^0.5
  i_dez <- unname(cumprod(1 + ipca_anual / 100)); i_dez_ant <- c(1, head(i_dez, -1))
  i_meio <- i_dez_ant * (1 + unname(ipca_anual) / 100)^0.5
  fat <- tibble(ano = as.integer(names(ipca_anual)), fator = i_meio[length(i_meio)] / i_meio)
  base <- base |> left_join(fat, by = "ano")
  metodo_defl <- "anual (IPCA dez/dez, aproximação de meio de ano), preços médios de 2025"
}
num0 <- function(x) coalesce(suppressWarnings(as.numeric(x)), 0)
base <- base |> mutate(
  val_tot_n = num0(VAL_TOT), val_sh_n = num0(VAL_SH), val_sp_n = num0(VAL_SP), val_uti_n = num0(VAL_UTI),
  val_ges_n = num0(VAL_SH_GES) + num0(VAL_SP_GES),
  val_tot_r = val_tot_n * fator, val_sh_r = val_sh_n * fator, val_sp_r = val_sp_n * fator,
  val_uti_r = val_uti_n * fator, val_ges_r = val_ges_n * fator)
cat("Deflação:", metodo_defl, "\n")
salvar_tab(tibble(metodo = metodo_defl), "tab00b_metodo_deflacao")
if (!file.exists(arq_ipca)) salvar_tab(fat |> mutate(ipca_anual = ipca_anual), "tab00c_fatores_deflacao")

print(fluxo)
salvar_tab(fluxo, "tab00_fluxo_selecao_sih")
saveRDS(base, file.path(D_PROC, "sih_df_gasto.rds"))
sink()

