# =============================================================================
# 00_extracao_microdatasus.R - obtenção dos dados do SIH/SUS (AIH reduzida) com o pacote microdatasus
# Origem dos dados do E05 (mesmos extratos do E04). Documenta o passo que gera:
#   1.data/raw/sih_d57_2015_2026.parquet  AIH com D57 em qualquer diagnóstico
#   1.data/raw/sih_hospitais_ano.parquet  resumo de todas as AIH por CNES e ano
# Para cada competência: fetch_datasus("SIH-RD") -> process_sih() -> parquet mensal em DIR_MENSAL;
# depois o filtro D57 e o resumo por hospital são feitos mês a mês (sem juntar tudo na memória).
# Pacotes: microdatasus 3.0.0, arrow 26.0.1, dplyr. Requer internet (FTP do DATASUS) e ~60 GB livres.
# Uso: Rscript 2.code/00_extracao_microdatasus.R   (variáveis opcionais: E05_ROOT, E05_MENSAL, E05_ANOS, E05_UFS)
# =============================================================================
suppressPackageStartupMessages({ library(microdatasus); library(arrow); library(dplyr) })

raiz       <- Sys.getenv("E05_ROOT", ".")
dir_mensal <- Sys.getenv("E05_MENSAL", file.path(raiz, "1.data", "raw", "sih_mensal"))   # parquet processados (não versionar)
dir_raw    <- file.path(raiz, "1.data", "raw")
anos       <- eval(parse(text = Sys.getenv("E05_ANOS", "2015:2026")))                   # 2026 só até onde o DATASUS publicou
ufs        <- strsplit(Sys.getenv("E05_UFS", "all"), ",")[[1]]                          # "all" ou ex.: "PE"
dir.create(dir_mensal, recursive = TRUE, showWarnings = FALSE)

cols_sih <- c("UF_ZI","ANO_CMPT","MES_CMPT","N_AIH","IDENT","MUNIC_RES","munResUf","NASC","SEXO",
              "UTI_MES_TO","MARCA_UTI","PROC_REA","VAL_SH","VAL_SP","VAL_TOT","VAL_UTI",
              "VAL_SH_FED","VAL_SP_FED","VAL_SH_GES","VAL_SP_GES","DT_INTER","DT_SAIDA",
              "DIAG_PRINC","DIAG_SECUN", paste0("DIAGSEC", 1:9), "NAT_JUR","GESTAO","MUNIC_MOV",
              "COD_IDADE","IDADE","DIAS_PERM","MORTE","CAR_INT","CNES","COMPLEX","RACA_COR",
              "ETNIA","CID_MORTE","ESPEC")
diag_cols <- c("DIAG_PRINC","DIAG_SECUN", paste0("DIAGSEC", 1:9))

# 1) Download e processamento mensal --------------------------------------------------------
for (ano in anos) for (mes in 1:12) {
  f <- file.path(dir_mensal, sprintf("SIH_%d_%02d.parquet", ano, mes))
  if (file.exists(f)) next                                   # retoma de onde parou
  r <- tryCatch({
    raw <- fetch_datasus(year_start = ano, year_end = ano, month_start = mes, month_end = mes,
                         uf = ufs, information_system = "SIH-RD")
    if (is.null(raw) || nrow(raw) == 0) { message("sem dados: ", ano, "-", mes); NULL }
    else { write_parquet(process_sih(raw), f); message("ok: ", basename(f)); TRUE }
  }, error = function(e) { message("erro ", ano, "-", sprintf("%02d", mes), ": ", conditionMessage(e)); NULL })
  invisible(gc())
}

# 2) Filtro D57 e resumo por hospital -------------------------------------------------------
arqs <- list.files(dir_mensal, pattern = "^SIH_\\d{4}_\\d{2}\\.parquet$", full.names = TRUE)
stopifnot(length(arqs) > 0)
lst_d57 <- list(); lst_h <- list()
for (f in arqs) {
  df <- as.data.frame(read_parquet(f))
  for (cc in setdiff(cols_sih, names(df))) df[[cc]] <- NA_character_
  tem_d57 <- Reduce(`|`, lapply(diag_cols, function(cc) grepl("^D57", df[[cc]])))
  lst_d57[[f]] <- df[tem_d57, cols_sih] |> mutate(arquivo = sub("\\.parquet$", "", basename(f)))
  lst_h[[f]] <- df |> group_by(CNES, ANO_CMPT) |>
    summarise(n_aih = n(), n_uti = sum(!MARCA_UTI %in% c("00", "", NA)),
              n_obitos = sum(MORTE == "Sim", na.rm = TRUE), n_altacomp = sum(COMPLEX == "03", na.rm = TRUE),
              nat_jur = names(which.max(table(NAT_JUR))), gestao = names(which.max(table(GESTAO))),
              munic_mov = names(which.max(table(MUNIC_MOV))), .groups = "drop")
  message(basename(f), ": ", sum(tem_d57)); rm(df); invisible(gc())
}
sih  <- bind_rows(lst_d57)
hosp <- bind_rows(lst_h) |> group_by(CNES, ANO_CMPT) |>
  summarise(across(c(n_aih, n_uti, n_obitos, n_altacomp), sum),
            nat_jur = first(nat_jur), gestao = first(gestao), munic_mov = first(munic_mov), .groups = "drop")
if (identical(ufs, "all")) {
  write_parquet(sih,  file.path(dir_raw, "sih_d57_2015_2026.parquet"))
  write_parquet(hosp, file.path(dir_raw, "sih_hospitais_ano.parquet"))
} else {   # teste parcial: não sobrescreve os extratos oficiais
  write_parquet(sih,  file.path(dir_raw, "TESTE_sih_d57.parquet")); write_parquet(hosp, file.path(dir_raw, "TESTE_sih_hospitais.parquet"))
}
message("Extração concluída: ", nrow(sih), " AIH com D57; ", nrow(hosp), " linhas hospital-ano")
