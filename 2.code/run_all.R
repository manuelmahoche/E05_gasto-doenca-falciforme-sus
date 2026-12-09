# Corre o pipeline E05 completo. Defina E05_ROOT se a pasta não estiver no caminho padrão (ver 00_config.R).
# Os dados brutos (1.data/raw) são os mesmos extraídos no E04 (01_extrair_sih_sim.R).
raiz <- Sys.getenv("E05_ROOT", ".")
Sys.setenv(E05_ROOT = raiz)
for (s in c("01_preparar_dados.R", "02_gasto_tendencia.R", "03_decomposicao.R", "04_determinantes.R", "05_territorio_concentracao.R")) {
  message("\n>>> ", s); source(file.path(raiz, "2.code", s), echo = FALSE)
}
