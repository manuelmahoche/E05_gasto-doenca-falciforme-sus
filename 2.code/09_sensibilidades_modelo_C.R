# =============================================================================
# 09_sensibilidades_modelo_C.R - variantes do modelo C (Tabela S14 do Suplemento)
#   Primário | 2016-2025 | sem UTI | com UTI | sem AIH eletivas cirúrgicas (grupo 04) e de
#   hemoterapia (subgrupo 03.06) | eletivas só 0303020040 | combinação sem/com UTI
#   Também: proporção de AIH sem internação anterior (truncamento do histórico em 2015).
# Uso: Rscript 2.code/09_sensibilidades_modelo_C.R   (depois de 01_preparar_dados.R)
# Demora: seis GLMM gama com efeitos cruzados.
# =============================================================================
source(file.path(Sys.getenv("E05_ROOT", "."), "2.code", "00_config.R"))
sink(file.path(O_LOG, "09_sensibilidades_modelo_C.log"), split = TRUE)
b <- readRDS(file.path(D_PROC, "sih_df_gasto.rds"))

# Mesma base e mesma fórmula do modelo C (05_territorio_concentracao.R)
d <- b |> filter(!is.na(raca4), !is.na(nat_grupo), !is.na(hosp_porte), !is.na(dist_cat), !is.na(reg_saude)) |>
  mutate(ano_f = factor(ano), CNES = factor(CNES), reg_saude = factor(reg_saude), uf_res = factor(uf_res),
         gestao = droplevels(gestao))
fC <- val_tot_r ~ raca4 + ns(idade, df = 4) + sexo + ano_f + subcod + urgencia + int_prev_cat + estacao + dist_cat +
  fora_uf + dx_sec_algum + dx_sec_resp + dx_sec_infec + nat_grupo + hosp_porte + hosp_tem_uti + vol_df_cat +
  hosp_altacomp + gestao + (1 | CNES) + (1 | reg_saude) + (1 | uf_res)

eletiva_cir_hemo <- !d$urgencia & (substr(d$PROC_REA, 1, 2) == "04" | substr(d$PROC_REA, 1, 4) == "0306")
eletiva_outra    <- !d$urgencia & d$PROC_REA != "0303020040"
bases <- list(
  "Primario"                = d,
  "2016-2025"               = filter(d, ano >= 2016),
  "Sem UTI"                 = filter(d, uti == 0),
  "Com UTI"                 = filter(d, uti == 1),
  "Sem eletivas cir e hemo" = d[!eletiva_cir_hemo, ],
  "Eletivas so 0303020040"  = d[!eletiva_outra, ]
)

termos <- c("Brown" = "raca4Parda", "Black" = "raca4Preta", "Emergency" = "urgenciaTRUE",
            "4+ previous admissions" = "int_prev_cat4+", "Distance >=300 km" = "dist_cat>=300 km",
            "Outside the state" = "fora_ufTRUE", "Respiratory secondary Dx" = "dx_sec_respTRUE",
            "For-profit private" = "nat_grupoPrivado com fins lucrativos", "Hospital with ICU" = "hosp_tem_uti",
            "High complexity >=20%" = "hosp_altacomp>=20%", "Volume >=150/year" = "vol_df_cat>=150/ano")

ajustar <- function(nome) {
  x <- droplevels(bases[[nome]])
  f <- fC
  # no subconjunto com UTI todos os hospitais têm UTI: a variável não é estimável
  if (length(unique(x$hosp_tem_uti)) < 2) f <- update(f, . ~ . - hosp_tem_uti)
  t0 <- Sys.time()
  m <- glmmTMB::glmmTMB(f, data = x, family = Gamma(link = "log"),
                        control = glmmTMB::glmmTMBControl(optCtrl = list(iter.max = 1e4, eval.max = 1e4)))
  cat(nome, "| AIH", nrow(x), "| hospitais", nlevels(x$CNES), "| regioes", nlevels(x$reg_saude),
      "| UF", nlevels(x$uf_res), "| conv", m$fit$convergence, m$fit$message, "| pdHess", m$sdr$pdHess,
      "|", format(Sys.time() - t0), "\n")
  s <- summary(m)$coefficients$cond
  i <- match(termos, rownames(s))
  tibble(analise = nome, variavel = names(termos), log_razao = s[i, 1], ep = s[i, 2],
         n_aih = nrow(x), hospitais = nlevels(x$CNES), regioes = nlevels(x$reg_saude), ufs = nlevels(x$uf_res),
         convergencia = m$fit$convergence, pdHess = m$sdr$pdHess)
}

res <- NULL
for (nome in names(bases)) {
  res <- bind_rows(res, ajustar(nome))
  salvar_tab(res, "tab32_sensibilidade_modelo_C")   # grava a cada ajuste
}

# Combinação sem/com UTI: log-coeficientes ponderados pela proporção de AIH com UTI
# (erro-padrão supondo estimativas independentes)
w <- mean(d$uti == 1)
comb <- inner_join(filter(res, analise == "Sem UTI"), filter(res, analise == "Com UTI"),
                   by = "variavel", suffix = c("_0", "_1")) |>
  transmute(analise = "Combinacao sem/com UTI", variavel,
            log_razao = (1 - w) * log_razao_0 + w * log_razao_1,
            ep = sqrt((1 - w)^2 * ep_0^2 + w^2 * ep_1^2))
res <- bind_rows(res, comb) |>
  mutate(razao = exp(log_razao), lo = exp(log_razao - qnorm(.975) * ep), hi = exp(log_razao + qnorm(.975) * ep))
salvar_tab(res, "tab32_sensibilidade_modelo_C")
cat("proporcao de AIH com UTI (peso):", w, "\n")
print(res |> mutate(txt = ifelse(is.na(razao), "n.e.", sprintf("%.2f (%.2f; %.2f)", razao, lo, hi))) |>
        select(variavel, analise, txt) |> pivot_wider(names_from = analise, values_from = txt), width = Inf, n = 20)

# Truncamento do histórico em 2015: % de AIH sem internação anterior nos 365 dias
trunc <- b |> filter(ano %in% 2015:2017) |>
  mutate(periodo = ifelse(ano == 2015, paste0("2015 T", (mes - 1) %/% 3 + 1), as.character(ano))) |>
  group_by(periodo) |> summarise(pct_sem_anterior = 100 * mean(int_prev_cat == "0"), .groups = "drop")
salvar_tab(trunc, "tab32b_truncamento_2015"); print(trunc)
sink()
