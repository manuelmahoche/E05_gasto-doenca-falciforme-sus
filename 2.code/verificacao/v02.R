suppressPackageStartupMessages({library(dplyr);library(nlme)})
b <- readRDS(file.path(Sys.getenv("E05_ROOT"),"1.data","processed","sih_df_gasto.rds"))
m <- b |> group_by(ano,mes) |> summarise(n=n(), g=sum(val_tot_r), med=median(val_tot_r), media=mean(val_tot_r), uti=sum(val_uti_r), .groups="drop") |> arrange(ano,mes)
m$t <- seq_len(nrow(m)); m$mes <- factor(m$mes)
fit <- function(y){
  d <- data.frame(y=log(m[[y]]), t=m$t, mes=m$mes)
  cands <- list(AR1=corARMA(p=1,q=0,form=~t), AR2=corARMA(p=2,q=0,form=~t), ARMA11=corARMA(p=1,q=1,form=~t), MA1=corARMA(p=0,q=1,form=~t))
  r <- lapply(names(cands), function(k) tryCatch(gls(y~t+mes, data=d, correlation=cands[[k]], method="ML"), error=function(e) NULL)); names(r) <- names(cands)
  r0 <- gls(y~t+mes, data=d, method="ML")
  aic <- sapply(r, function(x) if(is.null(x)) NA else AIC(x)); best <- names(which.min(aic))
  mm <- gls(y~t+mes, data=d, correlation=cands[[best]], method="ML")
  co <- summary(mm)$tTable["t",]; se <- co[2]
  ap <- 100*(exp(12*c(co[1], co[1]-1.96*se, co[1]+1.96*se))-1)
  cat(sprintf("%-6s best=%s AIC=%s  APC %.2f (%.2f; %.2f)\n", y, best, paste(round(aic,1),collapse="/"), ap[1],ap[2],ap[3]))
}
for (y in c("g","n","uti","med","media")) fit(y)
# model N diagnostics
cat("exact UTI pct 2015/2025:", 100*mean(b$uti[b$ano==2015]), 100*mean(b$uti[b$ano==2025]), "\n")
# model C N
cc <- b |> filter(!is.na(raca), !is.na(reg_saude), !is.na(dist_km))
cat("N complete model C:", nrow(cc), " hosp:", n_distinct(cc$CNES), " reg:", n_distinct(cc$reg_saude), " uf:", n_distinct(cc$uf_res), "\n")
ca <- b |> filter(!is.na(raca)); cat("N model A:", nrow(ca), " hosp:", n_distinct(ca$CNES), "\n")
