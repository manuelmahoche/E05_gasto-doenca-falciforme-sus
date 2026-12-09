suppressPackageStartupMessages({library(dplyr);library(tidyr);library(nlme)})
b <- readRDS(file.path(Sys.getenv("E05_ROOT"),"1.data","processed","sih_df_gasto.rds"))
cat("N", nrow(b), " gasto", sum(b$val_tot_r), "\n")
# UTI share exact
print(b |> filter(ano %in% c(2015,2025)) |> group_by(ano) |> summarise(pct_uti=100*mean(uti), sh_uti_gasto=100*sum(val_uti_r)/sum(val_tot_r)))
# procedure
p <- b |> filter(PROC_REA=="0303020040")
print(p |> group_by(ano) |> summarise(n=n(), med_nom=median(val_tot_n), med_real=median(val_tot_r)) |> filter(ano %in% c(2015,2025)))
cat("share proc 2025:", 100*mean(b$PROC_REA[b$ano==2025]=="0303020040"), "\n")
p15 <- p |> filter(ano==2015); p25 <- p |> filter(ano==2025)
cat("nominal median change %:", 100*(median(p25$val_tot_n)/median(p15$val_tot_n)-1), " real:", 100*(median(p25$val_tot_r)/median(p15$val_tot_r)-1), "\n")
# HSCT
b$tmo <- grepl("^0505", b$PROC_REA)
cat("HSCT n:", sum(b$tmo), " gasto:", sum(b$val_tot_r[b$tmo]), " pct:", 100*sum(b$val_tot_r[b$tmo])/sum(b$val_tot_r), " pct AIH:", 100*mean(b$tmo), "\n")
print(b |> group_by(periodo = ifelse(ano %in% 2015:2016,"P0",ifelse(ano %in% 2024:2025,"P1",NA))) |> filter(!is.na(periodo)) |> summarise(tmo=sum(val_tot_r[tmo])/2, tot=sum(val_tot_r)/2, N=n()/2, Nsem=sum(!tmo)/2, media_sem=mean(val_tot_r[!tmo]), media=mean(val_tot_r)))
decomp <- function(d){
  d <- d |> mutate(periodo = case_when(ano %in% 2015:2016 ~ "P0", ano %in% 2024:2025 ~ "P1")) |> filter(!is.na(periodo))
  agg <- d |> group_by(periodo) |> summarise(N=n()/2, g=sum(val_tot_r)/2, m=g/N)
  dT <- diff(agg$g); vol <- diff(agg$N)*mean(agg$m); med <- diff(agg$m)*mean(agg$N)
  e <- d |> mutate(est=interaction(faixa,uti,regiao,drop=TRUE)) |> group_by(periodo,est) |> summarise(n=n(),c=mean(val_tot_r),.groups="drop") |> group_by(periodo) |> mutate(s=n/sum(n)) |> ungroup() |> select(periodo,est,s,c) |> pivot_wider(names_from=periodo,values_from=c(s,c)) |> filter(!is.na(c_P0),!is.na(c_P1)) |> mutate(s_P0=s_P0/sum(s_P0), s_P1=s_P1/sum(s_P1))
  comp <- sum((e$s_P1-e$s_P0)*(e$c_P0+e$c_P1)/2); within <- sum((e$c_P1-e$c_P0)*(e$s_P0+e$s_P1)/2)
  c(dT=dT, vol_pct=100*vol/dT, med_pct=100*med/dT, m0=agg$m[1], m1=agg$m[2], comp=comp, within=within, nr_NE=NA)
}
cat("--- sem TMO\n"); print(round(decomp(b |> filter(!tmo)),2))
cat("--- sem HEMOPE 0000809\n"); print(round(decomp(b |> filter(CNES!="0000809")),2)); cat("n sem HEMOPE:", sum(b$CNES=="0000809"), "\n")
# NE contribution sem HEMOPE
reg <- function(d){ d |> mutate(periodo=case_when(ano %in% 2015:2016~"P0",ano %in% 2024:2025~"P1")) |> filter(!is.na(periodo)) |> group_by(regiao,periodo) |> summarise(g=sum(val_tot_r)/2,.groups="drop") |> pivot_wider(names_from=periodo,values_from=g) |> mutate(d=P1-P0, pct=100*d/sum(d)) }
print(reg(b |> filter(CNES!="0000809")))
# SP share, PE
cat("SP(35) pct gasto:", 100*sum(b$val_tot_r[b$uf_res=="35"])/sum(b$val_tot_r), "\n")
pe <- b |> filter(uf_res=="26", ano %in% 2016:2017) |> count(ano); print(pe)
print(b |> filter(CNES=="0000809", ano %in% 2015:2017) |> count(ano))
# Paraná
pr <- b |> filter(uf_res=="41"); cat("PR n", nrow(pr), " media", mean(pr$val_tot_r), " pct TMO gasto:", 100*sum(pr$val_tot_r[pr$tmo])/sum(pr$val_tot_r), "\n")
# South region mean value
print(b |> mutate(per=case_when(ano %in% 2015:2016~"P0",ano %in% 2024:2025~"P1")) |> filter(!is.na(per)) |> group_by(regiao,per) |> summarise(m=mean(val_tot_r),n=n()/2,.groups="drop") |> pivot_wider(names_from=per,values_from=c(m,n)) |> mutate(rat=m_P1/m_P0, gast_rat=(m_P1*n_P1)/(m_P0*n_P0)))
# NE spending growth
# Annual mean/median 
# Theil decomposition per AIH
theilT <- function(x){mu <- mean(x); mean(x/mu*log(x/mu))}
tdec <- function(x,g){ d <- data.frame(x=x,g=g) |> filter(x>0); mu <- mean(d$x); T <- theilT(d$x); gs <- d |> group_by(g) |> summarise(n=n(),mu=mean(x),T=theilT(x),.groups="drop"); w <- gs$n/sum(gs$n)
  btw <- sum(w*(gs$mu/mu)*log(gs$mu/mu)); within <- sum(w*(gs$mu/mu)*gs$T); c(groups=nrow(gs), T=T, between=btw, within=within, pct_between=100*btw/T)}
for (g in c("CNES","reg_saude","uf_res","macro_saude","regiao")) cat(g, round(tdec(b$val_tot_r, b[[g]]),3), "\n")
cat("n zeros val:", sum(b$val_tot_r<=0), "\n")
