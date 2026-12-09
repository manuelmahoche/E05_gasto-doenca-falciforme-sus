suppressPackageStartupMessages({library(dplyr);library(tidyr);library(nlme);library(arrow)})
b <- readRDS(file.path(Sys.getenv("E05_ROOT"),"1.data","processed","sih_df_gasto.rds"))
sf <- read.csv(file.path(Sys.getenv("E05_ROOT"),"2.code","verificacao","ipca_saude_fator.csv"))
ip <- read.csv(file.path(Sys.getenv("E05_ROOT"),"2.code","verificacao","ipca_mensal.csv")); ref <- mean(ip$indice[ip$ano==2025])
chk <- merge(sf, transmute(ip, ano, mes, f=ref/indice)); cat("max |fator_ipca - recomputed|:", max(abs(chk$fator_ipca-chk$f)), "\n")
# 1. LOS range
print(b |> group_by(ano) |> summarise(los=mean(dias_perm,na.rm=TRUE)) |> summarise(min=min(los), max=max(los)))
# 2. state shares, state increase
st <- b |> group_by(uf_res) |> summarise(g=sum(val_tot_r)) |> mutate(p=100*g/sum(g)) |> arrange(-p); print(head(st,5))
per <- function(d) d |> mutate(per=case_when(ano %in% 2015:2016~"P0",ano %in% 2024:2025~"P1")) |> filter(!is.na(per))
su <- per(b) |> group_by(uf_res,per) |> summarise(g=sum(val_tot_r)/2,.groups="drop") |> pivot_wider(names_from=per,values_from=g,values_fill=0) |> mutate(d=P1-P0, pct=100*d/sum(d)) |> arrange(-pct); print(head(su,6)); cat("top5 sum:", sum(head(su$pct,5)), "\n")
# Goias outside state
go <- b |> filter(uf_res=="52"); cat("GO fora UF %:", 100*mean(go$fora_uf), " dest DF:", 100*mean(go$uf_hosp[go$fora_uf]=="53"), "\n")
fo <- b |> group_by(uf_res) |> summarise(p=100*mean(fora_uf)) |> arrange(-p); print(head(fo,4))
# 3. procedure modal etc
p <- b |> filter(PROC_REA=="0303020040")
print(p |> filter(ano %in% c(2015,2025)) |> group_by(ano) |> summarise(med_nom=median(val_tot_n)))
nu <- p |> filter(uti==0); mode_nom <- names(which.max(table(round(nu$val_tot_n,2)))); cat("modal nominal no UTI:", mode_nom, "\n")
mo <- nu |> filter(round(val_tot_n,2)==as.numeric(mode_nom)) |> group_by(ano) |> summarise(f=mean(fator)); cat("modal real change % 2015->2025 (mean factor):", 100*((as.numeric(mode_nom)*mo$f[mo$ano==2025])/(as.numeric(mode_nom)*mo$f[mo$ano==2015])-1), "\n")
mm <- function(d) d |> filter(ano %in% c(2015,2025)) |> group_by(ano) |> summarise(m=median(val_tot_r))
x <- mm(nu); cat("real median chg no UTI:", 100*(x$m[2]/x$m[1]-1), "\n"); x <- mm(p |> filter(uti==1)); cat("real median chg UTI:", 100*(x$m[2]/x$m[1]-1), "\n")
# 4. Parana
b$tmo <- grepl("^0505", b$PROC_REA); pr <- b |> filter(uf_res=="41")
cat("PR mean sem TMO:", mean(pr$val_tot_r[!pr$tmo]), " BR mean sem TMO:", mean(b$val_tot_r[!b$tmo]), "\n")
sul <- per(b) |> filter(regiao=="Sul") |> group_by(per) |> summarise(g=sum(val_tot_r)/2, tmo=sum(val_tot_r[tmo])/2); cat("TMO share of S increase %:", 100*diff(sul$tmo)/diff(sul$g), "\n")
# 5. Annual APC with t and z CIs + IPCA-saude
ap <- function(y, df=TRUE){ a <- data.frame(y=log(y), t=2015:2025); m <- gls(y~t,data=a,correlation=corAR1(form=~t),method="ML"); co <- summary(m)$tTable["t",]; z <- 1.96; tq <- qt(.975, 9)
  c(apc=100*(exp(co[1])-1), z_lo=100*(exp(co[1]-z*co[2])-1), z_hi=100*(exp(co[1]+z*co[2])-1), t_lo=100*(exp(co[1]-tq*co[2])-1), t_hi=100*(exp(co[1]+tq*co[2])-1)) }
an <- b |> group_by(ano) |> summarise(g=sum(val_tot_r), n=n(), uti=sum(val_uti_r), media=mean(val_tot_r))
cat("annual APC (z and t CIs):\n"); print(round(rbind(gasto=ap(an$g), n=ap(an$n), uti=ap(an$uti), media=ap(an$media)),2))
# w/o TMO annual
a2 <- b |> filter(!tmo) |> group_by(ano) |> summarise(g=sum(val_tot_r)); print(round(ap(a2$g),2))
# IPCA-saude
bs <- b |> left_join(sf |> select(ano,mes,fs=fator_saude), by=c("ano","mes")) |> mutate(vs=val_tot_n*fs)
asa <- bs |> group_by(ano) |> summarise(g=sum(vs), n=n(), media=mean(vs), med=median(vs))
cat("IPCA-Saude annual APC:\n"); print(round(rbind(gasto=ap(asa$g), media=ap(asa$media), med=ap(asa$med)),2))
ms <- bs |> group_by(ano,mes) |> summarise(g=sum(vs), media=mean(vs), med=median(vs), n=n(), .groups="drop") |> arrange(ano,mes); ms$t <- 1:nrow(ms); ms$mf <- factor(ms$mes)
apm <- function(y){ d <- data.frame(y=log(ms[[y]]), t=ms$t, mf=ms$mf); cands <- list(AR1=corARMA(p=1,q=0,form=~t), AR2=corARMA(p=2,q=0,form=~t), ARMA11=corARMA(p=1,q=1,form=~t)); r <- lapply(cands, function(k) gls(y~t+mf,data=d,correlation=k,method="ML")); best <- names(which.min(sapply(r,AIC))); co <- summary(r[[best]])$tTable["t",]; cat(y,best, round(100*(exp(12*c(co[1],co[1]-1.96*co[2],co[1]+1.96*co[2]))-1),2),"\n") }
for (y in c("g","media","med")) apm(y)
# decomposition with IPCA-saude
d <- per(bs); agg <- d |> group_by(per) |> summarise(N=n()/2, g=sum(vs)/2, m=g/N); dT <- diff(agg$g); cat("IPCA-Saude volume effect %:", 100*diff(agg$N)*mean(agg$m)/dT, "\n")
# 6. monthly APC with covid indicator
m <- b |> group_by(ano,mes) |> summarise(g=sum(val_tot_r), n=n(), .groups="drop") |> arrange(ano,mes); m$t <- 1:nrow(m); m$mf <- factor(m$mes); m$cov <- as.integer((m$ano==2020 & m$mes>=3) | m$ano==2021)
for (y in c("g","n")){ d <- data.frame(y=log(m[[y]]), t=m$t, mf=m$mf, cov=m$cov); k <- list(AR1=corARMA(p=1,q=0,form=~t), AR2=corARMA(p=2,q=0,form=~t), ARMA11=corARMA(p=1,q=1,form=~t)); r <- lapply(k, function(c) gls(y~t+mf+cov,data=d,correlation=c,method="ML")); best <- names(which.min(sapply(r,AIC))); tt <- summary(r[[best]])$tTable; cat(y,best,"APC", round(100*(exp(12*c(tt["t",1],tt["t",1]-1.96*tt["t",2],tt["t",1]+1.96*tt["t",2]))-1),2), " cov level %", round(100*(exp(c(tt["cov",1],tt["cov",1]-1.96*tt["cov",2],tt["cov",1]+1.96*tt["cov",2]))-1),1),"\n") }
# 7. HEMOPE all-cause
h <- as.data.frame(read_parquet(file.path(Sys.getenv("E05_ROOT"),"1.data","raw","sih_hospitais_ano.parquet"))); h <- h |> filter(CNES=="0000809") |> mutate(ano=as.integer(ANO_CMPT), n=as.numeric(n_aih)) |> group_by(ano) |> summarise(n=sum(n)); print(h |> filter(ano %in% c(2015:2017,2025)))
