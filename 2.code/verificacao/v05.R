suppressPackageStartupMessages({library(dplyr);library(nlme)})
b <- readRDS(file.path(Sys.getenv("E05_ROOT"),"1.data","processed","sih_df_gasto.rds")); b$tmo <- grepl("^0505", b$PROC_REA)
ap <- function(y){ a <- data.frame(y=log(y), t=2015:2025); m <- gls(y~t,data=a,correlation=corAR1(form=~t),method="ML"); tt <- summary(m)$tTable["t",]; q <- qt(.975,9)
  round(100*(exp(c(tt[1],tt[1]-q*tt[2],tt[1]+q*tt[2]))-1),2) }
s <- b |> filter(!tmo) |> group_by(ano) |> summarise(g=sum(val_tot_r), m=mean(val_tot_r)); cat("sem TMO gasto t:", ap(s$g), " media t:", ap(s$m), "\n")
a <- b |> group_by(ano) |> summarise(g=sum(val_tot_r), n=n(), m=mean(val_tot_r), u=sum(val_uti_r)); cat("todas: gasto", ap(a$g), " n", ap(a$n), " media", ap(a$m), " uti", ap(a$u), "\n")
