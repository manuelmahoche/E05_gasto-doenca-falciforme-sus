suppressPackageStartupMessages({library(dplyr);library(nlme)})
b <- readRDS(file.path(Sys.getenv("E05_ROOT"),"1.data","processed","sih_df_gasto.rds"))
an <- b |> group_by(ano) |> summarise(g=sum(val_tot_r), n=n()) |> mutate(cov=as.integer(ano %in% 2020:2021))
for (y in c("g","n")) { d <- data.frame(y=log(an[[y]]), t=an$ano, cov=an$cov); m <- gls(y~t+cov,data=d,correlation=corAR1(form=~t),method="ML"); tt <- summary(m)$tTable
 cat(y,"APC z:", round(100*(exp(c(tt["t",1],tt["t",1]-1.96*tt["t",2],tt["t",1]+1.96*tt["t",2]))-1),2), " t:", round(100*(exp(c(tt["t",1]-qt(.975,8)*tt["t",2],tt["t",1]+qt(.975,8)*tt["t",2]))-1),2), " level z %:", round(100*(exp(c(tt["cov",1],tt["cov",1]-1.96*tt["cov",2],tt["cov",1]+1.96*tt["cov",2]))-1),1), " level t:", round(100*(exp(c(tt["cov",1]-qt(.975,8)*tt["cov",2],tt["cov",1]+qt(.975,8)*tt["cov",2]))-1),1), "\n") }
# without 2020-2021 annual
a2 <- an |> filter(!ano %in% 2020:2021)
for (y in c("g","n")) { d <- data.frame(y=log(a2[[y]]), t=a2$ano); m <- gls(y~t,data=d,correlation=corAR1(form=~t),method="ML"); tt <- summary(m)$tTable; cat("w/o2020-21",y, round(100*(exp(c(tt["t",1],tt["t",1]-1.96*tt["t",2],tt["t",1]+1.96*tt["t",2]))-1),2),"\n") }
