library(tidyverse)

IC_AGE1_ONLY = FALSE

source("demo/cod_model/parameters.cod.R")
# source("demo/cod_model/simulator.7.R")
source("demo/cod_model/simulator.8_matprocess_fixed.R")

res = simulate(0,45,display=T)

df <- read.delim("iebt_fishmodel_communityprops.txt", header=F)

## Time/age alignment between the C++ output (df) and the R model (res)
## (see also the comments in tests/iebt_fish_model.cpp)
## - C++ integer time t = start of R year t+1, after that year's maturation step.
##   So C++ time t <-> R row t+1 of res$N and res$MAT (row 1 = initial condition = t = 0).
## - res$summaries row y holds end-of-year values: TSB_e/SSB_e are computed from N[y+1,] and MAT[y+1,].
##   So summaries row y <-> C++ time t = y (plotted at x = 1:250, not 0:249).
## - In df, rows of var U_tot/mat are labelled with the age class a (cohorts at x = a + 0.001).
##   U_tot is stored as MINUS the numbers in that class (difference of "above" integrals), hence -value below.

p1 = df |> setNames(c("t", "a", "var", "value")) |> 
  filter(var == "ssb", t > 0) |>   # C++ ssb at t=0 is all-immature IC (0); R summaries start at t=1
  pivot_wider(names_from = var, values_from=value) |> 
  ggplot() +
  geom_line(aes(x=t, y=ssb/1e9), col="cyan3") + 
  # summaries row y = end of year y = C++ time t = y  ->  x = 1:250
  geom_point(data = tibble(y=res$summaries$SSB/1e9, x=1:250)[1:100,],
             aes(x=x,y=y), col="red") + 
  labs(y="SSB (MT)", x="Years")

p1.1 = df |> setNames(c("t", "a", "var", "value")) |> 
  filter(var == "tsb") |>
  pivot_wider(names_from = var, values_from=value) |> 
  ggplot() +
  geom_line(aes(x=t, y=tsb/1e9), col="cyan3") + 
  # summaries row y = end of year y = C++ time t = y  ->  x = 1:250
  # (C++ tsb at t=0 is the IC; it equals sum(N[1,]*W) in R, which summaries does not hold)
  geom_point(data = tibble(y=res$summaries$TSB/1e9, x=1:250)[1:100,],
             aes(x=x,y=y), col="red") + 
  labs(y="TSB (MT)", x="Years")


matobs<-c(0,0,0.0002,0.0029,0.0565,0.3240,0.6361,0.8451,0.9473,0.9838,0.9944,0.9964,1) # maturity-at-age
  
p2 = df |> setNames(c("t", "a", "var", "value")) |> 
  filter(var == "mat") |>
  filter(t > 50) |>
  ggplot() + 
  geom_line(aes(x=a, y=value, group=t, col=t)) + 
  scale_color_viridis_c(direction = -1) + 
  # matobs[i] is the ogive at age i, and C++ maturity at integer t (post-maturation) should equal omega(a) at age a
  geom_point(data = tibble(x=1:length(matobs), y=matobs), aes(x=x, y=y), col="red")+
  labs(y="maturity", x="age") + 
  xlim(c(0,15))

p3 = df |> setNames(c("t", "a", "var", "value")) |> 
  filter(var == "U_tot") |> 
  filter(t > 50, a > 0) |>
  ggplot() + 
  geom_line(aes(x=a, y=-value/1e9, group=t, col=t)) +   # -value: U_tot is stored negated
  scale_color_viridis_c(direction = -1) + 
  # scale_x_log10() + 
  # scale_y_log10() + 
  # N row 250 = start of year 250 = C++ t = 249 (equilibrium); columns are ages 1..30, same as the C++ labels
  geom_point(data = tibble(y=res$N[250,]/1e9, x=1:30),
             aes(x=x,y=y), col="red") + 
  labs(y="Number (billions)", x="age") 

p4 <- df |> setNames(c("t", "a", "var", "value")) |> 
  filter(var == "U_tot") |> 
  filter(a > 1) |>
  ggplot() + 
  geom_raster(aes(x=t, fill=log(1-value/1e6), y=a)) +   # 1-value/1e6 = 1 + numbers(mn), since U_tot is negated
  scale_color_viridis_c(direction = 1) + 
  labs(y="age", x="years", fill="log(number (mn))")

p5 <- df |> setNames(c("t", "a", "var", "value")) |> 
  filter(var == "mat") |> 
  filter(a > 1) |>
  ggplot() + 
  geom_raster(aes(x=t, fill=value, y=a)) + 
  scale_color_viridis_c(direction = 1) + 
  labs(y="age", x="years", fill="mat")


# Mean maturity, per row of N/MAT (start of year). simulate() does not return this, so compute it here.
res$mat = rowSums(res$N*res$MAT)/rowSums(res$N)

p6 = df |> setNames(c("t", "a", "var", "value")) |> 
  filter(var %in% c("U_tot", "mat")) |> 
  pivot_wider(names_from=var, values_from=value) |> 
  group_by(t) |> 
  filter(t > 0) |>
  summarize(mat = sum(U_tot*mat)/sum(U_tot)) |>
  ggplot() + 
  geom_line(aes(x=t, y=mat), col="cyan3") + 
  # Unlike summaries, N/MAT row y is the START of year y = C++ time t = y-1  ->  x = 0:249.
  # [2:100] drops row 1 (t = 0, IC) to match filter(t > 0) above.
  # Note: C++ age classes cover ages 0..28 only, and IC cohorts are binned imperfectly until t = 30 (see cpp).
  geom_point(data = tibble(y=res$mat, x=0:249)[2:100,],
             aes(x=x,y=y), col="red") + 
  labs(y="maturity", x="Years") 


library(patchwork)  

print(
  (p1 + p1.1) / (p3 + (p3+scale_x_log10()+scale_y_log10()))  / (p2 + p6) / (p4 + p5)
)

