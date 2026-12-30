## Compare the C++ cod model with the discrete R model (v8-fixed) at different harvest proportions h.
## Run from the repository root, after building the C++ demo:
##   make libpspm && cd demo/cod_model && make

library(tidyverse)

IC_AGE1_ONLY = FALSE   # must match _IC_AGE1_ONLY_ in iebt_fish_model.cpp

source("demo/cod_model/parameters.cod.R")
source("demo/cod_model/simulator.8_matprocess_fixed.R")

h_vec = round(seq(0, 0.95, by=0.05), 2)

## ---- C++ ----
# The model is run from here, so that its output always corresponds to h_vec and to the current executable
exe = "demo/cod_model/iebt_fish_model.exec"
src = c("demo/cod_model/iebt_fish_model.cpp", "demo/cod_model/cod_model.h", "lib/libpspm.a")
if (!file.exists(exe)) stop(exe, " not found. Build it first.")
if (any(file.mtime(src) > file.mtime(exe), na.rm=T)) stop(exe, " is older than its sources. Rebuild it first.")

wd = setwd(dirname(exe))  # the executable writes its output to the current directory
status = system2(paste0("./", basename(exe)), args = as.character(h_vec), stdout = FALSE)
setwd(wd)
if (status != 0) stop(exe, " failed")

df_cpp = read.delim("demo/cod_model/iebt_fishmodel_harvest.txt")

## ---- R ----
# Time alignment, as in analysis_codmodel.R: C++ time t <-> row t of res$summaries (SSB, TSB and R at the end of
# year t, and Y during year t), and row t+1 of res$N and res$MAT, which therefore end at t = years-1
df_r = map(h_vec, function(h){
  res = simulate(h, LF50)
  N_y   = rowSums(res$N)
  mat_y = rowSums(res$N*res$MAT)/N_y
  tibble(h = h, t = 1:years,
         ssb = res$summaries$SSB, tsb = res$summaries$TSB, R = res$summaries$R, Y = res$summaries$Y,
         N = lead(N_y), mat = lead(mat_y))
}) |> list_rbind()

labels = c(ssb = "SSB (MT)", tsb = "TSB (MT)", Y = "Yield (MT/yr)",
           R = "Recruits (billions/yr)", N = "Total number (billions)", mat = "Mature fraction")

df = bind_rows(list(cpp = df_cpp, r = df_r), .id = "model") |>
  mutate(mat = if_else(N < 1, NA, mat)) |>   # mature fraction is meaningless once the stock is extinct (less than 1 fish)
  pivot_longer(all_of(names(labels)), names_to = "var") |>
  pivot_wider(names_from = model, values_from = value) |>
  filter(!is.na(r), !is.na(cpp)) |>
  mutate(var = factor(var, levels = names(labels)))

## ---- Errors ----
# Largest difference over all years, relative to the largest value in that run. (Not relative to the value in each
# year: when the stock collapses, the C++ solver removes cohorts with less than ebt_ucut = 1e-10 fish, but R keeps them)
err = df |>
  group_by(h, var) |>
  summarize(err = max(abs(cpp-r))/max(abs(r), 1e-300), .groups = "drop") |>
  pivot_wider(names_from = var, values_from = err)

cat("Max difference between C++ and R over", years, "years, relative to the largest value in each run:\n")
print(as.data.frame(err), digits=2)

## ---- Plot: mean over the years after the transient, vs h ----
df_mean = df |>
  filter(t > skip) |>
  group_by(h, var) |>
  summarize(cpp = mean(cpp), r = mean(r), .groups = "drop") |>
  mutate(across(c(cpp, r), ~ if_else(var == "mat", .x, .x/1e9)))

p = ggplot(df_mean, aes(x=h)) +
  geom_line(aes(y=cpp, col="C++ (libpspm)"), linewidth=0.8) +
  geom_point(aes(y=r, col="R (v8-fixed)"), size=1.8) +
  facet_wrap(~var, scales="free_y", labeller = as_labeller(labels)) +
  scale_color_manual(values = c("C++ (libpspm)"="cyan3", "R (v8-fixed)"="red"), name=NULL) +
  guides(color = guide_legend(override.aes = list(linetype=c(1,0), shape=c(NA,16)))) +
  expand_limits(y=0) +
  labs(x="Harvest proportion, h", y=NULL, subtitle=paste0("Mean over years ", skip+1, "-", years)) +
  theme_bw() +
  theme(legend.position="top", strip.background=element_blank(), panel.grid.minor=element_blank())

print(p)
