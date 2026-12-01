

library(here)
library(tidync)
library(tidyverse)
library(collapse)

out<-tidync(here("consumption", "data-raw", "outputFolder", "outputGOA02357_test.nc"))
outprod<-tidync(here("consumption", "data-raw", "outputFolder","outputGOA02357_testPROD.nc"))

fg<-"Steller_sea"


# Extract and download relevant variables ---------------------------------

# This is slower than just using pure matrices but it is a bit cleaner
# and I don't need the speed

#Extract from the output .nc file the appropriate reserve N time series variables
resN_vars <- hyper_vars(out) |> # all variables in the .nc file active grid
  filter(grepl("_ResN",name) & grepl(fg,name))  # filter for reserve N and functional group

#Extract from the output .nc file the appropriate structural N time series variables
strucN_vars <- hyper_vars(out) |> # all variables in the .nc file active grid
  filter(grepl("_StructN",name) & grepl(fg,name))  # filter for structural N and functional group

# Get numbers by box
abun_vars <- hyper_vars(out) |> # all variables in the .nc file active grid
  filter(grepl("_Nums",name) & grepl(fg,name))  # filter for abundance variables and functional group

out_vars<-bind_rows(resN_vars, strucN_vars, abun_vars)

eat_vars <- outprod |>
  activate("D1,D0") |>
  hyper_vars() |> # all variables in the .nc file active grid
  filter(grepl("_Eat",name) & grepl(fg,name)) # filter for Eat and functional group

# Download data from nc files
out.df<-out |>
  hyper_tibble(select_var = c(out_vars$name)) |>
  pivot_longer(-c(z:t)) |> # for some reason I could not get the regex pattern to work here
  separate_wider_regex(cols=name,
                         patterns = c(
                           species = "^.*?(?=[0-9])", 
                           age = "[0-9]+",
                           variable = ".*$"
                         )) |>
  mutate(across(where(is.character), ~ str_remove_all(., "_")))

eat.df<-outprod |>
  activate("D1,D0") |>
  hyper_tibble(select_var = eat_vars$name) |>
  pivot_longer(-c(b:t)) |> # for some reason I could not get the regex pattern to work here
  separate_wider_regex(cols=name,
                       patterns = c(
                         species = "^.*?(?=[0-9])", 
                         age = "[0-9]+",
                         variable = ".*$"
                       )) |>
  mutate(across(where(is.character), ~ str_remove_all(., "_")))

# Just a note that these vary over time, which affects the outputs if you use time-specific volume estimates
volumes <- out |>
  hyper_filter(t=t==0)|>
  hyper_tibble(select_var="volume") 

# Combine and calculate consumption ---------------------------------------

biomass<-out.df |>
  fsubset(variable=="ResN" | variable=="StructN" | variable=="Nums")|>
  fgroup_by(z, b, t, species, age)|>
  fsummarise(biomass=(value[variable=="ResN"] + value[variable=="StructN"])*value[variable=="Nums"],
             abundance=value[variable=="Nums"]) |>
  fungroup()|>
  fgroup_by(b,t,species, age)|>
  fmutate(sum_biomass=sum(biomass), prop_biomass=biomass/sum_biomass) |>
  fungroup()

consume<-join(biomass, eat.df |> fselect(b, t, species, age, value) |> rename(eat=value), how="full",multiple=T) |>
  join(volumes, how="full", multiple=T)|>
  fmutate(dist_eat=if_else(!is.nan(prop_biomass), eat*prop_biomass * volume*(20*5.7/1000000000),0))


daily_consume<-consume |>
  group_by(species,t, age) |>
  summarise(daily_eat_mt=sum(dist_eat), abund=sum(abundance)) |>
  ungroup()|>
  group_by(species, age)|>
  arrange(t)|>
  mutate(ts=(1:n()-1)*73) |>
  ungroup() |>
  filter(ts>0)|>
  group_by(age) |>
  complete(ts = full_seq(ts, 1), fill = list(daily_eat_mt = NA)) |>
  arrange(ts) |>
  mutate(daily_eat_mt = approx(ts, daily_eat_mt, xout = ts)$y,
         abund=approx(ts, abund, xout=ts)$y,
         t=as.POSIXct(t[1])+days(ts-min(ts)),
         tsyear=ts/365) |>
  ungroup()|>
  mutate(species=species[1]) |>
  filter(tsyear>=30) # Removes data during the 30 year burn in


