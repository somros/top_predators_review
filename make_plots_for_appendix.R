pacman::p_load(tidyverse, RColorBrewer, here)

# ── Inputs ────────────────────────────────────────────────────────────────────

diet_file <- here("data", "outputGOA_000DietCheck.txt")
grps_file <- here("data", "GOA_Groups.csv")

# Output folder takes the stem of the diet file (e.g. "outputGOA_000DietCheck")
out_dir <- here(tools::file_path_sans_ext(basename(diet_file)))
dir.create(out_dir, showWarnings = FALSE)

# ── Load & process data ───────────────────────────────────────────────────────

grps <- read.csv(grps_file, header = TRUE)

pred_names <- grps %>%
  filter(GroupType %in% c("MAMMAL", "BIRD")) %>%
  pull(Name)

diet <- read.table(diet_file, sep = " ", header = TRUE)

diet_long <- diet %>%
  filter(Time < max(Time)) %>%          # drop incomplete last time step
  mutate(Time = Time / 365) %>%
  filter(Time >= 25, Time <= 30) %>%    # equilibrium window: years 25–30 (5 steps/yr)
  rowwise() %>%
  mutate(row_sum = sum(c_across(KWT:DR))) %>%
  ungroup() %>%
  filter(row_sum > 0) %>%              # drop time steps when predator is out of domain (migrants)
  select(-row_sum) %>%
  group_by(Predator, Cohort) %>%
  summarise(across(KWT:DR, mean), .groups = "drop") %>%
  pivot_longer(-c(Predator, Cohort), names_to = "Prey", values_to = "Prop") %>%
  left_join(grps %>% select(Code, Name, LongName), by = c("Predator" = "Code")) %>%
  rename(Predator_Name = Name, Predator_LongName = LongName) %>%
  select(-Predator) %>%
  left_join(grps %>% select(Code, Name, LongName), by = c("Prey" = "Code")) %>%
  rename(Prey_Name = Name, Prey_LongName = LongName) %>%
  select(Prop, Predator_Name, Predator_LongName, Cohort, Prey_Name, Prey_LongName) %>%
  filter(Prop > 0.001) %>%
  filter(Predator_Name %in% pred_names)

# ── Plot function ─────────────────────────────────────────────────────────────

create_diet_plot <- function(pred) {
  n <- diet_long %>%
    filter(Predator_Name == pred) %>%
    pull(Prey_Name) %>%
    unique() %>%
    length()
  
  colors <- colorRampPalette(brewer.pal(9, "Set1"))(n)
  
  diet_long %>%
    filter(Predator_Name == pred) %>%
    ggplot(aes(x = Cohort + 1, y = Prop * 100, fill = Prey_LongName)) +
    geom_bar(stat = "identity", position = "stack") +
    scale_fill_manual(values = colors) +
    scale_x_continuous(breaks = 1:10) +
    theme_bw() +
    labs(
      title = grps %>% filter(Name == pred) %>% pull(LongName),
      x     = "Age class",
      y     = "Diet composition (%)",
      fill  = "Prey"
    )
}

# ── Save plots ────────────────────────────────────────────────────────────────

for (pred in pred_names) {
  p <- create_diet_plot(pred)
  
  # Skip predators absent from the diet data
  if (nrow(p$data) == 0) next
  
  fname <- file.path(out_dir, paste0(pred, "_diet.png"))
  ggsave(fname, plot = p, width = 7, height = 5, dpi = 150)
  message("Saved: ", fname)
}

message("\nDone — plots written to: ", out_dir)