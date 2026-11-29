#!/usr/bin/env Rscript
# =============================================================================
# Figure 1 — Common Loon study-area map
# Points = collection locations; color = EcoSeason (Wong palette); shape = Disease vs Trauma
# Design rationale: EcoSeason is a bird property (color), NOT geography (no region shading).
# The inland-freshwater -> coastal-marine spread IS the ecological transition.
# =============================================================================
#
# SETUP (run once in R):
#   install.packages(c("sf","ggplot2","dplyr","readr","tidygeocoder",
#                      "rnaturalearth","rnaturalearthdata","ggspatial"))
#   # rnaturalearthhires may be needed for state detail:
#   # install.packages("rnaturalearthhires", repos="https://ropensci.r-universe.dev")
#
# INPUT: tableB.tsv (TV, Age, Sex, Cause_of_death, EcoSeason, State, Markers)
# OUTPUT: Fig1_study_area_map.pdf  (vector, journal-ready) + .png (preview)
# =============================================================================

library(sf)
library(ggplot2)
library(dplyr)
library(readr)
library(tidygeocoder)
library(rnaturalearth)

# ---- 1. Load bird data -------------------------------------------------------
birds <- read_tsv("tableB.tsv", show_col_types = FALSE) %>%
  filter(grepl("^TV", TV))   # drop any q2:types / header cruft

# ---- 2. Location cleanup + manual overrides ---------------------------------
# Automated geocoding handles clean "Town, State". Messy entries get manual
# lat/long here (water bodies, marine strandings, and unknowns).
# EDIT THESE if you have better coordinates (e.g. exact pond locations).
manual_coords <- tribble(
  ~raw,                  ~lat,      ~long,     ~note,
  "Cape Cod, NMFS",      41.6688,  -70.2962,  "marine stranding, Cape Cod representative pt",
  "Powder Mill Pond",    42.9865,  -71.8890,  "Powder Mill Pond, NH (Hillsborough Co)",
  "Lower Suncook Lake",  43.3115,  -71.2662,  "Lower Suncook Lake, Barnstead NH",
  "Long Pond, ME",       44.0500,  -70.5300,  "AMBIGUOUS - Long Pond ME (verify which one)",
  "Long Lake, ME",       44.0800,  -70.6100,  "AMBIGUOUS - Long Lake ME (verify which one)",
  "Peacham Pond, VT",    44.3300,  -72.1800,  "Peacham Pond, VT",
  "Winter Harbor, ME",   44.3970,  -68.0870,  "Winter Harbor, ME (coastal)"
)
# Locations with NO usable geography -> excluded from the map (noted in legend)
drop_locations <- c("none indicated", "Unknown, ME", "NH")

birds <- birds %>%
  mutate(loc_raw = State) %>%
  filter(!loc_raw %in% drop_locations)

n_dropped <- nrow(read_tsv("tableB.tsv", show_col_types = FALSE) %>%
                    filter(grepl("^TV", TV), State %in% drop_locations))
cat("Birds excluded from map (no usable location):", n_dropped, "\n")

# ---- 3. Geocode the clean town names ----------------------------------------
to_geocode <- birds %>%
  filter(!loc_raw %in% manual_coords$raw) %>%
  distinct(loc_raw) %>%
  # ensure "Town, ST, USA" for better hits
  mutate(query = ifelse(grepl(",", loc_raw), paste0(loc_raw, ", USA"),
                        paste0(loc_raw, ", USA")))

cat("Geocoding", nrow(to_geocode), "unique clean locations...\n")
geo <- to_geocode %>%
  geocode(address = query, method = "osm", lat = lat, long = long)

# combine geocoded + manual
coords <- bind_rows(
  geo %>% select(loc_raw, lat, long),
  manual_coords %>% select(loc_raw = raw, lat, long)
)

# report any geocoding failures to fix by hand
failed <- coords %>% filter(is.na(lat) | is.na(long))
if (nrow(failed) > 0) {
  cat("\n*** GEOCODING FAILED for these - add to manual_coords: ***\n")
  print(failed$loc_raw)
}

# ---- 4. Join coords back to birds; jitter shared locations ------------------
birds_geo <- birds %>%
  left_join(coords, by = "loc_raw") %>%
  filter(!is.na(lat)) %>%
  # tiny jitter so birds from the same town don't fully overlap
  mutate(lat  = lat  + runif(n(), -0.04, 0.04),
         long = long + runif(n(), -0.04, 0.04))

# ---- 5. Tidy factor labels ---------------------------------------------------
birds_geo <- birds_geo %>%
  mutate(
    EcoSeason = factor(EcoSeason,
                       levels = c("Breeding","Freshwater_Nonbreeding","Saltwater"),
                       labels = c("Breeding (freshwater)","Freshwater non-breeding","Wintering (marine)")),
    DvT = factor(Cause_of_death %in% c("Trauma"),
                 levels = c(FALSE, TRUE),
                 labels = c("Disease-associated","Trauma-associated"))
  )

# ---- 6. Base map: New England states -----------------------------------------
states <- ne_states(country = "United States of America", returnclass = "sf")
ne <- states %>% filter(name %in% c("Maine","New Hampshire","Vermont",
                                     "Massachusetts","Connecticut","Rhode Island","New York"))

# Wong colorblind-safe palette (match your other figures)
wong <- c("Breeding (freshwater)"      = "#0072B2",  # blue
          "Freshwater non-breeding"    = "#009E73",  # green
          "Wintering (marine)"         = "#D55E00")  # vermillion

# ---- 7. Plot -----------------------------------------------------------------
p <- ggplot() +
  geom_sf(data = ne, fill = "grey96", color = "grey70", linewidth = 0.3) +
  geom_point(data = birds_geo,
             aes(x = long, y = lat, color = EcoSeason, shape = DvT),
             size = 3, stroke = 1.1, alpha = 0.9) +
  scale_color_manual(values = wong, name = "Ecological season") +
  scale_shape_manual(values = c("Disease-associated" = 16, "Trauma-associated" = 17),
                     name = "Cause of death") +
  coord_sf(xlim = c(-73.5, -66.8), ylim = c(41.2, 47.5), expand = FALSE) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 12) +
  theme(panel.grid = element_line(color = "grey92", linewidth = 0.2),
        legend.position = "right",
        legend.key = element_blank(),
        panel.background = element_rect(fill = "aliceblue", color = NA),
        panel.border = element_rect(color = "grey60", fill = NA, linewidth = 0.4))

# ---- 8. Export (journal specs: 170mm wide, 300 dpi, fonts embedded) ----------
ggsave("Fig1_study_area_map.pdf", p, width = 170, height = 150, units = "mm",
       device = cairo_pdf)                 # cairo_pdf embeds fonts
ggsave("Fig1_study_area_map.png", p, width = 170, height = 150, units = "mm",
       dpi = 300)                          # preview

cat("\nDone. Wrote Fig1_study_area_map.pdf (+ .png preview)\n")
cat("Birds plotted:", nrow(birds_geo), "\n")
cat("\n*** CHECK THE 'AMBIGUOUS' entries in manual_coords (Long Pond / Long Lake) ***\n")
cat("*** and verify Cape Cod strandings are placed sensibly. ***\n")
