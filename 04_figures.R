# ============================================================
# 04_figures.R
# Generate Figures 1-3 and main-text Tables 1-2 from the fitted primary analysis objects.
# Run 02_primary_analysis.R first.
#
# Figure 1: geographic sampling coverage for the three focal species
# Figure 2: model-predicted P(Female) by species and age class
# Figure 3: age-specific latitude and longitude slopes
# Table 1: demographic composition for all six study species
# Table 2: within-species immature-adult differences in geographic slopes
# ============================================================


library(data.table)
library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)
library(scales)
library(sf)
library(rnaturalearth)
library(rnaturalearthdata)
library(flextable)
library(officer)


# ============================================================
# 0. CHECK REQUIRED INPUTS AND DEFINE PLOT SETTINGS
# ============================================================

required_objects <- c(
  "results",
  "comparative_primary",
  "comparative_df",
  "m_comparative_full",
  "focal_species",
  "species_order",
  "species_ids",
  "csv_file",
  "months_keep",
  "primary_start_month",
  "primary_start_day",
  "primary_end_month",
  "primary_end_day",
  "countries_keep",
  "lon_min",
  "lon_max",
  "lat_min",
  "lat_max"
)

missing_objects <- required_objects[
  !vapply(
    required_objects,
    exists,
    logical(1),
    envir = .GlobalEnv,
    inherits = FALSE
  )
]

if (length(missing_objects) > 0L) {
  stop(
    "Missing required object(s): ",
    paste(missing_objects, collapse = ", "),
    ". Run 01_functions.R and 02_primary_analysis.R first."
  )
}


focal_display_order <- c(
  "Rufous",
  "Black-chinned",
  "Ruby-throated"
)

retained_display_order <- c(
  focal_display_order,
  "Calliope",
  "Broad-tailed",
  "Allen's"
)

stopifnot(
  identical(focal_species, focal_display_order),
  identical(species_order, retained_display_order)
)


# Load map boundaries shared by Figures 1 and 2.
us_states <- map_data("state")

world_map <- map_data("world") %>%
  filter(
    region %in% c("USA", "Canada")
  )


get_ci_cols <- function(x) {
  lower <- intersect(
    c("asymp.LCL", "lower.CL"),
    names(x)
  )[1]
  
  upper <- intersect(
    c("asymp.UCL", "upper.CL"),
    names(x)
  )[1]
  
  if (
    length(lower) == 0L ||
    length(upper) == 0L ||
    is.na(lower) ||
    is.na(upper)
  ) {
    stop("Could not identify confidence-interval columns.")
  }
  
  c(lower = lower, upper = upper)
}


fmt_p <- function(x) {
  ifelse(
    is.na(x),
    "",
    ifelse(
      x < 0.001,
      "<0.001",
      sprintf("%.3f", x)
    )
  )
}


standardize_emm <- function(x, axis, result_type) {
  x <- as.data.frame(x)
  ci <- get_ci_cols(x)
  
  if ("estimate" %in% names(x)) {
    est <- x$estimate
  } else {
    trend_col <- grep("\\.trend$", names(x), value = TRUE)[1]
    
    if (length(trend_col) == 0L || is.na(trend_col)) {
      stop("Could not identify trend column.")
    }
    
    est <- x[[trend_col]]
  }
  
  tibble(
    Axis = axis,
    Result = result_type,
    Species =
      if ("Species" %in% names(x)) as.character(x$Species) else "",
    Age =
      if ("Immature_f" %in% names(x)) as.character(x$Immature_f) else "",
    Contrast =
      if ("contrast" %in% names(x)) as.character(x$contrast) else "",
    Estimate = est,
    SE = x$SE,
    CI_low = x[[ci["lower"]]],
    CI_high = x[[ci["upper"]]],
    z =
      if ("z.ratio" %in% names(x)) x$z.ratio else NA_real_,
    p = x$p.value
  )
}


nice_ft <- function(x, font_size = 9) {
  flextable(x) %>%
    theme_booktabs() %>%
    fontsize(size = font_size, part = "all") %>%
    bold(part = "header") %>%
    align(align = "center", part = "header") %>%
    valign(valign = "center", part = "all") %>%
    autofit()
}


# ============================================================
# FIGURE 1
# Geographic coverage of primary-analysis records
# ============================================================

# ------------------------------------------------------------
# 1.1 Build the common 100-km grid used for sampling counts
# ------------------------------------------------------------

land <- rnaturalearth::ne_countries(
  country = c(
    "United States of America",
    "Canada"
  ),
  returnclass = "sf"
)

land_5070 <- st_transform(
  land,
  5070
)

land_union_5070 <- st_union(
  land_5070
)

grid_geom <- st_make_grid(
  land_union_5070,
  cellsize = c(
    100000,
    100000
  ),
  what = "polygons",
  square = TRUE
)

grid_5070 <- st_sf(
  cell_id = seq_along(
    grid_geom
  ),
  geometry = grid_geom
)

grid_5070 <- grid_5070[
  lengths(
    st_intersects(
      grid_5070,
      land_union_5070
    )
  ) > 0,
  ,
  drop = FALSE
]


# ------------------------------------------------------------
# 1.2 Assign primary-analysis records to grid cells by species
# ------------------------------------------------------------

make_sampling_cells <- function(
    res,
    species_name
) {
  pts <- st_as_sf(
    res$data_points,
    coords = c(
      "lon_dd",
      "lat_dd"
    ),
    crs = 4326,
    remove = FALSE
  ) %>%
    st_transform(
      5070
    )
  
  counts <- st_join(
    pts,
    grid_5070,
    join = st_intersects,
    left = FALSE
  ) %>%
    st_drop_geometry() %>%
    count(
      cell_id,
      name = "N"
    )
  
  # Every primary-analysis record must be assigned exactly once.
  if (sum(counts$N) != nrow(res$data_points)) {
    stop(
      "Figure 1 grid assignment did not preserve the exact number of ",
      "primary-analysis records for ", species_name, "."
    )
  }
  
  grid_5070 %>%
    inner_join(
      counts,
      by = "cell_id"
    ) %>%
    mutate(
      Species = species_name
    ) %>%
    st_transform(
      4326
    )
}


sampling_sf <- do.call(
  rbind,
  lapply(
    focal_display_order,
    function(sp) {
      make_sampling_cells(
        results[[sp]],
        sp
      )
    }
  )
)

sampling_sf$Species <- factor(
  sampling_sf$Species,
  levels = focal_display_order
)


# ------------------------------------------------------------
# 1.3 Set the plotting extent from occupied grid cells
# ------------------------------------------------------------

fig1_bbox <- st_bbox(
  sampling_sf
)

fig1_extent_pad <- 0.5

fig1_xlim <- c(
  min(-102, unname(fig1_bbox["xmin"]) - fig1_extent_pad),
  max(-72.5, unname(fig1_bbox["xmax"]) + fig1_extent_pad)
)

fig1_ylim <- c(
  min(24, unname(fig1_bbox["ymin"]) - fig1_extent_pad),
  max(43.5, unname(fig1_bbox["ymax"]) + fig1_extent_pad)
)


# ------------------------------------------------------------
# 1.4 Define map labels, scale bar, and north arrow
# ------------------------------------------------------------

# Coordinates are longitude and latitude in decimal degrees.
fig1_labels <- data.frame(
  x = c(-90, -74, -97.3, -79.4, -100),
  y = c(27.2, 31.5, 41.3, 45.2, 25.2),
  label = c(
    "Gulf of Mexico",
    "Atlantic\nOcean",
    "United States",
    "Canada",
    "Mexico"
  ),
  type = c(
    "water",
    "water",
    "country",
    "country",
    "country"
  )
)

# The maps use unprojected coordinates, so east-west distance per degree
# varies with latitude. The bar is calculated at the central map latitude,
# which is also where coord_sf() sets the aspect ratio.
fig1_scale_km <- 500
fig1_scale_lat <- mean(fig1_ylim)
fig1_scale_width <- fig1_scale_km / (
  111.32 * cos(fig1_scale_lat * pi / 180)
)
fig1_scale_xmax <- -70
fig1_scale_xmin <- fig1_scale_xmax - fig1_scale_width
fig1_scale_y <- 25.2

message(
  "Figure 1 scale bar calculated at ",
  round(fig1_scale_lat, 1),
  " degrees N."
)


# ------------------------------------------------------------
# 1.5 Build Figure 1
# ------------------------------------------------------------

fig1 <- ggplot() +
  geom_path(
    data = world_map,
    aes(
      x = long,
      y = lat,
      group = group
    ),
    inherit.aes = FALSE,
    colour = "grey50",
    linewidth = 0.35
  ) +
  geom_path(
    data = us_states,
    aes(
      x = long,
      y = lat,
      group = group
    ),
    inherit.aes = FALSE,
    colour = "grey75",
    linewidth = 0.25
  ) +
  geom_sf(
    data = sampling_sf,
    aes(
      fill = N
    ),
    inherit.aes = FALSE,
    color = "white",
    linewidth = 0.1
  ) +
  geom_text(
    data = fig1_labels[fig1_labels$type == "water", ],
    aes(
      x = x,
      y = y,
      label = label
    ),
    inherit.aes = FALSE,
    colour = "steelblue4",
    fontface = "italic",
    size = 3,
    lineheight = 0.9
  ) +
  geom_text(
    data = fig1_labels[fig1_labels$type == "country", ],
    aes(
      x = x,
      y = y,
      label = label
    ),
    inherit.aes = FALSE,
    colour = "grey30",
    size = 3
  ) +
  # Scale bar
  annotate(
    "segment",
    x = fig1_scale_xmin,
    xend = fig1_scale_xmax,
    y = fig1_scale_y,
    yend = fig1_scale_y,
    linewidth = 0.8
  ) +
  annotate(
    "text",
    x = (fig1_scale_xmin + fig1_scale_xmax) / 2,
    y = fig1_scale_y + 0.8,
    label = paste(fig1_scale_km, "km"),
    size = 3
  ) +
  # North arrow
  annotate(
    "segment",
    x = fig1_scale_xmax - 0.6,
    xend = fig1_scale_xmax - 0.6,
    y = 27.2,
    yend = 29.2,
    linewidth = 0.6,
    arrow = grid::arrow(
      length = grid::unit(2, "mm"),
      type = "closed"
    )
  ) +
  annotate(
    "text",
    x = fig1_scale_xmax - 0.6,
    y = 30,
    label = "N",
    fontface = "bold",
    size = 3.2
  ) +
  facet_wrap(
    ~ Species,
    ncol = 2
  ) +
  coord_sf(
    xlim = fig1_xlim,
    ylim = fig1_ylim,
    expand = FALSE,
    default_crs = st_crs(
      4326
    )
  ) +
  scale_fill_viridis_c(
    trans = "log10",
    breaks = c(
      1,
      3,
      10,
      30,
      100,
      300,
      1000
    ),
    labels = scales::comma,
    name = paste0(
      "Number of records per 100 \u00d7 100 km cell\n",
      "(actual counts; log-spaced colors)"
    )
  ) +
  theme_void(
    base_size = 11
  ) +
  theme(
    strip.text = element_text(
      face = "bold",
      size = 12,
      margin = margin(
        t = 0,
        b = 11
      )
    ),
    strip.background = element_blank(),
    panel.background = element_rect(
      fill = "white",
      colour = NA
    ),
    plot.background = element_rect(
      fill = "white",
      colour = NA
    ),
    legend.position = c(
      0.63,
      0.13
    ),
    legend.justification = c(
      0,
      0
    ),
    legend.title = element_text(
      size = 11,
      face = "plain",
      margin = margin(
        b = 10
      )
    ),
    legend.text = element_text(
      size = 9
    ),
    legend.background = element_rect(
      fill = scales::alpha(
        "white",
        0.9
      ),
      colour = NA
    ),
    panel.spacing.x = grid::unit(
      3,
      "mm"
    ),
    panel.spacing.y = grid::unit(
      3,
      "mm"
    ),
    plot.margin = margin(
      t = 20,
      r = 20,
      b = 20,
      l = 20,
      unit = "pt"
    )
  )


# ============================================================
# TABLE 1
# Demographic composition for all six study species
# ============================================================

# ------------------------------------------------------------
# Summarize age and sex composition by species
# ------------------------------------------------------------

fmt_n_pct <- function(n, total) {
  sprintf(
    "%s (%.0f)",
    scales::comma(n, accuracy = 1),
    100 * n / total
  )
}


table_1 <- purrr::map_dfr(
  retained_display_order,
  function(sp) {
    d <- results[[sp]]$data_points
    
    n_total <- nrow(d)
    n_adult <- sum(d$Immature == 0)
    n_immature <- sum(d$Immature == 1)
    n_female <- sum(d$Female == 1)
    n_adult_female <- sum(d$Immature == 0 & d$Female == 1)
    n_immature_female <- sum(d$Immature == 1 & d$Female == 1)
    
    tibble(
      Species = ifelse(sp == "Allen's", "Allen’s", sp),
      n = scales::comma(n_total, accuracy = 1),
      Adult = fmt_n_pct(n_adult, n_total),
      Immature = fmt_n_pct(n_immature, n_total),
      Female_overall = fmt_n_pct(n_female, n_total),
      Adult_female = fmt_n_pct(n_adult_female, n_adult),
      Immature_female = fmt_n_pct(n_immature_female, n_immature)
    )
  }
)


# ------------------------------------------------------------
# Format Table 1
# ------------------------------------------------------------

# Match the figure captions: bold label followed by regular text.
table_caption_label_fp <- fp_text(
  font.family = "Times New Roman",
  font.size = 12,
  bold = TRUE,
  italic = FALSE
)

table_caption_text_fp <- fp_text(
  font.family = "Times New Roman",
  font.size = 12,
  bold = FALSE,
  italic = FALSE
)

# Italicize n in the column headings.
table_1_headers <- c(
  Adult = "Adult, ",
  Immature = "Immature, ",
  Female_overall = "Female overall, ",
  Adult_female = "Adult female, ",
  Immature_female = "Immature female, "
)

ft_table_1 <- flextable(
  table_1
) %>%
  flextable::compose(
    j = "n",
    part = "header",
    value = as_paragraph(as_i("n"))
  )

for (column in names(table_1_headers)) {
  ft_table_1 <- flextable::compose(
    ft_table_1,
    j = column,
    part = "header",
    value = as_paragraph(
      table_1_headers[[column]],
      as_i("n"),
      "\u00a0(%)"
    )
  )
}

ft_table_1 <- ft_table_1 %>%
  align(
    align = "left",
    part = "all"
  ) %>%
  valign(
    valign = "center",
    part = "all"
  ) %>%
  bold(
    part = "header"
  ) %>%
  border_remove() %>%
  font(
    fontname = "Times New Roman",
    part = "all"
  ) %>%
  fontsize(
    size = 12,
    part = "all"
  ) %>%
  set_table_properties(
    layout = "fixed"
  ) %>%
  width(
    j = "Species",
    width = 1.15
  ) %>%
  width(
    j = "n",
    width = 0.60
  ) %>%
  width(
    j = names(table_1_headers),
    width = 0.95
  ) %>%
  set_caption(
    caption = as_paragraph(
      as_chunk(
        "Table 1.",
        props = table_caption_label_fp
      ),
      as_chunk(
        paste0(
          " Demographic composition of hummingbird records for the six ",
          "study species. Only records with classifiable age and known sex ",
          "are included. Female percentages are shown overall and within ",
          "age classes."
        ),
        props = table_caption_text_fp
      )
    )
  )


# ------------------------------------------------------------
# Export Table 1
# ------------------------------------------------------------

table_1_doc <- read_docx()

table_1_doc <- body_add_flextable(
  table_1_doc,
  ft_table_1
)

print(
  table_1_doc,
  target = "Table1.docx"
)


# ============================================================
# FIGURE 2
# Model-predicted P(Female)
#
# Predictions are shown only in 100 × 100 km cells containing at least one
# record of the corresponding species × age class in the primary comparative
# analysis. Cell color represents only predicted P(Female).
#
# Sampling-support symbols:
#   no symbol    = 1–4 records
#   open circle  = 5–9 records
#   filled circle = ≥10 records
# ============================================================

fig2_cell_km <- 100


# ------------------------------------------------------------
# Build a reproducible common grid from all qualifying focal-species records.
# ------------------------------------------------------------

fig2_raw <- fread(
  csv_file,
  select = c(
    "band",
    "species_id",
    "event_year",
    "event_month",
    "event_day",
    "iso_country",
    "lat_dd",
    "lon_dd"
  )
)

fig2_lookup <- data.table(
  Species = names(species_ids),
  species_id = as.integer(
    species_ids
  )
)

fig2_raw <- merge(
  fig2_raw,
  fig2_lookup,
  by = "species_id"
)

fig2_raw <- fig2_raw[
  Species %in%
    focal_display_order
]

fig2_raw[, event_year :=
           as.integer(
             event_year
           )]

fig2_raw[, event_month :=
           as.integer(
             event_month
           )]

fig2_raw[, event_day :=
           as.integer(
             event_day
           )]


fig2_date_keep <- in_month_day_window(
  month = fig2_raw$event_month,
  day = fig2_raw$event_day,
  start_month = primary_start_month,
  start_day = primary_start_day,
  end_month = primary_end_month,
  end_day = primary_end_day
)

fig2_raw <- fig2_raw[
  iso_country %in% countries_keep &
    event_month %in% months_keep &
    fig2_date_keep &
    is.finite(lat_dd) &
    is.finite(lon_dd) &
    lon_dd >= lon_min &
    lon_dd <= lon_max &
    lat_dd >= lat_min &
    lat_dd <= lat_max
]

# Missing day is used only for ordering after date-window filtering.
fig2_raw[
  is.na(event_day),
  event_day := 15L
]

fig2_raw[, dt :=
           as.IDate(
             sprintf(
               "%04d-%02d-%02d",
               event_year,
               event_month,
               event_day
             )
           )]

fig2_raw <- fig2_raw[
  !is.na(dt) &
    !is.na(band)
]

fig2_winter_fun <- infer_season_year_fun(
  months_keep
)

fig2_raw[, winter_year :=
           fig2_winter_fun(
             event_year,
             event_month
           )]

setorder(
  fig2_raw,
  Species,
  band,
  winter_year,
  dt
)

fig2_records <- fig2_raw[
  ,
  .SD[1L],
  by = .(
    Species,
    band,
    winter_year
  )
]


fig2_pts_5070 <- st_as_sf(
  fig2_records,
  coords = c(
    "lon_dd",
    "lat_dd"
  ),
  crs = 4326,
  remove = FALSE
) %>%
  st_transform(
    5070
  )


cell_m <- fig2_cell_km * 1000
fig2_bbox <- st_bbox(
  fig2_pts_5070
)

x0 <- floor(
  fig2_bbox["xmin"] /
    cell_m
) * cell_m

y0 <- floor(
  fig2_bbox["ymin"] /
    cell_m
) * cell_m

fig2_grid_geom <- st_make_grid(
  fig2_pts_5070,
  cellsize = cell_m,
  what = "polygons",
  square = TRUE,
  offset = c(
    x0,
    y0
  )
)

fig2_grid <- st_sf(
  cell_id = seq_along(
    fig2_grid_geom
  ),
  geometry = fig2_grid_geom
)


# ------------------------------------------------------------
# Count age-specific sampling support from the primary model data.
# ------------------------------------------------------------

fig2_model_pts <- st_as_sf(
  comparative_df,
  coords = c(
    "lon_dd",
    "lat_dd"
  ),
  crs = 4326,
  remove = FALSE
) %>%
  st_transform(
    5070
  )

fig2_age_counts <- st_join(
  fig2_model_pts,
  fig2_grid,
  join = st_within,
  left = FALSE
) %>%
  st_drop_geometry() %>%
  mutate(
    Species = as.character(
      Species
    ),
    Age = as.character(
      Immature_f
    )
  ) %>%
  count(
    Species,
    Age,
    cell_id,
    name = "N_age"
  ) %>%
  mutate(
    Support = case_when(
      N_age <= 4 ~ "1–4",
      N_age <= 9 ~ "5–9",
      TRUE ~ "≥10"
    ),
    Species = factor(
      Species,
      levels = focal_display_order
    ),
    Age = factor(
      Age,
      levels = c(
        "Adult",
        "Immature"
      )
    ),
    Support = factor(
      Support,
      levels = c(
        "1–4",
        "5–9",
        "≥10"
      )
    )
  )

fig2_support_sf <- fig2_grid %>%
  inner_join(
    fig2_age_counts,
    by = "cell_id"
  )


# ------------------------------------------------------------
# Calculate population-level fixed-effect predictions at cell centers.
# ------------------------------------------------------------

predict_fig2_species <- function(
    species_name
) {
  
  predict_age <- function(
    age_name
  ) {
    cells <- fig2_support_sf %>%
      filter(
        Species == species_name,
        Age == age_name
      )
    
    if (nrow(cells) == 0L) {
      return(NULL)
    }
    
    centers_ll <- st_centroid(
      cells
    ) %>%
      st_transform(
        4326
      )
    
    xy <- st_coordinates(
      centers_ll
    )
    
    cells$lon_dd <- xy[, 1]
    cells$lat_dd <- xy[, 2]
    cells$lat5 <- (
      cells$lat_dd - 31
    ) / 5
    cells$lon5 <- (
      cells$lon_dd + 90
    ) / 5
    
    newdata <- data.frame(
      Species = factor(
        rep(
          species_name,
          nrow(cells)
        ),
        levels = levels(
          comparative_df$Species
        )
      ),
      Immature_f = factor(
        rep(
          age_name,
          nrow(cells)
        ),
        levels = levels(
          comparative_df$Immature_f
        )
      ),
      lat5 = cells$lat5,
      lon5 = cells$lon5
    )
    
    fixed_terms <- delete.response(
      terms(
        lme4::nobars(
          formula(
            m_comparative_full
          )
        )
      )
    )
    
    X <- model.matrix(
      fixed_terms,
      data = newdata
    )
    
    beta <- lme4::fixef(
      m_comparative_full
    )
    
    X <- X[
      ,
      names(beta),
      drop = FALSE
    ]
    
    cells$pred <- plogis(
      as.numeric(
        X %*% beta
      )
    )
    
    cells
  }
  
  rbind(
    predict_age(
      "Adult"
    ),
    predict_age(
      "Immature"
    )
  )
}


predicted_sf <- do.call(
  rbind,
  lapply(
    focal_display_order,
    predict_fig2_species
  )
)

predicted_sf$Species <- factor(
  predicted_sf$Species,
  levels = focal_display_order
)

predicted_sf$Age <- factor(
  predicted_sf$Age,
  levels = c(
    "Adult",
    "Immature"
  )
)

predicted_sf$Support <- factor(
  predicted_sf$Support,
  levels = c(
    "1–4",
    "5–9",
    "≥10"
  )
)


# ------------------------------------------------------------
# Verify that grid-cell counts reproduce the primary model sample sizes.
# ------------------------------------------------------------

stopifnot(
  all(
    predicted_sf$N_age >= 1
  )
)

fig2_support_record_check <- fig2_age_counts %>%
  group_by(
    Species,
    Age
  ) %>%
  summarise(
    N_from_cells = sum(
      N_age
    ),
    .groups = "drop"
  ) %>%
  mutate(
    Species = as.character(
      Species
    ),
    Age = as.character(
      Age
    )
  ) %>%
  arrange(
    Species,
    Age
  )

fig2_model_record_check <- comparative_df %>%
  transmute(
    Species = as.character(
      Species
    ),
    Age = as.character(
      Immature_f
    )
  ) %>%
  count(
    Species,
    Age,
    name = "N_model"
  ) %>%
  arrange(
    Species,
    Age
  )

stopifnot(
  isTRUE(
    all.equal(
      fig2_support_record_check %>%
        select(
          Species,
          Age,
          N_model = N_from_cells
        ),
      fig2_model_record_check,
      check.attributes = FALSE
    )
  )
)


# ------------------------------------------------------------
# Sampling-support symbols and plotting extent.
# ------------------------------------------------------------

fig2_support_points <- predicted_sf %>%
  filter(
    Support %in% c(
      "5–9",
      "≥10"
    )
  ) %>%
  st_centroid()

fig2_support_points$Support_symbol <- factor(
  as.character(
    fig2_support_points$Support
  ),
  levels = c(
    "5–9",
    "≥10"
  )
)


# Set the plotting extent to include every occupied species x age cell.
fig2_extent_all <- predicted_sf %>%
  st_transform(
    4326
  )

fig2_bbox_all <- st_bbox(
  fig2_extent_all
)

fig2_extent_pad <- 1.0

fig2_xlim <- c(
  min(
    -100,
    unname(
      fig2_bbox_all["xmin"]
    ) -
      fig2_extent_pad
  ),
  max(
    -74,
    unname(
      fig2_bbox_all["xmax"]
    ) +
      fig2_extent_pad
  )
)

fig2_ylim <- c(
  min(
    25,
    unname(
      fig2_bbox_all["ymin"]
    ) -
      fig2_extent_pad
  ),
  max(
    42,
    unname(
      fig2_bbox_all["ymax"]
    ) +
      fig2_extent_pad
  )
)


# Scale bar and north arrow. Positions are set in map units (EPSG:5070, meters)
# and converted to longitude and latitude, which coord_sf() expects.
fig2_scale_km <- 500

fig2_map_marks <- st_as_sf(
  data.frame(
    x = c(1850, 1850 + fig2_scale_km, 2100, 2200) * 1000,
    y = c(330, 330, 410, 540) * 1000
  ),
  coords = c(
    "x",
    "y"
  ),
  crs = 5070
) %>%
  st_transform(
    4326
  ) %>%
  st_coordinates()

fig2_scale_start <- fig2_map_marks[1, ]
fig2_scale_end <- fig2_map_marks[2, ]
fig2_scale_label <- fig2_map_marks[3, ]

# The arrow follows a line of longitude, so it points to true north.
fig2_north_x <- unname(fig2_map_marks[4, "X"])
fig2_north_y <- unname(fig2_map_marks[4, "Y"])


fig2 <- ggplot() +
  geom_path(
    data = world_map,
    aes(
      x = long,
      y = lat,
      group = group
    ),
    inherit.aes = FALSE,
    colour = "grey50",
    linewidth = 0.30
  ) +
  geom_path(
    data = us_states,
    aes(
      x = long,
      y = lat,
      group = group
    ),
    inherit.aes = FALSE,
    colour = "grey75",
    linewidth = 0.22
  ) +
  geom_sf(
    data = predicted_sf,
    aes(
      fill = pred
    ),
    inherit.aes = FALSE,
    color = "darkgray",
    linewidth = 0.20
  ) +
  geom_sf(
    data = fig2_support_points,
    aes(
      shape = Support_symbol
    ),
    inherit.aes = FALSE,
    color = "black",
    size = 0.75,
    stroke = 0.28
  ) +
  # Scale bar
  annotate(
    "segment",
    x = fig2_scale_start[["X"]],
    xend = fig2_scale_end[["X"]],
    y = fig2_scale_start[["Y"]],
    yend = fig2_scale_end[["Y"]],
    linewidth = 0.5
  ) +
  annotate(
    "text",
    x = fig2_scale_label[["X"]],
    y = fig2_scale_label[["Y"]],
    label = paste(fig2_scale_km, "km"),
    size = 2.2
  ) +
  # North arrow
  annotate(
    "segment",
    x = fig2_north_x,
    xend = fig2_north_x,
    y = fig2_north_y,
    yend = fig2_north_y + 2.2,
    linewidth = 0.4,
    arrow = grid::arrow(
      length = grid::unit(1.2, "mm"),
      type = "closed"
    )
  ) +
  annotate(
    "text",
    x = fig2_north_x,
    y = fig2_north_y + 3.1,
    label = "N",
    fontface = "bold",
    size = 2.4
  ) +
  facet_grid(
    Species ~ Age
  ) +
  coord_sf(
    xlim = fig2_xlim,
    ylim = fig2_ylim,
    expand = FALSE,
    default_crs = st_crs(
      4326
    )
  ) +
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "gray98",
    high = "#B2182B",
    midpoint = 0.50,
    limits = c(
      0,
      1
    ),
    breaks = c(
      0,
      0.25,
      0.50,
      0.75,
      1
    ),
    labels = scales::percent,
    name = "Predicted P(Female)"
  ) +
  # Cells with 1–4 records have no symbol on the map. They are included in the
  # scale so the legend shows an empty cell (shape 32 is blank).
  scale_shape_manual(
    values = c(
      "1–4" = 32,
      "5–9" = 1,
      "≥10" = 16
    ),
    limits = c(
      "1–4",
      "5–9",
      "≥10"
    ),
    breaks = c(
      "1–4",
      "5–9",
      "≥10"
    ),
    labels = expression(
      1-4,
      5-9,
      "" >= 10
    ),
    name = "Cell records"
  ) +
  guides(
    fill = guide_colorbar(
      order = 1
    ),
    shape = guide_legend(
      order = 2,
      override.aes = list(
        size = 2.2,
        stroke = 0.45
      ),
      # Draw each legend key as an outlined grid cell.
      theme = theme(
        legend.key = element_rect(
          fill = "white",
          colour = "darkgray",
          linewidth = 0.4
        ),
        legend.key.width = grid::unit(
          14,
          "pt"
        ),
        legend.key.height = grid::unit(
          14,
          "pt"
        ),
        legend.key.spacing.y = grid::unit(
          5,
          "pt"
        )
      )
    )
  ) +
  theme_void(
    base_size = 11
  ) +
  theme(
    strip.text.x = element_text(
      face = "bold",
      size = 12,
      hjust = 0.33,
      margin = margin(
        b = 11
      )
    ),
    strip.text.y = element_text(
      face = "bold",
      size = 12
    ),
    strip.background = element_blank(),
    panel.background = element_rect(
      fill = "white",
      colour = NA
    ),
    plot.background = element_rect(
      fill = "white",
      colour = NA
    ),
    legend.position = "right",
    legend.box.spacing = grid::unit(
      26,
      "pt"
    ),
    legend.box = "vertical",
    legend.spacing.y = grid::unit(
      25,
      "pt"
    ),
    legend.title = element_text(
      margin = margin(
        b = 10
      )
    ),
    panel.spacing.x = grid::unit(
      3,
      "mm"
    ),
    panel.spacing.y = grid::unit(
      3,
      "mm"
    ),
    plot.margin = margin(
      t = 20,
      r = 20,
      b = 20,
      l = 20,
      unit = "pt"
    )
  )


# ============================================================
# FIGURE 3
# Age-specific geographic slopes from the primary comparative GLMM
#
# Slopes are changes in log-odds of a record being female per 5° increase
# in latitude or longitude.
# ============================================================

latitude_slopes <- as.data.frame(
  comparative_primary$latitude_slopes
)

longitude_slopes <- as.data.frame(
  comparative_primary$longitude_slopes
)

lat_ci <- get_ci_cols(
  latitude_slopes
)

lon_ci <- get_ci_cols(
  longitude_slopes
)


fig3_df <- bind_rows(
  latitude_slopes %>%
    transmute(
      Species = as.character(
        Species
      ),
      Age = as.character(
        Immature_f
      ),
      Axis = "Latitude",
      estimate = lat5.trend,
      conf.low = .data[[lat_ci["lower"]]],
      conf.high = .data[[lat_ci["upper"]]]
    ),
  longitude_slopes %>%
    transmute(
      Species = as.character(
        Species
      ),
      Age = as.character(
        Immature_f
      ),
      Axis = "Longitude",
      estimate = lon5.trend,
      conf.low = .data[[lon_ci["lower"]]],
      conf.high = .data[[lon_ci["upper"]]]
    )
) %>%
  mutate(
    Species = factor(
      Species,
      levels = rev(
        focal_display_order
      )
    ),
    Age = factor(
      Age,
      levels = c(
        "Adult",
        "Immature"
      )
    ),
    Axis = factor(
      Axis,
      levels = c(
        "Latitude",
        "Longitude"
      ),
      labels = c(
        "Latitude slope",
        "Longitude slope"
      )
    )
  )


fig3_xmax <- max(
  abs(
    c(
      fig3_df$conf.low,
      fig3_df$conf.high
    )
  ),
  na.rm = TRUE
)

fig3_xmax <- ceiling(
  fig3_xmax * 10
) / 10


fig3 <- ggplot(
  fig3_df,
  aes(
    x = estimate,
    y = Species
  )
) +
  geom_vline(
    xintercept = 0,
    linetype = 2,
    linewidth = 0.45,
    color = "grey50"
  ) +
  geom_errorbar(
    aes(
      xmin = conf.low,
      xmax = conf.high
    ),
    orientation = "y",
    width = 0.14,
    linewidth = 0.65
  ) +
  geom_point(
    size = 2.7
  ) +
  facet_grid(
    Axis ~ Age
  ) +
  coord_cartesian(
    xlim = c(
      -fig3_xmax,
      fig3_xmax
    )
  ) +
  labs(
    x = "Change in log-odds of female per 5 degrees geographic change (95% C.I.)",
    y = NULL
  ) +
  theme_classic(
    base_size = 11
  ) +
  theme(
    strip.text.x = element_text(
      face = "bold",
      size = 12,
      margin = margin(
        b = 11
      )
    ),
    strip.text.y = element_text(
      face = "bold",
      size = 12
    ),
    strip.background = element_blank(),
    axis.text.x = element_text(
      size = 10
    ),
    axis.text.y = element_text(
      size = 10
    ),
    axis.title.x = element_text(
      size = 11
    ),
    panel.spacing.x = grid::unit(
      3,
      "mm"
    ),
    panel.spacing.y = grid::unit(
      3,
      "mm"
    ),
    plot.margin = margin(
      t = 20,
      r = 20,
      b = 20,
      l = 20,
      unit = "pt"
    )
  )


# ============================================================
# TABLE 2
# Within-species immature-adult differences in geographic slopes
# ============================================================


# ------------------------------------------------------------
# Formatting functions
# ------------------------------------------------------------

fmt_est <- function(x) {
  out <- sprintf("%.2f", x)
  
  gsub(
    "-",
    "\u2212",
    out,
    fixed = TRUE
  )
}


fmt_p_manuscript <- function(x) {
  case_when(
    is.na(x) ~ "",
    x < 0.001 ~ "<0.001",
    x < 0.01 ~ sprintf("%.3f", x),
    TRUE ~ sprintf("%.2f", x)
  )
}


# ------------------------------------------------------------
# Latitude contrasts
# ------------------------------------------------------------

table_2_lat <- standardize_emm(
  comparative_primary$latitude_age_differences,
  "Latitude",
  "Immature – Adult"
) %>%
  transmute(
    Species,
    Latitude_difference = paste0(
      fmt_est(Estimate),
      " (",
      fmt_est(CI_low),
      ", ",
      fmt_est(CI_high),
      ")"
    ),
    Latitude_P = fmt_p_manuscript(p)
  )


# ------------------------------------------------------------
# Longitude contrasts
# ------------------------------------------------------------

table_2_lon <- standardize_emm(
  comparative_primary$longitude_age_differences,
  "Longitude",
  "Immature – Adult"
) %>%
  transmute(
    Species,
    Longitude_difference = paste0(
      fmt_est(Estimate),
      " (",
      fmt_est(CI_low),
      ", ",
      fmt_est(CI_high),
      ")"
    ),
    Longitude_P = fmt_p_manuscript(p)
  )


# ------------------------------------------------------------
# Combine latitude and longitude contrasts
# ------------------------------------------------------------

table_2 <- table_2_lat %>%
  left_join(
    table_2_lon,
    by = "Species"
  ) %>%
  mutate(
    Species = factor(
      Species,
      levels = focal_display_order
    )
  ) %>%
  arrange(
    Species
  ) %>%
  mutate(
    Species = as.character(Species)
  )


# ------------------------------------------------------------
# Format Table 2
# ------------------------------------------------------------

ft_table_2 <- flextable(
  table_2
) %>%
  
  set_header_labels(
    Species = "Species",
    Latitude_difference = "Difference (95% C.I.)",
    Latitude_P = "P",
    Longitude_difference = "Difference (95% C.I.)",
    Longitude_P = "P"
  ) %>%
  
  add_header_row(
    values = c(
      "",
      "Latitude",
      "Longitude"
    ),
    colwidths = c(
      1,
      2,
      2
    )
  ) %>%
  
  align(
    align = "left",
    part = "all"
  ) %>%
  
  valign(
    valign = "center",
    part = "all"
  ) %>%
  
  bold(
    part = "header"
  ) %>%
  
  italic(
    i = 2,
    j = c(
      "Latitude_P",
      "Longitude_P"
    ),
    part = "header"
  ) %>%
  
  border_remove() %>%
  
  # Use one typeface for all cells, including those with Unicode minus signs.
  font(
    fontname = "Times New Roman",
    part = "all"
  ) %>%
  
  fontsize(
    size = 12,
    part = "all"
  ) %>%
  
  set_table_properties(
    layout = "fixed"
  ) %>%
  
  width(
    j = "Species",
    width = 1.35
  ) %>%
  
  width(
    j = c(
      "Latitude_difference",
      "Longitude_difference"
    ),
    width = 1.75
  ) %>%
  
  width(
    j = c(
      "Latitude_P",
      "Longitude_P"
    ),
    width = 0.80
  ) %>%
  
  set_caption(
    caption = as_paragraph(
      as_chunk(
        "Table 2.",
        props = table_caption_label_fp
      ),
      as_chunk(
        paste0(
          " Within-species immature–adult differences in geographic ",
          "sex-ratio slopes. Estimates are immature minus adult slope ",
          "differences per 5° increase in latitude or longitude; positive ",
          "values indicate more positive slopes among immatures."
        ),
        props = table_caption_text_fp
      )
    )
  )


# ------------------------------------------------------------
# Export Table 2
# ------------------------------------------------------------

table_2_doc <- read_docx()

table_2_doc <- body_add_flextable(
  table_2_doc,
  ft_table_2
)

print(
  table_2_doc,
  target = "Table2.docx"
)

# ============================================================
# SAVE FIGURES AS PNG AND VECTOR PDF
# ============================================================

# Export raster figures at 600 dpi for journal submission.
figure_dpi <- 600

ggsave(
  "Figure1.png",
  fig1,
  width = 9,
  height = 8,
  dpi = figure_dpi,
  bg = "white"
)

ggsave(
  "Figure2.png",
  fig2,
  width = 8,
  height = 6,
  dpi = figure_dpi,
  bg = "white"
)

ggsave(
  "Figure3.png",
  fig3,
  width = 8,
  height = 6,
  dpi = figure_dpi,
  bg = "white"
)

ggsave(
  "Figure1.pdf",
  fig1,
  width = 9,
  height = 8,
  bg = "white"
)

ggsave(
  "Figure2.pdf",
  fig2,
  width = 8,
  height = 6,
  bg = "white"
)

ggsave(
  "Figure3.pdf",
  fig3,
  width = 8,
  height = 6,
  bg = "white"
)
