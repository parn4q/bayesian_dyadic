############################################################
# This script contains the covariates needed for the model #
############################################################

library(tidyverse) # Data manipulation, visualization
library(elevatr) # gets elevation points of africa's elevation
library(sf) # to manipulate spatial data
library(rnaturalearth) #obtain geographic data from africa
library(geodist) # calculates the haversine distanc
library(scales) # for plotting
library(magick) # used for image data


################################################################################
# Load language data and create a Grid of spatial points to predict on         #
################################################################################

time_data = readxl::read_excel(
  './Geo-coordinates-timing.xlsx', 
  sheet = 'Sheet1'
)

time_data = time_data |> 
    select(1, latitude, longitude, `5000BP+`, `4-5000BP`, `3200BP`) |>
    rename(word = 1) |>
    mutate(word = str_replace_all(word, "\\*", "")) |>
    mutate(word = ifelse(word == 'D308_Bodo2', 'D308_Bodo', word)) |>
    filter(!word %in% c('C401_Babati_1919', 'D313_Mbuttu_1919',
                    'Zaambo_Jarawan', 'Bwazza_Jarawan', 
                    'Mbula_Jarawan', 'Bile_Jarawan', 
                    'Kulung_Jarawan', 'Duguri_Jarawan', 
                    'D308_Ebodo')) |>
    mutate(longitude = as.numeric(longitude), latitude = as.numeric(latitude)
) 

africa <- ne_countries(continent = "Africa", scale = "medium", returnclass = "sf")



 
# --- Step 1: Create Grid --- #

lon_min <- 7
lon_max <- 46.0
lat_min <- -31.5
lat_max <- 6.5   # Aligns sequence to cover 1.0 / 1.5
step_deg <- 0.1



# Generate regular grid restricted to your exact domain

grid_df <- expand.grid(

  longitude = seq(lon_min, lon_max, by = step_deg),

  latitude  = seq(lat_min, lat_max, by = step_deg)

) |>
  mutate(across(c(longitude, latitude), ~ round(.x, 2)))



# Convert to sf points

grid_sf <- st_as_sf(grid_df, coords = c("longitude", "latitude"), crs = 4326)



# --- Step 2: Load Africa and drop Madagascar by country name --- #

africa_mainland <- ne_countries(continent = "Africa", scale = "medium", returnclass = "sf") %>%

  filter(admin != "Madagascar")



# --- Step 3: Intersect grid with mainland Africa --- #

grid_land <- st_intersection(grid_sf, st_union(africa_mainland))



# --- Step 4: Extract coordinates --- #

grid_land_df2 <- grid_land %>%

  mutate(

    longitude = st_coordinates(.)[, 1],

    latitude  = st_coordinates(.)[, 2]

  ) %>%

  st_drop_geometry() %>%

  select(longitude, latitude)



# --- Step 5: Add manual points & bind to time_data --- #

manual_points <- tibble(

  longitude = c(44.0, 43.30740, 43.72, 44.337),

  latitude  = c(1.2, -11.46817, -12.30, -12.199)

) %>%

  mutate(

    longitude = round(longitude / step_deg) * step_deg,

    latitude  = round(latitude / step_deg) * step_deg

  )



grid_land_df2 <- bind_rows(grid_land_df2, manual_points) %>%
  mutate(across(c(longitude, latitude), ~ round(.x, 2))) |>

  distinct()



time_data <- time_data %>%

  # select(-1) %>%

  # bind_rows(grid_land_df2) %>%

  mutate(

    long_sc = scale(longitude),

    lat_sc  = scale(latitude)

  ) 

train_long <- attr(time_data$long_sc, "scaled:center")
train_long_sc  <- attr(time_data$long_sc, "scaled:scale")
train_lat <- attr(time_data$lat_sc, "scaled:center")
train_lat_sc  <- attr(time_data$lat_sc, "scaled:scale")

grid_land_df2$long_sc = scale(
  grid_land_df2$longitude, 
  center = train_long, 
  scale = train_long_sc
)

grid_land_df2$lat_sc = scale(
  grid_land_df2$latitude, 
  center = train_lat, 
  scale = train_lat_sc
)


# Plot the prediction grid

# ggplot() + 
#   geom_sf(data = africa_mainland, fill = "lightgray", color = "black") + 
#   geom_point(data = grid_land_df2, aes(x = longitude, y = latitude))



################################################################################
# Grabbing Elevation Data                                                      #
################################################################################

# 1. Create sf object for annual_at_all_locs_2006
africa_elevation_sf <- st_as_sf(
  time_data,
  coords = c("longitude", "latitude"), 
  crs = 4326
)

# 2. Use get_elev_point() on the sf object
#    'prj' should match the CRS of your sf object
elevation_all_locs_sf <- get_elev_point(africa_elevation_sf, prj = 4326, 
                                        src = "aws")
africa_elevation_sf$elevation <- elevation_all_locs_sf$elevation

# Extract coordinates
elevation_coords <- africa_elevation_sf %>%
  st_coordinates() %>%
  as.data.frame() %>%
  rename(Longitude_ele = X, Latitude_ele = Y)

elevation_coords$elevation = africa_elevation_sf$elevation

# === prediction grid elevation === #

africa_elevation_sf_grid <- st_as_sf(
  grid_land_df2,
  coords = c("longitude", "latitude"), 
  crs = 4326
)

# 2. Use get_elev_point() on the sf object
#    'prj' should match the CRS of your sf object
elevation_all_locs_sf <- get_elev_point(africa_elevation_sf_grid, prj = 4326, 
                                        src = "aws")
africa_elevation_sf_grid$elevation <- elevation_all_locs_sf$elevation

# Extract coordinates
elevation_coords_grid <- africa_elevation_sf_grid %>%
  st_coordinates() %>%
  as.data.frame() %>%
  rename(Longitude_ele = X, Latitude_ele = Y)

elevation_coords_grid$elevation = africa_elevation_sf_grid$elevation




############################
# Grabbing Freshwater Data #
############################


# # Disable s2 processing to avoid self-intersection issues
# sf_use_s2(FALSE)

# # Load natural water bodies
# africa_lakes <- ne_download(scale = 10, category = "physical", 
#                             type = "lakes", returnclass = "sf")
# africa_rivers <- ne_download(scale = 10, category = "physical", 
#                              type = "rivers_lake_centerlines", 
#                              returnclass = "sf")


# # Ensure geometries are valid
# africa_lakes <- st_make_valid(africa_lakes)
# africa_rivers <- st_make_valid(africa_rivers)

# # Remove invalid geometries if any still exist
# africa_lakes <- africa_lakes[st_is_valid(africa_lakes), ]
# africa_rivers <- africa_rivers[st_is_valid(africa_rivers), ]

# # Perform spatial intersection
# africa_lakes <- st_intersection(africa_lakes, africa)
# africa_rivers <- st_intersection(africa_rivers, africa)

# #Plot the extracted freshwater data
# # plt = ggplot() +
# #   geom_sf(data = africa, fill = "lightgray", color = "black") +
# #   geom_sf(data = africa_lakes, fill = "blue", color = "blue") +
# #   geom_sf(data = africa_rivers, color = "blue")  +
# #   geom_point(
# #     data = time_data[1:415, ], 
# #     aes(x = longitude, y = latitude, color = elevation)) +
# #   ggnewscale::new_scale('color') +
# #   scale_color_gradient2(low = 'red', mid = 'yellow', high = 'green')+
# #   ggtitle("Freshwater Bodies in Africa for each Language") +
# #   theme_minimal()

# # ggsave("./afr_bod.pdf", plt, height = 10, width = 10)

# #extract the latitude and longitude data for lakes

# lake_coords <- africa_lakes %>%
#   mutate(geometry = st_cast(geometry, "LINESTRING"))

# # Extract coordinates
# lake_coords <- lake_coords %>%
#   st_coordinates() %>%
#   as.data.frame() %>%
#   rename(Longitude = X, Latitude = Y)


# #extract the latitude and longitude data for river

# # Ensure geometries are converted to LINESTRING (if necessary)
# river_coords <- africa_rivers %>%
#   mutate(geometry = st_cast(geometry, "LINESTRING"))

# # Extract coordinates
# river_coords <- river_coords %>%
#   st_coordinates() %>%
#   as.data.frame() %>%
#   rename(Longitude = X, Latitude = Y)


# # Calculating the distance to the nearest freshwater----------------------------

# # Add a 'type' column
# lakes_sf <- lake_coords %>% mutate(type = "lake")
# rivers_sf <- river_coords %>% mutate(type = "river")

# # Combine into one sf object
# water_bodies_sf <- rbind(lakes_sf, rivers_sf)

# water_bodies_sf = st_as_sf(water_bodies_sf, 
#                            coords = c("Longitude","Latitude"), crs = 4326)


# # Find nearest body of water

# dis_data_sf = time_data |> 
#   st_as_sf(coords = c("longitude","latitude"), crs = 4326)

# dis_coords <- dis_data_sf %>%
#   st_coordinates() %>%
#   as.data.frame() %>%
#   rename(Longitude = X, Latitude = Y)




# nearest_idx <- st_nearest_feature(dis_data_sf, water_bodies_sf)

# # Get nearest water body details
# result <- dis_data_sf  %>%
#   mutate(
#     nearest_water_id = water_bodies_sf$id[nearest_idx],
#     nearest_water_type = water_bodies_sf$type[nearest_idx],
#     nearest_water_lat = st_coordinates(water_bodies_sf)[nearest_idx, 2],
#     nearest_water_lon = st_coordinates(water_bodies_sf)[nearest_idx, 1]
#   )


# time_data = time_data |> mutate(nearest_water_type = result$nearest_water_type,
#                              nearest_water_lat = result$nearest_water_lat,
#                              nearest_water_lon = result$nearest_water_lon)

##############################
# Another Take on Freshwater #
##############################

# sf_use_s2(FALSE)

# # 1. Load, clean, and add a unique index to water bodies
# africa_lakes <- ne_download(scale = 10, category = "physical", type = "lakes", returnclass = "sf") %>%
#   st_make_valid() %>%
#   filter(st_is_valid(.)) %>%
#   st_intersection(africa) %>%
#   mutate(water_type = "lake")

# africa_rivers <- ne_download(scale = 10, category = "physical", type = "rivers_lake_centerlines", returnclass = "sf") %>%
#   st_make_valid() %>%
#   filter(st_is_valid(.)) %>%
#   st_intersection(africa) %>%
#   mutate(water_type = "river")

# # Combine and assign a unique row index
# water_bodies_sf <- bind_rows(
#   africa_lakes %>% select(water_type, geometry),
#   africa_rivers %>% select(water_type, geometry)
# ) %>%
#   mutate(water_index = row_number())

# # 2. Project both datasets to a metric CRS (e.g., EPSG: 3857)
# projected_crs <- 3857 
# water_bodies_sf <- st_transform(water_bodies_sf, projected_crs)

# dis_data_sf <- time_data %>%
#   st_as_sf(coords = c("longitude", "latitude"), crs = 4326) %>%
#   st_transform(projected_crs)

# # 3. Find ALL freshwater bodies within your distance threshold (e.g., 50 km = 50,000 meters)
# all_nearby_water <- st_join(
#   dis_data_sf,
#   water_bodies_sf,
#   join = st_is_within_distance,
#   dist = 50000 
# )

# # 4. Filter out points with no matches, then calculate precise distances using the water_index
# all_nearby_water <- all_nearby_water %>%
#   filter(!is.na(water_index))

# # Extract the exact matching water geometries using the index
# matched_water_geoms <- water_bodies_sf[all_nearby_water$water_index, ]

# # Calculate distance row-by-row
# all_nearby_water <- all_nearby_water %>%
#   mutate(
#     distance_to_water_m = as.numeric(st_distance(., matched_water_geoms, by_element = TRUE))
#   )

# point_water_summary <- all_nearby_water %>%
#   st_drop_geometry() %>%
#   group_by(long_sc, lat_sc) %>%
#   summarise(
#     min_distance_m = if(all(is.na(distance_to_water_m))) NA_real_ else min(distance_to_water_m, na.rm = TRUE),
#     cumulative_distance_m = if(all(is.na(distance_to_water_m))) 0 else sum(distance_to_water_m, na.rm = TRUE),
#     water_bodies_count = sum(!is.na(distance_to_water_m)),
#     .groups = "drop"
#   )





#######################
# Grabbing image Data #
#######################


# Convert time data points to a spatial sf object for S2 queries
time_sf <- st_as_sf(
  time_data, 
  coords = c("longitude", "latitude"), crs = 4326, remove = FALSE)

# --- 2. Define Biome Mappings & Category Encodings --- #
savanna_colors    <- c('thistle', 'thistle3', 'bisque2')
rainforest_colors <- c('springgreen4', 'azure3', 'lightcyan4', 'seagreen', 
                       'darkseagreen2', 'mediumseagreen', 'mistyrose2')
grasslands_colors <- c('khaki1', 'khaki2', 'powderblue', 'palegoldenrod')
woodland_colors   <- c('palegreen3', 'lightcyan2', 'mediumseagreen', 'lavenderblush3')
scrub_colors      <- c('darkseagreen2', 'darkseagreen3', 'honeydew2', 'ivory3')
semidesert_colors <- c('burlywood1', 'navajowhite2', 'navajowhite', 'bisque', 'wheat', 'tan')

# Category mapping table
region_codes <- c(
  "semi_desert"          = 1,
  "grasslands"           = 2,
  "tropical_rainforest"  = 3,
  "woodland"             = 4,
  "scrub"                = 5,
  "savanna"              = 6
)

process_color_period <- function(csv_path, time_data) {
  non_white_pixels <- read_csv(csv_path, show_col_types = FALSE)
  
  # 1. Classify regions on the pixel data directly & drop unmapped/invalid pixels
  valid_pixels <- non_white_pixels %>%
    mutate(
      region = case_when(
        color_name %in% semidesert_colors ~ 'semi_desert',
        color_name %in% grasslands_colors ~ 'grasslands',
        lon >= 8.65 & lat >= -18.2 & color_name %in% savanna_colors    ~ 'savanna',
        lon >= 8.78 & lat >= -12.8 & color_name %in% rainforest_colors ~ 'tropical_rainforest',
        lon >= 17.3 & lat >= -28.0 & color_name %in% woodland_colors   ~ 'woodland',
        lon >= 10.5 & lat >= -22.7 & color_name %in% scrub_colors      ~ 'scrub'
      )
    ) %>%
    filter(!is.na(region)) # Keeps ONLY pixels with valid biome classifications
  
  # 2. Convert both datasets to sf spatial objects
  time_sf  <- st_as_sf(time_data, coords = c("longitude", "latitude"), crs = 4326)
  color_sf <- st_as_sf(valid_pixels, coords = c("lon", "lat"), crs = 4326)
  
  # 3. Match every time point to the nearest VALID biome pixel
  closest_index <- st_nearest_feature(time_sf, color_sf)
  
  return(color_sf$region[closest_index])
}


# Process each time period directly into time_data
time_data <- time_data %>%
  mutate(
    geo_region_5000   = process_color_period('./color_data_5000BCE.csv', time_data),
    geo_region_4_5000 = process_color_period('./color_data_3000BCE.csv', time_data),
    geo_region_3200   = process_color_period('./color_data_0BCE.csv', time_data),
    
    # Numeric category mapping via named lookup vector
    cat_5000   = unname(region_codes[geo_region_5000]),
    cat_4_5000 = unname(region_codes[geo_region_4_5000]),
    cat_3200   = unname(region_codes[geo_region_3200])
  )

grid_land_df2 <- grid_land_df2 %>%
  mutate(
    geo_region_5000   = process_color_period('./color_data_5000BCE.csv', grid_land_df2),
    geo_region_4_5000 = process_color_period('./color_data_3000BCE.csv', grid_land_df2),
    geo_region_3200   = process_color_period('./color_data_0BCE.csv', grid_land_df2),
    
    # Numeric category mapping via named lookup vector
    cat_5000   = unname(region_codes[geo_region_5000]),
    cat_4_5000 = unname(region_codes[geo_region_4_5000]),
    cat_3200   = unname(region_codes[geo_region_3200])
  )


# 1. Pivot periods to long format for easy faceting
time_long <- time_data %>%
  select(longitude, latitude, geo_region_5000, geo_region_4_5000, geo_region_3200) %>%
  pivot_longer(
    cols = starts_with("geo_region"),
    names_to = "period",
    values_to = "region"
  ) %>%
  mutate(
    period = factor(
      period,
      levels = c("geo_region_5000", "geo_region_4_5000", "geo_region_3200"),
      labels = c("5000 BP", "4-5000 BP", "2500BP")
    )
  )

# 2. Convert to spatial sf object
time_sf_long <- st_as_sf(time_long, coords = c("longitude", "latitude"), crs = 4326)



# 4. Color palette mapping for biomes
# biome_colors <- c(
#   "semi_desert"         = "#d97724",
#   "grasslands"          = "#e6c280",
#   "tropical_rainforest" = "#1b5e20",
#   "woodland"            = "#4caf50",
#   "scrub"               = "#9e9d24",
#   "savanna"             = "#fbc02d"
# )

# # 5. Plot maps side-by-side
# veg_plot = ggplot() +
#   geom_sf(data = africa, fill = "#f5f5f5", color = "#cccccc", linewidth = 0.2) +
#   geom_sf(data = time_sf_long, aes(color = region), size = 0.8, alpha = 0.85) +
#   scale_color_manual(values = biome_colors, name = "Biome Region") +
#   facet_wrap(~ period, ncol = 3) +
#   coord_sf(xlim = c(8.5, 44.0), ylim = c(-31.5, 6.5)) +
#   theme_minimal() +
#   theme(
#     plot.title = element_text(hjust = 0.5, size = 18, face = "bold", margin = margin(b = 2)),
#     legend.position = "top",
#     legend.title = element_text(size = 16),
#     legend.text = element_text(size = 16),
#     strip.text = element_text(size = 16, face = "bold"),
#     axis.text = element_blank(),
#     axis.ticks = element_blank()
#   ) +
#   labs(
#     title = "Historical Biome Classifications Across Africa"
# )

# veg_plot

# ggsave("./veg_plot.pdf", plot = veg_plot, width = 15)

#########################################
# Split the prediction grid and dataset #
#########################################


# scale elevation, freshwater and save those values for the prediction grid

time_data$elevation = scale(africa_elevation_sf$elevation,
                            center = T,
                            scale = T
)

train_elev <- attr(time_data$elevation, "scaled:center")
train_sc_elev  <- attr(time_data$elevation, "scaled:scale")

# time_data$nearest_water_lat_sc = scale(time_data$nearest_water_lat,
#                                     center = T,
#                                     scale = T)
# time_data$nearest_water_lon_sc = scale(time_data$nearest_water_lon,
#                                   center = T,
#                                   scale = T)



# train_nw_lat_cent <- attr(time_data$nearest_water_lat_sc, "scaled:center")
# train_nw_lat_scale  <- attr(time_data$nearest_water_lat_sc, "scaled:scale")

# train_nw_lon_cent <- attr(time_data$nearest_water_lon_sc, "scaled:center")
# train_nw_lon_scale  <- attr(time_data$nearest_water_lon_sc, "scaled:scale")




################################################################################


time_data = time_data |> 
  mutate(is_homeland = if_else(word == "Tiv_Tivoid", 1, 0)) |>
  janitor::clean_names()

time_data <- time_data |> 
  mutate(
    # Define your logic cleanly in one place
    x4_5000bp = if_else(
      x4_5000bp == 1 & x3200bp == 1, 0, x4_5000bp
    ),
    cat_math = cat_5000 * x5000bp + cat_4_5000 * x4_5000bp + cat_3200 * x3200bp
  )

# --- ds --- #

# Number of rows
n <- nrow(time_data)


# Create an empty matrix to store 
ds_mat <- matrix(NA, nrow = n, ncol = n)

for (i in 1:n) {
  for (j in i:n) {  # Only loop through upper triangle
    ds_diff <- geodist_vec(x1 = unlist(time_data[i, 'longitude']), 
                           y1 = unlist(time_data[i, 'latitude']),
                           x2 = unlist(time_data[j, 'longitude']), 
                           y2 = unlist(time_data[j, 'latitude']),
                           paired = F,
                           measure = 'haversine')/1000
    
    ds_mat[i, j] <- ds_diff
    ds_mat[j, i] <- ds_diff  # Symmetric
  }
}

max(ds_mat)

time_data$distance = ds_mat[9, ]

ds_vec = c()

for (i in 1:(nrow(ds_mat) - 1)) {
  ds_vec <- c(ds_vec, ds_mat[i, (i + 1):ncol(ds_mat)])
}


ds_vec = rescale(ds_vec, to = c(0.00001, 1))

time_data = time_data |>
  arrange(
    desc(is_homeland),
    desc(x5000bp),
    desc(x4_5000bp),
    desc(x3200bp),
    desc(distance)
  ) |>
  select(-is_homeland)


save(time_data, file = "./time_data.RData")

write.csv(time_data, file = "./time_data_for_modeling.csv")




grid_land_df2$elevation = scale(
  africa_elevation_sf_grid$elevation, 
  center = train_elev, 
  scale = train_sc_elev
)

# grid_land_df2$nearest_water_lat = scale(
#   grid_land_df2$nearest_water_lat, 
#   center = train_nw_lat_cent, 
#   scale = train_nw_lat_scale
# )

# grid_land_df2$nearest_water_lon = scale(
#   grid_land_df2$nearest_water_lon, 
#   center = train_nw_lon_cent, 
#   scale = train_nw_lon_scale
# )


grid_land_df2 = grid_land_df2 |> 
           mutate(cat_math = cat_5000 + cat_4_5000 + cat_3200)




# --- Send to julia for Krieging --- #

write.csv(grid_land_df2, "./for_krieg.csv")


###################################################
# Euclidean Distance for nearest water            #
###################################################

# n <- nrow(time_data) # Number of rows
# n2 = nrow(grid_land_df2)


# euclid_vec <- vector() # Create an empty matrix to store distances


# # Train data
# for (i in 1:n) {

#     euclid_vec[i] = sqrt((time_data$longitude[i] - time_data$nearest_water_lon[i])^2 + 
#                              (time_data$latitude[i] - time_data$nearest_water_lat[i])^2)
# }


# euclid_vec_sc = scale(euclid_vec)
# train_center <- attr(euclid_vec_sc, "scaled:center")
# train_scale  <- attr(euclid_vec_sc, "scaled:scale")

# # test Data

# euclid_vec_grid = vector()

# for (i in 1:n2) {

#     euclid_vec_grid[i] = sqrt((grid_land_df2$longitude[i] - grid_land_df2$nearest_water_lon[i])^2 + 
#                              (grid_land_df2$latitude[i] - grid_land_df2$nearest_water_lat[i])^2)
# }


# euclid_vec_sc2 = scale(euclid_vec_grid, center = train_center, scale = train_scale)

# # This is when we need this info for predictions
# save(euclid_vec_sc2, file = "./euclid_vec_sc2.RData")




###############################
# Calculating the differences #
###############################

# Difference in latitude, longitude, interaction, and quadratic

#start_time <- proc.time()

n <- nrow(time_data)

# Extract vectors once to avoid data frame overhead inside the loop
x5000BP_v  <- time_data$x5000bp
x4_5000BP_v <- time_data$x4_5000bp
x3200BP_v  <- time_data$x3200bp
long_sc_v  <- time_data$long_sc
lat_sc_v   <- time_data$lat_sc

# Create matrices
long_mat <- matrix(NA, nrow = n, ncol = n)
lat_mat <- matrix(NA, nrow = n, ncol = n)
long_mat_sq <- matrix(NA, nrow = n, ncol = n)
lat_mat_sq <- matrix(NA, nrow = n, ncol = n)
long_lat_int_mat <- matrix(NA, nrow = n, ncol = n)

for (i in 1:n) {
  for (j in i:n) {
      
    long_diff <- long_sc_v[j] - long_sc_v[i]
    long_mat[i, j] <- long_diff
    long_mat[j, i] <- long_diff 

    lat_diff <- lat_sc_v[j] - lat_sc_v[i]
    lat_mat[i, j] <- lat_diff
    lat_mat[j, i] <- lat_diff 

    long_diff_sq <- (long_sc_v[j]^2) - (long_sc_v[i]^2)
    long_mat_sq[i, j] <- long_diff_sq
    long_mat_sq[j, i] <- long_diff_sq

    lat_diff_sq <- (lat_sc_v[j]^2) - (lat_sc_v[i]^2)
    lat_mat_sq[i, j] <- lat_diff_sq
    lat_mat_sq[j, i] <- lat_diff_sq

    long_lat_mat_int_diff <- (long_sc_v[j] * lat_sc_v[j]) - (long_sc_v[i] * lat_sc_v[i])
    long_lat_int_mat[i, j] <- long_lat_mat_int_diff
    long_lat_int_mat[j, i] <- long_lat_mat_int_diff
    
  }
}

# end_time <- proc.time()
# print(end_time - start_time)

long_vec = c()
lat_vec = c()
long_vec_sq = c()
lat_vec_sq = c()
long_lat_int_sq = c()



for (i in 1:(nrow(long_mat) - 1)) {
  long_vec <- c(long_vec, long_mat[i, (i + 1):ncol(long_mat)])
  lat_vec <- c(lat_vec, lat_mat[i, (i + 1):ncol(lat_mat)])
  long_vec_sq <- c(long_vec_sq, long_mat_sq[i, (i + 1):ncol(long_mat_sq)])
  lat_vec_sq <- c(lat_vec_sq, lat_mat_sq[i, (i + 1):ncol(lat_mat_sq)])
  long_lat_int_sq <- c(long_lat_int_sq, long_lat_int_mat[i, (i + 1):ncol(long_lat_int_mat)])
}


# --- Differences in Elevation --- #

# Number of rows
n <- nrow(time_data)

# Create an empty matrix to store distances
elevation_matrix <- matrix(NA, nrow = n, ncol = n)
elevation_matrix_sq <- matrix(NA, nrow = n, ncol = n)



for (i in 1:n) {
  for (j in i:n) {  # Only loop through upper triangle
  
  elevation_diff <- unlist(time_data[j, 'elevation']) - unlist(time_data[i, 'elevation'])
  elevation_matrix[i, j] <- elevation_diff
  elevation_matrix[j, i] <- elevation_diff  # Symmetric

  elevation_diff_sq <- unlist(time_data[j, 'elevation']^2) - unlist(time_data[i, 'elevation']^2)
  elevation_matrix_sq[i, j] <- elevation_diff_sq
  elevation_matrix_sq[j, i] <- elevation_diff_sq  # Symmetric
    
    
  }
}


elev_mat = elevation_matrix
elev_mat_sq = elevation_matrix_sq


elev_vec = c()
elev_vec_sq = c()

for (i in 1:(nrow(elev_mat) - 1)) {
  elev_vec <- c(elev_vec, elev_mat[i, (i + 1):ncol(elev_mat)])
  elev_vec_sq = c(elev_vec_sq, elev_mat_sq[i, (i + 1):ncol(elev_mat)])
}




# --- Differences in Fresh Water --- #


# nearest_matrix = matrix(NA, nrow = n, ncol = n)
# nearest_matrix_sq = matrix(NA, nrow = n, ncol = n)

# for (i in 1:n) {
#   for (j in i:n) {  # Only loop through upper triangle
#   nearest_diff <- euclid_vec_sc[j] - euclid_vec_sc[i]
#   nearest_diff_sq = euclid_vec_sc[j]^2 - euclid_vec_sc[i]^2
#   nearest_matrix[i, j] <- nearest_diff
#   nearest_matrix[j, i] <- nearest_diff  # Symmetric
#   nearest_matrix_sq[i, j] <- nearest_diff_sq
#   nearest_matrix_sq[j, i] <- nearest_diff_sq 

#   }
# }

# dist2fresh_diff <- c()
# dist2fresh_diff_sq <- c()

# # Loop through each row and extract the upper triangular part row-wise
# for (i in 1:(nrow(nearest_matrix) - 1)) {
#   dist2fresh_diff <- c(dist2fresh_diff, nearest_matrix[i, (i + 1):ncol(nearest_matrix)])
#   dist2fresh_diff_sq <- c(dist2fresh_diff_sq, nearest_matrix_sq[i, (i + 1):ncol(nearest_matrix_sq)])
# }


# --- Differencing the cat_math column --- #

# Number of rows
n <- nrow(time_data)

# Create an empty matrix to store distances
cat_math_matrix <- matrix(NA, nrow = n, ncol = n)


for (i in 1:n) {
  for (j in i:n) {
    
    cat_math_diff <- unlist(time_data[j, 'cat_math']) - unlist(time_data[i, 'cat_math'])
    cat_math_matrix[i, j] <- cat_math_diff
    cat_math_matrix[j, i] <- cat_math_diff
  }
}


cat_math_mat = cat_math_matrix

cat_math_vec = c()

for (i in 1:(nrow(cat_math_mat) - 1)) {
  cat_math_vec <- c(cat_math_vec, cat_math_mat[i, (i + 1):ncol(cat_math_mat)])
}

#################################################
# Calculating H, K, and string differences  #
#################################################




# --- H Mapping Matrix --- #

# n = nrow(time_data)

# N = n*(n-1)/2


# H = matrix(data = 0, nrow = N, ncol = n)

# idx = 1

# for (i in 1:(n-1)) {
#   for (j in (i+1):n) {  
#       H[idx, i] <- 1
#       H[idx, j] = 1
#       idx = idx + 1
#   }
# }

# write.csv(H, file = './h_nodt.csv')


# --- K Mapping Matrix --- #

# n = nrow(time_data)

# N = n*(n-1)/2


# K = matrix(data = 0, nrow = N, ncol = n)

# idx = 1

# for (i in 1:(n-1)) {
#   for (j in (i+1):n) {  
#     K[idx, i] <- 1
#     K[idx, j] = -1
#     idx = idx + 1
#   }
# }

# write.csv(K, file = './k_nodt.csv')


# --- Grab the string distances --- #

# string_mat = read.csv('./distance_mat_nodt.csv')

# string_mat = string_mat[,-1]


# string_vec = c()

# for (i in 1:(nrow(string_mat) - 1)) {
#   string_vec <- c(string_vec, string_mat[i, (i + 1):ncol(string_mat)])
# }



lines <- read_lines("Nexus-Distance.txt")

start <- which(str_detect(lines, "^MATRIX")) + 1
end   <- which(str_detect(lines, "^;")) - 1

mat_lines <- lines[start:end]

clean <- lapply(mat_lines, function(x) {
  x <- str_remove(x, "^\\[\\d+\\]\\s*")
  parts <- str_split(x, "\\s{2,}", simplify = TRUE)
  c(str_remove_all(parts[1], "'"), str_split(parts[2], "\\s+")[[1]])
})

df <- as.data.frame(do.call(rbind, clean), stringsAsFactors = FALSE)
names(df)[1] <- "language"
df[-1] <- lapply(df[-1], as.numeric)

df = df |> select(-language)


string_vec = c()

for (i in 1:(nrow(df) - 1)) {
  string_vec <- c(string_vec, df[i, (i + 1):ncol(df)])
}

################################
# Create the covariate dataset #
################################

cov_data = cbind(
  unlist(string_vec), 
  unlist(long_vec),
  unlist(lat_vec),
  unlist(elev_vec), 
  unlist(elev_vec_sq),
  #unlist(dist2fresh_diff), 
  #unlist(dist2fresh_diff_sq),
  unlist(long_vec_sq),
  unlist(lat_vec_sq),
  unlist(long_lat_int_sq),
  unlist(cat_math_vec),
  unlist(ds_vec)
)

cov_data = as.data.frame(cov_data)

cov_data = cov_data |> rename('string_diff' = V1,
                              'long_diff' = V2,
                              'lat_diff' = V3,
                              'elev_diff' = V4,
                              'elev_diff_sq' = V5,
                              #'dist2fresh_diff' = V6,
                              #'dist2fresh_diff_sq' = V7,
                              'long_diff_sq' = V6,
                              'lat_diff_sq' = V7,
                              'long_lat_int_sq' = V8,
                              'cat_math_diff' = V9,
                              'ds' = V10)

write.csv(cov_data, file = './cov_data_nodt.csv')

# time_data = time_data |> mutate(nearest_diff = dist2fresh_diff) # for plotting purposes

# write.csv(time_data, file = './time_data_sc_nodt.csv') #scaled data for plotting
