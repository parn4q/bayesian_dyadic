########################################################################
# Plotting the predictions of new data: Potential Surface and Krieging #
########################################################################

library(tidyverse)
library(rnaturalearth)
#library(rnaturalearthdata)
library(sf)
library(scales)
#library(elevatr) 
library(ggpubr)

# --- Set working Directories if needed --- #

#setwd("E:\\Likun\\Bayesian Dyadic") 
#setwd("/Volumes/Lexar/Likun/Bayesian Dyadic") 

#data comes from post data preprocessing
time_data = read_csv("./time_data_for_modeling.csv")

sp_data = read_csv("./spline_coef_for_plot.csv")

# --- load the betameans for potential surface --- #

betaMeans = read.csv('./betameans_r.csv')

# --- Load Krieging data --- #

etaDF = read.csv("./etaDF.csv")

load("./euclid_vec_sc2.RData")

# --- load the OOS set --- #

grid_land_df2 = read.csv("./for_krieg.csv")


grid_land_df2_copy = grid_land_df2



# --- load the Africa Data --- #


# Disable s2 processing to avoid self-intersection issues
sf_use_s2(FALSE)

# # Load Africa map
africa <- ne_countries(continent = "Africa", returnclass = "sf") #shape file of Africa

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


# # Convert polygons to individual coordinate points
# africa_coords <- africa %>%
#   st_cast("MULTIPOLYGON") %>%
#   st_cast("POLYGON") %>%
#   st_cast("LINESTRING") %>%
#   st_cast("POINT") %>%
#   st_coordinates() %>%
#   as.data.frame()



##################################################
##### Creating the potential surface    ##########
##################################################

# "long_diff"
# "lat_diff"
# "elev_diff"
# "elev_diff_sq"
# "dist2fresh_diff"
# "dist2fresh_diff_sq"
# "long_diff_sq"
# "lat_diff_sq"
# "long_lat_int_sq"
# "cat_math_diff"

# --- Longitude, Latitude, and interaction --- #

grid_land_df2$pred <- with(grid_land_df2,
    long_sc * betaMeans$betaMeans_r[8] +
    long_sc^2 * betaMeans$betaMeans_r[12] +
    lat_sc * betaMeans$betaMeans_r[9] +
    lat_sc^2 * betaMeans$betaMeans_r[13] +
    (long_sc * lat_sc) * betaMeans$betaMeans_r[14]
)

# Plot with shape overlay
plot1 = ggplot() +
    geom_sf(data = africa, fill = "lightgray", color = "black") +
    geom_contour_filled(data = grid_land_df2, 
        aes(x = longitude, y = latitude, z = pred),  bins = 10) +
    labs(title = "Longitude, Latitude, Quadratic, and Interaction Effect on the Potential Surface",
        x = "Longitude", y = "Latitude",
        fill = "Prediction") +
    coord_sf(
     xlim = c(min(time_data$longitude) - 2, max(time_data$longitude) + 2),
     ylim = c(min(time_data$latitude) - 2, max(time_data$latitude) + 2),
     expand = FALSE
   )  +
    theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 20, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 16),
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12),
    legend.title = element_text(size = 14),
    legend.text = element_text(size = 14),
    legend.position = "top",
    strip.text = element_text(size = 14)
  )

plot1


ggsave("lon__lat_int_quad.pdf", width = 15) 


# --- Elevation and Distance to Fresh Water --- #

grid_land_df2$pred <- with(grid_land_df2,
   elevation * betaMeans$betaMeans_r[10] +
   elevation^2 * betaMeans$betaMeans_r[11]
)

# Plot with shape overlay
elev = ggplot() +
    geom_sf(data = africa, fill = "lightgray", color = "black")  +
    #geom_point(data = grid_land_df2, aes(x = longitude, y = latitude), color = "black", size = 0.8, alpha = 0.5) +
    geom_contour_filled(data = grid_land_df2, 
        aes(x = longitude, y = latitude, z = pred), bins = 10) +
    labs(title = "Elevation Effect on the Potential Surface",
        x = "Longitude", y = "Latitude",
        fill = "Prediction") +
    coord_sf(
     xlim = c(min(time_data$longitude) - 2, max(time_data$longitude) + 2),
     ylim = c(min(time_data$latitude) - 2, max(time_data$latitude) + 2),
     expand = FALSE
   )  +
    theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 20, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 16),
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12),
    legend.title = element_text(size = 14),
    legend.text = element_text(size = 14),
    legend.position = "top",
    strip.text = element_text(size = 14)
  )
elev

ggsave("elevation.pdf", elev, width = 15)



grid_land_df2$pred <- with(grid_land_df2,
   euclid_vec_sc2 * betaMeans$betaMeans_r[5]
)

# Plot with shape overlay
dtfw = ggplot() +
    geom_sf(data = africa, fill = "lightgray", color = "black")  +
    #geom_point(data = grid_land_df2, aes(x = longitude, y = latitude), color = "black", size = 0.8, alpha = 0.5) +
    geom_contour_filled(data = grid_land_df2, 
        aes(x = longitude, y = latitude, z = pred), bins = 10) +
    labs(title = "Distance to Fresh Water Effect on the Potential Surface",
        x = "Longitude", y = "Latitude",
        fill = "Prediction") +
    coord_sf(
     xlim = c(min(time_data$longitude) - 2, max(time_data$longitude) + 2),
     ylim = c(min(time_data$latitude) - 2, max(time_data$latitude) + 2),
     expand = FALSE
   )  +
    theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 20, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 16),
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12),
    legend.title = element_text(size = 14),
    legend.text = element_text(size = 14),
    legend.position = "top",
    strip.text = element_text(size = 14)
  )
dtfw

ggsave("./dist_to_fresh_eff.pdf", plot = dtfw, width = 15)





###########################################
# Plotting the iso geo plots and ps plots #
###########################################

# --- Create Isolated Geographic Region Covariate plots --- #

common_theme <- theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold", margin = margin(b = 2)),
    axis.title = element_text(size = 16),
    axis.text = element_text(size = 14),
    legend.title = element_text(size = 16),
    legend.text = element_text(size = 16),
    legend.position = "top"  
)

# --- Geo Regions --- #

grid_land_df2_copy$pred1 <- with(grid_land_df2,
  cat_5000 * betaMeans$betaMeans_r[15]
)

grid_land_df2_copy$pred2 <- with(grid_land_df2,
  cat_4_5000 * betaMeans$betaMeans_r[15]
)

grid_land_df2_copy$pred3 <- with(grid_land_df2,
  cat_3200 * betaMeans$betaMeans_r[15]
)

grid_land_df2_copy$Epi1 <- grid_land_df2_copy$pred1
grid_land_df2_copy$Epi2 <- grid_land_df2_copy$pred2
grid_land_df2_copy$Epi3 <- grid_land_df2_copy$pred3

# --- Shared Theme for Spacing Control ---


# --- Subplot 1 ---
p1 <- ggplot() +
  geom_sf(data = africa, fill = "lightgray", color = "black") +
  geom_contour_filled(
    data = grid_land_df2_copy, 
    aes(x = longitude, y = latitude, z = Epi1), bins = 10
  ) +
  labs(title = "5000BP+", x = "Longitude", y = "Latitude", fill = "Prediction") +
  coord_sf(
    xlim = c(min(time_data$longitude) - 2, max(time_data$longitude) + 2),
    ylim = c(min(time_data$latitude) - 2, max(time_data$latitude) + 2),
    expand = FALSE
  ) +
  common_theme

# --- Subplot 2 ---
p2 <- ggplot() +
  geom_sf(data = africa, fill = "lightgray", color = "black") +
  geom_contour_filled(
    data = grid_land_df2_copy, 
    aes(x = longitude, y = latitude, z = Epi2), bins = 10
  ) +
  labs(title = "4-5000BP", x = "Longitude", y = "Latitude", fill = "Prediction") +
  coord_sf(
    xlim = c(min(time_data$longitude) - 2, max(time_data$longitude) + 2),
    ylim = c(min(time_data$latitude) - 2, max(time_data$latitude) + 2),
    expand = FALSE
  ) +
  common_theme

# --- Subplot 3 ---
p3 <- ggplot() +
  geom_sf(data = africa, fill = "lightgray", color = "black") + 
  geom_contour_filled(
    data = grid_land_df2_copy, 
    aes(x = longitude, y = latitude, z = Epi3), bins = 10
  ) +
  labs(title = "2500BP", x = "Longitude", y = "Latitude", fill = "Prediction") +
  coord_sf(
    xlim = c(min(time_data$longitude) - 2, max(time_data$longitude) + 2),
    ylim = c(min(time_data$latitude) - 2, max(time_data$latitude) + 2),
    expand = FALSE
  ) +
  common_theme

# --- Arrange subplots ---
combined_plot <- ggarrange(p1, p2, p3, nrow = 1, common.legend = TRUE)

# --- Add Overall Main Title ---
final_plot <- annotate_figure(
  combined_plot,
  top = text_grob(
    "Isolated Geographic Region Covariate Potential Surface Plot", 
    face = "bold", 
    size = 20
  )
)

# --- Save output ---
ggsave("./iso_geo_region.pdf", plot = final_plot, width = 15)


# --- Create the PS plots for 5000, 4200-5000, 3200 BP --- #


grid_land_df2$pred1 <- with(grid_land_df2,
long_sc * betaMeans$betaMeans_r[8] +
lat_sc * betaMeans$betaMeans_r[9] +
elevation * betaMeans$betaMeans_r[10] +
(elevation^2) * betaMeans$betaMeans_r[11] +
#euclid_vec_sc2 * betaMeans$betaMeans_r[5] +
(long_sc^2) * betaMeans$betaMeans_r[12] +
(lat_sc^2) * betaMeans$betaMeans_r[13] +
(long_sc * lat_sc) * betaMeans$betaMeans_r[14] +
cat_5000 * betaMeans$betaMeans_r[15]
)

grid_land_df2$pred2 <- with(grid_land_df2,
long_sc * betaMeans$betaMeans_r[8] +
lat_sc * betaMeans$betaMeans_r[9] +
elevation * betaMeans$betaMeans_r[10] +
(elevation^2) * betaMeans$betaMeans_r[11] +
#euclid_vec_sc2 * betaMeans$betaMeans_r[5] +
(long_sc^2) * betaMeans$betaMeans_r[12] +
(lat_sc^2) * betaMeans$betaMeans_r[13] +
(long_sc * lat_sc) * betaMeans$betaMeans_r[14] +
cat_4_5000 * betaMeans$betaMeans_r[15]
)

grid_land_df2$pred3 <- with(grid_land_df2,
long_sc * betaMeans$betaMeans_r[8] +
lat_sc * betaMeans$betaMeans_r[9] +
elevation * betaMeans$betaMeans_r[10] +
(elevation^2) * betaMeans$betaMeans_r[11] +
#euclid_vec_sc2 * betaMeans$betaMeans_r[5] +
(long_sc^2) * betaMeans$betaMeans_r[12] +
(lat_sc^2) * betaMeans$betaMeans_r[13] +
(long_sc * lat_sc) * betaMeans$betaMeans_r[14] +
cat_3200 * betaMeans$betaMeans_r[15]
)


grid_land_df2$Epi1 = etaDF$z + grid_land_df2$pred1
grid_land_df2$Epi2 = etaDF$z + grid_land_df2$pred2
grid_land_df2$Epi3 = etaDF$z + grid_land_df2$pred3

common_theme <- theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold", margin = margin(b = 2)),
    axis.title = element_text(size = 16),
    axis.text = element_text(size = 14),
    legend.title = element_text(size = 16),
    legend.text = element_text(size = 16),
    legend.position = "top"  
)

all_epi <- c(grid_land_df2$Epi1, grid_land_df2$Epi2, grid_land_df2$Epi3)
q_limits <- quantile(all_epi, probs = c(0.01, 0.99), na.rm = TRUE)


grid_land_df2$Epi1_plot <- pmin(pmax(grid_land_df2$Epi1, q_limits[1]), q_limits[2])
grid_land_df2$Epi2_plot <- pmin(pmax(grid_land_df2$Epi2, q_limits[1]), q_limits[2])
grid_land_df2$Epi3_plot <- pmin(pmax(grid_land_df2$Epi3, q_limits[1]), q_limits[2])


custom_breaks <- seq(q_limits[1], q_limits[2], length.out = 10)

p1 = ggplot() +
geom_sf(data = africa, fill = "lightgray", color = "black") +
#geom_point(data = grid_land_df2, aes(x = longitude, y = latitude), color = "black", size = 0.8, alpha = 0.5) +
geom_contour_filled(
data = grid_land_df2, 
aes(x = longitude, y = latitude, z = Epi1_plot), breaks = custom_breaks) +
labs(title = "Potential Surface Plot 5000BP+",
x = "Longitude", y = "Latitude", fill = "Prediction") +
coord_sf(
  xlim = c(min(time_data$longitude) - 2, max(time_data$longitude) + 2),
  ylim = c(min(time_data$latitude) - 2, max(time_data$latitude) + 2),
  expand = FALSE
) +
common_theme

p2 = ggplot() +
geom_sf(data = africa, fill = "lightgray", color = "black") +
#geom_point(data = grid_land_df2, aes(x = longitude, y = latitude), color = "black", size = 0.8, alpha = 0.5) +
geom_contour_filled(
data = grid_land_df2, 
aes(x = longitude, y = latitude, z = Epi2_plot), breaks = custom_breaks) +
labs(title = "Potential Surface Plot 4-5000BP",
x = "Longitude", y = "Latitude",
fill = "Prediction") +
coord_sf(
    xlim = c(min(time_data$longitude) - 2, max(time_data$longitude) + 2),
    ylim = c(min(time_data$latitude) - 2, max(time_data$latitude) + 2),
    expand = FALSE
  ) +
common_theme

p3 = ggplot() +
geom_sf(data = africa, fill = "lightgray", color = "black")  +
#geom_point(data = grid_land_df2, aes(x = longitude, y = latitude), color = "black", size = 0.8, alpha = 0.5) +
geom_contour_filled(
data = grid_land_df2, 
aes(x = longitude, y = latitude, z = Epi3_plot), breaks = custom_breaks) +
labs(title = "Potential Surface Plot 2500BP",
x = "Longitude", y = "Latitude",
fill = "Prediction") +
coord_sf(
    xlim = c(min(time_data$longitude) - 2, max(time_data$longitude) + 2),
    ylim = c(min(time_data$latitude) - 2, max(time_data$latitude) + 2),
    expand = FALSE
  ) +
common_theme


ps_plot = ggarrange(p1,p2,p3, nrow = 1, common.legend = TRUE)

# --- Add Overall Main Title ---
final_plot <- annotate_figure(
  ps_plot,
  top = text_grob(
    "All Covariates Potential Surface Plot", 
    face = "bold", 
    size = 20
  )
)

ggsave("./overall_ps.pdf", final_plot, width = 15)




###
### Kriging
###


plot2 = ggplot() +
geom_sf(data = africa, fill = "lightgray", color = "black") +
geom_sf(data = africa_lakes, fill = "blue", color = "blue") +
geom_sf(data = africa_rivers, color = "blue") +
geom_point(data = grid_land_df2, aes(x = longitude, y = latitude), color = "black", size = 0.8, alpha = 0.6) +
geom_contour_filled(data = grid_land_df2, aes(x = longitude, y = latitude, z = etaDF$z), alpha = 0.7, bins = 10) +
labs(title = expression(eta ~ " Surface") ,
x = "Longitude", y = "Latitude",
fill = "Prediction") +
coord_sf(xlim = c(0, 50), ylim = c(-35, 5)) +
theme_minimal() +
theme(plot.title = element_text(hjust = 0.5))

plot2


# --- Standard Deviation --- #

Epi = etaDF$z + grid_land_df2$pred

togdf = data.frame(x = grid_land_df2$long_sc,
y = grid_land_df2$lat_sc,
z = Epi)


plot3 = ggplot() +
geom_sf(data = africa, fill = "lightgray", color = "black") +
geom_sf(data = africa_lakes, fill = "blue", color = "blue") +
geom_sf(data = africa_rivers, color = "blue") +
#geom_point(data = grid_land_df2, aes(x = longitude, y = latitude), color = "black", size = 0.8, alpha = 0.6) +
geom_contour_filled(
data = grid_land_df2, 
aes(x = longitude, y = latitude, z = togdf$z), 
alpha = 0.7, bins = 24) +
labs(x = "", y = "", title = "Potential Surface (All Times)", fill = "ρ") +
coord_sf(xlim = c(0, 50), ylim = c(-35, 5)) +
theme_minimal() +
theme(plot.title = element_text(hjust = 0.5)) 

plot3

ggsave("./ps_pot_alltime.png", plot3, width = 10, height = 10)