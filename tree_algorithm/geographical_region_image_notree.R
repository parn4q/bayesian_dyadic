################################################################################
# This script uses image data from 5000-3000 BC to infer what Geographical     #
# Regions of Africa our languages were in. We do not use the tree data here    #
################################################################################

############################################
# set directory, load libraries, load data #
############################################


# --- load libraries --- #
library(magick) 
library(geodist)
library(tidyverse)

time_data = readxl::read_excel('./Geo-coordinates-timing.xlsx', sheet = 'Sheet1')



# clean the data like we do for other covariates

time_data = time_data |>

    select(1, longitude, latitude) |>

    rename(word = 1) |>

    mutate(word = str_replace_all(word, "\\*", "")) |>

    mutate(word = ifelse(word == 'D308_Bodo2', 'D308_Bodo', word)) |>

    filter(!word %in% c('C401_Babati_1919', 'D313_Mbuttu_1919',

                    'Zaambo_Jarawan', 'Bwazza_Jarawan',

                    'Mbula_Jarawan', 'Bile_Jarawan',

                    'Kulung_Jarawan', 'Duguri_Jarawan',

                    'D308_Ebodo')) |>

    mutate(longitude = as.numeric(longitude), latitude = as.numeric(latitude))





# --- Load in the image data --- #



closest_color_name <- function(hex) {
  hex_rgb <- tryCatch(col2rgb(hex), error = function(e) return(NA))
  if (any(is.na(hex_rgb))) return(NA)
  
  all_colors <- colors()
  all_rgb    <- col2rgb(all_colors)
  
  distances <- apply(all_rgb, 2, function(color_rgb) {
    sum((color_rgb - hex_rgb)^2)
  })
  
  return(all_colors[which.min(distances)])
}

extract_color_data <- function(image_path, output_csv_path,
                               white_threshold = 248,
                               min_lon = -20, max_lon = 55,
                               min_lat = -35, max_lat = 37) {

  img <- image_read(image_path)
  print(image_info(img))
  
  img_raster <- image_data(img, channels = 'rgb')
  img_matrix <- as.integer(img_raster)
  dims       <- dim(img_matrix)

  rgb_values <- data.frame(
    x = rep(1:dims[2], each = dims[1]),
    y = rep(1:dims[1], times = dims[2]),
    r = as.vector(img_matrix[,,1]),
    g = as.vector(img_matrix[,,2]),
    b = as.vector(img_matrix[,,3])
  )

  rgb_values$hex <- rgb(rgb_values$r / 255, rgb_values$g / 255, rgb_values$b / 255)

  # Filter ONLY true background white (where ALL THREE channels exceed threshold)
  non_white_pixels <- rgb_values %>%
    filter(!(r >= white_threshold & g >= white_threshold & b >= white_threshold))

  # Map pixel (x, y) to geographic coordinates
  non_white_pixels <- non_white_pixels %>%
    mutate(
      lon = min_lon + (x / dims[2]) * (max_lon - min_lon),
      lat = max_lat - (y / dims[1]) * (max_lat - min_lat) # Invert y-axis
    )

  # Map to base R color names
  non_white_pixels$color_name <- sapply(non_white_pixels$hex, closest_color_name)

  # Remove gray pixels and restrict to study area
  non_white_pixels2 <- non_white_pixels %>%
    filter(!str_detect(color_name, regex("gra", ignore_case = TRUE))) %>%
    filter(lon > 5 & lat < 10)

  # Save CSV
  write.csv(non_white_pixels2, file = output_csv_path, row.names = FALSE)
  
  return(non_white_pixels2)
}

# --- Re-extract 5000 BCE color data --- #
color_data_5000 <- extract_color_data(
  image_path      = "./5000bc_.PNG",
  output_csv_path = "./color_data_5000BCE.csv",
  white_threshold = 248
)



# Period 2: 4-5000 BP (3000 BCE)

color_data_3000 <- extract_color_data(

  image_path     = "./3000BC_.png",

  output_csv_path = "./color_data_3000BCE.csv"

)



# Period 3: 3200 BP (0 BCE)

color_data_0 <- extract_color_data(

  image_path     = "./Africa0BC.PNG",

  output_csv_path = "./color_data_0BCE.csv"

) 

