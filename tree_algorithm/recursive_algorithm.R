##########################################################################
# This script contains the recursive algorithm to generate a tree        #
# from the potential surface.  Make sure to run covariates_notdr.r first #
# to grab the euclid_vec_sc2                                             #
##########################################################################

library(mvtnorm)
library(gganimate)
library(rnaturalearth)
library(sf)
library(terra)
library(tidyterra)
library(ape)
library(elevatr)

load("./time_data.RData")
load("./euclid_vec_sc2.RData")

# Create a new column containing just the first letter ('F', 'M', 'A', 'T', etc.)
time_data$first_letter <- substr(time_data$word, 1, 1)


# 1. Extract the first letter
time_data$first_letter <- substr(time_data$word, 1, 1)

# 2. Load background map data
world_map <- map_data("world")

#3. Create the plot
p = ggplot() +
  # Draw the world map boundaries in the background
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), 
               fill = "#f4f4f4", color = "#d3d3d3") +
  
  # Plot your language points colored by their first letter
  geom_text(data = time_data, 
            aes(x = longitude, y = latitude, label = first_letter, color = first_letter),
            fontface = "bold", 
            size = 5,          # Adjust size if letters overlap too much
            check_overlap = FALSE) +
  
  # Zoom specifically into the Cameroon/Nigeria region where these languages live
  coord_fixed(xlim = c(0, 55), ylim = c(-30, 15)) +
  
# Aesthetics and layout labels
  labs(
    title = "Linguistic Mapping by First Letter Group",
    x = "Longitude", 
    y = "Latitude",
    color = "Language Group"
  ) +
  theme_minimal() +
  theme(
    panel.background = element_rect(fill = "#e0f2f1", color = NA), # Light blue ocean
    plot.title = element_text(face = "bold", size = 14),
    panel.grid.major = element_line(color = "#ebeeef"),
    legend.position = "right"
  )

p

# ggsave("./ling_map_by_let.pdf", p, height = 10, width = 10)

# Disable s2 processing to avoid self-intersection issues
sf_use_s2(FALSE)

# Load Africa map
africa <- ne_countries(continent = "Africa", returnclass = "sf") #shape file of Africa

# Fetch raster elevation for Africa (z = 4 provides good resolution for the continent)
africa_elev_raster <- get_elev_raster(
  locations = africa, 
  z = 4, 
  clip = "locations"
)

africa_rast <- rast(africa_elev_raster) |>
  mask(vect(africa)) 


# --- load the betameans for potential surface --- #

betaMeans = read.csv('./betameans_r.csv')

# --- Load Krieging data --- #

etaDF = read.csv("./etaDF.csv")

# --- load the OOS set --- #

grid_land_df2 = read.csv("./for_krieg.csv")

grid_land_df2_copy = grid_land_df2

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
# --- Data Preparation --- #

sites = as.matrix(
  time_data[, c("longitude", "latitude")]
)


r0_idx = 9
diff_matrix <- diag(2)

# Combine your prediction vectors into a list
# pred1: 5000BP, pred2: 4200BP, pred3: 3000BP
pred_list <- list(
  grid_land_df2$Epi1, 
  grid_land_df2$Epi2,
  grid_land_df2$Epi3
)


local_grad_2d <- function(x, z, y, x0, z0, h, degree = 2, k = NULL) {
    n <- length(y)
    u <- x - x0
    v <- z - z0
    d <- sqrt(u^2 + v^2)
    
    # 1. Ensure we have enough neighbors for a Quadratic fit (needs at least 6)
    # If the radius h is too small, we force it to take the 15 nearest neighbors
    idx <- which(d <= 3 * h)
    if (length(idx) < 15) {
        idx <- order(d)[1:min(20, n)] 
    }
    
    u_loc <- u[idx]; v_loc <- v[idx]; y_loc <- y[idx]; d_loc <- d[idx]
    w <- exp(-(d_loc^2) / (2 * h^2))
    sw <- sqrt(w)
    
    # 2. Build Design Matrix
    # We use tryCatch to handle cases where the Quadratic math fails
    grad_out <- tryCatch({
        if (degree == 2) {
            X <- cbind(1, u_loc, v_loc, u_loc^2, u_loc * v_loc, v_loc^2)
            beta_hat <- qr.solve(X * sw, y_loc * sw)
            c(dx = beta_hat[2], dz = beta_hat[3])
        } else {
            X <- cbind(1, u_loc, v_loc)
            beta_hat <- qr.solve(X * sw, y_loc * sw)
            c(dx = beta_hat[2], dz = beta_hat[3])
        }
    }, error = function(e) {
        # FALLBACK: If Quadratic fails, try a Simple Linear fit
        X_simple <- cbind(1, u_loc, v_loc)
        beta_simple <- qr.solve(X_simple * sw, y_loc * sw)
        return(c(dx = beta_simple[2], dz = beta_simple[3]))
    })
    
    return(list(grad = grad_out))
}



# Provide the full vectors, removing 'unique()'
grid_coords_list <- list(
  longitude = grid_land_df2$longitude, 
  latitude  = grid_land_df2$latitude
)

# Create the plotting data frame cleanly
plot_data <- data.frame(
  x = as.numeric(sites[, 1]), 
  y = as.numeric(sites[, 2]),
  # If x5000bp is 1, label it "5000BP", otherwise use the first letter attribute
  first_letter = ifelse(
    time_data$x5000bp == 1, 
    "5000BP", 
    as.character(time_data$first_letter)
  ),
  stringsAsFactors = FALSE
)

build_migration_tree <- function(
    S, r0_idx, pred_list, grid_coords, dt_g, Q, rho, p_min, 
    K_max, g_scale, max_jump, alpha0, alpha1, g_ref = 0.1, 
    plot_data, eps = 1e-6
) {
  
  S_clean <- unname(matrix(as.numeric(as.matrix(S[, 1:2])), ncol = 2))
  N <- nrow(S_clean)
  
  labels <- as.character(plot_data$first_letter)
  idx_5000BP <- which(labels == "5000BP")
  
  root_node <- list(idx = r0_idx, loc = S_clean[r0_idx, ], depth = 0,
                    parent_idx = NULL, is_leaf = FALSE)
  
  V_global <- c(r0_idx)
  All_Nodes <- list(root_node)
  Frontier <- list(root_node)
  
  current_phase <- 1
  k <- 0
  
  while (k < K_max && length(V_global) < N) {
    
    # --- PHASE TRANSITION CHECK ---
    all_5000bp_touched <- all(idx_5000BP %in% V_global)
    
    if (current_phase == 1 && (length(Frontier) == 0 || all_5000bp_touched)) {
      current_phase <- 2
      if (all_5000bp_touched) {
        message("--- Phase 1 COMPLETE: All 5000BP sites touched. Unlocking Phase 2. ---")
      } else {
        message("--- Phase 1 STALEMATE: Switching to Phase 2. ---")
      }
      
      Frontier <- All_Nodes
      for (i in seq_along(Frontier)) {
        Frontier[[i]]$is_leaf <- FALSE
      }
    }
    
    # --- FIX 1: GLOBAL BACKTRACKING (Ensures no skipped points) ---
    # If the active frontier dies out before visiting all points, pull from all built nodes
    if (length(Frontier) == 0 && length(V_global) < N) {
      Frontier <- All_Nodes
    }
    if (length(Frontier) == 0) break
    
    F_next <- list()
    
    for (i_f in seq_along(Frontier)) {
      v <- Frontier[[i_f]]
      
      # Environmental gradient calculation
      grad_out <- local_grad_2d(grid_coords$longitude, grid_coords$latitude,
                                pred_list[[current_phase]], v$loc[1], v$loc[2], h = 2)
      g_mag <- sqrt(sum(grad_out$grad^2))
      if (is.na(g_mag)) g_mag <- 0
      
      # Early stopping disabled when unvisited nodes remain (alpha0 set very low by default)
      if (v$idx != r0_idx) {
        pi_stop <- 1 / (1 + exp(-(alpha0 + alpha1 * (g_mag / (g_ref + eps)))))
        if (runif(1) < pi_stop) next
      }
      
      # Candidate pool
      U_indices <- setdiff(1:N, V_global)
      if (current_phase == 1) {
        U_indices <- intersect(U_indices, idx_5000BP)
      }
      
      if (length(U_indices) == 0) next
      
      # --- FIX 2: STRICT DISTANCE MASK + NEAREST-NEIGHBOR FALLBACK ---
      dists <- sqrt(rowSums(sweep(S_clean[U_indices, , drop = FALSE], 2, v$loc)^2))
      valid_neighbors <- which(dists <= max_jump)
      
      # FIXED: Allow fallback only up to a strict cutoff (e.g., 1.5 * max_jump)
      if (length(valid_neighbors) == 0) {
          closest_idx <- order(dists)[1:min(2, length(dists))]
          valid_neighbors <- closest_idx[dists[closest_idx] <= (1.5 * max_jump)]
      }
      
      U_indices <- U_indices[valid_neighbors]
      dists_valid <- dists[valid_neighbors]
      
      if (length(U_indices) == 0) next
      
      # --- FIX 3: DISTANCE PENALIZED LIKELIHOOD (Suppresses Long Steps) ---
      m <- -grad_out$grad * dt_g
      S_local <- S_clean[U_indices, , drop = FALSE]
      
      log_w <- dmvnorm(S_local, mean = v$loc + m, sigma = Q * dt_g, log = TRUE)
      
      log_w[is.na(log_w)] <- -100
      max_log_w <- max(log_w)
      probs <- exp(log_w - max_log_w)
      probs <- probs / sum(probs)
      
      # Stochastic Branching Evaluation
      ord <- order(probs, decreasing = TRUE)
      p_j1 <- probs[ord[1]]
      
      if (v$idx == r0_idx) {
        indices_to_add <- U_indices[ord[1:min(2, length(ord))]]
      } else if (length(probs) >= 2 && (p_j1 / probs[ord[2]]) <= rho && probs[ord[2]] >= p_min) {
        indices_to_add <- U_indices[ord[1:2]]
      } else {
        indices_to_add <- U_indices[sample(length(U_indices), 1, prob = probs)]
      }
      
      # Append children
      for (idx in indices_to_add) {
        if (!(idx %in% V_global)) {
          child <- list(idx = idx, loc = S_clean[idx, ], depth = v$depth + 1, 
                        parent_idx = v$idx, is_leaf = FALSE)
          F_next <- c(F_next, list(child))
          V_global <- c(V_global, idx)
        }
      }
    }
    
    All_Nodes <- c(All_Nodes, F_next)
    Frontier <- F_next
    k <- k + 1
  }
  
  return(list(tree = All_Nodes))
}

# --- PLOTTING ENGINE ---

common_theme <- theme_minimal() +
  theme(
    plot.title   = element_text(
      hjust = 0.5, 
      size = 16, 
      face = "bold", 
      margin = margin(b = 2)
    ),
    axis.title   = element_text(size = 14),
    axis.text    = element_text(size = 12),
    # 1. Scale down theme font sizes for legend elements
    legend.title = element_text(size = 12, face = "bold"),
    legend.text  = element_text(size = 10),
    # 2. Tighten spacing between legend elements and shrink keys
    legend.key.size  = unit(0.6, "cm"),
    legend.spacing.y = unit(0.1, "cm"),
    legend.box.margin = margin(2, 2, 2, 2)
)

plot_migration_tree = function (sim_output, all_sites_df, grid_data, filter_targets = FALSE) 
{
    tree_nodes <- sim_output$tree
    node_lookup <- list()
    for (node in tree_nodes) node_lookup[[as.character(node$idx)]] <- node
    
    segments_list <- lapply(tree_nodes, function(node) {
        if (is.null(node$parent_idx)) 
            return(NULL)
        parent <- node_lookup[[as.character(node$parent_idx)]]
        if (is.null(parent) || length(parent$loc) < 2 || length(node$loc) < 2) 
            return(NULL)
        
        x <- parent$loc[1]
        y <- parent$loc[2]
        xend_orig <- node$loc[1]
        yend_orig <- node$loc[2]
        
        # --- Calculate shortened endpoint for the arrow ---
        dx <- xend_orig - x
        dy <- yend_orig - y
        dist <- sqrt(dx^2 + dy^2)
        
        # Adjust 'offset' value if you want the arrow to stop closer or further away
        offset <- 0.3
        
        if (dist > offset) {
            xend <- xend_orig - (dx / dist) * offset
            yend <- yend_orig - (dy / dist) * offset
        } else {
            xend <- xend_orig
            yend <- yend_orig
        }
        
        data.frame(
            x = x, y = y, 
            xend = xend, yend = yend,                     # Shortened end for arrows
            xend_orig = xend_orig, yend_orig = yend_orig, # True position for points
            label = as.character(all_sites_df[["first_letter"]][node$idx]), 
            id = paste(parent$idx, node$idx, sep = "_"), 
            stringsAsFactors = FALSE
        )
    })
    
    segments <- do.call(rbind, segments_list[!sapply(segments_list, is.null)])
    
    root_node <- Find(function(x) is.null(x$parent_idx), tree_nodes)
    if (is.null(root_node)) 
        stop("Root node not found.")
        
    root_df <- data.frame(
        xend = root_node$loc[1], yend = root_node$loc[2], 
        label = as.character(all_sites_df[["first_letter"]][root_node$idx]), 
        id = "root", stringsAsFactors = FALSE
    )
    
    if (filter_targets) {
        target_languages <- c("5000BP", "A", "B", "C", "H")
        segments <- segments[segments$label %in% target_languages, ]
        root_df <- root_df[root_df$label %in% target_languages, ]
    }
    
    p <- ggplot() + 
         geom_sf(data = africa, fill = "gray98", color = "gray85") + 
         ggnewscale::new_scale_fill() + 
         # --- Segments use the shortened coordinates & arrows ---
         geom_segment(
           data = segments, 
           aes(x = x, y = y, xend = xend, yend = yend, color = label), 
           arrow = arrow(length = unit(0.18, "cm"), type = "closed"), 
           linewidth = 0.1, alpha = 0.8
         ) + 
         # --- Points use xend_orig / yend_orig so they stay centered on the nodes ---
         geom_point(
           data = segments, 
           aes(x = xend_orig, y = yend_orig, color = label, shape = label), 
           size = 2.5
         ) + 
         # --- Point for root node ---
         geom_point(
           data = root_df, 
           aes(x = xend, y = yend, color = label, shape = label), 
           size = 2.5
         ) + 
         scale_color_manual(
           values = cb_colors, 
           name = "Language Group"
         ) + 
         scale_shape_manual(
           values = cb_shapes, 
           name = "Language Group"
         ) + 
         common_theme + 
         labs(
           title = "Bantu Expansion: Migration Tree", 
           x = "Longitude", y = "Latitude"
         ) +
         coord_sf(
           xlim = c(min(time_data$longitude) - 2, max(time_data$longitude) + 2),
           ylim = c(min(time_data$latitude) - 2, max(time_data$latitude) + 2),
           expand = FALSE
         ) 
     
    return(ggsave("./plot_tree.pdf", p, width = 15))
}

migration_results <- build_migration_tree(
  S           = sites, 
  r0_idx      = r0_idx, 
  pred_list   = pred_list, 
  grid_coords = grid_coords_list, 
  plot_data   = plot_data,   
  dt_g        = 0.1, 
  Q           = diff_matrix, 
  rho         = 1.8, 
  p_min       = 0.001, 
  K_max       = 1000, 
  g_scale     = 1, 
  max_jump    = 3.75,    
  alpha0      = -10, 
  alpha1      = 0, 
  g_ref       = 0.1
)

n_categories <- length(unique(time_data$first_letter))

noaa_radar_colors <- c(
  "#00ECEC", # Cloud / Mist / Light Fog
  "#01A0F6", # Drizzle
  "#0000F6", # Very Light Rain
  "#00FF00", # Light Rain
  "#00C800", # Light to Moderate Rain
  "#009000", # Moderate Rain
  "#FFFF00", # Moderate to Heavy Rain
  "#E7C000", # Heavy Rain
  "#FF9000", # Very Heavy Rain
  "#FF0000", # Intense Rain
  "#D60000", # Torrential Rain
  "#C00000", # Hail Likely
  "#FF00FF", # Severe Hail / Core
  "#990099"  # Extreme Hail
)

# Interpolate smoothly to get exactly 17 distinct colors matching your categories
cb_colors <- colorRampPalette(noaa_radar_colors)(n_categories)

# Distinct point shapes for colorblind accessibility
cb_shapes <- rep(c(0:14, 17:18), length.out = n_categories)

target_level <- grep("non-bantu", unique(time_data$first_letter), ignore.case = TRUE, value = TRUE)
other_levels <- setdiff(unique(time_data$first_letter), target_level)

time_data$first_letter <- factor(
  time_data$first_letter, 
  levels = c(target_level, sort(other_levels)) # keeps the rest sorted alphabetically
)

plot_migration_tree(
  migration_results, 
  plot_data, 
  grid_land_df2, 
  filter_targets = FALSE
)

################################################################################


library(gganimate)
library(gifski)

animate_migration_tree <- function(
    sim_output, all_sites_df, grid_data, filter_targets = FALSE, 
    fps = 10, duration = 15, output_file = "./plot_tree_animated.gif"
) {
  tree_nodes <- sim_output$tree
  node_lookup <- list()
  for (node in tree_nodes) node_lookup[[as.character(node$idx)]] <- node
  
  # 1. Extract segment data along with generational depth
  segments_list <- lapply(tree_nodes, function(node) {
    if (is.null(node$parent_idx)) return(NULL)
    parent <- node_lookup[[as.character(node$parent_idx)]]
    if (is.null(parent) || length(parent$loc) < 2 || length(node$loc) < 2) return(NULL)
    
    data.frame(
      x     = parent$loc[1], 
      y     = parent$loc[2], 
      xend  = node$loc[1], 
      yend  = node$loc[2], 
      label = as.character(all_sites_df[["first_letter"]][node$idx]), 
      id    = paste(parent$idx, node$idx, sep = "_"), 
      depth = node$depth, # Generational step
      stringsAsFactors = FALSE
    )
  })
  
  segments <- do.call(rbind, segments_list[!sapply(segments_list, is.null)])
  
  root_node <- Find(function(x) is.null(x$parent_idx), tree_nodes)
  if (is.null(root_node)) stop("Root node not found.")
  
  root_df <- data.frame(
    xend  = root_node$loc[1], 
    yend  = root_node$loc[2], 
    label = as.character(all_sites_df[["first_letter"]][root_node$idx]), 
    id    = "root", 
    depth = 0, 
    stringsAsFactors = FALSE
  )
  
  if (filter_targets) {
    target_languages <- c("5000BP", "A", "B", "C", "H")
    segments <- segments[segments$label %in% target_languages, ]
    root_df  <- root_df[root_df$label %in% target_languages, ]
  }
  
  max_depth <- max(segments$depth)
  
  # 2. Build base ggplot using your exact design layout
  p <- ggplot() + 
    geom_sf(data = africa, fill = "gray98", color = "gray85") + 
    geom_sf(data = africa_lakes, fill = "aliceblue", color = "skyblue", alpha = 0.5) + 
    geom_sf(data = africa_rivers, color = "skyblue") + 
    geom_contour_filled(data = grid_data, aes(x = longitude, y = latitude, z = Epi3), 
                        alpha = 0.4, bins = 8) + 
    geom_point(data = all_sites_df, aes(x, y), color = "gray70", alpha = 0.1, size = 0.6) + 
    geom_segment(
      data = segments, 
      aes(x = x, y = y, xend = xend, yend = yend, color = label, group = id), 
      arrow = arrow(length = unit(0.12, "cm"), type = "closed"), 
      linewidth = 0.6, alpha = 0.8
    ) + 
    geom_text(
      data = segments, 
      aes(x = xend, y = yend, label = label, color = label, group = id), 
      fontface = "bold", size = 2, vjust = -0.6, check_overlap = TRUE
    ) + 
    geom_text(
      data = root_df, 
      aes(x = xend, y = yend, label = label, color = label), 
      fontface = "bold", size = 2, vjust = -0.6
    ) + 
    scale_color_viridis_d(option = "turbo", name = "Language Group") + 
    scale_fill_viridis_d(option = "magma", name = "Potential", guide = "none") + 
    theme_minimal() + 
    coord_sf(xlim = c(0, 50), ylim = c(-35, 5)) +
    
    # 3. Add gganimate transitions and frame labels
    labs(
      title    = "Bantu Expansion: Anchored Migration Tree", 
      subtitle = "Generational Step / Depth: {closest_state} of " |> paste0(max_depth),
      x        = "Longitude", 
      y        = "Latitude"
    ) +
    transition_states(depth, transition_length = 1, state_length = 1) +
    shadow_mark(past = TRUE, future = FALSE) # Retains all previous tree branches
  
  # 4. Render and export animation
  anim <- animate(
    p, 
    duration = 30,
    nframes   = max_depth, 
    fps       = fps, 
    width     = 800, 
    height    = 800, 
    res       = 100, 
    renderer  = gifski_renderer(output_file)
  )
  
  return(anim)
}

# Render the animated GIF
animate_migration_tree(
  sim_output   = migration_results, 
  all_sites_df = plot_data, 
  grid_data    = grid_land_df2, 
  filter_targets = FALSE,
  fps          = 8,
  output_file  = "./plot_tree_animated.gif"
)


################################################################################


migration_to_language_phylo <- function(sim_output, plot_data, branch_type = "spatial") {
  tree_nodes <- sim_output$tree
  M <- length(tree_nodes)
  
  # Lookup index in tree_nodes by original site index
  node_idx_to_pos <- setNames(seq_len(M), sapply(tree_nodes, function(x) as.character(x$idx)))
  
  # Tip labels are solely the language group identifiers
  tip_labels <- sapply(tree_nodes, function(node) {
    as.character(plot_data$first_letter[node$idx])
  })
  
  edge_list <- list()
  edge_lens <- numeric()
  
  # Tips: 1..M
  # Internal nodes: (M+1)..(2*M)
  for (i in seq_len(M)) {
    node <- tree_nodes[[i]]
    tip_id <- i
    internal_id <- M + i
    
    # 1. Attach language tip to the node's internal position (len = 0)
    edge_list[[length(edge_list) + 1]] <- c(internal_id, tip_id)
    edge_lens <- c(edge_lens, 0.0)
    
    # 2. Connect parent internal node to current internal node
    if (!is.null(node$parent_idx)) {
      parent_pos <- node_idx_to_pos[[as.character(node$parent_idx)]]
      parent_internal_id <- M + parent_pos
      parent_node <- tree_nodes[[parent_pos]]
      
      edge_list[[length(edge_list) + 1]] <- c(parent_internal_id, internal_id)
      
      if (branch_type == "spatial") {
        # Euclidean spatial distance
        len <- sqrt(sum((node$loc - parent_node$loc)^2))
      } else {
        len <- 1.0
      }
      edge_lens <- c(edge_lens, len)
    }
  }
  
  edge_mat <- do.call(rbind, edge_list)
  
  phy <- list(
    edge = edge_mat,
    edge.length = edge_lens,
    tip.label = tip_labels,
    Nnode = M
  )
  class(phy) <- "phylo"
  
  # Collapse unbranched transit nodes and reorder cladewise
  phy <- ape::collapse.singles(phy)
  phy <- ape::reorder.phylo(phy, order = "cladewise")
  
  return(phy)
}

# Convert simulation output
phy_lang <- migration_to_language_phylo(migration_results, plot_data, branch_type = "spatial")

# Map colors to language groups (matching turbo/viridis map colors)
unique_langs <- unique(phy_lang$tip.label)
lang_cols <- viridisLite::turbo(length(unique_langs))
color_map <- setNames(lang_cols, unique_langs)
tip_colors <- color_map[phy_lang$tip.label]

# Plot tree
par(mar = c(4, 2, 3, 8))
plot(
  phy_lang, 
  show.tip.label = TRUE, 
  tip.color = tip_colors,
  font = 1, 
  cex = 0.7,
  main = "Phylogenetic Tree of Bantu Language Dispersal"
)
axisPhylo(1, xlab = "Geographic Distance (Degrees)")
legend(
  "topright", 
  legend = names(color_map), 
  col = color_map, 
  pch = 19, 
  title = "Language Group", 
  bty = "n", 
  cex = 0.8
)

#write.tree(phy_spatial, file = "./bantu_migration_phylo.nwk")