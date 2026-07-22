library(sf)
library(spatstat)
library(spatstat.linnet)
library(spatstat.geom)
library(raster)
library(viridisLite)

start <- Sys.time()

### 1) Read data
back_ign = st_read("../analysis_data/ignition_data/background_igns_since_1998.shp")

### Uncomment this if you want analysis in units of meter
crs_meters <- "EPSG:26942"
back_ign <- st_transform(back_ign, crs_meters)

### Removing duplicates based on latitude and longitude
back_ign$X <- st_coordinates(back_ign)[,1]  # X (Longitude)
back_ign$Y <- st_coordinates(back_ign)[,2] 
ignitions_unique <- back_ign[!duplicated(back_ign[c("X", "Y")]),]
ign_coordinates <- st_coordinates(ignitions_unique)
# Separate X and Y coordinates
x_ign <- ign_coordinates[, "X"]
y_ign <- ign_coordinates[, "Y"]

### Sonoma County boundry 
region_boundary <- st_read('../analysis_data/county_boundary/BND_CNTY_land.shp')

### Uncomment this if you want analysis in units of meter
region_boundary <- st_transform(region_boundary, crs_meters)

# Inspect the geometry type
st_geometry_type(region_boundary)
county_window <- as.owin(region_boundary)
W <- county_window

### Fuel type data
r_fuel <-raster::raster("../analysis_data/spatial_covariates/fuel_grouped_2226.tif")

# Only do this when you know the raster is actually EPSG:2226
if (is.na(raster::crs(r_fuel))) {
  raster::crs(r_fuel) <- st_crs(2226)$wkt
}


### Uncomment this if you want analysis in units of meter
r_fuel_m <- raster::projectRaster(
  r_fuel,
  crs = sf::st_crs(crs_meters)$wkt,
  method = "ngb"
)

## Road distance data
road_distance <- readRDS("/Users/gabrielacalana/Desktop/Project_1/Roads_data/Road_distance_objects_for_spatstats/major_road_dist_fine_res_10_m.rds")

#### TESTING: 2000, 1000, 500, ... 15
#road_lt_2000 <- eval.im(road_distance < 2000)
#road_lt_1000 <- eval.im(road_distance < 1000)
#road_lt_500 <- eval.im(road_distance < 500)
#road_lt_250 <- eval.im(road_distance < 250)
#road_lt_125 <- eval.im(road_distance < 125)
#road_lt_60 <- eval.im(road_distance < 60)
#road_lt_30 <- eval.im(road_distance < 30)
#road_lt_15 <- eval.im(road_distance < 15)

### 2) Create point pattern in space
ignitions_pp <- ppp(x_ign, y_ign, window = county_window)

### eps = 2000 means dummy points will be spaced 2000 ft in x and y direction
### Units come from the crs. Make sure all the data is the same CRS to track units

### Uncomment this if you want analysis in units of feet
#Q <- quadscheme(data = ignitions_pp, method = "grid", eps = 2000)

### Uncomment this if you want analysis in units of meter
Q <- quadscheme(data = ignitions_pp, method = "grid", eps = 609.6)

### 3) Function to make raster files into im objects. Provided by: Adrian Baddeley
raster2im <- function(X) {
  r <- raster::res(X)
  orig <- sp::bbox(X)[, 1] + 0.5 * r
  dm <- dim(X)[2:1]
  xx <- unname(orig[1] + cumsum(c(0, rep(r[1], dm[1] - 1))))
  yy <- unname(orig[2] + cumsum(c(0, rep(r[2], dm[2] - 1))))
  return(spatstat.geom::im(matrix(raster::values(X), ncol = dm[1],
                                  nrow = dm[2], byrow = TRUE)[dm[2]:1, ],
                           xcol = xx, yrow = yy))
}

### Now convert to im
### Uncomment this if you want analysis in units of feet
#m_fuel <- raster2im(r_fuel)

### Uncomment this if you want analysis in units of meter
m_fuel <- raster2im(r_fuel_m)
### Make fuel a categorical covariate with the baseline fuel = grass
### Fuel code labels:
### 90: Non-burnable
### 91: Urban
### 100: Grass
### 120: Grass-shrub
### 140: Shrub
### 160: Timber-understory
### 180: Timber-litter

fuel_levels <- sort(unique(as.vector(m_fuel$v)))
fuel_levels <- c(100, setdiff(fuel_levels, 100))
fuel_cat_covariate <- eval.im(factor(m_fuel, levels = fuel_levels))

### 4) Fit Poisson Point Process Model
### The outputs of this model are in units of the CRS used
fit <- ppm(Q ~ fuel_cat_covariate)
print(summary(fit))

### 5) Plot intensity map
lambda <- predict(fit, dimyx=100)
plot(lambda , col = viridis(256), ribbon = TRUE, main = "Intensity map", box = FALSE,
  axes = TRUE,      # keep legend tick labels
  xaxt = "n",       # remove x-axis labels
  yaxt = "n",       # remove y-axis labels
  xlab = "",
  ylab = "",
  ribargs = list(las = 1, cex.axis = 1.0))
  

### 6) Check the residual map
res_1 <- residuals(fit, type = "raw")
print(res_1)
### Uncomment and input file path to save image
#png("ppm_raw_residuals_test_f_1.png", width = 2400, height = 2000, res = 300, type = "cairo")
#par(mar = c(1, 1, 2.5, 6.5), xaxs = "i", yaxs = "i")
plot(Smooth(res_1), 
     main = "Raw residuals", 
     box = FALSE, 
     axes = TRUE, 
     xaxt = "n", 
     yaxt = "n", 
     xlab = "", 
     ylab = "",
     ann = TRUE, 
     cex = 0.45, 
     pch = 16)
plot(ignitions_pp, add=TRUE)
legend(
 "bottomleft",
  legend = "Ignitions",
  pch = 16,
  pt.cex = 0.8,
  bty = "n",
  cex = 1.0)
#dev.off()
print(integral(res_1, county_window))

### 7) Simulate ignitions in space
sims <- simulate(fit, nsim = 5, drop = FALSE)

for (i in seq_along(sims)) {
  sim <- sims[[i]]
  coords_i <- as.data.frame(coords(sim))
  lambda_i <- predict(fit, locations = coords_i)
  
  combined_df <- cbind(coords_i, lambda = lambda_i)
  
  write.csv(
    combined_df,
    paste0("../analysis_data/simulated_data/bck_sims_", i, ".csv"),
    row.names = FALSE
  )
}


Sys.sleep(2)

end <- Sys.time()
elapsed <- end - start
print(elapsed)  # returns a difftime object
