library(sf)
library(spatstat)
library(spatstat.linnet)
library(spatstat.geom)
library(raster)
library(viridisLite)

start <- Sys.time()

### 1) Read data 
# Change the ignition subgroup
back_ign = st_read("../analysis_data/spatial_temp_dependence_data/bck_q4/bck_q4.shp")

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
road_distance <- readRDS("../analysis_data/spatial_covariates/major_road_dist_fine_res_10_m.rds")
road_lt_30 <- eval.im(road_distance < 30)

### 2) Create point pattern in space
ignitions_pp <- ppp(x_ign, y_ign, window = county_window)
plot(road_lt_30)
plot(ignitions_pp, add=TRUE, pch=16, cex=0.5)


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
fit <- ppm(Q ~  fuel_cat_covariate + road_lt_30)
print(summary(fit))

