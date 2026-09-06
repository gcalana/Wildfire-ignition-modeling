library(sf)
library(spatstat)
library(spatstat.linnet)
library(spatstat.geom)
library(raster)
library(viridisLite)

start <- Sys.time()

### 1) Read data
back_ign = st_read("../analysis_data/ignition_data/background_igns_since_1998.shp")

### Units of meter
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

### 2) Create point pattern in space
ignitions_pp <- ppp(x_ign, y_ign, window = county_window)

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

### Fuel type data
r_fuel <-raster::raster("../analysis_data/spatial_covariates/fuel_grouped_2226.tif")

# Only do this when you know the raster is actually EPSG:2226
if (is.na(raster::crs(r_fuel))) {raster::crs(r_fuel) <- st_crs(2226)$wkt}

### Uncomment this if you want analysis in units of meter
r_fuel_m <- raster::projectRaster(r_fuel,crs = sf::st_crs(crs_meters)$wkt, method = "ngb")

### Units of meter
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

### Canopy stand height covariate function as im
r_ch_st_ft <- raster::raster('../analysis_data/spatial_covariates/canopy_stand_height_2226_feet.tif')
# Only do this when you know the raster is actually EPSG:2226
if (is.na(raster::crs(r_ch_st_ft))) {raster::crs(r_ch_st_ft) <- st_crs(2226)$wkt}

### Uncomment this if you want to work on SI units
r_ch_st_m_crs <- raster::projectRaster(r_ch_st_ft, crs = sp::CRS(SRS_string = "EPSG:26942"), method = "bilinear")

ftUS_to_m <- 1200 / 3937
r_ch_st_m <- r_ch_st_m_crs * ftUS_to_m

r_crop <- raster::crop(r_ch_st_m,raster::extent(W$xrange[1], W$xrange[2], W$yrange[1], W$yrange[2]))
m_ch <- raster2im(r_crop)

### Canopy base height covariate function as linim
r_ch_b_ft <- raster::raster('../analysis_data/spatial_covariates/canopy_base_height_2226_feet.tif')
# Only do this when you know the raster is actually EPSG:2226
if (is.na(raster::crs(r_ch_b_ft))) {raster::crs(r_ch_b_ft) <- st_crs(2226)$wkt}

### Uncomment this if you want to work on SI units
r_ch_b_m_crs <- raster::projectRaster(r_ch_b_ft, crs = sp::CRS(SRS_string = "EPSG:26942"),method = "bilinear")
r_ch_b_m <- r_ch_b_m_crs * ftUS_to_m

r_crop_cbh <- raster::crop(r_ch_b_m,raster::extent(W$xrange[1], W$xrange[2], W$yrange[1], W$yrange[2]))
m_ch_b <- raster2im(r_crop_cbh)

### Canopy bulk density
r_cbd_lbft3 <- raster::raster("../analysis_data/spatial_covariates/canopy_bulk_density_2226_feet.tif")

# Only assign the CRS when you know the file is actually EPSG:2226
if (is.na(raster::crs(r_cbd_lbft3))) {
  raster::crs(r_cbd_lbft3) <- sf::st_crs(2226)$wkt
}

# Reproject coordinates to EPSG:26942, whose coordinate units are meters
r_cbd_lbft3_m_crs <- raster::projectRaster(r_cbd_lbft3, crs = sf::st_crs(26942)$wkt, method = "bilinear")

# Convert raster values from lb/ft^3 to kg/m^3
lbft3_to_kgm3 <- 0.45359237 / (0.3048^3)
# 16.01846337396
r_cbd_kgm3 <- r_cbd_lbft3_m_crs * lbft3_to_kgm3
names(r_cbd_kgm3) <- "canopy_bulk_density_kg_m3"

# Crop using an extent expressed in EPSG:26942 coordinates
r_cbd_crop <- raster::crop(
  r_cbd_kgm3,
  raster::extent(
    W$xrange[1], W$xrange[2],
    W$yrange[1], W$yrange[2]
  )
)

# Convert to spatstat objects
m_cbd <- raster2im(r_cbd_crop)

# Canopy cover
r_cc_pct_ft <- raster::raster("../analysis_data/spatial_covariates/canopy_cover_2226.tif")

# Assign the CRS only when you know the raster is actually EPSG:2226
if (is.na(raster::crs(r_cc_pct_ft))) {
  raster::crs(r_cc_pct_ft) <- sf::st_crs(2226)$wkt
}

# Reproject coordinates to EPSG:26942, which uses meters
# Bilinear interpolation is suitable for continuous percent cover
r_cc_pct_m_crs <- raster::projectRaster(
  r_cc_pct_ft,
  crs = sp::CRS(SRS_string = "EPSG:26942"),
  method = "bilinear"
)

# No value conversion is needed: values remain percentages
names(r_cc_pct_m_crs) <- "canopy_cover_percent"

# Crop using coordinates expressed in EPSG:26942
r_cc_crop <- raster::crop(
  r_cc_pct_m_crs,
  raster::extent(
    W$xrange[1], W$xrange[2],
    W$yrange[1], W$yrange[2]
  )
)

# Convert to spatstat objects
m_cc <- raster2im(r_cc_crop)


## Road distance data
road_distance <- readRDS("../analysis_data/spatial_covariates/major_road_dist_fine_res_10_m.rds")
road_lt_2000 <- eval.im(road_distance < 2000)
road_lt_1000 <- eval.im(road_distance < 1000)
road_lt_500 <- eval.im(road_distance < 500)
road_lt_250 <- eval.im(road_distance < 250)
road_lt_125 <- eval.im(road_distance < 125)
road_lt_60 <- eval.im(road_distance < 60)
road_lt_30 <- eval.im(road_distance < 30)
road_lt_15 <- eval.im(road_distance < 15)

### 4) Fit Poisson Point Process Model
### These are the models tested and compared based on AIC scores
### The outputs of this model are in units of the CRS used


fit_fuel <- ppm(Q ~  fuel_cat_covariate)
print(summary(fit_fuel))
AIC(fit_fuel)
logLik(fit_fuel)

fit_csh <- ppm(Q ~  m_ch)
print(summary(fit_csh))
AIC(fit_csh)
logLik(fit_csh)

fit_cbh <- ppm(Q ~  m_ch_b)
print(summary(fit_cbh))
AIC(fit_cbh)
logLik(fit_cbh)

fit_cbd <- ppm(Q ~  m_cbd)
print(summary(fit_cbd))
AIC(fit_cbd)
logLik(fit_cbd)

fit_cc <- ppm(Q ~  m_cc)
print(summary(fit_cc))
AIC(fit_cc)
logLik(fit_cc)

fit_fuel_cbd <- ppm(Q ~  fuel_cat_covariate + m_cbd)
print(summary(fit_fuel_cbd))
AIC(fit_fuel_cbd)
logLik(fit_fuel_cbd)

fit_fuel_ch <- ppm(Q ~  fuel_cat_covariate + m_ch)
print(summary(fit_fuel_ch))
AIC(fit_fuel_ch)
logLik(fit_fuel_ch)

fit_road_2000 <- ppm(Q ~ fuel_cat_covariate + road_lt_2000)
print(summary(fit_road_2000))
AIC(fit_road_2000)
logLik(fit_road_2000)

fit_road_1000 <- ppm(Q ~ fuel_cat_covariate + road_lt_1000)
print(summary(fit_road_1000))
AIC(fit_road_1000)
logLik(fit_road_1000)

fit_road_500 <- ppm(Q ~ fuel_cat_covariate + road_lt_500)
print(summary(fit_road_500))
AIC(fit_road_500)
logLik(fit_road_500)

fit_road_250 <- ppm(Q ~ fuel_cat_covariate + road_lt_250)
print(summary(fit_road_250))
AIC(fit_road_250)
logLik(fit_road_250)

fit_road_125 <- ppm(Q ~ fuel_cat_covariate + road_lt_125)
print(summary(fit_road_125))
AIC(fit_road_125)
logLik(fit_road_125)

fit_road_60 <- ppm(Q ~ fuel_cat_covariate + road_lt_60)
print(summary(fit_road_60))
AIC(fit_road_60)
logLik(fit_road_60)


fit_road_30 <- ppm(Q ~ fuel_cat_covariate + road_lt_30)
print(summary(fit_road_30))
AIC(fit_road_30)
logLik(fit_road_30)

fit_road_15 <- ppm(Q ~ fuel_cat_covariate + road_lt_15)
print(summary(fit_road_15))
AIC(fit_road_15)
logLik(fit_road_15)

fit_null <- ppm(Q ~  1)
print(summary(fit_null))
AIC(fit_null)
logLik(fit_null)




