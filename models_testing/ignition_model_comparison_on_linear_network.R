library(sf)
library(spatstat)
library(spatstat.linnet)
library(spatstat.geom)	
library(raster)
library(devEMF)
library(viridisLite)

start <- Sys.time()

### 1) Read linear network
## Use this linear network if working in SI units
L <- readRDS('../analysis_data/infrastructure_data/sonoma_linear_network_eps_001524_m.rds')

### 2) Read data
### Original EPSG: 2226 (units of USFt)
pge_ign = st_read('../analysis_data/ignition_data/sonoma_pge_ignitions.shp')

### Sonoma County boundry 
### Original EPSG: 2226 (units of USFt)
region_boundary <- st_read('../analysis_data/county_boundary/BND_CNTY_land.shp')

### Uncomment these if you want to work in SI units
pge_ign <- st_transform(pge_ign, st_crs("EPSG:26942"))
region_boundary <- st_transform(region_boundary, st_crs("EPSG:26942"))

### Inspect the geometry type
st_geometry_type(region_boundary)
county_window <- as.owin(region_boundary)
W <- county_window

### Removing duplicates based on latitude and longitude
pge_ign$X <- st_coordinates(pge_ign)[,1]  # X (Longitude)
pge_ign$Y <- st_coordinates(pge_ign)[,2] 
ignitions_unique <- pge_ign[!duplicated(pge_ign[c("X", "Y")]),]
ign_coordinates <- st_coordinates(ignitions_unique)
### Separate X and Y coordinates
x_ign <- ign_coordinates[, "X"]
y_ign <- ign_coordinates[, "Y"]

### 3) Create point pattern along the network
ignitions_lpp_unmarked <- lpp(ppp(x_ign, y_ign, window = county_window), L)

### 4) Function to make raster files into im objects. Provided by: Adrian Baddeley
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

### 5) Read spatial covariates to test

### Voltage covariate function as linfun (Already in SI units)
voltages <- marks(L)
voltages <- as.numeric(unlist(voltages))
f <- function(x,y,seg,tp) {voltages[seg]}
voltage <- linfun(f, L)

### Canopy stand height covariate function as linim
r_ch_st_ft <- raster::raster('../analysis_data/spatial_covariates/canopy_stand_height_2226_feet.tif')
# Only do this when you know the raster is actually EPSG:2226
if (is.na(raster::crs(r_ch_st_ft))) {raster::crs(r_ch_st_ft) <- st_crs(2226)$wkt}

### Uncomment this if you want to work on SI units
r_ch_st_m_crs <- raster::projectRaster(r_ch_st_ft, crs = sp::CRS(SRS_string = "EPSG:26942"),
  method = "bilinear")

ftUS_to_m <- 1200 / 3937
r_ch_st_m <- r_ch_st_m_crs * ftUS_to_m

r_crop <- raster::crop(r_ch_st_m,raster::extent(W$xrange[1], W$xrange[2], W$yrange[1], W$yrange[2]))
m_ch <- raster2im(r_crop)
linim_canopy_height_m <- as.linim(m_ch, L = L, eps = 4.877) # Requires a lot of memory


### Canopy base height covariate function as linim
r_ch_b_ft <- raster::raster('../analysis_data/spatial_covariates/canopy_base_height_2226_feet.tif')
# Only do this when you know the raster is actually EPSG:2226
if (is.na(raster::crs(r_ch_b_ft))) {raster::crs(r_ch_b_ft) <- st_crs(2226)$wkt}

### Uncomment this if you want to work on SI units
r_ch_b_m_crs <- raster::projectRaster(r_ch_b_ft, crs = sp::CRS(SRS_string = "EPSG:26942"),method = "bilinear")
r_ch_b_m <- r_ch_b_m_crs * ftUS_to_m

r_crop_cbh <- raster::crop(r_ch_b_m,raster::extent(W$xrange[1], W$xrange[2], W$yrange[1], W$yrange[2]))
m_ch_b <- raster2im(r_crop_cbh)
linim_canopy_height_b_m <- as.linim(m_ch_b, L = L, eps = 4.877) # Requires a lot of memory

### Fuel type 
r_fuel <-raster::raster("../analysis_data/spatial_covariates/fuel_grouped_2226.tif")

# Only do this when you know the raster is actually EPSG:2226
if (is.na(raster::crs(r_fuel))) {raster::crs(r_fuel) <- st_crs(2226)$wkt}
r_fuel_m <- raster::projectRaster(r_fuel,crs = sf::st_crs("EPSG:26942")$wkt, method = "ngb")

m_fuel <- raster2im(r_fuel_m)
fuel_levels <- sort(unique(as.vector(m_fuel$v)))
fuel_levels <- c(100, setdiff(fuel_levels, 100))
fuel_cat_covariate <- eval.im(factor(m_fuel, levels = fuel_levels))
fuel_linim <- as.linim(fuel_cat_covariate, L=L, eps = 4.877)


### Canopy bulk density
r_cbd_lbft3 <- raster::raster("../analysis_data/spatial_covariates/canopy_bulk_density_2226_feet.tif")

# Only assign the CRS when you know the file is actually EPSG:2226
if (is.na(raster::crs(r_cbd_lbft3))) {
  raster::crs(r_cbd_lbft3) <- sf::st_crs(2226)$wkt
}

# Reproject coordinates to EPSG:26942, whose coordinate units are meters
r_cbd_lbft3_m_crs <- raster::projectRaster(
  r_cbd_lbft3,
  crs = sf::st_crs(26942)$wkt,
  method = "bilinear"
)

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

linim_canopy_bulk_density_kg_m3 <- as.linim(m_cbd, L = L, eps = 4.877)


# Canopy cover
r_cc_pct_ft <- raster::raster("../analysis_data/spatial_covariates/canopy_cover_2226_percent.tif")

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

linim_canopy_cover_pct <- as.linim(m_cc, L = L, eps = 4.877)

### 6) Fit Linear Poisson Point Process Model
### The outputs of this model are in meters

fit_null <- lppm(ignitions_lpp_unmarked ~ 1, eps = 609.6,nd = NULL)
print(summary(fit_null))
print(AIC(fit_null))
print(logLik(fit_null))

fit_volt <- lppm(ignitions_lpp_unmarked ~ voltage, eps = 609.6,nd = NULL)
print(summary(fit_volt))
print(AIC(fit_volt))
print(logLik(fit_volt))

fit_csh <- lppm(ignitions_lpp_unmarked ~ linim_canopy_height_m, eps = 609.6,nd = NULL)
print(summary(fit_csh))
print(AIC(fit_csh))
print(logLik(fit_csh))

fit_cbh <- lppm(ignitions_lpp_unmarked ~ linim_canopy_height_b_m, eps = 609.6,nd = NULL)
print(summary(fit_cbh))
print(AIC(fit_cbh))
print(logLik(fit_cbh))

fit_fuel <- lppm(ignitions_lpp_unmarked ~ fuel_linim, eps = 609.6,nd = NULL)
print(summary(fit_fuel))
print(AIC(fit_fuel))
print(logLik(fit_fuel))

fit_cbd <- lppm(ignitions_lpp_unmarked ~ linim_canopy_bulk_density_kg_m3, eps = 609.6,nd = NULL)
print(summary(fit_cbd))
print(AIC(fit_cbd))
print(logLik(fit_cbd))

fit_cc <- lppm(ignitions_lpp_unmarked ~ linim_canopy_cover_pct, eps = 609.6,nd = NULL)
print(summary(fit_cc))
print(AIC(fit_cc))
print(logLik(fit_cc))


fit_volt_csh <- lppm(ignitions_lpp_unmarked ~ voltage + linim_canopy_height_m, eps = 609.6,nd = NULL)
print(summary(fit_volt_csh))
print(AIC(fit_volt_csh))
print(logLik(fit_volt_csh))

fit_csh_v_cbd <- lppm(ignitions_lpp_unmarked ~ voltage +  linim_canopy_height_m + linim_canopy_bulk_density_kg_m3, eps = 609.6,nd = NULL)
print(summary(fit_csh_v_cbd))
print(AIC(fit_csh_v_cbd))
print(logLik(fit_csh_v_cbd))

fit_cbulk_v <- lppm(ignitions_lpp_unmarked ~ voltage +  linim_canopy_bulk_density_kg_m3, eps = 609.6,nd = NULL)
print(summary(fit_cbulk_v))
print(AIC(fit_cbulk_v))
print(logLik(fit_cbulk_v))

fit_csh_cbd <- lppm(ignitions_lpp_unmarked ~ linim_canopy_height_m + linim_canopy_bulk_density_kg_m3, eps = 609.6,nd = NULL)
print(summary(fit_csh_cbd))
print(AIC(fit_csh_cbd))
print(logLik(fit_csh_cbd))


Sys.sleep(2)

end <- Sys.time()
elapsed <- end - start
print(elapsed)


