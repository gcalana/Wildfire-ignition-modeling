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

### 2) Read ignition data
pge_ign_y1 = st_read('../analysis_data/spatial_temp_dependence_data/pui_h1/pui_h1.shp')
pge_ign_y2 = st_read('../analysis_data/spatial_temp_dependence_data/pui_h2/pui_h2.shp')

pge_ign_q1 = st_read('../analysis_data/spatial_temp_dependence_data/pui_q1/pui_q1.shp')
pge_ign_q2 = st_read('../analysis_data/spatial_temp_dependence_data/pui_q2/pui_q2.shp')
pge_ign_q3 = st_read('../analysis_data/spatial_temp_dependence_data/pui_q3/pui_q3.shp')
pge_ign_q4 = st_read('../analysis_data/spatial_temp_dependence_data/pui_q4/pui_q4.shp')


pge_ign_y1 <- st_transform(pge_ign_y1, st_crs("EPSG:26942"))
pge_ign_y2 <- st_transform(pge_ign_y2, st_crs("EPSG:26942"))

pge_ign_q1 <- st_transform(pge_ign_q1, st_crs("EPSG:26942"))
pge_ign_q2 <- st_transform(pge_ign_q2, st_crs("EPSG:26942"))
pge_ign_q3 <- st_transform(pge_ign_q3, st_crs("EPSG:26942"))
pge_ign_q4 <- st_transform(pge_ign_q4, st_crs("EPSG:26942"))


# Sonoma County boundry shapefile
region_boundary <- st_read('../analysis_data/county_boundary/BND_CNTY_land.shp')
region_boundary <- st_transform(region_boundary, st_crs("EPSG:26942"))

# Inspect the geometry type
st_geometry_type(region_boundary)
county_window <- as.owin(region_boundary)
W <- county_window

pge_ign_y1$X <- st_coordinates(pge_ign_y1)[,1]  # X (Longitude)
pge_ign_y1$Y <- st_coordinates(pge_ign_y1)[,2]
ignitions_unique_y1 <- pge_ign_y1[!duplicated(pge_ign_y1[c("X", "Y")]),]
ign_coordinates_y1 <- st_coordinates(ignitions_unique_y1)
# Separate X and Y coordinates
x_ign_y1 <- ign_coordinates_y1[, "X"]
y_ign_y1 <- ign_coordinates_y1[, "Y"]

pge_ign_y2$X <- st_coordinates(pge_ign_y2)[,1]  # X (Longitude)
pge_ign_y2$Y <- st_coordinates(pge_ign_y2)[,2]
ignitions_unique_y2 <- pge_ign_y2[!duplicated(pge_ign_y2[c("X", "Y")]),]
ign_coordinates_y2 <- st_coordinates(ignitions_unique_y2)
# Separate X and Y coordinates
x_ign_y2 <- ign_coordinates_y2[, "X"]
y_ign_y2 <- ign_coordinates_y2[, "Y"]

pge_ign_q1$X <- st_coordinates(pge_ign_q1)[,1]  # X (Longitude)
pge_ign_q1$Y <- st_coordinates(pge_ign_q1)[,2]
ignitions_unique_q1 <- pge_ign_q1[!duplicated(pge_ign_q1[c("X", "Y")]),]
ign_coordinates_q1 <- st_coordinates(ignitions_unique_q1)
# Separate X and Y coordinates
x_ign_q1 <- ign_coordinates_q1[, "X"]
y_ign_q1 <- ign_coordinates_q1[, "Y"]


pge_ign_q2$X <- st_coordinates(pge_ign_q2)[,1]  # X (Longitude)
pge_ign_q2$Y <- st_coordinates(pge_ign_q2)[,2]
ignitions_unique_q2 <- pge_ign_q2[!duplicated(pge_ign_q2[c("X", "Y")]),]
ign_coordinates_q2 <- st_coordinates(ignitions_unique_q2)
# Separate X and Y coordinates
x_ign_q2 <- ign_coordinates_q2[, "X"]
y_ign_q2 <- ign_coordinates_q2[, "Y"]

pge_ign_q3$X <- st_coordinates(pge_ign_q3)[,1]  # X (Longitude)
pge_ign_q3$Y <- st_coordinates(pge_ign_q3)[,2]
ignitions_unique_q3 <- pge_ign_q3[!duplicated(pge_ign_q3[c("X", "Y")]),]
ign_coordinates_q3 <- st_coordinates(ignitions_unique_q3)
# Separate X and Y coordinates
x_ign_q3 <- ign_coordinates_q3[, "X"]
y_ign_q3 <- ign_coordinates_q3[, "Y"]

pge_ign_q4$X <- st_coordinates(pge_ign_q4)[,1]  # X (Longitude)
pge_ign_q4$Y <- st_coordinates(pge_ign_q4)[,2]
ignitions_unique_q4 <- pge_ign_q4[!duplicated(pge_ign_q4[c("X", "Y")]),]
ign_coordinates_q4 <- st_coordinates(ignitions_unique_q4)
# Separate X and Y coordinates
x_ign_q4 <- ign_coordinates_q4[, "X"]
y_ign_q4 <- ign_coordinates_q4[, "Y"]


ignitions_lpp_y1 <- lpp(ppp(x_ign_y1, y_ign_y1, window = county_window), L)
ignitions_lpp_y2 <- lpp(ppp(x_ign_y2, y_ign_y2, window = county_window), L)

ignitions_lpp_q1 <- lpp(ppp(x_ign_q1, y_ign_q1, window = county_window), L)
ignitions_lpp_q2 <- lpp(ppp(x_ign_q2, y_ign_q2, window = county_window), L)
ignitions_lpp_q3 <- lpp(ppp(x_ign_q3, y_ign_q3, window = county_window), L)
ignitions_lpp_q4 <- lpp(ppp(x_ign_q4, y_ign_q4, window = county_window), L)

### 5) Read spatial covariates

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
r_ch_st_m_crs <- raster::projectRaster(r_ch_st_ft,
                                       crs = sp::CRS(SRS_string = "EPSG:26942"),
                                       method = "bilinear")

ftUS_to_m <- 1200 / 3937
r_ch_st_m <- r_ch_st_m_crs * ftUS_to_m

r_crop <- raster::crop(r_ch_st_m,
                       raster::extent(W$xrange[1], W$xrange[2], W$yrange[1], W$yrange[2]))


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

m_ch <- raster2im(r_crop)

linim_canopy_height_m <- as.linim(m_ch, L = L, eps = 4.877) # Requires a lot of memory


H_y <- hyperframe(X = list(ignitions_lpp_y1, ignitions_lpp_y2), period = factor(c("first_half", "second_half"),
 levels = c("first_half", "second_half")), 
 voltage = list(voltage, voltage),
 csh = list(linim_canopy_height_m, linim_canopy_height_m))


H_q <- hyperframe( X = list(ignitions_lpp_q1, ignitions_lpp_q2, ignitions_lpp_q3, ignitions_lpp_q4),
period = factor(c("first_q", "second_q", "third_q", "fourth_q"), levels = c("first_q", "second_q", "third_q", "fourth_q")),
voltage = list(voltage, voltage, voltage, voltage),
csh = list(linim_canopy_height_m, linim_canopy_height_m, linim_canopy_height_m, linim_canopy_height_m))


fit_sep_y <- mppm( X ~ period + voltage + csh, data = H_y, interaction = Poisson())
fit_sep_q <- mppm( X ~ period + voltage + csh, data = H_q, interaction = Poisson())

print(summary(fit_sep_y))
print(summary(fit_sep_q))


fit_alt_y <- mppm( X ~ period * (voltage + csh), data = H_y, interaction = Poisson())
fit_alt_q <- mppm( X ~ period * (voltage + csh), data = H_q, interaction = Poisson())

print(summary(fit_alt_y))
print(summary(fit_alt_q))


lrt_y <- anova(fit_sep_y, fit_alt_y, test = "LRT")
lrt_q <- anova(fit_sep_q, fit_alt_q, test = "LRT")

print(lrt_y)
print(lrt_q)

