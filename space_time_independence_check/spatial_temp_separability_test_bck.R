library(sf)
library(spatstat)
library(spatstat.linnet)
library(spatstat.geom)
library(raster)
library(viridisLite)

start <- Sys.time()
## Year halves comparison
### 1) Read data 
# Change the ignition subgroup
back_ign_y1 = st_read("../analysis_data/spatial_temp_dependence_data/bck_h1/bck_h1.shp")
back_ign_y2 = st_read("../analysis_data/spatial_temp_dependence_data/bck_h2/bck_h2.shp")

### Uncomment this if you want analysis in units of meter
crs_meters <- "EPSG:26942"
back_ign_y1 <- st_transform(back_ign_y1, crs_meters)
back_ign_y2 <- st_transform(back_ign_y2, crs_meters)

### Removing duplicates based on latitude and longitude
back_ign_y1$X <- st_coordinates(back_ign_y1)[,1]  # X (Longitude)
back_ign_y1$Y <- st_coordinates(back_ign_y1)[,2] 
ignitions_unique_y1 <- back_ign_y1[!duplicated(back_ign_y1[c("X", "Y")]),]
ign_coordinates_y1 <- st_coordinates(ignitions_unique_y1)
# Separate X and Y coordinates
x_ign_y1 <- ign_coordinates_y1[, "X"]
y_ign_y1 <- ign_coordinates_y1[, "Y"]


back_ign_y2$X <- st_coordinates(back_ign_y2)[,1]  # X (Longitude)
back_ign_y2$Y <- st_coordinates(back_ign_y2)[,2] 
ignitions_unique_y2 <- back_ign_y2[!duplicated(back_ign_y2[c("X", "Y")]),]
ign_coordinates_y2 <- st_coordinates(ignitions_unique_y2)
# Separate X and Y coordinates
x_ign_y2 <- ign_coordinates_y2[, "X"]
y_ign_y2 <- ign_coordinates_y2[, "Y"]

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
road_lt_60 <- eval.im(road_distance < 60)

### 2) Create point pattern in space
ignitions_pp_y1 <- ppp(x_ign_y1, y_ign_y1, window = county_window)
ignitions_pp_y2 <- ppp(x_ign_y2, y_ign_y2, window = county_window)

### eps = 2000 means dummy points will be spaced 2000 ft in x and y direction
### Units come from the crs. Make sure all the data is the same CRS to track units

### Uncomment this if you want analysis in units of feet
#Q <- quadscheme(data = ignitions_pp, method = "grid", eps = 2000)

### Uncomment this if you want analysis in units of meter
Q1 <- quadscheme(data = ignitions_pp_y1, method = "grid", eps = 609.6)
Q2 <- quadscheme(data = ignitions_pp_y2, method = "grid", eps = 609.6)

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

H <- hyperframe(
  Q = list(Q1, Q2),
  
  period = factor(
    c("first_half", "second_half"),
    levels = c("first_half", "second_half")
  ),
  
  fuel = list(
    fuel_cat_covariate,
    fuel_cat_covariate
  ),
  
  road60 = list(
    road_lt_60,
    road_lt_60
  )
)

### 4) Fit Poisson Point Process Model
### The outputs of this model are in units of the CRS used
fit_sep <- mppm(Q ~ period + fuel + road60, data = H, interaction = Poisson())
summary(fit_sep)

fit_nonsep <- mppm(Q ~ period * (fuel + road60), data = H, interaction = Poisson())
summary(fit_nonsep)

lrt_y <- anova(fit_sep, fit_nonsep, test = "LRT")
print(lrt_y)


## Quarter comparisons
### 1) Read data 
# Change the ignition subgroup
back_ign_q1 = st_read("../analysis_data/spatial_temp_dependence_data/bck_q1/bck_q1.shp")
back_ign_q2 = st_read("../analysis_data/spatial_temp_dependence_data/bck_q2/bck_q2.shp")
back_ign_q3 = st_read("../analysis_data/spatial_temp_dependence_data/bck_q3/bck_q3.shp")
back_ign_q4 = st_read("../analysis_data/spatial_temp_dependence_data/bck_q4/bck_q4.shp")

### Uncomment this if you want analysis in units of meter
crs_meters <- "EPSG:26942"
back_ign_q1 <- st_transform(back_ign_q1, crs_meters)
back_ign_q2 <- st_transform(back_ign_q2, crs_meters)
back_ign_q3 <- st_transform(back_ign_q3, crs_meters)
back_ign_q4 <- st_transform(back_ign_q4, crs_meters)

### Removing duplicates based on latitude and longitude
back_ign_q1$X <- st_coordinates(back_ign_q1)[,1]  # X (Longitude)
back_ign_q1$Y <- st_coordinates(back_ign_q1)[,2] 
ignitions_unique_q1 <- back_ign_q1[!duplicated(back_ign_q1[c("X", "Y")]),]
ign_coordinates_q1 <- st_coordinates(ignitions_unique_q1)
# Separate X and Y coordinates
x_ign_q1 <- ign_coordinates_q1[, "X"]
y_ign_q1 <- ign_coordinates_q1[, "Y"]


back_ign_q2$X <- st_coordinates(back_ign_q2)[,1]  # X (Longitude)
back_ign_q2$Y <- st_coordinates(back_ign_q2)[,2] 
ignitions_unique_q2 <- back_ign_q2[!duplicated(back_ign_q2[c("X", "Y")]),]
ign_coordinates_q2 <- st_coordinates(ignitions_unique_q2)
# Separate X and Y coordinates
x_ign_q2 <- ign_coordinates_q2[, "X"]
y_ign_q2 <- ign_coordinates_q2[, "Y"]

back_ign_q3$X <- st_coordinates(back_ign_q3)[,1]  # X (Longitude)
back_ign_q3$Y <- st_coordinates(back_ign_q3)[,2] 
ignitions_unique_q3 <- back_ign_q3[!duplicated(back_ign_q3[c("X", "Y")]),]
ign_coordinates_q3 <- st_coordinates(ignitions_unique_q3)
# Separate X and Y coordinates
x_ign_q3 <- ign_coordinates_q3[, "X"]
y_ign_q3 <- ign_coordinates_q3[, "Y"]


back_ign_q4$X <- st_coordinates(back_ign_q4)[,1]  # X (Longitude)
back_ign_q4$Y <- st_coordinates(back_ign_q4)[,2] 
ignitions_unique_q4 <- back_ign_q4[!duplicated(back_ign_q4[c("X", "Y")]),]
ign_coordinates_q4 <- st_coordinates(ignitions_unique_q4)
# Separate X and Y coordinates
x_ign_q4 <- ign_coordinates_q4[, "X"]
y_ign_q4 <- ign_coordinates_q4[, "Y"]

ignitions_pp_q1 <- ppp(x_ign_q1, y_ign_q1, window = county_window)
ignitions_pp_q2 <- ppp(x_ign_q2, y_ign_q2, window = county_window)
ignitions_pp_q3 <- ppp(x_ign_q3, y_ign_q3, window = county_window)
ignitions_pp_q4 <- ppp(x_ign_q4, y_ign_q4, window = county_window)

Q1 <- quadscheme(data = ignitions_pp_q1, method = "grid", eps = 609.6)
Q2 <- quadscheme(data = ignitions_pp_q2, method = "grid", eps = 609.6)
Q3 <- quadscheme(data = ignitions_pp_q3, method = "grid", eps = 609.6)
Q4 <- quadscheme(data = ignitions_pp_q4, method = "grid", eps = 609.6)

H_q <- hyperframe(Q = list(Q1, Q2, Q3, Q4),
    period = factor(
    c("first_q", "second_q", "third_q", "fourth_q"),
    levels = c("first_q", "second_q", "third_q", "fourth_q")
  ),
  
  fuel = list(
    fuel_cat_covariate,
    fuel_cat_covariate, 
    fuel_cat_covariate,
    fuel_cat_covariate
  ),
  
  road60 = list(
    road_lt_60,
    road_lt_60,
    road_lt_60,
    road_lt_60
  )
)

fit_sep_q <- mppm(Q ~ period + fuel + road60, data = H_q, interaction = Poisson())
summary(fit_sep_q)

fit_nonsep_q <- mppm(Q ~ period * (fuel + road60), data = H_q, interaction = Poisson())
summary(fit_nonsep_q)

lrt_q <- anova(fit_sep_q, fit_nonsep_q, test = "LRT")
print(lrt_q)



