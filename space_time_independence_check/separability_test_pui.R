# Separability check
library(sf)
library(spatstat.geom)
library(kernstadapt)

# Formal check
# Background ignitions
pui_ign = st_read('../analysis_data/ignition_data/sonoma_pge_ignitions.shp')

### Removing duplicates based on latitude and longitude
pui_ign$X <- st_coordinates(pui_ign)[,1]  # X (Longitude)
pui_ign$Y <- st_coordinates(pui_ign)[,2] 
ignitions_unique <- pui_ign[!duplicated(pui_ign[c("X", "Y")]),]

# Make sure dates are Date objects
ignitions_unique$date <- as.Date(ignitions_unique$DATE)

# Extract projected coordinates
coords <- st_coordinates(ignitions_unique)

# Convert date to numeric time
time_num <- as.numeric(ignitions_unique$date - min(ignitions_unique$date, na.rm = TRUE))
time_num <- time_num - min(time_num, na.rm = TRUE)

min(time_num, na.rm = TRUE)
range(time_num, na.rm = TRUE)
which.min(time_num)
ignitions_unique$date[which.min(time_num)]

head(ignitions_unique$date)
head(time_num)

# Create spatstat window
boundary <- st_read('../analysis_data/county_boundary/BND_CNTY_land.shp')
W <- as.owin(boundary)

# Create point pattern
X <- ppp(x = coords[, 1], y = coords[, 2], window = W)

# Separability test
sep_test <- separability.test(
  X = X,
  t = time_num,
  nx = 10,
  ny = 10,
  nt = 120, # number of temporal period (12x10 = 120, per month)
  nperm = 1200
)

sep_test


# Plots to check spatial distribution of ignitions by month
pui_1 = st_read('../analysis_data/spatial_temp_dependence_data/pui_ign_by_month/pge_igns_1.shp')
pui_2 = st_read('../analysis_data/spatial_temp_dependence_data/pui_ign_by_month/pge_igns_2.shp')
pui_3 = st_read('../analysis_data/spatial_temp_dependence_data/pui_ign_by_month/pge_igns_3.shp')
pui_4 = st_read('../analysis_data/spatial_temp_dependence_data/pui_ign_by_month/pge_igns_4.shp')
pui_5 = st_read('../analysis_data/spatial_temp_dependence_data/pui_ign_by_month/pge_igns_5.shp')
pui_6 = st_read('../analysis_data/spatial_temp_dependence_data/pui_ign_by_month/pge_igns_6.shp')
pui_7 = st_read('../analysis_data/spatial_temp_dependence_data/pui_ign_by_month/pge_igns_7.shp')
pui_8 = st_read('../analysis_data/spatial_temp_dependence_data/pui_ign_by_month/pge_igns_8.shp')
pui_9 = st_read('../analysis_data/spatial_temp_dependence_data/pui_ign_by_month/pge_igns_9.shp')
pui_10 = st_read('../analysis_data/spatial_temp_dependence_data/pui_ign_by_month/pge_igns_10.shp')
pui_11 = st_read('../analysis_data/spatial_temp_dependence_data/pui_ign_by_month/pge_igns_11.shp')
pui_12 = st_read('../analysis_data/spatial_temp_dependence_data/pui_ign_by_month/pge_igns_12.shp')


# Extract projected coordinates
coords_1 <- st_coordinates(pui_1)
coords_2 <- st_coordinates(pui_2)
coords_3 <- st_coordinates(pui_3)
coords_4 <- st_coordinates(pui_4)
coords_5 <- st_coordinates(pui_5)
coords_6 <- st_coordinates(pui_6)
coords_7 <- st_coordinates(pui_7)
coords_8 <- st_coordinates(pui_8)
coords_9 <- st_coordinates(pui_9)
coords_10 <- st_coordinates(pui_10)
coords_11 <- st_coordinates(pui_11)
coords_12 <- st_coordinates(pui_12)

# Create point pattern
X1 <- ppp(x = coords_1[, 1], y = coords_1[, 2], window = W)
X2 <- ppp(x = coords_2[, 1], y = coords_2[, 2], window = W)
X3 <- ppp(x = coords_3[, 1], y = coords_3[, 2], window = W)
X4 <- ppp(x = coords_4[, 1], y = coords_4[, 2], window = W)
X5 <- ppp(x = coords_5[, 1], y = coords_5[, 2], window = W)
X6 <- ppp(x = coords_6[, 1], y = coords_6[, 2], window = W)
X7 <- ppp(x = coords_7[, 1], y = coords_7[, 2], window = W)
X8 <- ppp(x = coords_8[, 1], y = coords_8[, 2], window = W)
X9 <- ppp(x = coords_9[, 1], y = coords_9[, 2], window = W)
X10 <- ppp(x = coords_10[, 1], y = coords_10[, 2], window = W)
X11 <- ppp(x = coords_11[, 1], y = coords_11[, 2], window = W)
X12 <- ppp(x = coords_12[, 1], y = coords_12[, 2], window = W)


spatial_counts_1 <- quadratcount(X1, nx = 10, ny = 10)
plot(X1, pch = 16, cols = "red", main = "January")
plot(spatial_counts_1, add = TRUE)

spatial_counts_2 <- quadratcount(X2, nx = 10, ny = 10)
plot(X2, pch = 16, cols='red', main='February')
plot(spatial_counts_2, add = TRUE)

spatial_counts_3 <- quadratcount(X3, nx = 10, ny = 10)
plot(X3, pch = 16, cols='red', main='March')
plot(spatial_counts_3, add = TRUE)

spatial_counts_4 <- quadratcount(X4, nx = 10, ny = 10)
plot(X4, pch = 16, cols='red', main='April')
plot(spatial_counts_4, add = TRUE)

spatial_counts_5 <- quadratcount(X5, nx = 10, ny = 10)
plot(X5, pch = 16, cols='red', main='May')
plot(spatial_counts_5, add = TRUE)

spatial_counts_6 <- quadratcount(X6, nx = 10, ny = 10)
plot(X6, pch = 16, cols='red', main='June')
plot(spatial_counts_6, add = TRUE)

spatial_counts_7 <- quadratcount(X7, nx = 10, ny = 10)
plot(X7, pch = 16, cols='red',main='July')
plot(spatial_counts_7, add = TRUE)

spatial_counts_8 <- quadratcount(X8, nx = 10, ny = 10)
plot(X8,  pch = 16, cols='red', main='August')
plot(spatial_counts_8, add = TRUE)

spatial_counts_9 <- quadratcount(X9, nx = 10, ny = 10)
plot(X9, pch = 16, cols='red', main='September')
plot(spatial_counts_9, add = TRUE)

spatial_counts_10 <- quadratcount(X10, nx = 10, ny = 10)
plot(X10, pch = 16, cols='red', main='October')
plot(spatial_counts_10, add = TRUE)

spatial_counts_11 <- quadratcount(X11, nx = 10, ny = 10)
plot(X11, pch = 16, cols='red',  main='November')
plot(spatial_counts_11, add = TRUE)

spatial_counts_12 <- quadratcount(X12, nx = 10, ny = 10)
plot(X12, pch = 16, cols='red', main='December')
plot(spatial_counts_12, add = TRUE, main='December')







