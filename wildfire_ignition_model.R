library(sf)
library(spatstat)
library(spatstat.linnet)
library(spatstat.geom)
library(raster)
library(devEMF)
library(viridisLite)

# Wildfire ignition model across a linear network

# Step 1: Make Infrastructure a linnet object (Linear Network)

# Linear infrastructre data (shapefiles)
# In this case is the power-utility network of Sonoma County
feeder_lines <- st_read("feeder_line_clipped.shp")
transmission_lines <- st_read("tranmission_line_clipped.shp")

# Infrastructure data volatge and geometry
feeder_lines_data <- subset(feeder_lines, select=c('VOLTNUM', 'geometry'))
transmission_lines_data <- subset(transmission_lines, select=c('RATEDKV', 'geometry'))
# Renaming columns
colnames(feeder_lines_data) <-c('RATEDKV', 'geometry')
# Combining feeder line and transmission line data
power_lines_data <- rbind(feeder_lines_data, transmission_lines_data)
# Make sure we are in the correct CRS
power_lines_data <- st_transform(power_lines_data, st_crs('EPSG:2226'))

# Plotting infrastructure data
plot(st_geometry(power_lines_data), main = "Sonoma CountyLine Shapefile")

# 1) Convert shapefile objects to SpatialLines
powerlines_sp <- as(power_lines_data, "Spatial")
plot(powerlines_sp)

class(powerlines_sp)

powerlines_sf <- st_as_sf(powerlines_sp)
powerlines_sf <- st_cast(powerlines_sf, "MULTILINESTRING")  # safe for line data

class(powerlines_sf)

# 2) Convert SpatialLines to Linear Network (linnet)
powerlines_psp <- as.psp(powerlines_sf)  # Convert to spatstat psp format
plot(powerlines_psp, main = 'Linear Network')

# Check with Sparse TRUE = More efficient for large dataset
power_lines_LL <- as.linnet(powerlines_psp, eps=0.05, sparse=TRUE) # Takes ~ 60 minutes to run

print(power_lines_LL)

plot(power_lines_LL)

# After this, save the linear network to avoid wasting time creating it everytime you run the model.
saveRDS(power_lines_LL, file = "sonoma_linear_network_eps_005.rds")

L <- power_lines_LL

# Step 2: Create points along the network
wildfire_igns = st_read('Sonoma_ignitions_with_covariates.shp')

# Region boundry shapefile
region_boundary <- st_read('BND_CNTY_land.shp')
# Inspect the geometry type
st_geometry_type(region_boundary)
county_window <- as.owin(region_boundary)

W <- county_window

# Removing duplicates based on latitude and longitude
wildfire_igns$X <- st_coordinates(wildfire_igns)[,1]  # X (Longitude)
wildfire_igns$Y <- st_coordinates(wildfire_igns)[,2]

# Drop any duplicates
ignitions_unique <- wildfire_igns[!duplicated(wildfire_igns[c("X", "Y")]),]
ign_coordinates <- st_coordinates(ignitions_unique)

# Separate X and Y coordinates
x_ign <- ign_coordinates[, "X"]
y_ign <- ign_coordinates[, "Y"]

# Create linear point process object
ignitions_lpp_unmarked <- lpp(ppp(x_ign, y_ign, window = county_window), L)

summary(ignitions_lpp_unmarked)

# Step 3: Prepare spatial covariates

# Function to make raster files into im objects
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

# Voltage covariate function as linfun
voltages <- marks(L)
voltages <- as.numeric(unlist(voltages))
f <- function(x,y,seg,tp) {voltages[seg]}
voltage <- linfun(f, L)

# Canopy stand height covariate function as linim
r_ch_st <- raster::raster('canopy_stand_height_2226_feet.tif')
r_crop <- raster::crop(r_ch_st,raster::extent(W$xrange[1], W$xrange[2], W$yrange[1], W$yrange[2]))
m_ch <- raster2im(r_crop)
linim_canopy_height <- as.linim(m_ch, L=L, eps = 16) # eps 16 sets up the resolution. Using default leads to longer run time and edge cases errors

# Step 4: Fit the linear point process model
# Having eps = 2000 create dummy points every 2000 ft
# eps value should be changed depending on the size of the network
fitted_fun <- lppm(ignitions_lpp_unmarked ~ linim_canopy_height + voltage, eps=2000, nd=NULL)
print(summary(fitted_fun))

# Step 5: Review outputs

lambda <- predict(fitted_fun)
log_lambda <-log(predict(fitted_fun))

# Intensity map plots
plot_intensity <- function(x, file, title) {
  png(file, width = 2400, height = 2000, res = 300, type = "cairo")
  
  par(mar = c(1, 1, 2.5, 6), xaxs = "i", yaxs = "i")
  
  plot(
    x,
    col = viridis(256),
    ribbon = TRUE,
    main = title,
    box = FALSE,
    axes = TRUE,      # keep legend tick labels
    xaxt = "n",       # remove x-axis labels
    yaxt = "n",       # remove y-axis labels
    xlab = "",
    ylab = "",
    ribargs = list(
      las = 1,
      cex.axis = 1.0
    )
  )
  
  dev.off()
}

plot_intensity(lambda,"lppm_fitted_intensity_map.png","Fitted intensity")

plot_intensity(log_lambda,"lppm_fitted_log_intensity_map.png","Log fitted intensity")

# AIC & BIC Checks
print(AIC(fit_2))
print(BIC(fit_2))

# Residual checks
r2 <- residuals(fitted_fun, type = "raw")
print(r2)
print(integral(r2, W))

# Lurking plots
# These check how the covariate performs in the fitted function
png("lppm_lurking_plot_csh.png", width = 2400, height = 1800, res = 300, type = "cairo")
par(mar = c(4.5, 4.8, 2.2, 1.2), mgp = c(2.7, 0.8, 0), las = 1, cex.axis = 1.05, cex.lab = 1.15, cex.main = 1.15)
plot(lurking(fitted_fun, linim_canopy_height, type='raw', cumulative = TRUE, envelope=FALSE),
     xlab = "Canopy Stand Height [ft]",
     ylab = "Cumulative residual",
     lwd = 2)
abline(h = 0, lty = 2, lwd = 1)
dev.off()


png("lppm_lurking_plot_volt.png", width = 2400, height = 1800, res = 300, type = "cairo")
par(mar = c(4.5, 4.8, 2.2, 1.2), mgp = c(2.7, 0.8, 0), las = 1, cex.axis = 1.05, cex.lab = 1.15, cex.main = 1.15)
plot(lurking(fitted_fun, expression(voltage), type='raw', cumulative = TRUE, envelope=FALSE),
     xlab = "Voltage [kV]",
     ylab = "Cumulative residual",
     lwd = 2)
abline(h = 0, lty = 2, lwd = 1)
dev.off()

# Generate realizations of the fitted function
# These can be saved as csv containing coordinates of each ignition and the corresponding lambda
nsim_val = 6 # number of simulation batches

sims <- simulate(fitted_fun, nsim = nsim_val, drop = FALSE)

for (i in seq_along(sims)) {
  sim <- sims[[i]]
  coords_i <- as.data.frame(coords(sim))
  lambda_i <- predict(fit_2, locations = coords_i)
  
  combined_df <- cbind(coords_i, lambda = lambda_i)
  
  write.csv(
    combined_df,
    paste0("pge_simulations_", i, ".csv"),
    row.names = FALSE
  )
}


# Wildfire ignition model in space

# Using the same region of Sonoma County for this analysis and the same raster2im function

# Ignitions
back_ign = st_read("background_igns_since_1998.shp")

# Removing duplicates based on latitude and longitude
back_ign$X <- st_coordinates(back_ign)[,1]  # X (Longitude)
back_ign$Y <- st_coordinates(back_ign)[,2]
ignitions_unique <- back_ign[!duplicated(back_ign[c("X", "Y")]),]
ign_coordinates <- st_coordinates(ignitions_unique)
# Separate X and Y coordinates
x_ign <- ign_coordinates[, "X"]
y_ign <- ign_coordinates[, "Y"]

ignitions_pp <- ppp(x_ign, y_ign, window = county_window)

# Covariates:
# Fuel model covariate function as im
r_fuel <-raster::raster("fuel_grouped_2226.tif")
# Now convert to im
m_fuel <- raster2im(r_fuel)
cat_covariate <- eval.im(as.factor(m_fuel))

fitted_fun_2d <- ppm(ignitions_pp ~ cat_covariate-1)
print(summary(fitted_fun_2d))

lambda <- predict(fitted_fun_2d)
log_lambda <- eval.im(log(lambda))

lambda_hi <- predict(fitted_fun_2d, dimyx = 1000)
log_lambda_hi <- eval.im(log(lambda_hi))

plot_intensity <- function(x, file, title) {
  png(file, width = 2400, height = 2000, res = 300, type = "cairo")

  par(mar = c(1, 1, 2.5, 6), xaxs = "i", yaxs = "i")

  plot(
    x,
    col = viridis(256),
    ribbon = TRUE,
    main = title,
    box = FALSE,
    axes = TRUE,      # keep legend tick labels
    xaxt = "n",       # remove x-axis labels
    yaxt = "n",       # remove y-axis labels
    xlab = "",
    ylab = "",
    ribargs = list(
      las = 1,
      cex.axis = 1.0
    )
  )

  dev.off()
}

plot_intensity(
  lambda_hi,
  "ppm_fitted_intensity_map.png",
  "Fitted intensity"
)

plot_intensity(
  log_lambda_hi,
  "ppm_fitted_log_intensity_map.png",
  "Log fitted intensity")

# Check the residuals 
res_1 <- residuals(fitted_fun_2d, type = "raw")
print(res_1)

png("ppm_raw_residuals.png",
    width = 2400, height = 2000, res = 300, type = "cairo")

par(mar = c(1, 1, 2.5, 6.5), xaxs = "i", yaxs = "i")

plot(
 res_1,
  main = "Raw residuals",
  box = FALSE,
  axes = TRUE,
  xaxt = "n",
  yaxt = "n",
  xlab = "",
  ylab = "",
  ann = TRUE,
  cex = 0.45,
  pch = 16,
  ribargs = list(
    las = 1,
    cex.axis = 1.0
  )
)

legend(
  "bottomleft",
  legend = "Ignitions",
  pch = 16,
  pt.cex = 0.8,
  bty = "n",
  cex = 1.0
)

dev.off()

print(integral(res_1, county_window))

# Generate realizations of the fitted function
# These can be saved as csv containing coordinates of each ignition and the corresponding lambda
nsim_val = 3 # number of simulation batches

sims <- simulate(fitted_fun_2d, nsim = nsim_val, drop = FALSE)

for (i in seq_along(sims)) {
  sim <- sims[[i]]
  coords_i <- as.data.frame(coords(sim))
  lambda_i <- predict(fit_2, locations = coords_i)
  
  combined_df <- cbind(coords_i, lambda = lambda_i)
  
  write.csv(
    combined_df,
    paste0("bck_simulations_", i, ".csv"),
    row.names = FALSE
  )
}

