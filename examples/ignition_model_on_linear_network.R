library(sf)
library(spatstat)
library(spatstat.linnet)
library(spatstat.geom)	
library(raster)
library(devEMF)
library(viridisLite)

start <- Sys.time()

### 1) Read linear network
## Use this linear network if working in feets
#L <- readRDS('../analysis_data/infrastructure_data/sonoma_linear_network_eps_005.rds')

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

### 5) Read spatial covariates

### Voltage covariate function as linfun (Already in SI units)
voltages <- marks(L)
voltages <- as.numeric(unlist(voltages))
f <- function(x,y,seg,tp) {voltages[seg]}
voltage <- linfun(f, L)

### Canopy stand height covariate function as linim
r_ch_st_ft <- raster::raster('../analysis_data/spatial_covariates/canopy_stand_height_2226_feet.tif')

# Only do this when you know the raster is actually EPSG:2226
if (is.na(raster::crs(r_ch_st_ft))) {
  raster::crs(r_ch_st_ft) <- st_crs(2226)$wkt
}

### Uncomment this if you want to work on SI units
r_ch_st_m_crs <- raster::projectRaster(
  r_ch_st_ft,
  crs = sp::CRS(SRS_string = "EPSG:26942"),
  method = "bilinear"
)

ftUS_to_m <- 1200 / 3937
r_ch_st_m <- r_ch_st_m_crs * ftUS_to_m

r_crop <- raster::crop(r_ch_st_m,
  raster::extent(W$xrange[1], W$xrange[2], W$yrange[1], W$yrange[2]))

m_ch <- raster2im(r_crop)

linim_canopy_height_m <- as.linim(m_ch, L = L, eps = 4.877) # Requires a lot of memory

### COMMENT STEPS ABOVE AND UNCOMMENT THESE IF YOU WANT TO WORK IN FT
#r_crop <- raster::crop(r_ch_st,raster::extent(W$xrange[1], W$xrange[2], W$yrange[1], W$yrange[2]))
#m_ch <- raster2im(r_crop)
#linim_canopy_height <- as.linim(m_ch, L=L, eps = 16)

### 6) Fit Linear Poisson Point Process Model
### The outputs of this model are in meters
fit <- lppm(ignitions_lpp_unmarked ~ voltage + linim_canopy_height_m, eps = 609.6,nd = NULL)

### The outputs of this model are in units of feet because of the CRS used
#fit <- lppm(ignitions_lpp_unmarked ~ voltage + linim_canopy_height, eps=2000, nd=NULL)
print(summary(fit))


### 7) Plot intensity map
lambda <- predict(fit, dimyx = 600)
log_lambda <- log(predict(fit, dimyx = 600))

plot_intensity <- function(x, file, title) {
  png(file, width = 2400, height = 2000, res = 300, type = "cairo")
  
  par(mar = c(1, 1, 2.5, 6), xaxs = "i", yaxs = "i")
  
  plot(x,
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
    ))
  
  plot(
    st_geometry(region_boundary),
    add = TRUE,
    border = "black",
    lwd = 1.5
  )
  dev.off()
}

plot_intensity(lambda, "lppm_fitted.png","Fitted intensity")
plot_intensity(log_lambda,"lppm_fitted_log_intensity_map_600_meter.png","Log fitted intensity")

### 8) Check residuals

r2 <- residuals(fit, type = "raw")
print(r2)
print(integral(r2, W))


### LURKING PLOTS: Residual of covariates

### CANOPY STAND HEIGHT
### Uncomment and input path to save plots as png
#png("lppm_lurking_plot_csh.png", width = 2400, height = 1800, res = 300, type = "cairo")
#par(mar = c(4.5, 4.8, 2.2, 1.2), mgp = c(2.7, 0.8, 0), las = 1, cex.axis = 1.05, cex.lab = 1.15, cex.main = 1.15)
plot(lurking(fit, linim_canopy_height_m, type='raw', cumulative = TRUE, envelope=FALSE),
     xlab = "Canopy Stand Height [m]", ## Verify units
     ylab = "Cumulative residual",
     lwd = 2)
abline(h = 0, lty = 2, lwd = 1)
#dev.off()


#png("lppm_lurking_plot_volt.png", width = 2400, height = 1800, res = 300, type = "cairo")
#par(mar = c(4.5, 4.8, 2.2, 1.2), mgp = c(2.7, 0.8, 0), las = 1, cex.axis = 1.05, cex.lab = 1.15, cex.main = 1.15)
plot(lurking(fit, expression(voltage), type='raw', cumulative = TRUE, envelope=FALSE),
     xlab = "Voltage [kV]",
     ylab = "Cumulative residual",
     lwd = 2)
abline(h = 0, lty = 2, lwd = 1)
#dev.off()

### 9) Simulate ignitions along the linear network

sims <- simulate(fit, nsim = 10, drop = FALSE)

for (i in seq_along(sims)) {
  sim <- sims[[i]]
  coords_i <- as.data.frame(coords(sim))
  lambda_i <- predict(fit, locations = coords_i)
  
  combined_df <- cbind(coords_i, lambda = lambda_i)
  
  write.csv(
    combined_df,
    paste0("../analysis_data/simulated_data/pui_sims_", i, ".csv"),
    row.names = FALSE
  )
}


Sys.sleep(2)

end <- Sys.time()
elapsed <- end - start
print(elapsed)


