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
feeder_lines <- st_read("../analysis_data/infrastructure_data/feeder_line_clipped.shp")
transmission_lines <- st_read("../analysis_data/infrastructure_data/tranmission_line_clipped.shp")

# Infrastructure data volatge and geometry
feeder_lines_data <- subset(feeder_lines, select=c('VOLTNUM', 'geometry'))
transmission_lines_data <- subset(transmission_lines, select=c('RATEDKV', 'geometry'))
# Renaming columns
colnames(feeder_lines_data) <-c('RATEDKV', 'geometry')
# Combining feeder line and transmission line data
power_lines_data <- rbind(feeder_lines_data, transmission_lines_data)


# Make sure we are in the correct CRS
## Uncomment to have the desired CRS
### EPSG: 2226 is units of feet
#power_lines_data <- st_transform(power_lines_data, st_crs('EPSG:2226'))

### EPSG: 26942 is units of meter
power_lines_data <- st_transform(power_lines_data, st_crs("EPSG:26942"))

st_crs(power_lines_data)
st_bbox(power_lines_data)

# Plotting infrastructure data to check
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

# 3) Create linnet object representing the network
# Check with Sparse TRUE = More efficient for large dataset
## If using units of feet eps = 0.05
## If using units of meter eps = 0.01524
#power_lines_LL <- as.linnet(powerlines_psp, eps=0.05, sparse=TRUE) # Takes ~ 60 minutes to run
power_lines_LL <- as.linnet(powerlines_psp, eps=0.01524, sparse=TRUE) # Takes ~ 60 minutes to run

# Check
print(power_lines_LL)
plot(power_lines_LL)

# Save the linear network to avoid creating it everytime you run the model.
#saveRDS(power_lines_LL, file = "../analysis_data/infrastructure_data/sonoma_linear_network_eps_005.rds")
saveRDS(power_lines_LL, file = "../analysis_data/infrastructure_data/sonoma_linear_network_eps_001524_m.rds")
