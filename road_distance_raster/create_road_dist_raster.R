library(sf)
library(spatstat)
library(spatstat.linnet)
library(spatstat.geom)
library(raster)
library(viridisLite)


### Sonoma County boundry 
crs_meters <- "EPSG:26942"
region_boundary <- st_read('../analysis_data/county_boundary/BND_CNTY_land.shp')

### Uncomment this if you want analysis in units of meter
region_boundary <- st_transform(region_boundary, crs_meters)

st_geometry_type(region_boundary)
county_window <- as.owin(region_boundary)
county_window_m <- county_window

st_crs(county_window_m)$units_gdal

# Distance to road
# Read roads and transform from US survey feet to metres
roads_sf <- st_read("../analysis_data/spatial_covariates/Major_roads_shp/major_roads.shp") |>
  st_transform(26942) |>
  st_zm(drop = TRUE, what = "ZM") |>
  st_cast("LINESTRING")

# Remove empty geometries
roads_sf <- roads_sf[!st_is_empty(roads_sf), ]

# Confirm the new coordinate units
st_crs(roads_sf)$units_gdal
# Should return "meter"

plot(roads_sf)

coords <- st_coordinates(roads_sf)

make_segments <- function(mat) {
  n <- nrow(mat)
  
  if (n < 2) {
    return(NULL)
  }
  
  data.frame(
    x0 = mat[-n, "X"],
    y0 = mat[-n, "Y"],
    x1 = mat[-1, "X"],
    y1 = mat[-1, "Y"]
  )
}

# L1 identifies each LINESTRING after casting
seg_list <- split(as.data.frame(coords), coords[, "L1"])

seg_df <- do.call(
  rbind,
  lapply(seg_list, function(d) {
    make_segments(as.matrix(d[, c("X", "Y")]))
  })
)

roads_psp <- psp(
  x0 = seg_df$x0,
  y0 = seg_df$y0,
  x1 = seg_df$x1,
  y1 = seg_df$y1,
  window = county_window_m,
  check = FALSE
)

# eps is now a pixel resolution of approximately 10 meters
# This creates the raster type object where every pixel is the distance to the road
road_dist <- distmap(roads_psp, eps = 10)

saveRDS(road_dist,"../analysis_data/spatial_covariates/major_road_dist_fine_res_10_m.rds")
road_dist_raster <- as(road_dist, "RasterLayer")
writeRaster(
  road_dist_raster,
  filename = "../analysis_data/spatial_covariates/major_road_dist_fine_res_10_m.tif",
  format = "GTiff",
  overwrite = TRUE)


