library(tinytest)
library(orange)
library(rgplates) # only for testing setup
library(parallel)

# enforce correct names
if(rgplates:::getOS()=="linux") wd <- file.path(Sys.getenv("Dropbox"), "Software/orange")
if(rgplates:::getOS()=="windows") wd <- file.path("D:/orange")
if(rgplates:::getOS()=="osx") wd <- file.path("~/Desktop/orange")

setwd(wd)

# make a cluster of 8
cl <- parallel::makeCluster(4, outfile="")
parallel::clusterCall(cl, source, "orange/tests/source.R")

################################################################################
# GEOMETRY-RELATED
################################################################################
# Small circle tests
sc_results <- run_test_dir("orange/tests/smallcircles", cluster=cl)

# Zone tests
zone_results <- run_test_dir("orange/tests/zone", cluster=cl)

################################################################################
# EXTENT-RELATED
################################################################################
# # Refactored
latrange_results <- run_test_dir("orange/tests/latrange", cluster=cl)
occupancy_results <- run_test_dir("orange/tests/occupancy", cluster=cl)
zonearea_results <- run_test_dir("orange/tests/zonearea", cluster=cl)

# # to do
maxdist_results <- run_test_dir("orange/tests/maxdist", cluster=cl)
mstlength_results <- run_test_dir("orange/tests/mstlength", cluster=cl)
radius_results <- run_test_dir("orange/tests/radius", cluster=cl)

################################################################################
# SHAPE-RELATED
################################################################################

# the shape metrics
centroid_results <- run_test_dir("orange/tests/centroid", cluster=cl)
gappiness_results <- run_test_dir("orange/tests/gappiness", cluster=cl)

# Finish
stopCluster(cl)
