library(tinytest)
suppressPackageStartupMessages(library(orange))

# setup
data(pinna)
nobilis <- pinna[pinna$species=="Pinna nobilis", ]

################################################################################
# 1. Matrix methods
################################################################################
mat <- as.matrix(nobilis[,c("decimalLongitude", "decimalLatitude")])

# manually
manual <- function(x){
	range(x[, "decimalLatitude"], na.rm=TRUE)
}
#-------------------------------------------------------------------------------
# Estimate only
#-------------------------------------------------------------------------------

## Complete dataset
expect_silent(zoneMat <- zone(mat))
expect_equal(as.numeric(zoneMat), manual(mat))
expect_equal(class(zoneMat), "zone")

## With missing values
### First
matFirstNA <- mat
matFirstNA[1, ] <- NA
expect_silent(zoneFirstNA <- zone(matFirstNA))
zoneFirstNAmanual <- manual(matFirstNA)
expect_equal(as.numeric(zoneFirstNA), zoneFirstNAmanual)
expect_equal(class(zoneFirstNA), "zone")

### Second
matSecondNA <- mat
matSecondNA[2, ] <- NA
expect_silent(zoneSecondNA <- zone(matSecondNA))
zoneSecondNAmanual <- manual(matSecondNA)
expect_equal(as.numeric(zoneSecondNA), zoneSecondNAmanual)
expect_equal(class(zoneSecondNA), "zone")

### Last 
matLastNA <- mat
matLastNA[nrow(mat), ] <- NA
expect_silent(zoneLastNA <- zone(matLastNA))
zoneLastNAmanual <- manual(matLastNA)
expect_equal(as.numeric(zoneLastNA), zoneLastNAmanual)
expect_equal(class(zoneLastNA), "zone")

## 0-length data 
matZero <- mat[0,]
expect_silent(zoneZero <- zone(matZero))
expect_equal(as.numeric(zoneZero), as.numeric(c(NA, NA)))
expect_equal(class(zoneZero), "zone")


## Singular data
matSingle <- mat[1,, drop=FALSE]
expect_silent(zoneSingle <- zone(matSingle))
expect_equal(as.numeric(zoneSingle), manual(matSingle))
expect_true(zoneSingle[1]==zoneSingle[2])
expect_equal(class(zoneSingle), "zone")

#-------------------------------------------------------------------------------
# Wrong argumnets, appropriate defaults, plotting
#-------------------------------------------------------------------------------
## Duplicates=TRUE
# Should not run
expect_error(zone(mat, duplicates=TRUE))

## ## Plotting - not yet!
expect_error(zonePlot <- zone(mat, plot=TRUE))




################################################################################
# 2. Single data.frame methods
################################################################################

#-------------------------------------------------------------------------------
# Estimate only
#-------------------------------------------------------------------------------

## Complete dataset
expect_silent(zon <- zone(nobilis, long="decimalLongitude", lat="decimalLatitude"))
expect_equal(zon, zoneMat)

## With missing values
### First
dfFirstNA <- nobilis
dfFirstNA[1, ] <- NA
expect_silent(zoneFirstNA <- zone(dfFirstNA, long="decimalLongitude", lat="decimalLatitude"))
zoneFirstNAmanual <- manual(dfFirstNA)
expect_equal(as.numeric(zoneFirstNA), zoneFirstNAmanual)
expect_equal(class(zoneFirstNA), "zone")

### Second
dfSecondNA <- nobilis
dfSecondNA[2, ] <- NA
expect_silent(zoneSecondNA <- zone(dfSecondNA, long="decimalLongitude", lat="decimalLatitude"))
zoneSecondNAmanual <- manual(dfSecondNA)
expect_equal(as.numeric(zoneSecondNA), zoneSecondNAmanual)
expect_equal(class(zoneSecondNA), "zone")

### Last 
dfLastNA <- nobilis 
dfLastNA[nrow(df), ] <- NA
expect_silent(zoneLastNA <- zone(dfLastNA, long="decimalLongitude", lat="decimalLatitude"))
zoneLastNAmanual <- manual(dfLastNA)
expect_equal(as.numeric(zoneLastNA), zoneLastNAmanual)
expect_equal(class(zoneLastNA), "zone")

## 0-length data 
dfZero <- nobilis[0,]
expect_silent(zoneZero <- zone(dfZero, long="decimalLongitude", lat="decimalLatitude"))
expect_equal(as.numeric(zoneZero), as.numeric(c(NA, NA)))
expect_equal(class(zoneZero), "zone")


## Singular data
dfSingle <- nobilis[1,, drop=FALSE]
expect_silent(zoneSingle <- zone(dfSingle, long="decimalLongitude", lat="decimalLatitude"))
expect_equal(as.numeric(zoneSingle), manual(dfSingle))
expect_true(zoneSingle[1]==zoneSingle[2])
expect_equal(class(zoneSingle), "zone")


## #-------------------------------------------------------------------------------
## # Wrong argumnets, appropriate defaults, plotting
## #-------------------------------------------------------------------------------
expect_error(zone(nobilis))
expect_error(zone(nobilis, lat="waste"))

## ## Plotting
expect_error(zonePlot <- zone(nobilis, long="decimalLongitude", lat="decimalLatitude", plot=TRUE))

## ################################################################################
## # 3. sfc - not yet! 
## ################################################################################

## #-------------------------------------------------------------------------------
## # Estimate only
## #-------------------------------------------------------------------------------

## #-------------------------------------------------------------------------------
## # Full output/tracability 
## #-------------------------------------------------------------------------------

## #-------------------------------------------------------------------------------
## # Wrong argumnets, appropriate defaults, plotting
## #-------------------------------------------------------------------------------
