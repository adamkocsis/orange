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




## ################################################################################
## # 2. Single data.frame methods
## ################################################################################

## #-------------------------------------------------------------------------------
## # Estimate only
## #-------------------------------------------------------------------------------

## ## Complete dataset
## expect_silent(occ <- occupancy(nobilis, long="decimalLongitude", lat="decimalLatitude"))
## expect_equal(occ, occMat)

## ### First
## dfFirstNA <- nobilis
## dfFirstNA[1, ] <- NA
## expect_silent(occFirstNAdf<- occupancy(dfFirstNA, long="decimalLongitude", lat="decimalLatitude"))
## expect_equal(occFirstNA, occFirstNAdf)

## ### Second
## dfSecondNA <- nobilis
## dfSecondNA[2, ] <- NA
## expect_silent(occSecondNAdf <- occupancy(dfSecondNA, long="decimalLongitude", lat="decimalLatitude"))
## expect_equal(occSecondNA, occSecondNAdf)

## ### Last 
## dfLastNA <- nobilis
## dfLastNA[nrow(mat), ] <- NA
## expect_silent(occLastNAdf <- occupancy(dfLastNA, long="decimalLongitude", lat="decimalLatitude"))
## expect_equal(occLastNA, occLastNAdf)

## ## 0-length data 
## dfZero <- nobilis[0,]
## expect_silent(occZerodf <- occupancy(dfZero, long="decimalLongitude", lat="decimalLatitude"))
## expect_equal(occZerodf, 0L)

## ## Singular data
## dfSingle <- nobilis[1,, drop=FALSE]
## expect_silent(occSingledf <- occupancy(dfSingle, long="decimalLongitude", lat="decimalLatitude"))
## expect_equal(occSingledf, 1L)

## #-------------------------------------------------------------------------------
## # Full output/tracability 
## #-------------------------------------------------------------------------------

## ## With missing values
## ### First
## expect_silent(occFirstNAfullDF <- occupancy(dfFirstNA, long="decimalLongitude", lat="decimalLatitude", full=TRUE))
## expect_true(inherits(occFirstNAfullDF, "orange"))
## expect_equal(occFirstNA, occFirstNAfullDF$estimate)
## expect_equal(occFirstNAfullDF$estimate, nrow(occFirstNAfullDF$occupied))

## ### Second
## expect_silent(occSecondNAfullDF <- occupancy(dfSecondNA, long="decimalLongitude", lat="decimalLatitude", full=TRUE))
## expect_true(inherits(occSecondNAfullDF, "orange"))
## expect_equal(occSecondNA, occSecondNAfullDF$estimate)
## expect_equal(occSecondNAfullDF$estimate, nrow(occSecondNAfullDF$occupied))

## ### Last 
## expect_silent(occLastNAfullDF <- occupancy(dfLastNA, long="decimalLongitude", lat="decimalLatitude", full=TRUE))
## expect_true(inherits(occLastNAfullDF, "orange"))
## expect_equal(occLastNA, occLastNAfullDF$estimate)
## expect_equal(occLastNAfullDF$estimate, nrow(occLastNAfullDF$occupied))

## ## 0-length data 
## expect_silent(occZeroFullDF <- occupancy(dfZero, long="decimalLongitude", lat="decimalLatitude", full=TRUE))
## expect_true(inherits(occZeroFullDF, "orange"))
## expect_equal(occZeroFullDF$estimate, 0L)
## expect_equal(nrow(occZeroFullDF$occupied), 0L)

## ## Singular data
## expect_silent(occSingleFullDF <- occupancy(dfSingle, long="decimalLongitude", lat="decimalLatitude", full=TRUE))
## expect_true(inherits(occSingleFullDF, "orange"))
## expect_equal(occSingleFullDF$estimate, 1L)
## expect_equal(nrow(occSingleFullDF$occupied), 1L)

## #-------------------------------------------------------------------------------
## # Wrong argumnets, appropriate defaults, plotting
## #-------------------------------------------------------------------------------
## expect_error(occupancy(nobilis))
## expect_error(occupancy(nobilis, long="gibberish", lat="waste"))

## ## Plotting
## expect_error(occPlot <- occupancy(nobilis, long="decimalLongitude", lat="decimalLatitude", plot=TRUE))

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
