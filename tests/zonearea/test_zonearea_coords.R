# For coordinate inputs (x=coordMat coordDF) -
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
	ra <- range(x[,2], na.rm=TRUE)
	zo <- zone(ra)
	area(zo, metric="prop")
}

za <- manual(mat) 
#-------------------------------------------------------------------------------
# Estimate only
#-------------------------------------------------------------------------------

## Complete dataset
expect_silent(zaMat <- zonearea(mat))
expect_equal(zaMat, za)
expect_true(is.null(names(zaMat)))

## With missing values
### First
matFirstNA <- mat
matFirstNA[1, ] <- NA
expect_silent(zaFirstNA <- zonearea(matFirstNA))
zaFirstNAmanual <- manual(matFirstNA)
expect_equal(zaFirstNA, zaFirstNAmanual)

### Second
matSecondNA <- mat
matSecondNA[2, ] <- NA
expect_silent(zaSecondNA <- zonearea(matSecondNA))
zaSecondNAmanual <- manual(matSecondNA)
expect_equal(zaSecondNA, zaSecondNAmanual)

### Last 
matLastNA <- mat
matLastNA[nrow(mat), ] <- NA
expect_silent(zaLastNA <- zonearea(matLastNA))
zaLastNAmanual <- manual(matLastNA)
expect_equal(zaLastNA, zaLastNAmanual)

## 0-length data 
matZero <- mat[0,]
expect_silent(zaZero <- zonearea(matZero))
expect_true(is.na(zaZero))

## Singular data
matSingle <- mat[1,, drop=FALSE]
expect_silent(zaSingle <- zonearea(matSingle))
expect_equal(zaSingle, 0L)

#-------------------------------------------------------------------------------
# Wrong argumnets, appropriate defaults, plotting
#-------------------------------------------------------------------------------
## Duplicates=TRUE
# Should not run
expect_silent(zaMatDupl <- zonearea(mat, duplicates=TRUE))
expect_equal(zaMatDupl, za)

## Plotting
p <- dev.cur()
while(p!=1){
	dev.off()
	p <- dev.cur()
}
expect_silent(zaPlot <- zonearea(mat, plot=TRUE))


# normal plotting
plot(NULL, xlim=c(-180, 180), ylim=c(-90, 90))
expect_silent(zaPlot <- zonearea(mat, plot=TRUE))



#-------------------------------------------------------------------------------
# metric change
#-------------------------------------------------------------------------------

expect_silent(zaArea <- zonearea(mat, long="decimalLongitude", lat="decimalLatitude", metric="area"))
expect_equal(zaArea, za*(orange:::authRadius^2)*4*pi)

expect_silent(zaAreaUnit <- zonearea(mat, long="decimalLongitude", lat="decimalLatitude", metric="area", sphererad=1))
expect_equal(zaAreaUnit, za*4*pi)

#-------------------------------------------------------------------------------
# Full output/tracability 
#-------------------------------------------------------------------------------

## Complete dataset
expect_silent(zaMatFull <- zonearea(mat, full=TRUE))
expect_true(inherits(zaMatFull, "orange"))
expect_equal(names(zaMatFull), c("estimate", "zone"))
expect_equal(zaMatFull$estimate, zaMat)

## With missing values
### First
expect_silent(zaFirstNAfull <- zonearea(matFirstNA, full=TRUE))
expect_true(inherits(zaFirstNAfull, "orange"))
expect_equal(zaFirstNA, zaFirstNAfull$estimate)
expect_equal(zaFirstNAfull$estimate, manual(matFirstNA))

### Second
expect_silent(zaSecondNAfull <- zonearea(matSecondNA, full=TRUE))
expect_true(inherits(zaSecondNAfull, "orange"))
expect_equal(zaSecondNA, zaSecondNAfull$estimate)
expect_equal(zaSecondNAfull$estimate, manual(matSecondNA))

### Last 
expect_silent(zaLastNAfull <- zonearea(matLastNA, full=TRUE))
expect_true(inherits(zaLastNAfull, "orange"))
expect_equal(zaLastNA, zaLastNAfull$estimate)
expect_equal(zaLastNAfull$estimate, manual(matLastNA))

## 0-length data 
expect_silent(zaZeroFull <- zonearea(matZero, full=TRUE))
expect_true(inherits(zaZeroFull, "orange"))
expect_true(is.na(zaZeroFull$estimate))
expect_equal(as.logical(zaZeroFull$zone), c(NA,NA))

## Singular data
expect_silent(zaSingleFull <- zonearea(matSingle, full=TRUE))
expect_true(inherits(zaSingleFull, "orange"))
expect_equal(zaSingleFull$estimate, 0L)


#-------------------------------------------------------------------------------
# Wrong argumnets, appropriate defaults, plotting
#-------------------------------------------------------------------------------



################################################################################
# 2. Single data.frame methods
################################################################################

#-------------------------------------------------------------------------------
# Estimate only
#-------------------------------------------------------------------------------

## Complete dataset
expect_silent(za <- zonearea(nobilis, long="decimalLongitude", lat="decimalLatitude"))
expect_equal(za, zaMat)

### First
dfFirstNA <- nobilis
dfFirstNA[1, ] <- NA
expect_silent(zaFirstNAdf<- zonearea(dfFirstNA, long="decimalLongitude", lat="decimalLatitude"))
expect_equal(zaFirstNA, zaFirstNAdf)

### Second
dfSecondNA <- nobilis
dfSecondNA[2, ] <- NA
expect_silent(zaSecondNAdf <- zonearea(dfSecondNA, long="decimalLongitude", lat="decimalLatitude"))
expect_equal(zaSecondNA, zaSecondNAdf)

### Last 
dfLastNA <- nobilis
dfLastNA[nrow(mat), ] <- NA
expect_silent(zaLastNAdf <- zonearea(dfLastNA, long="decimalLongitude", lat="decimalLatitude"))
expect_equal(zaLastNA, zaLastNAdf)

## 0-length data 
dfZero <- nobilis[0,]
expect_silent(zaZerodf <- zonearea(dfZero, long="decimalLongitude", lat="decimalLatitude"))
expect_true(is.na(zaZerodf))

## Singular data
dfSingle <- nobilis[1,, drop=FALSE]
expect_silent(zaSingledf <- zonearea(dfSingle, long="decimalLongitude", lat="decimalLatitude"))
expect_equal(zaSingledf, 0L)

#-------------------------------------------------------------------------------
# Full output/tracability 
#-------------------------------------------------------------------------------

## With missing values
### First
expect_silent(zaFirstNAfullDF <- zonearea(dfFirstNA, long="decimalLongitude", lat="decimalLatitude", full=TRUE))
expect_true(inherits(zaFirstNAfullDF, "orange"))
expect_equal(zaFirstNA, zaFirstNAfullDF$estimate)
expect_equal(zaFirstNAfullDF$estimate, area(zaFirstNAfullDF$zone, metric="prop"))

### Second
expect_silent(zaSecondNAfullDF <- zonearea(dfSecondNA, long="decimalLongitude", lat="decimalLatitude", full=TRUE))
expect_true(inherits(zaSecondNAfullDF, "orange"))
expect_equal(zaSecondNA, zaSecondNAfullDF$estimate)
expect_equal(zaSecondNAfullDF$estimate, area(zaSecondNAfullDF$zone, metric="prop"))

### Last 
expect_silent(zaLastNAfullDF <- zonearea(dfLastNA, long="decimalLongitude", lat="decimalLatitude", full=TRUE))
expect_true(inherits(zaLastNAfullDF, "orange"))
expect_equal(zaLastNA, zaLastNAfullDF$estimate)
expect_equal(zaLastNAfullDF$estimate, area(zaLastNAfullDF$zone, metric="prop"))

## 0-length data 
expect_silent(zaZeroFullDF <- zonearea(dfZero, long="decimalLongitude", lat="decimalLatitude", full=TRUE))
expect_true(inherits(zaZeroFullDF, "orange"))
expect_true(is.na(zaZeroFullDF$estimate))

## Singular data
expect_silent(zaSingleFullDF <- zonearea(dfSingle, long="decimalLongitude", lat="decimalLatitude", full=TRUE))
expect_true(inherits(zaSingleFullDF, "orange"))
expect_equal(zaSingleFullDF$estimate, 0L)
expect_equal(as.numeric(diff(zaSingleFullDF$zone)), 0L)

#-------------------------------------------------------------------------------
# Wrong argumnets, appropriate defaults, plotting
#-------------------------------------------------------------------------------
expect_error(zoenarea(nobilis))
expect_error(zonearea(nobilis, long="gibberish", lat="waste"))

## Plotting
p <- dev.cur()
while(p!=1){
	dev.off()
	p <- dev.cur()
}
expect_silent(zaPlot <- zonearea(nobilis,  long="decimalLongitude", lat="decimalLatitude", plot=TRUE))


# normal plotting
plot(NULL, xlim=c(-180, 180), ylim=c(-90, 90))
expect_silent(lrPlot <- zonearea(mat,  long="decimalLongitude", lat="decimalLatitude", plot=TRUE))

################################################################################
# 3. sfc - not yet! 
################################################################################

#-------------------------------------------------------------------------------
# Estimate only
#-------------------------------------------------------------------------------

#-------------------------------------------------------------------------------
# Full output/tracability 
#-------------------------------------------------------------------------------

#-------------------------------------------------------------------------------
# Wrong argumnets, appropriate defaults, plotting
#-------------------------------------------------------------------------------
