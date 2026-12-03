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
manual <- function(x) diff(range(x[,2], na.rm=TRUE))
lr <- manual(mat) 
#-------------------------------------------------------------------------------
# Estimate only
#-------------------------------------------------------------------------------

## Complete dataset
expect_silent(lrMat <- latrange(mat))
expect_equal(lrMat, lr)
expect_true(is.null(names(lrMat)))

## With missing values
### First
matFirstNA <- mat
matFirstNA[1, ] <- NA
expect_silent(lrFirstNA <- latrange(matFirstNA))
lrFirstNAmanual <- manual(matFirstNA)
expect_equal(lrFirstNA, lrFirstNAmanual)

### Second
matSecondNA <- mat
matSecondNA[2, ] <- NA
expect_silent(lrSecondNA <- latrange(matSecondNA))
lrSecondNAmanual <- manual(matSecondNA)
expect_equal(lrSecondNA, lrSecondNAmanual)

### Last 
matLastNA <- mat
matLastNA[nrow(mat), ] <- NA
expect_silent(lrLastNA <- latrange(matLastNA))
lrLastNAmanual <- manual(matLastNA)
expect_equal(lrLastNA, lrLastNAmanual)

## 0-length data 
matZero <- mat[0,]
expect_silent(lrZero <- latrange(matZero))
expect_true(is.na(lrZero))

## Singular data
matSingle <- mat[1,, drop=FALSE]
expect_silent(lrSingle <- latrange(matSingle))
expect_equal(lrSingle, 0L)

#-------------------------------------------------------------------------------
# Wrong argumnets, appropriate defaults, plotting
#-------------------------------------------------------------------------------
## Duplicates=TRUE
# Should not run
expect_silent(lrMatDupl <- latrange(mat, duplicates=TRUE))
expect_equal(lrMatDupl, lr)

## Plotting
p <- dev.cur()
while(p!=1){
	dev.off()
	p <- dev.cur()
}
expect_silent(lrPlot <- latrange(mat, plot=TRUE))


# normal plotting
plot(NULL, xlim=c(-180, 180), ylim=c(-90, 90))
expect_silent(lrPlot <- latrange(mat, plot=TRUE))



#-------------------------------------------------------------------------------
# Full output/tracability 
#-------------------------------------------------------------------------------

## Complete dataset
expect_silent(lrMatFull <- latrange(mat, full=TRUE))
expect_true(inherits(lrMatFull, "orange"))
expect_equal(names(lrMatFull), c("estimate", "zone"))
expect_equal(lrMatFull$estimate, lrMat)

## With missing values
### First
expect_silent(lrFirstNAfull <- latrange(matFirstNA, full=TRUE))
expect_true(inherits(lrFirstNAfull, "orange"))
expect_equal(lrFirstNA, lrFirstNAfull$estimate)
expect_equal(lrFirstNAfull$estimate, manual(matFirstNA))

### Second
expect_silent(lrSecondNAfull <- latrange(matSecondNA, full=TRUE))
expect_true(inherits(lrSecondNAfull, "orange"))
expect_equal(lrSecondNA, lrSecondNAfull$estimate)
expect_equal(lrSecondNAfull$estimate, manual(matSecondNA))

### Last 
expect_silent(lrLastNAfull <- latrange(matLastNA, full=TRUE))
expect_true(inherits(lrLastNAfull, "orange"))
expect_equal(lrLastNA, lrLastNAfull$estimate)
expect_equal(lrLastNAfull$estimate, manual(matLastNA))

## 0-length data 
expect_silent(lrZeroFull <- latrange(matZero, full=TRUE))
expect_true(inherits(lrZeroFull, "orange"))
expect_true(is.na(lrZeroFull$estimate))
expect_equal(as.logical(lrZeroFull$zone), c(NA,NA))

## Singular data
expect_silent(lrSingleFull <- latrange(matSingle, full=TRUE))
expect_true(inherits(lrSingleFull, "orange"))
expect_equal(lrSingleFull$estimate, 0L)
expect_equal(as.numeric(diff(lrSingleFull$zone)), as.numeric(lrSingleFull$estimate))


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
expect_silent(lr <- latrange(nobilis, long="decimalLongitude", lat="decimalLatitude"))
expect_equal(lr, lrMat)

### First
dfFirstNA <- nobilis
dfFirstNA[1, ] <- NA
expect_silent(lrFirstNAdf<- latrange(dfFirstNA, long="decimalLongitude", lat="decimalLatitude"))
expect_equal(lrFirstNA, lrFirstNAdf)

### Second
dfSecondNA <- nobilis
dfSecondNA[2, ] <- NA
expect_silent(lrSecondNAdf <- latrange(dfSecondNA, long="decimalLongitude", lat="decimalLatitude"))
expect_equal(lrSecondNA, lrSecondNAdf)

### Last 
dfLastNA <- nobilis
dfLastNA[nrow(mat), ] <- NA
expect_silent(lrLastNAdf <- latrange(dfLastNA, long="decimalLongitude", lat="decimalLatitude"))
expect_equal(lrLastNA, lrLastNAdf)

## 0-length data 
dfZero <- nobilis[0,]
expect_silent(lrZerodf <- latrange(dfZero, long="decimalLongitude", lat="decimalLatitude"))
expect_true(is.na(lrZerodf))

## Singular data
dfSingle <- nobilis[1,, drop=FALSE]
expect_silent(lrSingledf <- latrange(dfSingle, long="decimalLongitude", lat="decimalLatitude"))
expect_equal(lrSingledf, 0L)

#-------------------------------------------------------------------------------
# Full output/tracability 
#-------------------------------------------------------------------------------

## With missing values
### First
expect_silent(lrFirstNAfullDF <- latrange(dfFirstNA, long="decimalLongitude", lat="decimalLatitude", full=TRUE))
expect_true(inherits(lrFirstNAfullDF, "orange"))
expect_equal(lrFirstNA, lrFirstNAfullDF$estimate)
expect_equal(lrFirstNAfullDF$estimate, as.numeric(diff(lrFirstNAfullDF$zone)))

### Second
expect_silent(lrSecondNAfullDF <- latrange(dfSecondNA, long="decimalLongitude", lat="decimalLatitude", full=TRUE))
expect_true(inherits(lrSecondNAfullDF, "orange"))
expect_equal(lrSecondNA, lrSecondNAfullDF$estimate)
expect_equal(lrSecondNAfullDF$estimate, as.numeric(diff(lrSecondNAfullDF$zone)))

### Last 
expect_silent(lrLastNAfullDF <- latrange(dfLastNA, long="decimalLongitude", lat="decimalLatitude", full=TRUE))
expect_true(inherits(lrLastNAfullDF, "orange"))
expect_equal(lrLastNA, lrLastNAfullDF$estimate)
expect_equal(lrLastNAfullDF$estimate, as.numeric(diff(lrLastNAfullDF$zone)))

## 0-length data 
expect_silent(lrZeroFullDF <- latrange(dfZero, long="decimalLongitude", lat="decimalLatitude", full=TRUE))
expect_true(inherits(lrZeroFullDF, "orange"))
expect_true(is.na(lrZeroFullDF$estimate))

## Singular data
expect_silent(lrSingleFullDF <- latrange(dfSingle, long="decimalLongitude", lat="decimalLatitude", full=TRUE))
expect_true(inherits(lrSingleFullDF, "orange"))
expect_equal(lrSingleFullDF$estimate, 0L)
expect_equal(as.numeric(diff(lrSingleFullDF$zone)), 0L)

#-------------------------------------------------------------------------------
# Wrong argumnets, appropriate defaults, plotting
#-------------------------------------------------------------------------------
expect_error(latrange(nobilis))
expect_error(latrange(nobilis, long="gibberish", lat="waste"))

## Plotting
p <- dev.cur()
while(p!=1){
	dev.off()
	p <- dev.cur()
}
expect_silent(lrPlot <- latrange(nobilis,  long="decimalLongitude", lat="decimalLatitude", plot=TRUE))


# normal plotting
plot(NULL, xlim=c(-180, 180), ylim=c(-90, 90))
expect_silent(lrPlot <- latrange(mat,  long="decimalLongitude", lat="decimalLatitude", plot=TRUE))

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
