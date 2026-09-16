# For coordinate inputs (x=coordMat coordDF) + s="icosa", not iteration

# Setup
library(tinytest)
suppressPackageStartupMessages(library(orange))

# setup
data(pinna)
nobilis <- pinna[pinna$species=="Pinna nobilis", ]
mat <- as.matrix(nobilis[, c("decimalLongitude", "decimalLatitude")])

# mke a hexagrid
suppressMessages(hex <- hexagrid(deg=2, sf=TRUE))

################################################################################
# 1. Matrix methods
################################################################################

#-------------------------------------------------------------------------------
# Estimate only
#-------------------------------------------------------------------------------

## Complete dataset
expect_silent(mst <- mstlength(x=mat, s=hex))
manual <- function(x, s){
	# locate the cells
	cells <- locate(s, x)
	# get cell coordinates
	nc <- icosa::centers(s)[levels(factor(cells)),]
	# make distance matrix
	dm <- icosa::arcdistmat(nc)
	# construct minimum spanning tree
	stre <- vegan::spantree(as.dist(dm))
	# calculate its length
	sum(stre$dist)
	 
}
expect_equal(manual(x=mat, s=hex), mst)

## With missing values
### First
matFirstNA <- mat
matFirstNA[1, ] <- NA
expect_silent(mstFirstNA <- mstlength(matFirstNA, s=hex))
expect_equal(mstFirstNA, manual(matFirstNA, s=hex))

### Second
matSecondNA <- mat
matSecondNA[2, ] <- NA
expect_silent(mstSecondNA <- mstlength(matSecondNA, s=hex))
expect_equal(mstSecondNA, manual(matSecondNA, s=hex))

### Last 
matLastNA <- mat
matLastNA[nrow(mat), ] <- NA
expect_silent(mstLastNA <- mstlength(matLastNA, s=hex))
expect_equal(mstLastNA, manual(matLastNA, s=hex))

## 0-length data 
matZero <- mat[0,]
expect_silent(mstZero <- mstlength(matZero, s=hex))
expect_equal(mstZero, 0)

## Singular data
matSingle <- mat[1,,drop=FALSE]
expect_silent(mstSingle <- mstlength(matSingle, s=hex))
expect_equal(mstSingle, 0)

## Duplicates=TRUE
expect_error(mstlength(matSingle, s=hex, duplicates=TRUE))
expect_error(mstlength(matSingle, s=hex, duplicates=FALSE))
 
## Plotting
# error without something to draw on
p <- dev.cur()
while(p!=1){
	dev.off()
	p <- dev.cur()
}
expect_silent(mstPlot <- mstlength(x=mat, s=hex, plot=TRUE))


# normal plotting
plot(NULL, xlim=c(-180, 180), ylim=c(-90, 90))
expect_silent(mstPlot <- mstlength(mat, hex, plot=TRUE))



#-------------------------------------------------------------------------------
# Full output/tracability 
#-------------------------------------------------------------------------------

# calculate the spanning tree length manually
mandist <- function(x){
	tot <- 0
	for(i in 1:nrow(x$index)){
		tot <- tot + arcdist(x$cells[x$index[i,1],], x$cells[x$index[i,2], ])
	}
	return(tot)

}

## Complete dataset
expect_silent(mstFull <- mstlength(x=mat, s=hex, full=TRUE))
expect_true(inherits(mstFull, "orange"))
expect_equal(mst, mstFull$estimate)
expect_equal(mstFull$estimate, mandist(mstFull))

### First
expect_silent(mstFirstNAfull <- mstlength(matFirstNA, s=hex, full=TRUE))
expect_true(inherits(mstFirstNAfull, "orange"))
expect_equal(mstFirstNA, mstFirstNAfull$estimate)
expect_equal(mstFirstNAfull$estimate, mandist(mstFirstNAfull))

### Second
expect_silent(mstSecondNAfull <- mstlength(matSecondNA, s=hex, full=TRUE))
expect_true(inherits(mstSecondNAfull, "orange"))
expect_equal(mstSecondNA, mstSecondNAfull$estimate)
expect_equal(mstSecondNAfull$estimate, mandist(mstSecondNAfull))

### Last 
expect_silent(mstLastNAfull <- mstlength(matLastNA, s=hex, full=TRUE))
expect_true(inherits(mstLastNAfull, "orange"))
expect_equal(mstLastNA, mstLastNAfull$estimate)
expect_equal(mandist(mstLastNAfull), mstLastNAfull$estimate)

## 0-length data 
expect_silent(mstZeroFull <- mstlength(matZero, s=hex, full=TRUE))
expect_true(inherits(mstZeroFull, "orange"))
expect_equal(mstZeroFull$estimate, 0L)
expect_equal(nrow(mstZeroFull$index), 0L)

## Singular data
expect_silent(mstSingleFull <- mstlength(matSingle, s=hex, full=TRUE))
expect_true(inherits(mstSingleFull, "orange"))
expect_equal(mstSingleFull$estimate, 0L)

## Duplicates=TRUE
expect_error(mstlength(matSingle, s=hex, duplicates=TRUE, full=TRUE))
expect_error(mstlength(matSingle, s=hex, duplicates=FALSE, full=TRUE))

## Plotting
# error without something to draw on
p <- dev.cur()
while(p!=1){
	dev.off()
	p <- dev.cur()
}
expect_silent(mstPlot <- mstlength(mat, hex, plot=TRUE, full=TRUE))


# normal plotting
plot(NULL, xlim=c(-180, 180), ylim=c(-90, 90))
expect_silent(mstPlot <- mstlength(mat, hex, plot=TRUE, full=TRUE))

#-------------------------------------------------------------------------------
# Wrong argumnets, appropriate defaults, plotting
#-------------------------------------------------------------------------------

# wrong column names
expect_silent(mstlength(x=mat, s=hex, long="decimalLongitude",lat="decimalLatitude"))
expect_error(mstlength(x=mat, s=hex, long="sdf"))
expect_error(mstlength(x=mat, s=hex, lat="sdf"))
expect_error(mstlength(x=mat, s=hex, long="sdf",lat="sdf"))

# not implemented yet
expect_error(mstlength(mat, hex, q=0.7))


################################################################################
# 2. Single data.frame methods
################################################################################

#-------------------------------------------------------------------------------
# Estimate only
#-------------------------------------------------------------------------------

## Complete dataset
expect_silent(mstDF <- mstlength(x=nobilis, long="decimalLongitude",lat="decimalLatitude", s=hex))
manualdf <- function(x, s){
	# get rid of missing vals
	xmat <- as.matrix(x[, c("decimalLongitude", "decimalLatitude")])
	manual(xmat, s)
}
expect_equal(manualdf(x=nobilis, s=hex), mstDF)
expect_equal(mst, mstDF)

## With missing values
### First
dfFirstNA <- nobilis
dfFirstNA[1, ] <- NA
expect_silent(mstFirstNAdf <- mstlength(dfFirstNA, long="decimalLongitude",lat="decimalLatitude",s=hex))
expect_equal(mstFirstNAdf, manualdf(dfFirstNA, s=hex))
expect_silent(mstFirstNA,mstFirstNAdf)

### Second
dfSecondNA <- nobilis
dfSecondNA[2, ] <- NA
expect_silent(mstSecondNAdf <- mstlength(dfSecondNA, long="decimalLongitude",lat="decimalLatitude",s=hex))
expect_equal(mstSecondNAdf, manualdf(dfSecondNA, s=hex))
expect_silent(mstSecondNA,mstSecondNAdf)

### Last 
dfLastNA <- nobilis
dfLastNA[nrow(nobilis), ] <- NA
expect_silent(mstLastNAdf <- mstlength(dfLastNA, long="decimalLongitude",lat="decimalLatitude",s=hex))
expect_equal(mstLastNAdf, manualdf(dfLastNA, s=hex))
expect_silent(mstLastNA,mstLastNAdf)

## 0-length data 
dfZero <- nobilis[0,]
expect_silent(mstZerodf <- mstlength(dfZero, long="decimalLongitude",lat="decimalLatitude",s=hex))
expect_equal(mstZerodf, 0L)

## Singular data
dfSingle <- nobilis[1,,drop=FALSE]
expect_silent(mstSingledf <- mstlength(dfSingle, long="decimalLongitude",lat="decimalLatitude",s=hex))
expect_equal(mstSingledf, 0L)

## Duplicates=TRUE
expect_error(mstlength(dfSingle, long="decimalLongitude",lat="decimalLatitude", s=hex, duplicates=TRUE))
expect_error(mstlength(dfSingle, long="decimalLongitude",lat="decimalLatitude", s=hex, duplicates=FALSE))
 
## Plotting
# error without something to draw on
p <- dev.cur()
while(p!=1){
	dev.off()
	p <- dev.cur()
}
expect_silent(mstPlot <- mstlength(nobilis, long="decimalLongitude",lat="decimalLatitude", hex, plot=TRUE))


# normal plotting
plot(NULL, xlim=c(-180, 180), ylim=c(-90, 90))
expect_silent(mstPlot <- mstlength(nobilis, long="decimalLongitude",lat="decimalLatitude", hex, plot=TRUE))

# reasonable column defaults for the data.frame-method
df <- as.data.frame(mat)
colnames(df) <- c("long", "lat")
expect_silent(mstDFdefault <- mstlength(df, s=hex))
expect_equal(mstDFdefault, mst)

#-------------------------------------------------------------------------------
# Full output/traceability 
#-------------------------------------------------------------------------------

## Complete dataset
expect_silent(mstDFFull <- mstlength(x=nobilis, long="decimalLongitude",lat="decimalLatitude", s=hex, full=TRUE))
expect_true(inherits(mstDFFull, "orange"))
expect_equal(mstDF, mstDFFull$estimate)
expect_equal(mstDFFull$estimate, mandist(mstDFFull))

## With missing values
### First
expect_silent(mstFirstNAdfFull <- mstlength(dfFirstNA, long="decimalLongitude",lat="decimalLatitude",s=hex, full=TRUE))
expect_true(inherits(mstFirstNAdfFull, "orange"))
expect_equal(mstFirstNAdf, mstFirstNAdfFull$estimate)
expect_equal(mandist(mstFirstNAdfFull), mstFirstNAdfFull$estimate)

### Second
expect_silent(mstSecondNAdfFull <- mstlength(dfSecondNA, long="decimalLongitude",lat="decimalLatitude",s=hex, full=TRUE))
expect_true(inherits(mstSecondNAdfFull, "orange"))
expect_equal(mstSecondNAdf, mstSecondNAdfFull$estimate)
expect_equal(mandist(mstSecondNAdfFull), mstSecondNAdfFull$estimate)

### Last 
expect_silent(mstLastNAdfFull <- mstlength(dfLastNA, long="decimalLongitude",lat="decimalLatitude",s=hex, full=TRUE))
expect_true(inherits(mstLastNAdfFull, "orange"))
expect_equal(mstLastNAdf, mstLastNAdfFull$estimate)
expect_equal(mandist(mstLastNAdfFull), mstLastNAdfFull$estimate)

## 0-length data 
expect_silent(mstZerodfFull <- mstlength(dfZero, long="decimalLongitude",lat="decimalLatitude",s=hex, full=TRUE))
expect_true(inherits(mstZerodfFull, "orange"))
expect_equal(mstZerodfFull$estimate, 0L)
expect_equal(nrow(mstZerodfFull$index),0L)
expect_equal(nrow(mstZerodfFull$show),0L)
expect_equal(nrow(mstZerodfFull$cells),0L)

## Singular data
expect_silent(mstSingledfFull <- mstlength(dfSingle, long="decimalLongitude",lat="decimalLatitude",s=hex, full=TRUE))
expect_true(inherits(mstSingledfFull, "orange"))
expect_equal(mstSingleFull$estimate, 0L)
expect_equal(nrow(mstSingleFull$index), 1L)

 
# Plotting
p <- dev.cur()
while(p!=1){
	dev.off()
	p <- dev.cur()
}
expect_silent(mstPlot <- mstlength(nobilis, long="decimalLongitude",lat="decimalLatitude", hex, plot=TRUE, full=TRUE))

# normal plotting
plot(NULL, xlim=c(-180, 180), ylim=c(-90, 90))
expect_silent(mstPlot <- mstlength(nobilis, long="decimalLongitude",lat="decimalLatitude", hex, plot=TRUE, full=TRUE))

## #-------------------------------------------------------------------------------
## # Wrong argumnets, appropriate defaults, plotting
## #-------------------------------------------------------------------------------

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
