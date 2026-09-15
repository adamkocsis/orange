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


## ################################################################################
## # 2. Single data.frame methods
## ################################################################################

## #-------------------------------------------------------------------------------
## # Estimate only
## #-------------------------------------------------------------------------------

## ## Complete dataset
## expect_silent(occDF <- occupancy(x=nobilis, long="decimalLongitude",lat="decimalLatitude", s=hex))
## manual <- function(x, s){
## 	# get rid of missing vals
## 	cellsManual <- levels(factor((locate(s,x[, c("decimalLongitude", "decimalLatitude")] ))))
## 	length(cellsManual)
## }
## expect_equal(manual(x=nobilis, s=hex), occDF)
## expect_equal(occ, occDF)

## ## With missing values
## ### First
## dfFirstNA <- nobilis
## dfFirstNA[1, ] <- NA
## expect_silent(occFirstNAdf <- occupancy(dfFirstNA, long="decimalLongitude",lat="decimalLatitude",s=hex))
## expect_equal(occFirstNAdf, manual(dfFirstNA, s=hex))
## expect_silent(occFirstNA,occFirstNAdf)

## ### Second
## dfSecondNA <- nobilis
## dfSecondNA[2, ] <- NA
## expect_silent(occSecondNAdf <- occupancy(dfSecondNA, long="decimalLongitude",lat="decimalLatitude",s=hex))
## expect_equal(occSecondNAdf, manual(dfSecondNA, s=hex))
## expect_silent(occSecondNA,occSecondNAdf)

## ### Last 
## dfLastNA <- nobilis
## dfLastNA[nrow(nobilis), ] <- NA
## expect_silent(occLastNAdf <- occupancy(dfLastNA, long="decimalLongitude",lat="decimalLatitude",s=hex))
## expect_equal(occLastNAdf, manual(dfLastNA, s=hex))
## expect_silent(occLastNA,occLastNAdf)

## ## 0-length data 
## dfZero <- nobilis[0,]
## expect_silent(occZerodf <- occupancy(dfZero, long="decimalLongitude",lat="decimalLatitude",s=hex))
## expect_equal(occZerodf, 0L)

## ## Singular data
## dfSingle <- nobilis[1,,drop=FALSE]
## expect_silent(occSingledf <- occupancy(dfSingle, long="decimalLongitude",lat="decimalLatitude",s=hex))
## expect_equal(occSingledf, 1L)

## ## Duplicates=TRUE
## expect_error(occupancy(dfSingle, long="decimalLongitude",lat="decimalLatitude", s=hex, duplicates=TRUE))
## expect_error(occupancy(dfSingle, long="decimalLongitude",lat="decimalLatitude", s=hex, duplicates=FALSE))
 
## ## Plotting
## # error without something to draw on
## p <- dev.cur()
## while(p!=1){
## 	dev.off()
## 	p <- dev.cur()
## }
## expect_silent(occPlot <- occupancy(nobilis, long="decimalLongitude",lat="decimalLatitude", hex, plot=TRUE))


## # normal plotting
## plot(NULL, xlim=c(-180, 180), ylim=c(-90, 90))
## expect_silent(occPlot <- occupancy(nobilis, long="decimalLongitude",lat="decimalLatitude", hex, plot=TRUE))

## # reasonable column defaults for the data.frame-method
## df <- as.data.frame(mat)
## colnames(df) <- c("long", "lat")
## expect_silent(occDFdefault <- occupancy(df, s=hex))
## expect_equal(occDFdefault, occ)

## #-------------------------------------------------------------------------------
## # Full output/traceability 
## #-------------------------------------------------------------------------------

## ## Complete dataset
## expect_silent(occDFFull <- occupancy(x=nobilis, long="decimalLongitude",lat="decimalLatitude", s=hex, full=TRUE))
## expect_true(inherits(occDFFull, "orange"))
## expect_equal(occDF, occDFFull$estimate)
## expect_equal(occDFFull$estimate, length(occDFFull$occupied))

## ## With missing values
## ### First
## expect_silent(occFirstNAdfFull <- occupancy(dfFirstNA, long="decimalLongitude",lat="decimalLatitude",s=hex, full=TRUE))
## expect_true(inherits(occFirstNAdfFull, "orange"))
## expect_equal(occFirstNAdf, occFirstNAdfFull$estimate)
## expect_equal(length(occFirstNAdfFull$occupied), occFirstNAdfFull$estimate)

## ### Second
## expect_silent(occSecondNAdfFull <- occupancy(dfSecondNA, long="decimalLongitude",lat="decimalLatitude",s=hex, full=TRUE))
## expect_true(inherits(occSecondNAdfFull, "orange"))
## expect_equal(occSecondNAdf, occSecondNAdfFull$estimate)
## expect_equal(length(occSecondNAdfFull$occupied), occSecondNAdfFull$estimate)

## ### Last 
## expect_silent(occLastNAdfFull <- occupancy(dfLastNA, long="decimalLongitude",lat="decimalLatitude",s=hex, full=TRUE))
## expect_true(inherits(occLastNAdfFull, "orange"))
## expect_equal(occLastNAdf, occLastNAdfFull$estimate)
## expect_equal(length(occLastNAdfFull$occupied), occLastNAdfFull$estimate)

## ## 0-length data 
## expect_silent(occZerodfFull <- occupancy(dfZero, long="decimalLongitude",lat="decimalLatitude",s=hex, full=TRUE))
## expect_true(inherits(occZerodfFull, "orange"))
## expect_equal(occZerodfFull$estimate, 0L)
## expect_equal(length(occZerodfFull$occupied), occZerodfFull$estimate)

## ## Singular data
## expect_silent(occSingledfFull <- occupancy(dfSingle, long="decimalLongitude",lat="decimalLatitude",s=hex, full=TRUE))
## expect_true(inherits(occSingledfFull, "orange"))
## expect_equal(occSingleFull$estimate, 1L)
## expect_equal(length(occSingleFull$occupied), occSingleFull$estimate)

 
## # Plotting
## p <- dev.cur()
## while(p!=1){
## 	dev.off()
## 	p <- dev.cur()
## }
## expect_silent(occPlot <- occupancy(nobilis, long="decimalLongitude",lat="decimalLatitude", hex, plot=TRUE, full=TRUE))

## # normal plotting
## plot(NULL, xlim=c(-180, 180), ylim=c(-90, 90))
## expect_silent(occPlot <- occupancy(nobilis, long="decimalLongitude",lat="decimalLatitude", hex, plot=TRUE, full=TRUE))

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
