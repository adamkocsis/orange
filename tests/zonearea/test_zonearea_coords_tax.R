# zonearea tests
# x: points, iterated with tax

# Setup
library(tinytest)
suppressPackageStartupMessages(library(orange))

# setup
data(pinna)

################################################################################
# 1. Data.frame with tax 
################################################################################

#-------------------------------------------------------------------------------
# With tax=NULL - wrong argumentation 
#-------------------------------------------------------------------------------
expect_silent(zaAll <- zonearea(pinna, long="decimalLongitude", lat="decimalLatitude"))

#-------------------------------------------------------------------------------
# Estimate only
#-------------------------------------------------------------------------------

# function to calculate - as different as possilbe..
manualEstimate <- function(x){
	# create contiainer
	ta <-levels(factor(x$species))
	res <- rep(NA, length(ta))
	names(res) <- ta

	# for loop to make sure!
	for(i in 1:length(ta)){
		thisTa <- x[which(x$species==ta[i]), ]
		# omit missing values
		ra <-range(thisTa$decimalLatitude, na.rm=TRUE) 
		res[i] <- area(zone(ra), metric="prop")
	}

	return(res)
}

## Complete dataset
expect_silent(za <- zonearea(pinna, long="decimalLongitude", lat="decimalLatitude",tax="species"))
expect_true(inherits(za, "numeric"))
expect_true(is.null(dim(za)))
expect_equal(za, manualEstimate(x=pinna))

## With missing values - first
naFirst <- pinna
naFirst[1:10, "decimalLatitude"] <- NA
expect_silent(zaFirst <- zonearea(naFirst, long="decimalLongitude", lat="decimalLatitude", tax="species"))
expect_equal(manualEstimate(x=naFirst), zaFirst)

## With missing values - second
naSecond <- pinna
naSecond[11:20, "decimalLatitude"] <- NA
expect_silent(zaSecond <- zonearea(naSecond, long="decimalLongitude", lat="decimalLatitude", tax="species"))
expect_equal(manualEstimate(naSecond), zaSecond)

## With missing values - last
naLast <- pinna
naLast[nrow(pinna), "decimalLatitude"] <- NA
expect_silent(zaLast <- zonearea(naLast, long="decimalLongitude", lat="decimalLatitude", tax="species"))
expect_equal(manualEstimate(naLast), zaLast)

## Singular data in some
naSingle <- pinna[1,]
expect_silent(zaSingle <- zonearea(naSingle, long="decimalLongitude", lat="decimalLatitude", tax="species"))
expect_equal(manualEstimate(naSingle), zaSingle)
expect_equivalent(0L, zaSingle)

# 0-length
naZero <- pinna[0,]
expect_silent(zaZero <- zonearea(naZero, long="decimalLongitude", lat="decimalLatitude", tax="species"))
expect_equal(zaZero, logical())

## Duplicates=TRUE
expect_silent(zonearea(pinna, long="decimalLongitude", lat="decimalLatitude", tax="species", duplicates=TRUE))

## Missing in taxon name 
missTax <- pinna
missTax$species[missTax$species=="Pinna rotundata"] <- NA
expect_silent(zaMissTax <- zonearea(missTax, long="decimalLongitude", lat="decimalLatitude", tax="species"))
expect_equal(length(zaMissTax)+1, length(za))
expect_equal(zaMissTax, za[names(za)!="Pinna rotundata"])

missTaxOne <- pinna
missTaxOne$species[1] <- NA
expect_silent(zaMissTaxOne <- zonearea(missTaxOne, long="decimalLongitude", lat="decimalLatitude", tax="species"))
expect_equal(length(zaMissTaxOne), length(za))
 
## Plotting
p <- dev.cur()
while(p!=1){
	dev.off()
	p <- dev.cur()
}

expect_warning(zaPlot <- zonearea(pinna, long="decimalLongitude", lat="decimalLatitude", tax="species", plot=TRUE))
expect_equal(zaPlot, za)


# normal plotting
plot(NULL, xlim=c(-180, 180), ylim=c(-90, 90))
expect_warning(zaPlot <- zonearea(pinna, long="decimalLongitude", lat="decimalLatitude", tax="species", plot=TRUE))


#-------------------------------------------------------------------------------
# Full output/tracability 
#-------------------------------------------------------------------------------

## Complete dataset
expect_silent(zaFull <- zonearea(pinna, long="decimalLongitude", lat="decimalLatitude", tax="species", full=TRUE))
expect_true(inherits(zaFull, "array"))
expect_equal(names(zaFull), names(za)) # data for same taxa
expect_equal(za, sapply(zaFull, function(b) area(b$zone, metric="prop"))) # results can be recreated 

## With missing values - first
expect_silent(zaFullFirst <- zonearea(naFirst, long="decimalLongitude", lat="decimalLatitude", tax="species", full=TRUE))
expect_equal(names(zaFullFirst), names(zaFirst)) # data for same taxa
expect_equal(zaFirst, sapply(zaFullFirst, function(b) area(b$zone, metric="prop"))) # results can be recreated 

## With missing values - second
expect_silent(zaFullSecond <- zonearea(naSecond, long="decimalLongitude", lat="decimalLatitude",tax="species", full=TRUE))
expect_equal(names(zaFullSecond), names(zaSecond)) # data for same taxa
expect_equal(zaSecond, sapply(zaFullSecond, function(b) area(b$zone, metric="prop"))) # results can be recreated 

## With missing values - last
expect_silent(zaFullLast <- zonearea(naLast, long="decimalLongitude", lat="decimalLatitude", tax="species", full=TRUE))
expect_equal(names(zaFullLast), names(zaLast)) # data for same taxa
expect_equal(zaLast, sapply(zaFullLast, function(b) area(b$zone, metric="prop"))) # results can be recreated 

## 0-length data 
expect_silent(zaZero <- zonearea(naZero, long="decimalLongitude", lat="decimalLatitude", tax="species", full=TRUE))
expect_equal(length(zaZero), 0L)

## Singular data
expect_silent(zaSingle <- zonearea(naSingle, long="decimalLongitude", lat="decimalLatitude", tax="species", full=TRUE))
expect_equal(length(zaSingle), 1L)
expect_equal(zaSingle[[1]]$estimate, 0L)
expect_equal(zaSingle[[1]]$estimate, area(zaSingle[[1]]$zone, metric="prop"))

## Plotting
p <- dev.cur()
while(p!=1){
	dev.off()
	p <- dev.cur()
}
expect_warning(zaPlotFull <- zonearea(pinna, long="decimalLongitude", lat="decimalLatitude", tax="species", plot=TRUE, full=TRUE))
expect_equal(zaPlotFull, zaFull)


# normal plotting
plot(NULL, xlim=c(-180, 180), ylim=c(-90, 90))
expect_warning(zaPlot <- zonearea(pinna, long="decimalLongitude", lat="decimalLatitude", tax="species", plot=TRUE))

#-------------------------------------------------------------------------------
# Wrong argumnets, appropriate defaults, plotting
#-------------------------------------------------------------------------------

expect_error(zonearea(pinna, long="decimalLongitude", lat="decimalLatitude",  tax="wrong", full=TRUE))


#-------------------------------------------------------------------------------
# NOn-listarray type return
#-------------------------------------------------------------------------------
manualMatrix <- function(x, met="prop"){
	# create contiainer
	ta <-levels(factor(x$species))
	res <- matrix(NA, ncol=3, nrow=length(ta))
	rownames(res) <- ta
	colnames(res) <-c("estimate", "south", "north")

	# for loop to make sure!
	for(i in 1:length(ta)){
		thisTa <- x[which(x$species==ta[i]), ]
		# omit missing values
		res[i,2:3] <- range(thisTa$decimalLatitude, na.rm=TRUE)
		res[i,1] <- area(zone(res[i,2:3]), metric=met)

	}

	return(res)
}


# Full
expect_silent(zaFullMat <- zonearea(pinna, long="decimalLongitude", lat="decimalLatitude", tax="species", full=TRUE, listarray=FALSE))
expect_true(inherits(zaFullMat, "matrix"))
expect_true(all(zaFullMat[,1]==apply(zaFullMat[,2:3], 1, function(x) area(zone(x), metric="prop"))))
expect_equal(zaFullMat, manualMatrix(pinna))

## With missing values - last
expect_silent(zaFullLastMat <- zonearea(naLast, long="decimalLongitude", lat="decimalLatitude", tax="species", full=TRUE, listarray=FALSE))
expect_true(inherits(zaFullLastMat, "matrix"))
expect_equal(zaFullLastMat, manualMatrix(naLast))

## 0-length data 
expect_silent(zaZeroMat <- zonearea(naZero, long="decimalLongitude", lat="decimalLatitude", tax="species", full=TRUE, listarray=FALSE))
expect_true(inherits(zaZeroMat, "matrix"))
expect_equal(nrow(zaZeroMat), 0L)

## Singular data
expect_silent(zaSingleMat <- zonearea(naSingle, long="decimalLongitude", lat="decimalLatitude", tax="species", full=TRUE, listarray=FALSE))
expect_true(inherits(zaSingleMat, "matrix"))
expect_equal(nrow(zaSingleMat), 1L)
expect_equal(zaSingleMat[1], area(zone(c(zaSingleMat[3], zaSingleMat[2])), metric="prop"))


# different metric!
expect_silent(zaFullMatAR <- zonearea(pinna, long="decimalLongitude", lat="decimalLatitude", tax="species", full=TRUE, listarray=FALSE, metric="area"))
expect_true(inherits(zaFullMatAR, "matrix"))
expect_true(all(zaFullMatAR[,1]==apply(zaFullMatAR[,2:3], 1, function(x) area(zone(x), metric="area"))))
expect_equal(zaFullMatAR, manualMatrix(pinna, met="area"))
################################################################################
# 2. sf data with tax 
################################################################################
