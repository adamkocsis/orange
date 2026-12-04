# Occupancy tests
# x: points, s: icosa, iterated with tax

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
expect_silent(lrAll <- latrange(pinna, long="decimalLongitude", lat="decimalLatitude"))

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
		res[i] <- diff(range(thisTa$decimalLatitude, na.rm=TRUE))
	}

	return(res)
}

## Complete dataset
expect_silent(lr <- latrange(pinna, long="decimalLongitude", lat="decimalLatitude",tax="species"))
expect_true(inherits(lr, "numeric"))
expect_true(is.null(dim(lr)))
expect_equal(lr, manualEstimate(x=pinna))

## With missing values - first
naFirst <- pinna
naFirst[1:10, "decimalLatitude"] <- NA
expect_silent(lrFirst <- latrange(naFirst, long="decimalLongitude", lat="decimalLatitude", tax="species"))
expect_equal(manualEstimate(x=naFirst), lrFirst)

## With missing values - second
naSecond <- pinna
naSecond[11:20, "decimalLatitude"] <- NA
expect_silent(lrSecond <- latrange(naSecond, long="decimalLongitude", lat="decimalLatitude", tax="species"))
expect_equal(manualEstimate(naSecond), lrSecond)

## With missing values - last
naLast <- pinna
naLast[nrow(pinna), "decimalLatitude"] <- NA
expect_silent(lrLast <- latrange(naLast, long="decimalLongitude", lat="decimalLatitude", tax="species"))
expect_equal(manualEstimate(naLast), lrLast)

## Singular data in some
naSingle <- pinna[1,]
expect_silent(lrSingle <- latrange(naSingle, long="decimalLongitude", lat="decimalLatitude", tax="species"))
expect_equal(manualEstimate(naSingle), lrSingle)
expect_equivalent(0L, lrSingle)

# 0-length
naZero <- pinna[0,]
expect_silent(lrZero <- latrange(naZero, long="decimalLongitude", lat="decimalLatitude", tax="species"))
expect_equal(lrZero, logical())

## Duplicates=TRUE
expect_silent(latrange(pinna, long="decimalLongitude", lat="decimalLatitude", tax="species", duplicates=TRUE))

## Missing in taxon name 
missTax <- pinna
missTax$species[missTax$species=="Pinna rotundata"] <- NA
expect_silent(lrMissTax <- latrange(missTax, long="decimalLongitude", lat="decimalLatitude", tax="species"))
expect_equal(length(lrMissTax)+1, length(lr))
expect_equal(lrMissTax, lr[names(lr)!="Pinna rotundata"])

missTaxOne <- pinna
missTaxOne$species[1] <- NA
expect_silent(lrMissTaxOne <- latrange(missTaxOne, long="decimalLongitude", lat="decimalLatitude", tax="species"))
expect_equal(length(lrMissTaxOne), length(lr))
 
## Plotting
p <- dev.cur()
while(p!=1){
	dev.off()
	p <- dev.cur()
}

expect_warning(lrPlot <- latrange(pinna, long="decimalLongitude", lat="decimalLatitude", tax="species", plot=TRUE))
expect_equal(lrPlot, lr)


# normal plotting
plot(NULL, xlim=c(-180, 180), ylim=c(-90, 90))
expect_warning(lrPlot <- latrange(pinna, long="decimalLongitude", lat="decimalLatitude", tax="species", plot=TRUE))


#-------------------------------------------------------------------------------
# Full output/tracability 
#-------------------------------------------------------------------------------

## Complete dataset
expect_silent(lrFull <- latrange(pinna, long="decimalLongitude", lat="decimalLatitude", tax="species", full=TRUE))
expect_true(inherits(lrFull, "array"))
expect_equal(names(lrFull), names(lr)) # data for same taxa
expect_equal(lr, sapply(lrFull, function(b) as.numeric(diff(b$zone)))) # results can be recreated 

## With missing values - first
expect_silent(lrFullFirst <- latrange(naFirst, long="decimalLongitude", lat="decimalLatitude", tax="species", full=TRUE))
expect_equal(names(lrFullFirst), names(lrFirst)) # data for same taxa
expect_equal(lrFirst, sapply(lrFullFirst, function(b) as.numeric(diff(b$zone)))) # results can be recreated 

## With missing values - second
expect_silent(lrFullSecond <- latrange(naSecond, long="decimalLongitude", lat="decimalLatitude",tax="species", full=TRUE))
expect_equal(names(lrFullSecond), names(lrSecond)) # data for same taxa
expect_equal(lrSecond, sapply(lrFullSecond, function(b) as.numeric(diff(b$zone)))) # results can be recreated 

## With missing values - last
expect_silent(lrFullLast <- latrange(naLast, long="decimalLongitude", lat="decimalLatitude", tax="species", full=TRUE))
expect_equal(names(lrFullLast), names(lrLast)) # data for same taxa
expect_equal(lrLast, sapply(lrFullLast, function(b) as.numeric(diff(b$zone)))) # results can be recreated 

## 0-length data 
expect_silent(lrZero <- latrange(naZero, long="decimalLongitude", lat="decimalLatitude", tax="species", full=TRUE))
expect_equal(length(lrZero), 0L)

## Singular data
expect_silent(lrSingle <- latrange(naSingle, long="decimalLongitude", lat="decimalLatitude", tax="species", full=TRUE))
expect_equal(length(lrSingle), 1L)
expect_equal(lrSingle[[1]]$estimate, 0L)
expect_equal(lrSingle[[1]]$estimate, as.numeric(diff(range(lrSingle[[1]]$zone))))

## Plotting
p <- dev.cur()
while(p!=1){
	dev.off()
	p <- dev.cur()
}
expect_warning(lrPlotFull <- latrange(pinna, long="decimalLongitude", lat="decimalLatitude", tax="species", plot=TRUE, full=TRUE))
expect_equal(lrPlotFull, lrFull)


# normal plotting
plot(NULL, xlim=c(-180, 180), ylim=c(-90, 90))
expect_warning(lrPlot <- latrange(pinna, long="decimalLongitude", lat="decimalLatitude", tax="species", plot=TRUE))

#-------------------------------------------------------------------------------
# Wrong argumnets, appropriate defaults, plotting
#-------------------------------------------------------------------------------

expect_error(latrange(pinna, long="decimalLongitude", lat="decimalLatitude",  tax="wrong", full=TRUE))


#-------------------------------------------------------------------------------
# NOn-listarray type return
#-------------------------------------------------------------------------------
manualMatrix <- function(x){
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
		res[i,1] <- diff(res[i,2:3])

	}

	return(res)
}


# Full
expect_silent(lrFullMat <- latrange(pinna, long="decimalLongitude", lat="decimalLatitude", tax="species", full=TRUE, listarray=FALSE))
expect_true(inherits(lrFullMat, "matrix"))
expect_true(all(lrFullMat[,1]==apply(lrFullMat[,2:3], 1, diff)))
expect_equal(lrFullMat, manualMatrix(pinna))

## With missing values - last
expect_silent(lrFullLastMat <- latrange(naLast, long="decimalLongitude", lat="decimalLatitude", tax="species", full=TRUE, listarray=FALSE))
expect_true(inherits(lrFullLastMat, "matrix"))
expect_equal(lrFullLastMat, manualMatrix(naLast))

## 0-length data 
expect_silent(lrZeroMat <- latrange(naZero, long="decimalLongitude", lat="decimalLatitude", tax="species", full=TRUE, listarray=FALSE))
expect_true(inherits(lrZeroMat, "matrix"))
expect_equal(nrow(lrZeroMat), 0L)

## Singular data
expect_silent(lrSingleMat <- latrange(naSingle, long="decimalLongitude", lat="decimalLatitude", tax="species", full=TRUE, listarray=FALSE))
expect_true(inherits(lrSingleMat, "matrix"))
expect_equal(nrow(lrSingleMat), 1L)
expect_equal(lrSingleMat[1], lrSingleMat[3]-lrSingleMat[2])


################################################################################
# 2. sf data with tax 
################################################################################
