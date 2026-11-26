# Occupancy tests
# x: points, s: icosa, iterated with tax

# Setup
library(tinytest)
suppressPackageStartupMessages(library(orange))

# setup
data(pinna)

# mke a hexagrid
suppressMessages(hex <- hexagrid(deg=2, sf=TRUE))

################################################################################
# 1. Data.frame with tax 
################################################################################

#-------------------------------------------------------------------------------
# With tax=NULL - wrong argumentation 
#-------------------------------------------------------------------------------
expect_silent(mstAll <- mstlength(pinna,
	long="decimalLongitude", lat="decimalLatitude", s=hex))

#-------------------------------------------------------------------------------
# Estimate only
#-------------------------------------------------------------------------------

# function to calculate - as different as possilbe..
manualEstimate <- function(x, s, full=FALSE){

	x <- x[!is.na(x$decimalLongitude) & !is.na(x$decimalLatitude),]
	ta <-levels(factor(x$species))
	res <- rep(NA, length(ta))
	names(res) <- ta
	# centers of the grid
	cents <- icosa::centers(s)
	for( i in 1:length(ta)){
		# subset of the species
		subd <- x[which(x$species==ta[i]), ]
		# refer to basic MST
		subd$cell <- locate(s, subd[, c("decimalLongitude", "decimalLatitude")])
		subd <- cbind(subd, cents[subd$cell,, drop=FALSE ])
		res[i] <- mstlength(subd, long="long", lat="lat", s=s)

	}

	return(res)
}

## Complete dataset
expect_silent(mst <- mstlength(pinna, s=hex, long="decimalLongitude", lat="decimalLatitude",tax="species"))
expect_true(inherits(mst, "numeric"))
expect_true(is.null(dim(mst)))
expect_equal(mst, manualEstimate(x=pinna, s=hex))

## With missing values - first
naFirst <- pinna
naFirst[1:10, "decimalLongitude"] <- NA
expect_silent(mstFirst <- mstlength(naFirst, s=hex, long="decimalLongitude", lat="decimalLatitude", tax="species"))
expect_equal(manualEstimate(x=naFirst, s=hex), mstFirst)

## With missing values - second
naSecond <- pinna
naSecond[11:20, "decimalLatitude"] <- NA
expect_silent(mstSecond <- mstlength(naSecond, s=hex, long="decimalLongitude", lat="decimalLatitude", tax="species"))
expect_equal(manualEstimate(naSecond, s=hex), mstSecond)

## With missing values - last
naLast <- pinna
naLast[nrow(pinna), "decimalLongitude"] <- NA
expect_silent(mstLast <- mstlength(naLast, s=hex, long="decimalLongitude", lat="decimalLatitude", tax="species"))
expect_equal(manualEstimate(naLast, s=hex), mstLast)

## Singular data in some
naSingle <- pinna[1,]
expect_silent(mstSingle <- mstlength(naSingle, s=hex, long="decimalLongitude", lat="decimalLatitude", tax="species"))
expect_equal(manualEstimate(naSingle, s=hex), mstSingle)
expect_equivalent(0L, mstSingle)

# 0-length
naZero <- pinna[0,]
expect_silent(mstZero <- mstlength(naZero, s=hex, long="decimalLongitude", lat="decimalLatitude", tax="species"))
expect_equal(mstZero, numeric())

## Duplicates=TRUE
expect_error(mstlength(pinna, s=hex, long="decimalLongitude", lat="decimalLatitude", tax="species", duplicates=TRUE))
## Missing in taxon name 
missTax <- pinna
missTax$species[missTax$species=="Pinna rotundata"] <- NA
expect_silent(mstMissTax <- mstlength(missTax, s=hex, long="decimalLongitude", lat="decimalLatitude", tax="species"))
expect_equal(length(mstMissTax)+1, length(mst))
expect_equal(mstMissTax, mst[names(mst)!="Pinna rotundata"])

missTaxOne <- pinna
missTaxOne$species[1] <- NA
expect_silent(mstMissTaxOne <- mstlength(missTaxOne, s=hex, long="decimalLongitude", lat="decimalLatitude", tax="species"))
expect_equal(length(mstMissTaxOne), length(mst))
 
## Plotting - not yet!
expect_warning(mstPlot <- mstlength(pinna, s=hex, long="decimalLongitude", lat="decimalLatitude", tax="species", plot=TRUE))
expect_equal(mstPlot, mst)


## # normal plotting
## plot(NULL, xlim=c(-180, 180), ylim=c(-90, 90))
## expect_silent(occPlot <- occupancy(pinna, s=hex, long="decimalLongitude", lat="decimalLatitude", tax="species", plot=TRUE))


## #-------------------------------------------------------------------------------
## # Full output/tracability 
## #-------------------------------------------------------------------------------

expect_error(mstFull <- mstlength(pinna, s=hex, long="decimalLongitude", lat="decimalLatitude", tax="species", full=TRUE))
## ## Complete dataset
## expect_silent(mstFull <- mstlength(pinna, s=hex, long="decimalLongitude", lat="decimalLatitude", tax="species", full=TRUE))
## expect_true(inherits(occFull, "array"))
## expect_equal(names(occFull), names(occ)) # data for same taxa
## expect_equal(occ, sapply(occFull, function(b) length(b$occupied))) # results can be recreated 

## ## With missing values - first
## expect_silent(occFullFirst <- occupancy(naFirst, s=hex, long="decimalLongitude", lat="decimalLatitude", tax="species", full=TRUE))
## expect_equal(names(occFullFirst), names(occFirst)) # data for same taxa
## expect_equal(occFirst, sapply(occFullFirst, function(b) length(b$occupied))) # results can be recreated 

## ## With missing values - second
## expect_silent(occFullSecond <- occupancy(naSecond, s=hex, long="decimalLongitude", lat="decimalLatitude",tax="species", full=TRUE))
## expect_equal(names(occFullSecond), names(occSecond)) # data for same taxa
## expect_equal(occSecond, sapply(occFullSecond, function(b) length(b$occupied))) # results can be recreated 

## ## With missing values - last
## expect_silent(occFullLast <- occupancy(naLast, s=hex, long="decimalLongitude", lat="decimalLatitude", tax="species", full=TRUE))
## expect_equal(names(occFullLast), names(occLast)) # data for same taxa
## expect_equal(occLast, sapply(occFullLast, function(b) length(b$occupied))) # results can be recreated 

## ## 0-length data 
## expect_silent(occZero <- occupancy(naZero, s=hex, long="decimalLongitude", lat="decimalLatitude", tax="species", full=TRUE))
## expect_equal(length(occZero), 0L)

## ## Singular data
## expect_silent(occSingle <- occupancy(naSingle, s=hex, long="decimalLongitude", lat="decimalLatitude", tax="species", full=TRUE))
## expect_equal(length(occSingle), 1L)
## expect_equal(occSingle[[1]]$estimate, 1L)
## expect_equal(occSingle[[1]]$estimate, length(occSingle[[1]]$occupied))

## ## Plotting
## p <- dev.cur()
## while(p!=1){
## 	dev.off()
## 	p <- dev.cur()
## }
## expect_silent(occPlotFull <- occupancy(pinna, s=hex, long="decimalLongitude", lat="decimalLatitude", tax="species", plot=TRUE, full=TRUE))
## expect_equal(occPlotFull, occFull)


## # normal plotting
## plot(NULL, xlim=c(-180, 180), ylim=c(-90, 90))
## expect_silent(occPlot <- occupancy(pinna, s=hex, long="decimalLongitude", lat="decimalLatitude", tax="species", plot=TRUE))

## #-------------------------------------------------------------------------------
## # Wrong argumnets, appropriate defaults, plotting
## #-------------------------------------------------------------------------------

expect_error(mstlength(pinna, s=hex, long="decimalLongitude", lat="decimalLatitude",  tax="wrong", full=TRUE))

## ################################################################################
## # 2. sf data with tax 
## ################################################################################
