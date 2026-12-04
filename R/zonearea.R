################################################################################
# Zonearea 
################################################################################

qTest <- FALSE

#' Calculate areas of zones (Latitudinal bands) 
#'
#' @param x Either a 2D numeric \code{matrix} with two columns: longitudes and latitudes, a \code{data.frame} with the same information.
#' @param long \code{character}, column name of the longitudes. (Not actually used, included for input consistency)
#' @param lat \code{character}, column name of the latitudes.
#' @param tax \code{character}, used only in the \code{data.frame} method. Column name of groups (e.g. taxa) that allows the iteration of the method for multiple groups.
#' @param duplicates \code{logical}, should identical coordinates be included in the calculation (default is \code{FALSE})
#' @param q \code{numeric}, a value between 0 and 1, the quantile.
#' @param plot Logical, should the result be plotted? Will plot over active plot (as in \code{add=TRUE}), if here is any.
#' @param plot.args List arguments passed to the plotting function: \code{points}.
#' @param full \code{logical}, should only the estimate (\code{FALSE}) be returned, or additional data as well?(\code{TRUE}).
#' @param metric \code{character} What metric should be used for area of the hull? \code{"area"} returns the values in square of the unit of \code{"sphererad"},
#' \code{prop} returns the area as a proportion of the sphere (default).
#' @param sphererad \code{numeric} The radius of the sphere used in the calculations, defaults to the authalic radius of Earth in km (6370.997).
#' @param listarray If the full traceable output is required, should this be organized with list-array (native output of tapply).
#' @param ... Arguments passed to class-specific methods.
#' @return Either a single numeric or a list with an estimate and other information. If iterated using `tax`, then either a named vector or list of lists.
#' @rdname zonearea
#' @export
#' @examples
#' # 1. Records
#' data(pinna)
#' # Subset to Pinna nobilis
#' nobilis <- pinna[pinna$species=="Pinna nobilis", ]
#' plot(nobilis[c("decimalLongitude", "decimalLatitude")], pch=16, col="#00BBAA66")
#'
#' # Number of unique coordinate pairs
#' za <- zonearea(nobilis, long="decimalLongitude", lat="decimalLatitude", full=TRUE)
#'
#' abline(h=lr$range, col="darkred", lty=3, lwd=4)
setGeneric(
	name="zonearea",
	package="orange",
	def=function(x, ...){
		standardGeneric("zonearea")
	}
)

#' @rdname zonearea
setMethod(
	"zonearea",
	signature=c(x="zone"),
	def= function(x, metric="prop", sphererad=authRadius){
		return(area(x, metric=metric, sphererad=sphererad))
	}
)

# coordinate pairs
#' @rdname zonearea
setMethod(
	"zonearea",
	signature=c(x="matrix"),
	definition=function(x,long=NULL,lat=NULL, q=1, duplicates=FALSE, plot=FALSE, plot.args=NULL, full=FALSE, metric="prop", sphererad=authRadius){

		if(q!=1 & !qTest) stop("Feature not yet finalized!")
		# if locality is given
		if(!is.null(long) & !is.null(lat)) x <- x[,c(long, lat), drop=FALSE]
		if(!duplicates) x <- unique(x)
		# omit missing
		notMiss <- !is.na(x[,1]) & !is.na(x[,2])
		if(sum(notMiss)!=0){
			x <- x[notMiss, , drop=FALSE]
			# the result
			zo <- zone(x)
		}else{
			zo <- zone(as.numeric(c(NA, NA)))
		}
		if(plot){
			if(is.null(plot.args)) plot.args <- list(col="#BB0000", lty=2, lwd=2)
			arguments <- c(list(h=zo), plot.args)
			# if no plots are open yet, make one!
			if(dev.cur()<=1) plot(x)
			do.call(abline, arguments)
		}
		# a single estimate
		estimate <- area(zo, metric=metric, sphererad=sphererad)
		names(estimate) <- NULL

		# full result vs estimate only
		if(full){
			result <- list(
				estimate=estimate,
				zone=zo
			)
			class(result) <- "orange"
		}else{
			result <- estimate
		}
		return(result)
	}
)

# coordinate pairs
#' @rdname zonearea
setMethod(
	"zonearea",
	signature=c(x="data.frame"),
	definition=function(x,tax=NULL, q=1, long="long", lat="lat", duplicates=FALSE, plot=FALSE, plot.args=NULL, full=FALSE, listarray=TRUE, metric="prop", sphererad=authRadius){

		if(!all(c(long, lat) %in% colnames(x))) stop("The 'long' and 'lat' parameters must be valid column names.")
		x <- x[,c(tax, long, lat)]
		if(!duplicates) x <- unique(x)

		# the result
		if(!is.null(tax)){
			if(plot) warning("Multi-taxon plotting is not yet supported.")
			# iterate with tapply
			res<- tapply(X=x[, c(long,lat)], INDEX=x[,tax], FUN=function(a){
				zonearea(as.matrix(a), duplicates=duplicates, plot=FALSE, plot.args=NULL, q=q, full=full, metric=metric, sphererad=sphererad)
			})
			if(!full){
				resNames <- names(res)
				dim(res) <- NULL
				names(res) <- resNames
			}else{
				# matrix output
				if(!listarray){
					# create a matrix
					resMat <- matrix(NA, ncol=3, nrow=length(res))
					colnames(resMat) <- c("estimate", "south", "north")

					# if there is something to put in there
					if(length(res)>0){
						# go through every taxon
						for(i in 1:length(res)){
							resMat[i,1]<- res[[i]]$estimate
							resMat[i,2:3 ]<- res[[i]]$zone
						}
						rownames(resMat) <- names(res)
					}
					# and overwrite results
					res <- resMat
					

				}
			}

		}else{
			# fall back to matrix method
			res <- zonearea(as.matrix(x), duplicates=duplicates, plot=plot, plot.args=plot.args, q=q, full=full, metric=metric, sphererad=sphererad)
		}

		return(res)
	}
)
