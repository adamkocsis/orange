#' Define a zone of a distribution
#'
#' @param x Either a 2D numeric \code{matrix} with two columns: longitudes and latitudes, a \code{data.frame} with the same information.
#' @param long \code{character}, column name of the longitudes.
#' @param tax \code{character}, used only in the \code{data.frame} method. Column name of groups (e.g. taxa) that allows the iteration of the method for multiple groups.
#' @param duplicates \code{logical}, should identical coordinates be included in the calculation (default is \code{FALSE})
#' @param q \code{numeric}, a value between 0 and 1, the quantile. Currently only \code{q=1} is implemented.
#' @param plot Logical, should the result be plotted? Will plot over active plot (as in \code{add=TRUE}), if here is any.
#' @param plot.args List arguments passed to the plotting function: \code{points}.
#' @param full \code{logical}, should only the estimate (\code{FALSE}) be returned, or additional data as well?(\code{TRUE}).
#' @param ... Arguments passed to class-specific methods.
#' @return A zone-class object, with a simple numeric vector. 
#' @rdname zonex
#' @export
#' @examples
#' # 1. Records
setGeneric(
	name="zone",
#	package="orange",
	def=function(x, ...){
		standardGeneric("zone")
	}
)

#' @rdname zone
setMethod(
	"zone",	
	signature=c(x="matrix"),
#	package="orange",
	def=function(x, lat=NULL, plot=FALSE, q=1){
		if(q!=1) stop("Not yet!")
		if(plot) stop("Not yet!")
		if(nrow(x)==0) {
			zb <- c(NA, NA)
		}else{

			if(!is.null(long)) x <- x[,c(lat), drop=FALSE]
			# subtract the longitude
			north<- max(x[,1], na.rm=TRUE)
			south<- min(x[,1], na.rm=TRUE)
			# the zonebox
			zb <- c(south, north)
		}

		names(zb) <- c("south", "north")
		class(zb) <- "zone"
		return(zb)
	}
)

#' @rdname zone
setMethod(
	"zone",	
	signature=c(x="data.frame"),
	def = function(x, long="long", lat="lat", tax=NULL, ...){
		# no taxon iteration
		if(is.null(tax)){
			x <- as.matrix(x[, c(long, lat)])
			# use matrix method here
			res <- zone(x, ...)

		}else{
			stop("Not yet!")

		}

		return(res)
	}
)

