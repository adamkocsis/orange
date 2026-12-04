################################################################################
# 1. De facto constructors for zones (S3)
################################################################################

#' Define a zone of a distribution
#'
#' @param x Either a two-value numeric vector (latitude bounds), a 2D numeric \code{matrix} with two columns: longitudes and latitudes, a \code{data.frame} with the same information.
#' @param lat \code{character}, column name of the latitutdes.
#' @param long \code{character}, column name of the longitudes. Not used, kept here for interface standardization.
#' @param tax \code{character}, used only in the \code{data.frame} method. Column name of groups (e.g. taxa) that allows the iteration of the method for multiple groups.
#' @param duplicates \code{logical}, should identical coordinates be included in the calculation (default is \code{FALSE})
#' @param q \code{numeric}, a value between 0 and 1, the quantile. Currently only \code{q=1} is implemented.
#' @param plot Logical, should the result be plotted? Will plot over active plot (as in \code{add=TRUE}), if here is any.
#' @param plot.args List arguments passed to the plotting function: \code{points}.
#' @param full \code{logical}, should only the estimate (\code{FALSE}) be returned, or additional data as well?(\code{TRUE}).
#' @param ... Arguments passed to class-specific methods.
#' @return A zone-class object, with a simple numeric vector. 
#' @rdname zone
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
	signature=c(x="numeric"),
	def=function(x){
		if(length(x)!=2) stop("Provide a single southern and northern latitude.")
		if(all(is.na(x))){
			zb <- c(NA, NA)
		} else{
			if(any(x< -90) | any(x> 90)) stop("Provide valid latitudes for the zone's boundaries.")
			zb <- range(x)
		}
		names(zb) <- c("south", "north")
		class(zb) <- "zone"
		return(zb)
	}
)


#' @rdname zone
setMethod(
	"zone",	
	signature=c(x="matrix"),
#	package="orange",
	def=function(x, lat=NULL, long=NULL, plot=FALSE, q=1){
		if(q!=1) stop("Not yet!")
		if(plot) stop("Not yet!")
		if(nrow(x)==0) {
			zb <- c(NA, NA)
		}else{

			if(!is.null(lat)){
				x <- x[,c(lat), drop=FALSE]
			}else{
				x <- x[,2, drop=FALSE]
			}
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
	def = function(x, lat="lat", long=NULL, ...){
		# no taxon iteration
		x <- as.matrix(x[, c(lat), drop=FALSE])
		# use matrix method here
		res <- zone(x, lat=lat, ...)
		return(res)
	}
)


################################################################################
# 2. Methods of the zone class follow. 
################################################################################

#' Calculate area of various geometries
#'
#' @param x The geometry object.
#' @param metric \code{character} What metric should be used for area of the hull? \code{area} returns the values in square of the unit of \code{sphererad} (defaults to square km),
#' \code{prop} returns the area as a proportion of the sphere, \code{count} returns the area as the number of components it occupies in \code{s}, when applicable.
#' @param sphererad \code{numeric} The radius of the sphere used in the calculations, defaults to the authalic radius of Earth in km (6370.997).
#' @rdname area
#' @export area
#' @examples
#' # define a zone and calculat its area
#' tropics<- zone(c(-30, 30))
#' area(tropics, metric="prop")
setMethod(
	"area",
	signature=c(x="zone"),
	def=function(x, metric="area", sphererad=authRadius){

		south <- x['south']
		north <- x['north']
		if(!is.na(south) & !is.na(north)){
			if(north<south) stop("No way!")

			# both positive exclusively northern hemispehre
			if(north>0 & south>=0){
				res <- CapArea(south)- CapArea(north)
			}

			# both hemispheres - need to add up
			if(north>0 & south <0){
				northern <- 0.5 - CapArea(north)
				southern <- 0.5 - CapArea(-south)
				res <- northern + southern

			}

			if(north<=0 & south <=0){
				res <- CapArea(-north) - CapArea(-south)
			}
			names(res) <-NULL
			if(metric=="prop"){
				return(res)
			}
			if(metric=="area"){
				res <- 4 * pi * sphererad^2*res
				return(res)

			}
		}else{
			return(NA)
		}
	}
)

#' @rdname plot
setMethod(
	"plot",
	signature=c(x="zone"),
	def=function(x){
		message("Plot-method of area.")
	}
)
