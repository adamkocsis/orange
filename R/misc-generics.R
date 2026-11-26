# area calculation
# define generic function depending on whether a package namespace is present

if(requireNamespace("terra", quietly = TRUE)){
	setGeneric("area", def=terra::area)
}else{
	setGeneric(
		name="area",
		def=function(x,...){
			standardGeneric("area")
		}
	)
}
