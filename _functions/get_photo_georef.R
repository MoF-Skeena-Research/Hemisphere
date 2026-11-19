get_photo_georef <- function(image_file){
  
  exif <- tryCatch(
    exifr::read_exif(
      image_file,
      tags = c(
        "GPSLatitude",
        "GPSLatitudeRef",
        "GPSLongitude",
        "GPSLongitudeRef",
        "GPSAltitude"
      )
    ),
    error = function(e) NULL
  )
  
  out <- list(
    latitude  = NA_real_,
    longitude = NA_real_,
    elevation = NA_real_
  )
  
  if(is.null(exif) || nrow(exif) == 0)
    return(out)
  
  if("GPSLatitude" %in% names(exif))
    out$latitude <- exif$GPSLatitude[1]
  
  if("GPSLongitude" %in% names(exif))
    out$longitude <- exif$GPSLongitude[1]
  
  if("GPSAltitude" %in% names(exif))
    out$elevation <- exif$GPSAltitude[1]
  
  if(
    "GPSLatitudeRef" %in% names(exif) &&
    !is.na(out$latitude)
  ){
    if(exif$GPSLatitudeRef[1] == "S")
      out$latitude <- -out$latitude
  }
  
  if(
    "GPSLongitudeRef" %in% names(exif) &&
    !is.na(out$longitude)
  ){
    if(exif$GPSLongitudeRef[1] == "W")
      out$longitude <- -out$longitude
  }
  
  out
}

#xx <- get_photo_georef("./canopy_photos/standardized_hemi/BB_FdMR2_hemi_masked.png")
