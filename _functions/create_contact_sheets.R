library(magick)

create_contact_sheets <- function(
    original_dir,
    binary_dir,
    output_dir,
    thumb_size = 700,
    sky_threshold = 127) {
  
  dir.create(
    output_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  originals <- list.files(
    original_dir,
    pattern = "\\.(jpg|dng|png)$",
    full.names = TRUE,
    ignore.case = TRUE
  )
  
  # Calculate percentage of white pixels
  calculate_open_sky <- function(img) {
    
    gray <- image_data(
      img,
      channels = "gray"
    )
    
    pixels <- as.integer(gray)
    
    100 * mean(pixels > sky_threshold)
  }
  
  for(original_file in originals) {
    
    image_name <- tools::file_path_sans_ext(
      basename(original_file)
    )
    
    cat("Creating sheet for", image_name, "\n")
    
    binary_files <- list.files(
      binary_dir,
      pattern = "\\.(jpg|jpeg|png|tif|tiff)$",
      recursive = TRUE,
      full.names = TRUE,
      ignore.case = TRUE
    )
    
    # Match binary files to original
    binary_names <- tools::file_path_sans_ext(
      basename(binary_files)
    )
    
    binary_files <- binary_files[
      startsWith(binary_names, paste0(image_name, "_"))
    ]
    
    if(length(binary_files) == 0)
      next
    
    # Original image
    original <- image_read(original_file)
    
    original <- image_resize(
      original,
      paste0(thumb_size, "x", thumb_size, "!")
    )
    
    original <- image_annotate(
      original,
      "ORIGINAL",
      gravity = "north",
      size = 40,
      color = "white",
      boxcolor = "black"
    )
    
    panels <- list(original)
    
    # Binary images
    for(f in sort(binary_files)) {
      
      img <- image_read(f)
      
      # Calculate open sky before resizing
      open_sky <- calculate_open_sky(img)
      
      # Resize for contact sheet
      img <- image_resize(
        img,
        paste0(thumb_size, "x", thumb_size, "!")
      )
      
      # Extract processing settings from filename
      label <- tools::file_path_sans_ext(basename(f))
      
      label <- substring(
        label,
        nchar(image_name) + 2
      )
      
      # Split filename components
      parts <- strsplit(label, "_")[[1]]
      
      # Remove 'masked' component
      parts <- parts[parts != "masked"]
       # Assuming filename order: channel_method_gamma
      channel <- parts[1]
      method  <- parts[2]
      gamma   <- parts[3]
      
      # Create descriptive label
      label <- paste0(
        "Method: ", method,
        "\nChannel: ", channel,
        "\nGamma: ", gamma,
        "\nOpen sky: ", sprintf("%.1f%%", open_sky)
      )
      
      img <- image_annotate(
        img,
        label,
        gravity = "north",
        size = 25,
        color = "white",
        boxcolor = "black"
      )
      
      img <- image_annotate(
        img,
        label,
        gravity = "north",
        size = 25,
        color = "white",
        boxcolor = "black"
      )
      
      panels[[length(panels) + 1]] <- img
    }
    
    n_panels <- length(panels)
    
    cols <- ceiling(sqrt(n_panels))
    rows <- ceiling(n_panels / cols)
    
    sheet <- image_montage(
      do.call(c, panels),
      tile = paste0(cols, "x", rows),
      geometry = paste0(
        thumb_size,
        "x",
        thumb_size,
        "+10+10"
      )
    )
    
    outfile <- file.path(
      output_dir,
      paste0(image_name, "_", method, "_contact_sheet.png")
    )
    
    image_write(
      sheet,
      path = outfile,
      format = "png"
    )
  }
}



# library(magick)
# 
# create_contact_sheets <- function(
#     original_dir,
#     binary_dir,
#     output_dir,
#     thumb_size = 700){
#   
#   dir.create(
#     output_dir,
#     recursive = TRUE,
#     showWarnings = FALSE
#   )
#   
#   originals <- list.files(
#     original_dir,
#     pattern = "\\.(jpg|dng|png)$",
#     full.names = TRUE,
#     ignore.case = TRUE
#   )
#   
#   for(original_file in originals){
#     
#     image_name <- tools::file_path_sans_ext(
#       basename(original_file)
#     )
#     
#     cat("Creating sheet for",
#         image_name,
#         "\n")
#     
#     binary_files <- list.files(
#       binary_dir,
#       pattern = paste0("^", image_name),
#       recursive = TRUE,
#       full.names = TRUE
#     )
#     
#     if(length(binary_files) == 0)
#       next
#     
#     # Original image
#     original <- image_read(original_file)
#     
#     original <- image_resize(
#       original,
#       paste0(thumb_size, "x", thumb_size, "!")
#     )
#     
#     original <- image_annotate(
#       original,
#       "ORIGINAL",
#       gravity = "north",
#       size = 40,
#       color = "white",
#       boxcolor = "black"
#     )
#     
#     panels <- list(original)
#     
#     # Binary images
#     for(f in sort(binary_files)){
#       
#       img <- image_read(f)
#       
#       img <- image_resize(
#         img,
#         paste0(thumb_size, "x", thumb_size, "!")
#       )
#       
#       label <- basename(f)
#       
#       label <- tools::file_path_sans_ext(label)
#       
#       label <- gsub(
#         paste0("^", image_name, "_"),
#         "",
#         label
#       )
#       
#       label <- gsub("_", "\n", label)
#       
#       img <- image_annotate(
#         img,
#         label,
#         gravity = "north",
#         size = 25,
#         color = "white",
#         boxcolor = "black"
#       )
#       
#       panels[[length(panels) + 1]] <- img
#       
#     }
#     
#     n_panels <- length(panels)
#     
#     cols <- ceiling(sqrt(n_panels))
#     rows <- ceiling(n_panels / cols)
#     
#     sheet <- image_montage(
#       do.call(c, panels),
#       tile = paste0(cols, "x", rows),
#       geometry = paste0(
#         thumb_size,
#         "x",
#         thumb_size,
#         "+10+10"
#       )
#     )
#     
#     outfile <- file.path(
#       output_dir,
#       paste0(
#         image_name,
#         "_contact_sheet.png"
#       )
#     )
#     
#     image_write(
#       sheet,
#       path = outfile,
#       format = "png"
#     )
#     
#   }
# }
