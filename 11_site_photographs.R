# MAGDES | Supplementary Figure S1: examples of study sites
# Five original photographs, 2 + 2 + 1 panels, labelled A-E.
# Save this script as UTF-8 so Czech filenames remain intact.

# install.packages("magick")  # Uncomment for first use.
library(magick)

# Select the folder containing the five JPG files (Windows).
photo_dir <- choose.dir(caption = "Select the folder with the five photographs")
if (is.na(photo_dir) || !dir.exists(photo_dir)) {
  stop("No valid photo folder selected.")
}
# Alternative (e.g. macOS/Linux): replace the choose.dir line with
# photo_dir <- "C:/Users/YourName/Documents/MAGDES/photos"

files <- c(
  A = "HODONÍN NÁDRAŽÍ.jpg",
  B = "ČB KASÁRNY.jpg",
  C = "BRNO ČD.jpg",
  D = "BRNO ČERVENÝ MLÝN.jpg",
  E = "ČB STROMOVKA.jpg"
)

paths <- file.path(photo_dir, unname(files))
if (any(!file.exists(paths))) {
  stop("Files not found: ", paste(files[!file.exists(paths)], collapse = "; "))
}

# Panel size (4:3, pixels); the full figure is about 166 mm wide at 600 dpi.
w <- 1920L
h <- 1440L
gap <- 40L
margin <- 30L

# TRUE: centered crop to a common 4:3 aspect ratio.
# FALSE: show whole photographs without cropping; white padding as needed.
crop_to_fit <- TRUE

make_panel <- function(path, label) {
  img <- image_orient(image_read(path)[1])
  img <- image_convert(img, colorspace = "sRGB")
  geometry <- paste0(w, "x", h)
  if (crop_to_fit) {
    img <- image_resize(img, paste0(geometry, "^"))
  } else {
    img <- image_resize(img, geometry)
  }
  img <- image_extent(img, geometry, gravity = "center", color = "white")
  img <- image_repage(img)

  # Separate white label badge ensures consistent text size for all photos.
  badge <- image_blank(112, 112, color = "white")
  badge <- image_annotate(
    badge, label, gravity = "center",
    color = "black", size = 72, font = "sans", weight = 700
  )
  image_composite(img, badge, operator = "over", offset = "+24+24")
}

panels <- Map(make_panel, paths, names(files))
names(panels) <- names(files)

#  A B
#  C D
#   E (centred)
total_w <- 2L * w + gap + 2L * margin
total_h <- 3L * h + 2L * gap + 2L * margin
canvas <- image_blank(total_w, total_h, color = "white")

x <- c(margin, margin + w + gap, margin, margin + w + gap,
       (total_w - w) %/% 2L)
y <- c(margin, margin, margin + h + gap, margin + h + gap,
       margin + 2L * (h + gap))

for (i in seq_along(panels)) {
  canvas <- image_composite(canvas, panels[[i]], operator = "over",
                            offset = sprintf("+%d+%d", x[i], y[i]))
}

# Preview
print(canvas)

# Export beside the source photographs, in a separate folder.
out_dir <- file.path(photo_dir, "output")
dir.create(out_dir, showWarnings = FALSE)
image_write(canvas, path = file.path(out_dir, "Figure_S1_site_photographs.tiff"),
            format = "tiff", density = "600x600", compression = "LZW")
image_write(canvas, path = file.path(out_dir, "Figure_S1_site_photographs.png"),
            format = "png", density = "600x600")

message("Saved to: ", out_dir)
print(image_info(canvas))

# Caption:
# Figure S1. Examples of urban green spaces surveyed in the study,
# illustrating variation in vegetation structure, management and urban
# context: (A) Vítkovice Steel, Ostrava; (B) Kasárny, České Budějovice;
# (C) ČD, Brno; (D) Červený mlýn, Brno; and (E) Stromovka,
# České Budějovice. Site A was excluded from the primary statistical analyses.
