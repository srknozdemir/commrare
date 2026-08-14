## -----------------------------------------------------------------------------
## Reproduction script
##
##   Estimating Community Rarity-Weighted Richness and Community Rarity
##   based on Generalized Deng Entropy
##
## Running this script reproduces every figure and every numerical result
## reported in the paper. Figures are written to the folder 'figures/'.
##
## Usage
##   setwd("<path to the commrare repository>")
##   source("reproduce_paper.R")
##
## Requires only base R (>= 3.5.0). No packages are needed.
## -----------------------------------------------------------------------------

source(file.path("R", "community_rarity.R"))

if (!dir.exists("figures")) dir.create("figures")

ALPHAS <- c(1e-10, 0.5, 1, 2, 4, 6, 10, 20)

## Figure output settings. Journals typically require 600 dpi for line art;
## TIFF with LZW compression is accepted by Wiley. Set DEVICE to "png" for
## quicker on-screen inspection.
DEVICE <- "tiff"      # "tiff" or "png"
DPI    <- 600
WIDTH  <- 7.5         # inches
HEIGHT <- 4.6         # inches
## Font family for the figures. Times New Roman is registered explicitly
## below, because passing its name to the device alone is not reliable on
## every platform. If it is unavailable the device falls back to its own
## serif face, which is visually equivalent for these figures.
FAMILY <- "TNR"

## The graphics back-end is selected automatically. R offers cairo on Linux
## and Windows, and quartz on macOS; on macOS cairo additionally requires
## XQuartz, which is often absent. The choice is reported at the end of the
## script.
.gfx_type <- local({
  cap <- capabilities()
  if (isTRUE(cap[["aqua"]])) {
    "quartz"                     # macOS, no XQuartz needed
  } else if (isTRUE(cap[["cairo"]])) {
    "cairo"                      # Linux and Windows
  } else {
    warning("Neither quartz nor cairo is available; figures will be written ",
            "as PDF, which is also accepted by most journals.")
    "pdf"
  }
})

local({
  if (.gfx_type == "quartz") {
    ## quartzFont() takes the four faces in order: plain, bold, italic,
    ## bold-italic. Giving the same name four times leaves italic() with no
    ## italic face to use, and the text is drawn upright.
    ok <- try(grDevices::quartzFonts(TNR = grDevices::quartzFont(c(
      "Times New Roman",
      "Times New Roman Bold",
      "Times New Roman Italic",
      "Times New Roman Bold Italic"))), silent = TRUE)
    if (inherits(ok, "try-error")) FAMILY <<- "serif"   # quartz alias for Times
  } else if (.Platform$OS.type == "windows") {
    grDevices::windowsFonts(TNR = grDevices::windowsFont("Times New Roman"))
  } else {
    ## cairo resolves family names, and their faces, through fontconfig
    FAMILY <<- "Times New Roman"
  }
})

open_device <- function(name) {
  if (.gfx_type == "pdf") {
    f <- file.path("figures", paste0(name, ".pdf"))
    grDevices::pdf(f, width = WIDTH, height = HEIGHT, family = "Times")
    graphics::par(family = "Times")
    return(f)
  }
  f <- file.path("figures", paste0(name, ".", DEVICE))
  if (DEVICE == "tiff") {
    ## LZW compression is available under cairo but not under quartz;
    ## the resolution and content of the file are identical either way.
    if (.gfx_type == "quartz") {
      grDevices::tiff(f, width = WIDTH, height = HEIGHT, units = "in",
                      res = DPI, type = "quartz", family = FAMILY)
    } else {
      grDevices::tiff(f, width = WIDTH, height = HEIGHT, units = "in",
                      res = DPI, compression = "lzw", type = .gfx_type,
                      family = FAMILY)
    }
  } else {
    grDevices::png(f, width = WIDTH, height = HEIGHT, units = "in",
                   res = DPI, type = .gfx_type, family = FAMILY)
  }
  graphics::par(family = FAMILY)
  f
}

## Quick check that an italic face is actually available. If plain and
## italic render at the same width the device has no italic face and the
## labels will come out upright; the script says so rather than failing
## silently.
.italic_ok <- function() {
  f <- tempfile(fileext = ".png")
  grDevices::png(f, width = 400, height = 300, type = .gfx_type,
                 family = FAMILY)
  graphics::par(mar = c(0, 0, 0, 0))
  graphics::plot.new()
  w1 <- graphics::strwidth(expression(italic(ISR)), cex = 3)
  w2 <- graphics::strwidth(expression(plain(ISR)), cex = 3)
  grDevices::dev.off(); unlink(f)
  !isTRUE(all.equal(w1, w2))
}

hr <- function(title) {
  cat("\n", strrep("-", 74), "\n", title, "\n", strrep("-", 74), "\n", sep = "")
}


## =============================================================================
## Section 4. Datasets
## =============================================================================

d1 <- example_dataset1()      # 100 species x 100 communities, nested
d2 <- example_dataset2()      # 14 species x 10 communities, irregular
de <- example_ecological()    # 180 species x 107 sampling plots

hr("Section 4. Datasets")

cat("Hypothetical dataset 1: ", nrow(d1), " species x ", ncol(d1),
    " communities\n", sep = "")
cat("  occurrence range   : ", min(rowSums(d1)), "-", max(rowSums(d1)), "\n")
cat("  richness range     : ", min(colSums(d1)), "-", max(colSums(d1)), "\n\n")

cat("Hypothetical dataset 2: ", nrow(d2), " species x ", ncol(d2),
    " communities\n", sep = "")
cat("  occurrence range   : ", min(rowSums(d2)), "-", max(rowSums(d2)), "\n")
cat("  richness range     : ", min(colSums(d2)), "-", max(colSums(d2)), "\n\n")

cat("Ecological dataset    : ", nrow(de), " species x ", ncol(de),
    " sampling plots\n", sep = "")
cat("  occurrence range   : ", min(rowSums(de)), "-", max(rowSums(de)), "\n")
cat("  richness range     : ", min(colSums(de)), "-", max(colSums(de)), "\n")
cat("  species occurring in a single plot: ", sum(rowSums(de) == 1), "\n")


## =============================================================================
## Fig. 1. Species rarity curves from hypothetical dataset 1
## =============================================================================

hr("Fig. 1. Species rarity curves (hypothetical dataset 1)")

E1 <- vapply(ALPHAS, function(a) edRarity(d1, alpha = a), numeric(nrow(d1)))
colnames(E1) <- ifelse(ALPHAS < 1e-6, "~0",
                       trimws(formatC(ALPHAS, format = "g", digits = 6)))

cat("Value at the midpoint of the occurrence range (Qi = 50):\n")
cat("  a value above 0.5 indicates a concave curve, below 0.5 a convex one\n\n")
print(round(E1[50, ], 3))

f <- open_device("Fig1_species_rarity_curves")
op <- par(mar = c(4.5, 4.5, 1.5, 6.5), xpd = TRUE)
cols <- hcl.colors(ncol(E1), palette = "Dark 3")
matplot(rowSums(d1), E1, type = "l", lty = 1, lwd = 2, col = cols,
        xlab = expression(italic(S[i])),
        ylab = expression(italic(E[d(rS[i])]^{minute * alpha})))
legend(x = par("usr")[2], y = par("usr")[4], legend = colnames(E1),
       col = cols, lty = 1, lwd = 2, bty = "n", cex = 0.8, xjust = 0,
       title = expression(italic(alpha)))
par(op); invisible(dev.off())
cat("\n  -> ", f, "\n", sep = "")


## =============================================================================
## Fig. 2. rrCn profiles from hypothetical dataset 2
## =============================================================================

hr("Fig. 2. rrCn profiles (hypothetical dataset 2)")

p2 <- rarityProfile(d2, alphas = ALPHAS, index = "rrCn")
print(round(p2, 4))

cat("\nRanking at alpha -> 0 (lowest to highest):\n")
print(names(sort(p2[, 1])))

cat("\nCoinciding profiles:\n")
cat("  C2 and C3 identical throughout: ",
    isTRUE(all.equal(p2["C2", ], p2["C3", ])), "\n")
cat("  C8 and C9 identical throughout: ",
    isTRUE(all.equal(p2["C8", ], p2["C9", ])), "\n")
cat("  C4 above C5 at every alpha    : ", all(p2["C4", ] > p2["C5", ]), "\n")

cat("\nOccurrence sets of the species of each community:\n")
for (j in c("C2", "C3", "C8", "C9", "C4", "C5")) {
  q <- sort(rowSums(d2)[d2[, j] == 1])
  cat(sprintf("  %-4s richness %d, occurrences (%s)\n",
              j, sum(d2[, j]), paste(q, collapse = ", ")))
}

f <- open_device("Fig2_rrCn_profiles")
plotRarityProfile(p2)
invisible(dev.off())
cat("\n  -> ", f, "\n", sep = "")


## =============================================================================
## Fig. 3. rCn profiles from hypothetical dataset 2
## =============================================================================

hr("Fig. 3. rCn profiles (hypothetical dataset 2)")

p3 <- rarityProfile(d2, alphas = ALPHAS, index = "rCn")
print(round(p3, 4))

cat("\nRanking at alpha -> 0 (highest to lowest):\n")
print(names(sort(p3[, 1], decreasing = TRUE)))

cat("\nC7 holds the highest rCn at every alpha: ",
    all(apply(p3, 2, function(x) names(which.max(x)) == "C7")), "\n")
cat("C7 richness: ", sum(d2[, "C7"]),
    " (the lowest of the ten communities)\n")
cat("S9 occurs in ", sum(d2["S9", ]), " community only\n")

f <- open_device("Fig3_rCn_profiles")
plotRarityProfile(p3)
invisible(dev.off())
cat("\n  -> ", f, "\n", sep = "")


## =============================================================================
## Fig. 4. Correlation of rrCn with the ISR variants (ecological dataset)
## =============================================================================

hr("Fig. 4. rrCn against the ISR variants (ecological dataset)")

c4 <- rarityCorProfile(de, alphas = ALPHAS, index = "rrCn")
print(round(c4, 3))

cat("\nValue of alpha at which each index is most closely reproduced:\n")
best4 <- data.frame(
  index = rownames(c4),
  alpha = colnames(c4)[apply(c4, 1, which.max)],
  r     = round(apply(c4, 1, max), 3),
  row.names = NULL
)
print(best4)

f <- open_device("Fig4_rrCn_vs_ISR")
plotCorProfile(c4)
invisible(dev.off())
cat("\n  -> ", f, "\n", sep = "")


## =============================================================================
## Fig. 5. Correlation of rCn with the IRR variants (ecological dataset)
## =============================================================================

hr("Fig. 5. rCn against the IRR variants (ecological dataset)")

c5 <- rarityCorProfile(de, alphas = ALPHAS, index = "rCn")
print(round(c5, 3))

cat("\nValue of alpha at which each index is most closely reproduced:\n")
best5 <- data.frame(
  index = rownames(c5),
  alpha = colnames(c5)[apply(c5, 1, which.max)],
  r     = round(apply(c5, 1, max), 3),
  row.names = NULL
)
print(best5)

f <- open_device("Fig5_rCn_vs_IRR")
plotCorProfile(c5)
invisible(dev.off())
cat("\n  -> ", f, "\n", sep = "")


## =============================================================================
## Association with species richness
## =============================================================================

hr("Association with species richness (ecological dataset)")

S <- colSums(de)
rich <- rbind(rrCn = c4["richness", ], rCn = c5["richness", ])
print(round(rich, 3))

cat("\nAt alpha -> 0, rrCn is almost species richness (r = ",
    round(c4["richness", 1], 3), "),\n", sep = "")
cat("whereas rCn is largely free of it at every alpha (r = ",
    round(c5["richness", 1], 3), " falling to ",
    round(c5["richness", ncol(c5)], 3), ").\n", sep = "")


## =============================================================================
## Ordering of the scale parameter against the steepness of the weighting
## =============================================================================

hr("Steepness of the weighting function and the alpha at which it is matched")

cat("The weighting functions are ordered below from the gentlest to the\n")
cat("steepest decline in occurrence. The value of alpha at which each is\n")
cat("reproduced rises monotonically along that order.\n\n")

ord <- c("ISR3", "ISR4", "ISR1e", "ISR1d", "ISR1c", "ISR1b", "ISR1a", "ISR2")
print(best4[match(ord, best4$index), ])


## =============================================================================
## Session information
## =============================================================================

hr("Session information")
print(sessionInfo()$R.version$version.string)
cat("Graphics back-end : ", .gfx_type, "\n", sep = "")
cat("Font family       : ", FAMILY, "\n", sep = "")
cat("Italic face found : ", .italic_ok(), "\n", sep = "")
cat("Figures written to: ", normalizePath("figures"), "\n")
