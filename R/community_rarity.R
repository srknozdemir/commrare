## -----------------------------------------------------------------------------
## Community rarity estimators based on the generalized Deng entropy
##
## Companion code for:
##   Estimating Community Rarity-Weighted Richness and Community Rarity
##   based on Generalized Deng Entropy
##
## The functions below compute the generalized relative community
## rarity-weighted richness (rrCn) and the generalized relative community
## rarity (rCn) from a species-by-community incidence matrix.
##
## Input convention follows the 'Rarity' package (Leroy 2023): species in
## rows, communities (sampling plots) in columns, so that the same object
## can be passed to Rarity::Isr() and Rarity::Irr() for comparison.
##
## No package dependencies. R >= 3.5.
## -----------------------------------------------------------------------------


## -----------------------------------------------------------------------------
## Internal: check and coerce the input matrix
## -----------------------------------------------------------------------------
.check_assemblages <- function(assemblages) {
  if (is.data.frame(assemblages)) assemblages <- as.matrix(assemblages)
  if (!is.matrix(assemblages)) {
    stop("'assemblages' must be a matrix or data frame with species in rows ",
         "and communities in columns.")
  }
  if (any(is.na(assemblages))) stop("'assemblages' must not contain NA values.")
  if (any(assemblages < 0)) {
    stop("'assemblages' must contain non-negative values only.")
  }
  assemblages[assemblages > 0] <- 1

  ## Species recorded in no community are removed. They contribute to no
  ## assemblage, but if retained they would take the largest possible rarity
  ## value and so distort the rescaling of Section 3.3.
  if (any(rowSums(assemblages) == 0)) {
    warning(sum(rowSums(assemblages) == 0), " species occur in no community ",
            "and were removed.")
    assemblages <- assemblages[rowSums(assemblages) > 0, , drop = FALSE]
  }

  ## Communities holding no species are RETAINED. An empty plot is still a
  ## sampled community and belongs in the total C, which enters Qz and the
  ## mass function. Removing it would alter the rarity value of every species.
  ## Its rarity-weighted richness is 0 and its community rarity undefined.
  if (any(colSums(assemblages) == 0)) {
    warning(sum(colSums(assemblages) == 0), " communities hold no species. ",
            "They are retained in the total number of communities; their ",
            "rrCn is 0 and their rCn is NA. Pass C explicitly to override.")
  }

  storage.mode(assemblages) <- "double"
  assemblages
}


## -----------------------------------------------------------------------------
## Internal: turn labels such as "C10", "ISR1a" or "richness" into plotmath
## expressions with the trailing identifier set as a subscript.
## -----------------------------------------------------------------------------
.sub_labels <- function(x) {
  out <- lapply(x, function(z) {
    m <- regmatches(z, regexec("^([A-Za-z]+)([0-9]+)([a-z]*)$", z))[[1L]]
    if (length(m) == 4L) {
      base <- m[2L]; num <- m[3L]; suf <- m[4L]
      if (nzchar(suf)) {
        ## e.g. ISR1a: base italic, digit upright, trailing letter italic
        bquote(italic(.(base))[.(num) * italic(.(suf))])
      } else {
        ## e.g. C1 or ISR2: base italic, digits upright
        bquote(italic(.(base))[.(num)])
      }
    } else {
      bquote(.(z))
    }
  })
  as.expression(out)
}


## -----------------------------------------------------------------------------
## Species rarity values from the generalized Deng entropy (Eqs. 9-10)
##
##   Qz   = C - Qi + 1        complement of the occurrence of species i
##   m    = Qz / (C + 1)      mass assigned to the absence set
##   Ed   = ( -m * log2( m / (2^Qz - 1) ) )^alpha
##
## log2(2^Qz - 1) is evaluated as Qz + log2(1 - 2^-Qz), which is exact for
## small Qz and remains finite for large Qz, where 2^Qz would overflow.
## The large-Qz limit of this expression is Eq. 11 of the paper.
## -----------------------------------------------------------------------------
edRarity <- function(assemblages, alpha = 1, scaled = TRUE, C = NULL) {

  assemblages <- .check_assemblages(assemblages)
  if (!is.numeric(alpha) || length(alpha) != 1L || alpha <= 0) {
    stop("'alpha' must be a single positive number. Use a small value such as ",
         "1e-10 to approximate the limit alpha -> 0.")
  }

  if (is.null(C)) C <- ncol(assemblages)
  if (!is.numeric(C) || length(C) != 1L || C < max(rowSums(assemblages))) {
    stop("'C' must be a single number not smaller than the largest occurrence.")
  }

  Qi <- rowSums(assemblages)
  Qz <- C - Qi + 1
  m  <- Qz / (C + 1)

  log2_pow <- Qz + log2(1 - 2^(-Qz))     # = log2(2^Qz - 1), overflow-free
  Ed <- (m * (log2_pow - log2(m)))^alpha

  if (scaled) {
    rng <- range(Ed)
    Ed <- if (diff(rng) > 0) (Ed - rng[1L]) / diff(rng) else rep(0, length(Ed))
  }

  names(Ed) <- rownames(assemblages)
  Ed
}


## -----------------------------------------------------------------------------
## Generalized relative community rarity-weighted richness (Eq. 15)
## Sum of the scaled species rarity values over the species of a community.
## -----------------------------------------------------------------------------
rrCn <- function(assemblages, alpha = 1, C = NULL) {
  assemblages <- suppressWarnings(.check_assemblages(assemblages))
  w <- edRarity(assemblages, alpha = alpha, scaled = TRUE, C = C)
  out <- as.vector(crossprod(assemblages, w))
  names(out) <- colnames(assemblages)
  out
}


## -----------------------------------------------------------------------------
## Generalized relative community rarity (Eq. 16)
## Mean of the scaled species rarity values over the species of a community.
## -----------------------------------------------------------------------------
rCn <- function(assemblages, alpha = 1, C = NULL) {
  assemblages <- .check_assemblages(assemblages)
  S <- colSums(assemblages)
  out <- rrCn(assemblages, alpha = alpha, C = C) / S
  out[S == 0] <- NA_real_
  out
}


## -----------------------------------------------------------------------------
## Rarity profile across a range of scale parameters
## Returns a matrix with communities in rows and alpha values in columns.
## -----------------------------------------------------------------------------
rarityProfile <- function(assemblages,
                          alphas = c(1e-10, 0.5, 1, 2, 4, 6, 10, 20),
                          index  = c("rrCn", "rCn"),
                          C = NULL) {

  index       <- match.arg(index)
  assemblages <- .check_assemblages(assemblages)
  FUN         <- if (index == "rrCn") rrCn else rCn

  out <- vapply(alphas,
                function(a) FUN(assemblages, alpha = a, C = C),
                numeric(ncol(assemblages)))

  labs <- ifelse(alphas < 1e-6, "~0",
                 trimws(formatC(alphas, format = "g", digits = 6)))

  out <- matrix(out, nrow = ncol(assemblages),
                dimnames = list(colnames(assemblages), labs))
  attr(out, "alphas") <- alphas
  attr(out, "index")  <- index
  out
}


## -----------------------------------------------------------------------------
## Plot a rarity profile
## -----------------------------------------------------------------------------
plotRarityProfile <- function(profile, ylab = NULL, legend = TRUE, ...) {

  x <- seq_len(ncol(profile))

  if (is.null(ylab)) {
    idx  <- attr(profile, "index")
    ylab <- if (identical(idx, "rCn")) {
      expression(italic(rC[j]^{minute * alpha}))
    } else {
      expression(italic(rrC[j]^{minute * alpha}))
    }
  }

  op <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(op), add = TRUE)
  if (legend) graphics::par(mar = c(4.5, 4.5, 1.5, 6.5), xpd = TRUE)
  graphics::par(family = op$family)

  cols <- grDevices::hcl.colors(nrow(profile), palette = "Dark 3")

  graphics::matplot(x, t(profile), type = "b", pch = 16, lty = 1,
                    col = cols, xaxt = "n",
                    xlab = expression(italic(alpha)),
                    ylab = ylab, ...)
  graphics::axis(1, at = x, labels = colnames(profile))

  if (legend) {
    graphics::legend(x = graphics::par("usr")[2L], y = graphics::par("usr")[4L],
                     legend = .sub_labels(rownames(profile)), col = cols,
                     lty = 1, pch = 16, bty = "n", cex = 0.8, xjust = 0)
  }

  invisible(profile)
}


## -----------------------------------------------------------------------------
## Worked example: hypothetical dataset 2 of the paper (Table 3)
## 14 species in 10 communities. Run with  example_dataset2()
## -----------------------------------------------------------------------------
example_dataset2 <- function() {
  occ <- list(
    S1  = 1,              S2  = c(2, 3, 4, 5, 6, 8, 10),
    S3  = c(6, 10),       S4  = c(2, 3, 8, 9),
    S5  = c(1, 2, 3, 10), S6  = c(2, 3, 4, 5, 6, 9, 10),
    S7  = c(1, 4, 6),     S8  = c(5, 9, 10),
    S9  = 7,              S10 = c(1, 6, 8),
    S11 = c(1, 2, 10),    S12 = c(3, 4, 7),
    S13 = c(1, 5, 6, 7, 10), S14 = c(6, 8, 9)
  )
  m <- matrix(0, nrow = length(occ), ncol = 10,
              dimnames = list(names(occ), paste0("C", 1:10)))
  for (s in names(occ)) m[s, occ[[s]]] <- 1
  m
}


## -----------------------------------------------------------------------------
## Rarity weights of Leroy et al. (2012, 2013)
##
##   w1  Gaussian weighting (Leroy et al. 2013), evaluated at a rarity cut-off
##       point r expressed as a proportion of the maximum occurrence
##   w2  Qmax / Qi          (Leroy et al. 2012)
##   w3  1 - Qi / Qmax      (Leroy et al. 2012)
##   w4  score method: species are scored 1 to 5 according to the percentage
##       of sampling plots they occupy (>25%, 15-25%, 5-15%, 1-5%, <1%),
##       following Solymos and Feher (2005)
##
## Provided so that the comparison reported in the paper can be reproduced
## without additional packages. For general use the 'Rarity' package of
## Leroy (2023) is recommended.
## -----------------------------------------------------------------------------
leroyWeights <- function(assemblages, method = c("w1", "w2", "w3", "w4"),
                         r = 0.25, Qmax = NULL) {

  method      <- match.arg(method)
  assemblages <- suppressWarnings(.check_assemblages(assemblages))

  Qi <- rowSums(assemblages)

  ## Qmax is the reference occurrence against which rarity is judged. Leroy
  ## et al. take it to be the largest occurrence observed; following the
  ## manuscript, the default here is the total number of communities, which
  ## is the largest occurrence a species could attain. Set
  ## Qmax = max(rowSums(assemblages)) to follow the original convention.
  if (is.null(Qmax)) Qmax <- ncol(assemblages)
  if (!is.numeric(Qmax) || length(Qmax) != 1L || Qmax < max(Qi)) {
    stop("'Qmax' must be a single number not smaller than the largest ",
         "occurrence.")
  }

  Qmin <- min(Qi)

  w <- switch(method,
    w1 = exp(-(((Qi - Qmin) / (r * Qmax - Qmin)) * 0.97 + 1.05)^2),
    w2 = Qmax / Qi,
    w3 = 1 - Qi / Qmax,
    w4 = {
      pct <- 100 * Qi / Qmax
      6 - cut(pct, breaks = c(-Inf, 1, 5, 15, 25, Inf),
              labels = FALSE, right = FALSE)
    }
  )

  names(w) <- rownames(assemblages)
  w
}


## -----------------------------------------------------------------------------
## Index of summed rarity (Eq. 17) and index of relative rarity (Eq. 18)
## -----------------------------------------------------------------------------
isr <- function(assemblages, w) {
  assemblages <- .check_assemblages(assemblages)
  out <- as.vector(crossprod(assemblages, w))
  names(out) <- colnames(assemblages)
  out
}

irr <- function(assemblages, w) {
  assemblages <- .check_assemblages(assemblages)
  s <- isr(assemblages, w) / colSums(assemblages)
  (s - min(w)) / (max(w) - min(w))
}


## -----------------------------------------------------------------------------
## Correlation between a proposed estimator and the existing rarity indices,
## across a range of scale parameters. Reproduces Figs. 4 and 5 of the paper.
##
## Returns a matrix with one row per index and one column per alpha value.
## Species richness is included as a reference row.
## -----------------------------------------------------------------------------
rarityCorProfile <- function(assemblages,
                             alphas = c(1e-10, 0.5, 1, 2, 4, 6, 10, 20),
                             index  = c("rrCn", "rCn"),
                             C = NULL, Qmax = NULL) {

  index       <- match.arg(index)
  assemblages <- .check_assemblages(assemblages)

  cutoffs <- c(w1a = 0.05, w1b = 0.10, w1c = 0.15, w1d = 0.20, w1e = 0.25)
  W <- lapply(cutoffs,
              function(r) leroyWeights(assemblages, "w1", r = r, Qmax = Qmax))
  W$w2 <- leroyWeights(assemblages, "w2", Qmax = Qmax)
  W$w3 <- leroyWeights(assemblages, "w3", Qmax = Qmax)
  W$w4 <- leroyWeights(assemblages, "w4", Qmax = Qmax)

  FUN  <- if (index == "rrCn") isr else irr
  ref  <- vapply(W, function(w) FUN(assemblages, w), numeric(ncol(assemblages)))
  ref  <- cbind(ref, richness = colSums(assemblages))
  colnames(ref) <- c(sub("^w", if (index == "rrCn") "ISR" else "IRR",
                         names(W)), "richness")

  EST <- if (index == "rrCn") rrCn else rCn
  out <- vapply(alphas,
                function(a) stats::cor(EST(assemblages, a, C = C), ref,
                                       use = "complete.obs"),
                numeric(ncol(ref)))

  labs <- ifelse(alphas < 1e-6, "~0",
                 trimws(formatC(alphas, format = "g", digits = 6)))
  out <- matrix(out, nrow = ncol(ref), dimnames = list(colnames(ref), labs))
  attr(out, "index") <- index
  out
}


## -----------------------------------------------------------------------------
## Plot a correlation profile (Figs. 4 and 5)
## -----------------------------------------------------------------------------
plotCorProfile <- function(profile, ylim = NULL, legend = TRUE, ...) {

  x <- seq_len(ncol(profile))
  if (is.null(ylim)) ylim <- range(c(profile, 0.5), na.rm = TRUE)


  op <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(op), add = TRUE)
  if (legend) graphics::par(mar = c(4.5, 4.5, 1.5, 7), xpd = TRUE)
  graphics::par(family = op$family)

  cols <- grDevices::hcl.colors(nrow(profile), palette = "Dark 3")

  graphics::matplot(x, t(profile), type = "b", pch = 16, lty = 1,
                    col = cols, xaxt = "n", ylim = ylim,
                    xlab = expression(italic(alpha)),
                    ylab = expression(italic(r)), ...)
  graphics::axis(1, at = x, labels = colnames(profile))

  if (legend) {
    graphics::legend(x = graphics::par("usr")[2L], y = graphics::par("usr")[4L],
                     legend = .sub_labels(rownames(profile)), col = cols,
                     lty = 1, pch = 16, bty = "n", cex = 0.8, xjust = 0)
  }

  invisible(profile)
}

## -----------------------------------------------------------------------------
## Hypothetical dataset 1 (Section 4.1): 100 species in 100 communities,
## perfectly nested. Community j holds species 1 to j, so that occurrence
## increases in unit steps from 1 to 100 across the species.
## -----------------------------------------------------------------------------
example_dataset1 <- function(n = 100) {
  m <- matrix(0, nrow = n, ncol = n,
              dimnames = list(paste0("S", seq_len(n)), paste0("C", seq_len(n))))
  for (j in seq_len(n)) m[seq_len(j), j] <- 1
  m
}


## -----------------------------------------------------------------------------
## Ecological dataset (Section 4.2): 180 vascular plant species recorded in
## 107 sampling plots of 400 square metres in the Kizildag Natural Park,
## Isparta, Turkiye.
## -----------------------------------------------------------------------------
example_ecological <- function() {
  f <- system.file("extdata", "ecological_dataset.csv", package = "commrare")
  if (!nzchar(f)) f <- file.path("inst", "extdata", "ecological_dataset.csv")
  if (!file.exists(f)) {
    stop("ecological_dataset.csv not found. If the code was sourced directly ",
         "rather than installed as a package, set the working directory to ",
         "the repository root.")
  }
  d <- utils::read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)
  m <- as.matrix(d[, -1L])
  rownames(m) <- d[[1L]]
  storage.mode(m) <- "double"
  m
}


## -----------------------------------------------------------------------------
## Worked example
##
##   source("community_rarity.R")
##
##   m <- example_dataset2()          # 14 species x 10 communities (Table 3)
##
##   rrCn(m, alpha = 1)               # rarity-weighted richness at alpha = 1
##   rCn(m,  alpha = 1)               # community rarity at alpha = 1
##
##   p <- rarityProfile(m, index = "rrCn")
##   plotRarityProfile(p, ylab = expression(rrC[j]^{minute*alpha}))
##
##   q <- rarityProfile(m, index = "rCn")
##   plotRarityProfile(q, ylab = expression(rC[j]^{minute*alpha}))
##
## Comparison with the indices of Leroy et al. (2011, 2013), as implemented
## in the 'Rarity' package:
##
##   library(Rarity)
##   w <- rWeights(rowSums(m), Qmax = ncol(m), rCutoff = 0.25)
##
##   cor(rrCn(m, alpha = 4), Isr(m, W = w))   # rrCn is the counterpart of ISR
##   cor(rCn(m,  alpha = 4), Irr(m, W = w))   # rCn  is the counterpart of IRR
##
## Both functions take the same species-by-community matrix, so the two sets
## of indices can be computed and compared on identical input.
## -----------------------------------------------------------------------------
