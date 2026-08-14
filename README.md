# commrare

Community rarity estimators based on the generalized Deng entropy.

This repository provides an R implementation of the two estimators introduced in:

> Özkan, K., Özdemir, S., Muys, B. (submitted). Estimating community
> rarity-weighted richness and community rarity based on generalized Deng
> entropy. *Ecology and Evolution*.

## Quick start

Download or clone this repository, set the working directory to the repository
folder, and run:

```r
setwd("path/to/commrare")
source("reproduce_paper.R")
```

This regenerates every figure and every numerical result reported in the paper.
The figures are written to a `figures/` folder as 600 dpi TIFF files; the tables
are printed to the console.

To apply the estimators to your own data instead:

```r
source("R/community_rarity.R")

rrCn(m, alpha = 1)   # m: species in rows, communities in columns
rCn(m,  alpha = 1)
```

## Background

Both estimators are computed from species occurrence data alone and are governed
by a single continuous scale parameter, α, that adjusts how much weight is given
to species of low occurrence. As α approaches 0 the weighting becomes nearly
uniform; as α increases, weight is progressively withdrawn from widespread
species until the score is determined almost entirely by the rarest ones.

| Function | Returns |
|---|---|
| `edRarity()` | Rarity value of each species |
| `rrCn()` | Generalized relative community rarity-weighted richness |
| `rCn()` | Generalized relative community rarity |
| `rarityProfile()` | Either estimator across a range of α values (Figs. 2, 3) |
| `plotRarityProfile()` | Profile plot |
| `leroyWeights()` | Rarity weights w1 to w4 of Leroy et al. (2012, 2013) |
| `isr()`, `irr()` | Index of summed rarity, index of relative rarity |
| `rarityCorProfile()` | Correlation with existing indices across α (Figs. 4, 5) |
| `plotCorProfile()` | Correlation profile plot |
| `example_dataset1()` | Hypothetical dataset 1 (100 species, 100 communities, nested) |
| `example_dataset2()` | Hypothetical dataset 2 (14 species, 10 communities) |
| `example_ecological()` | Ecological dataset (180 species, 107 sampling plots) |

`rrCn()` is a sum over the species of an assemblage and therefore increases with
richness; `rCn()` is the corresponding mean and is free of richness. The two
answer different questions and are intended to be read together.

## Installation

```r
# install.packages("remotes")
remotes::install_github("srknozdemir/commrare")
```

Alternatively, source the single file directly:

```r
source("https://raw.githubusercontent.com/srknozdemir/commrare/main/R/community_rarity.R")
```

The package has no dependencies beyond base R (>= 3.5.0).

## Usage

```r
library(commrare)

m <- example_dataset2()   # species in rows, communities in columns

rrCn(m, alpha = 1)        # rarity-weighted richness
rCn(m,  alpha = 1)        # community rarity
```

Rarity profiles across a range of scale parameters:

```r
p <- rarityProfile(m, index = "rrCn")
plotRarityProfile(p)

q <- rarityProfile(m, index = "rCn")
plotRarityProfile(q)
```

The default range is `c(1e-10, 0.5, 1, 2, 4, 6, 10, 20)`, matching the values
used in the paper. A small positive value such as `1e-10` is used in place of
the limit α → 0. The axis labels are derived from the profile itself, so no
`ylab` need be supplied.

## Reproducing the results of the paper

The script `reproduce_paper.R` regenerates every figure and every numerical
result reported in the paper:

```r
setwd("path/to/commrare")
source("reproduce_paper.R")
```

Figures are written to `figures/` as 600 dpi LZW-compressed TIFF files
(Figs. 1 to 5), the resolution required for line art by most journals. Set
`DEVICE <- "png"` near the top of the script for quicker on-screen inspection.
The console output gives the underlying tables: the profiles of hypothetical dataset 2, the
correlation matrices against the eight ISR and IRR variants, and the value of
alpha at which each existing index is most closely reproduced.

The individual steps may also be run separately.

```r
## Fig. 1: species rarity curves from the nested dataset
m1 <- example_dataset1()
edRarity(m1, alpha = 1e-10)   # concave
edRarity(m1, alpha = 0.5)     # linear
edRarity(m1, alpha = 2)       # convex

## Figs. 2 and 3: community profiles from the irregular dataset
m2 <- example_dataset2()
rarityProfile(m2, index = "rrCn")
rarityProfile(m2, index = "rCn")

## Section 6.2: association with species richness in the ecological dataset
me <- example_ecological()    # 180 species x 107 plots
cor(rrCn(me, alpha = 1e-10), colSums(me))   # 0.994
cor(rCn(me,  alpha = 1e-10), colSums(me))   # 0.633
cor(rCn(me,  alpha = 20),    colSums(me))   # 0.415

## Figs. 4 and 5: correlation with the eight ISR and IRR variants across alpha
c4 <- rarityCorProfile(me, index = "rrCn")
plotCorProfile(c4)

c5 <- rarityCorProfile(me, index = "rCn")
plotCorProfile(c5)
```

Each existing index reaches its maximum correlation at a particular value of
alpha, and that value rises as the weighting function of the index becomes more
concentrated on rare species: ISR3, which declines linearly with occurrence, at
alpha = 0.5; ISR4 at alpha = 2; the Gaussian variants at alpha between 6 and 20
as the cut-off point is lowered; and ISR2 = Qmax/Qi, the steepest of all, at
alpha = 20.

The contrast in the last three lines is the point of the two estimators:
`rrCn` at low alpha is almost species richness, whereas `rCn` is largely
independent of it at every value of the scale parameter.

## Input format

A matrix or data frame with species in rows and communities (sampling plots) in
columns. Values may be presence–absence or abundances; abundances are reduced to
presence–absence internally, since the estimators are occurrence-based.

This is the format used by the [`Rarity`](https://CRAN.R-project.org/package=Rarity)
package (Leroy 2023), so the same object can be passed to both.

### Three settings that affect the results

The estimators are governed by three quantities. The first is the scale
parameter; the other two are decisions about the dataset that are easily
overlooked but that change every value the functions return. Each corresponds
to an input cell in the spreadsheets accompanying the paper:

| Spreadsheet cell | Meaning | R equivalent |
|---|---|---|
| B1 | Scale parameter | `alpha` argument |
| B2 | 1 = use C, 2 = use the largest observed occurrence | `Qmax` argument |
| B3 | Number of sampled plots holding no species | added to `C` |
| B4 | Reference value derived from B2 and B3 | computed internally |

The defaults of the functions correspond to B1 = 1, B2 = 1 and B3 = 0.

**The scale parameter, `alpha`.** How steeply rarity declines as occurrence
rises, and hence how far the score of an assemblage is determined by its rarest
members. Values near zero weight all species almost equally, so that `rrCn`
approaches species richness; large values confine appreciable weight to the
species of lowest occurrence. A single value is rarely the right object of
interest — use `rarityProfile()` to obtain the whole range at once.

**The total number of communities, `C`.** This enters the rarity value of every
species through `Qz = C - Qi + 1` and the mass function `Qz / (C + 1)`, so a
change in `C` shifts all values, not merely those of the communities concerned.
The default is the number of columns supplied. Plots in which no species was
recorded are therefore **retained**, with a warning: an empty plot is still a
sampled community and belongs in the total. Its `rrCn` is 0 and its `rCn` is
`NA`. Pass `C` explicitly when the columns supplied are not the whole survey:

```r
rrCn(m, alpha = 1, C = ncol(m) + 3)   # three empty plots not in the matrix
rrCn(m, alpha = 1, C = 10)            # or state the total directly
```

The difference is not negligible. Extending a ten-community dataset by three
empty plots raises `rrCn` for the first community from 3.380 to 3.502, purely
through the change in `C`.

Species recorded in no community are removed, also with a warning. They belong
to no assemblage, but if retained they would take the largest possible rarity
value and so compress every other value in the rescaling to the unit interval.

**The reference occurrence, `Qmax`.** This affects the rarity weights of Leroy
et al. only, not the proposed estimators. Leroy et al. take `Qmax` to be the
largest occurrence observed; following the paper, the default here is the total
number of communities, that is, the largest occurrence a species could attain.
In the ecological dataset the two differ, 99 against 107. To follow the original
convention:

```r
leroyWeights(m, method = "w3", Qmax = max(rowSums(m)))
rarityCorProfile(m, index = "rrCn", Qmax = max(rowSums(m)))
```

`C` is available in `rrCn()`, `rCn()`, `rarityProfile()` and
`rarityCorProfile()`; `Qmax` in `leroyWeights()` and `rarityCorProfile()`.

## Comparison with existing rarity indices

The weighting functions of Leroy et al. (2012, 2013) are implemented here, so
the comparison can be reproduced without additional packages:

```r
w <- leroyWeights(m, method = "w3")     # w3 = 1 - Qi/Qmax
cor(rrCn(m, alpha = 0.5), isr(m, w))    # rrCn is the counterpart of ISR
cor(rCn(m,  alpha = 0.5), irr(m, w))    # rCn  is the counterpart of IRR
```

The `Rarity` package may of course be used instead, and takes the same matrix:

```r
library(Rarity)

## rCutoff = 0.25 corresponds to the cut-off point of w1e in the paper
w <- rWeights(rowSums(m), Qmax = ncol(m), rCutoff = 0.25)

cor(rrCn(m, alpha = 4), Isr(m, W = w))
cor(rCn(m,  alpha = 4), Irr(m, W = w))
```

Note that `rWeights()` takes a *vector* of occurrences, obtained here as
`rowSums(m)`, whereas `Isr()` and `Irr()` take the assemblage matrix itself.
The `Qmax` argument is set to the number of communities so that the cut-off is
expressed relative to the total number of plots, as in the paper.

## Numerical note

The term `2^Qz - 1` overflows for large numbers of communities. The
implementation evaluates `log2(2^Qz - 1)` as `Qz + log2(1 - 2^-Qz)`, which is
exact for small `Qz` and remains finite for large `Qz`. No threshold or manual
switch to an approximate form is required.

## References

Deng, Y. (2016). Deng entropy. *Chaos, Solitons & Fractals*, 91, 549–553.

Leroy, B. (2023). *Rarity: Calculation of Rarity Indices for Species and
Assemblages of Species*. R package version 1.3-6.

Leroy, B., Pétillon, J., Gallon, R., Canard, A., Ysnel, F. (2012). Improving
occurrence-based rarity metrics in conservation studies by including multiple
rarity cut-off points. *Insect Conservation and Diversity*, 5, 159–168.

Leroy, B., Canard, A., Ysnel, F. (2013). Integrating multiple scales in rarity
assessments of invertebrate taxa. *Diversity and Distributions*, 19, 794–803.

Sólymos, P., Fehér, Z. (2005). Conservation prioritization based on distribution
of land snails in Hungary. *Conservation Biology*, 19, 1084–1094.

## License

GPL-3
