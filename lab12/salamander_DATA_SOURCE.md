# Data source — `salamander_tree.tre` and `salamander_data.csv`

## Where it came from

**Tree and body size:** the `caudata` example dataset in the R package
`geiger` (`data(caudata)`; file `data/caudata.rda`, taken from the CRAN
mirror at <https://github.com/cran/geiger>).

- `caudata$phy` is a time-scaled tree of 197 salamander species. The geiger
  documentation describes it as an unpublished composite of mostly
  family-level phylogenies from the literature, on the backbone of Zhang &
  Wake (2009). It is fine for teaching, but it is not a single published
  phylogeny.
- `caudata$dat` is natural-log body size for the same species. The geiger
  documentation only says "body sizes"; the values match adult snout-vent
  length in millimeters (e.g. *Plethodon cinereus* 45 mm, hellbender 309 mm),
  which is what the listed sources report.
- `caudata$tax` supplied the family of each species.

> Pennell MW, Eastman JM, Slater GJ, Brown JW, Uyeda JC, FitzJohn RG, Alfaro
> ME, Harmon LJ (2014). geiger v2.0: an expanded suite of methods for fitting
> macroevolutionary models to phylogenetic trees. *Bioinformatics* 30(15):
> 2216-2218. <https://doi.org/10.1093/bioinformatics/btu181>
>
> Zhang P, Wake DB (2009). Higher-level salamander relationships and
> divergence dates inferred from complete mitochondrial genomes. *Molecular
> Phylogenetics and Evolution* 53: 492-508.

**Developmental mode:** AmphiBIO v1 (columns `Dir`, `Lar`, `Viv`), CC-BY.
Downloaded from the UTF-8 copy at <https://github.com/rdmpage/amphibio>
(`AmphiBIO_v1.csv`); original at <https://doi.org/10.6084/m9.figshare.4644424>.

> Oliveira BF, São-Pedro VA, Santos-Barrera G, Penone C, Costa GC (2017).
> AmphiBIO, a global database for amphibian ecological traits. *Scientific
> Data* 4: 170123. <https://doi.org/10.1038/sdata.2017.123>

## What I did to them

1. Matched the 197 geiger tip labels to AmphiBIO species names. 196 matched
   directly; *Hydromantes italicus* is listed in AmphiBIO under its synonym
   *Speleomantes italicus*.
2. Coded `development` as `direct` (Dir = 1) or `larval` (Lar = 1). Species
   that never leave the water as adults (mudpuppies, sirens, amphiumas) are
   `larval` in AmphiBIO.
3. Dropped 7 species: five with no developmental mode in AmphiBIO (*Ambystoma
   mavortium*, *Ichthyosaura alpestris*, *Eurycea aquatica*, *Plethodon
   chlorobryonis*, *P. mississippi*) and the two live-bearing species
   (*Salamandra atra*, *S. salamandra*), leaving 190 species (82 direct, 108
   larval).
4. Pruned the tree to those 190 species. Tip heights in the geiger tree differ
   by up to 0.054 My from rounding, so tips were extended to make it exactly
   ultrametric (`phytools::force.ultrametric(method = "extend")`). Node labels
   were removed and the tree was ladderized.
5. Back-transformed body size to millimeters, rounded to one decimal place
   (`svl_mm`). Rows of the CSV are in the same order as the tip labels.

No values were edited by hand.

## Script

```r
library(ape); library(phytools)
load("caudata.rda")
amph <- read.csv("AmphiBIO_v1.csv", stringsAsFactors = FALSE)
tree <- caudata$phy
amph <- amph[amph$Order == "Caudata", ]
amph$sp <- gsub(" ", "_", amph$Species)
amph$sp[amph$sp == "Speleomantes_italicus"] <- "Hydromantes_italicus"
m <- match(tree$tip.label, amph$sp)
dat <- data.frame(species = tree$tip.label,
                  family = unname(caudata$tax[tree$tip.label, "family"]),
                  svl_mm = round(unname(exp(caudata$dat[tree$tip.label])), 1),
                  Dir = amph$Dir[m], Lar = amph$Lar[m], Viv = amph$Viv[m])
dat$development <- NA
dat$development[which(dat$Dir == 1 & dat$Lar == 0 & dat$Viv == 0)] <- "direct"
dat$development[which(dat$Dir == 0 & dat$Lar == 1 & dat$Viv == 0)] <- "larval"
keep <- dat[!is.na(dat$development), ]
tree2 <- drop.tip(tree, setdiff(tree$tip.label, keep$species))
tree2 <- force.ultrametric(tree2, method = "extend", message = FALSE)
tree2 <- ladderize(tree2)
tree2$node.label <- NULL
write.tree(tree2, "salamander_tree.tre", digits = 8)
tree2 <- read.tree("salamander_tree.tre")
keep <- keep[match(tree2$tip.label, keep$species),
             c("species", "family", "svl_mm", "development")]
write.csv(keep, "salamander_data.csv", row.names = FALSE, quote = FALSE)
```
