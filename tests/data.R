# Basic consistency checks for the included reported figure tables.
f2 <- read.csv("data/figure2.csv", stringsAsFactors = FALSE)
f3 <- read.csv("data/figure3.csv", stringsAsFactors = FALSE)
g <- read.csv("data/figure4_rg.csv", check.names = FALSE)
h <- read.csv("data/figure4_h2.csv", check.names = FALSE)
d <- read.csv("data/figure5_markers.csv", stringsAsFactors = FALSE)
e <- read.csv("data/figure5_tissues.csv", stringsAsFactors = FALSE)
f <- read.csv("data/figure5_coloc.csv", stringsAsFactors = FALSE)
stopifnot(nrow(f2) == 18L, length(unique(f2$outcome)) == 9L,
 nrow(f3) == 18L, !anyDuplicated(f3[c("pair_id", "direction")]),
 nrow(g) == 10L, nrow(h) == 11L, nrow(d) == 19L, nrow(e) == 30L,
 identical(f$matched_snps, c(388L, 224L, 387L)))
cat("PASS: reported figure tables have the expected rows and identifiers.\n")
