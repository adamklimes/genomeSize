## phylo_preparation
library(V.PhyloMaker2)
library(ape)

## data_loading
gs <- read.csv("data/GS.csv")

## data_preparation
gs$deter_level <- "species"
gs$deter_level[grep("_sp\\.$", gs$species)] <- "genus"
gs$deter_level[grep("ceae$", gs$species)] <- "family"
add_num <- function(vec, suf) {
  x <- sort(vec)
  sel <- grep(suf, x)
  x[sel] <- unlist(tapply(x[sel], x[sel], function(y) 
    paste0(y, c("", 2:length(vec))[seq_along(y)])))
  x[rank(vec, ties.method = "first")]
}
gs$species <- add_num(gs$species, "_sp\\.$|ceae$")
div_groups <- function(x, thres = 1.8) {
  group_s <- cumsum(c(TRUE, (tail(sort(x), -1) / head(sort(x), -1)) > thres))
  group_s[rank(x, ties.method = "first")]  
}
spec_groups <- paste0("_", unlist(tapply(gs$X2C_pg, gs$species, div_groups)))
div_sp <- lapply(tapply(gs$X2C_pg, gs$species, div_groups), function(x) length(unique(x)))
div_sp <- names(div_sp[div_sp != 1])
spec_groups[spec_groups == "_1"] <- ""
gs$species[order(gs$species)] <- paste0(gs$species[order(gs$species)], spec_groups)
take1 <- function(x) sapply(strsplit(x, " "), "[", 1)
 # only angiosperms
gs <- gs[gs$order %in% c("monocots", "eudicots"), ]
aux_spec <- data.frame(species = gs$species, genus = take1(gs$species), family = gs$family)

## phylo_generation
set.seed(104)
gs_trees <- phylo.maker(aux_spec, scenarios = "S2", r = 10)
vcvs <- lapply(gs_trees$scenario.2, vcv)
vcvs_vec <- data.frame(lapply(vcvs, as.vector))
min(cor(vcvs_vec)) # minimum correlation 0.9975
table(gs_trees$species.list$status) # prune 220, bind 869 + 1
gs_phy <- gs_trees$scenario.2$run.1

 # binding one failed tip manually
poaceae_edges <- gs_phy$edge[, 2] %in% grep("Poaceae", gs_phy$tip.label)
tip <- list(edge = matrix(c(2, 1), 1, 2),
    tip.label = "Poaceae8",
    edge.length = unique(gs_phy$edge.length[poaceae_edges]),
    Nnode = 1)
class(tip) <- "phylo"
gs_phy <- bind.tree(gs_phy, tip, where = gs_phy$edge[sample(which(poaceae_edges), 1), 1])
# write.tree(gs_phy, file = "data/gs_phy.tre")
# write.csv(gs, "data/GS_phyNames.csv", row.names = FALSE)

#_
