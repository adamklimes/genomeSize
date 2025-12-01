## gs_analyses
library(phylolm)
library(msm)
library(caper)

## loading_data
gs <- read.csv("data/GS_phyNames.csv")
phy <- read.tree("data/gs_phy.tre")

## data_preparation
# selecting one country per species
aux_majority <- function(x) {
  tab <- table(x)
  sample(names(tab[tab == max(tab)]), 1)
}
set.seed(10)
spec_country <- tapply(gs$country, gs$species, aux_majority)
gs_sc <- gs[spec_country[match(gs$species, names(spec_country))] == gs$country, ]

# species means
aux_mean <- function(x) if(length(unique(x)) == 1) unique(x) else mean(as.numeric(x))
  # ignore warnings
gsm <- data.frame(apply(gs_sc, 2, tapply, gs_sc$species, aux_mean))
gsm$X2C_pg <- as.numeric(gsm$X2C_pg)

phy$node.label <- NULL
phy_eudi <- keep.tip(phy, rownames(gsm)[gsm$order == "eudicots" & gsm$growth_form == "herb"])
phy_monoH <- keep.tip(phy, rownames(gsm)[gsm$order == "monocots" & gsm$growth_form == "herb"])
gsm$gf <- gsm$growth_form
gsm$gf[gsm$gf == "geophyte"] <- "herbg"

## analyses
# main model
cdat <- comparative.data(phy, gsm, "species", na.omit = FALSE)
mod <- pgls(log(X2C_pg) ~ order + gf * country, data = cdat, lambda = "ML")
mod_a <- anova(mod)

# plot(mod)
# plot(pgls.profile(mod))

# main model using phylolm - varying contrasts and default levels
gsm2 <- gsm
gsm2$gfC <- factor(gsm2$gf)
contrasts(gsm2$gfC) <- contr.sum
gsm2$orderC <- factor(gsm2$order)
contrasts(gsm2$orderC) <- contr.sum
gsm2$countryC <- factor(gsm2$country)
contrasts(gsm2$countryC) <- contr.sum

mod2 <- phylolm(log(X2C_pg) ~ order + gf * country, data = gsm2, phy = phy, model = "lambda")
mod2_country <- phylolm(log(X2C_pg) ~ orderC + gfC * country, data = gsm2, phy = phy, model = "lambda")
mod2_gfcountry <- phylolm(log(X2C_pg) ~ orderC + gf * country, data = gsm2, phy = phy, model = "lambda")

## info
table(gsm$deter_level)
gsm[,c("species", "X2C_pg", "family")][gsm$X2C_pg %in% range(gsm$X2C_pg), ]
calc_geo_mean <- function(x) {
  mean_log <- mean(log(x))
  aux <- qt(1 - 0.05 / 2, df = length(x) - 1) * sd(log(x)) / sqrt(length(x))
  c(geometric_mean = exp(mean_log), lower_CI = exp(mean_log - aux), upper_CI = exp(mean_log + aux))
}
calc_geo_mean(gsm$X2C_pg)
round(exp(coef(phylolm(log(X2C_pg) ~ orderC + gfC * countryC, data = gsm2, phy = phy, model = "lambda"))[1]), 2)

## supplementary
 # non-phylogenetic model
modNP <- lm(log(X2C_pg) ~ order + gf * country, data = gsm)
# plot(modNP)
anova(modNP)

# clades - eudicots
cdatE <- comparative.data(phy_eudi, gsm, "species", na.omit = FALSE)
modE <- pgls(log(X2C_pg) ~ country, data = cdatE, lambda = "ML")
mod_aE <- anova(modE)
modE_country <- phylolm(log(X2C_pg) ~ country, data = gsm2[gsm2$order == "eudicots" & gsm2$growth_form == "herb", ], phy = phy_eudi, model = "lambda")

# round(exp(aux_plot_mgf(modE_country, gsm2[gsm2$order == "eudicots" & gsm2$growth_form == "herb", ])), 2)

# clades - monocots
cdatM <- comparative.data(phy_monoH, gsm, "species", na.omit = FALSE)
modM <- pgls(log(X2C_pg) ~ country, data = cdatM, lambda = "ML")
mod_aM <- anova(modM)
modM_country <- phylolm(log(X2C_pg) ~ country, data = gsm2[gsm2$order == "monocots" & gsm2$growth_form == "herb", ], phy = phy_monoH, model = "lambda")

# round(exp(aux_plot_mgf(modM_country, gsm2[gsm2$order == "monocots" & gsm2$growth_form == "herb", ], plot = FALSE)), 2)

# exclusion of polyploids
polyp <- grep("_[1-9]*$", gsm$species, value = TRUE)
polypAll <- c(polyp, sub("_[1-9]*$", "", polyp))
phy_poly <- keep.tip(phy, gsm$species[!gsm$species %in% polypAll])
cdatP <- comparative.data(phy_poly, gsm, "species", na.omit = FALSE)
modP <- pgls(log(X2C_pg) ~ order + gf * country, data = cdatP, lambda = "ML")
mod_aP <- anova(modP)

## tables
# Table S1 - number of observations
tabE <- table(gsm$country[gsm$order == "eudicots"], gsm$gf[gsm$order == "eudicots"])
tabM <- table(gsm$country[gsm$order == "monocots"], gsm$gf[gsm$order == "monocots"])
colnames(tabM) <- paste0("M", colnames(tabM))
cbind(tabE,tabM)[, c(1,5,2,6,3,7,4)]

## figures
aux_d <- function(vars, mod){
  cf <- coef(mod)
  pars <- c(1, which(names(cf) %in% vars))
  form <- as.formula(paste("~", paste0("x", pars, collapse = " + ")))
  c(Estimate = sum(cf[pars]), StdError = deltamethod(form, cf, vcov(mod)))
}
aux_ci <- function(pars, mod){
  qt(c(0.025, 0.975, 0.25, 0.75), mod$n - mod$d) * pars["StdError"] + pars["Estimate"] 
}
prep_pars <- function(mod, group = NULL){
  ests <- rbind(ARGcushion = aux_d(c(group, NULL), mod),
                ARGherb = aux_d(c(group, "gfherb"), mod),
                ARGherbg = aux_d(c(group, "gfherbg"), mod),
                ARGwoody = aux_d(c(group, "gfwoody"), mod),
                BOLcushion = aux_d(c(group, "countryBOL"), mod),
                BOLherb = aux_d(c(group, "gfherb", "countryBOL", "gfherb:countryBOL"), mod),
                BOLherbg = aux_d(c(group, "gfherbg", "countryBOL", "gfherbg:countryBOL"), mod),
                BOLwoody = aux_d(c(group, "gfwoody", "countryBOL", "gfwoody:countryBOL"), mod),
                ECUcushion = aux_d(c(group, "countryECU"), mod),
                ECUherb = aux_d(c(group, "gfherb", "countryECU", "gfherb:countryECU"), mod),
                ECUherbg = aux_d(c(group, "gfherbg", "countryECU", "gfherbg:countryECU"), mod),
                ECUwoody = aux_d(c(group, "gfwoody", "countryECU", "gfwoody:countryECU"), mod),
                USAcushion = aux_d(c(group, "countryUSA"), mod),
                USAherb = aux_d(c(group, "gfherb", "countryUSA", "gfherb:countryUSA"), mod),
                USAherbg = aux_d(c(group, "gfherbg", "countryUSA", "gfherbg:countryUSA"), mod),
                USAwoody = aux_d(c(group, "gfwoody", "countryUSA", "gfwoody:countryUSA"), mod)
  )
  res <- cbind(ests, t(apply(ests, 1, aux_ci, mod)))
  colnames(res)[3:6] <- paste0("CI", c(0.025, 0.975, 0.25, 0.75))
  res
}
prep_pars_mgf <- function(mod){
  ests <- rbind(ARG = aux_d(NULL, mod),
                BOL = aux_d("countryBOL", mod),
                ECU = aux_d("countryECU", mod),
                USA = aux_d("countryUSA", mod)
  )
  res <- cbind(ests, t(apply(ests, 1, aux_ci, mod)))
  colnames(res)[3:6] <- paste0("CI", c(0.025, 0.975, 0.25, 0.75))
  res
}
prep_pars_me <- function(mod){
  ests <- rbind(ARGmono = aux_d("ordermonocots", mod),
                BOLmono = aux_d(c("ordermonocots", "countryBOL", "ordermonocots:countryBOL"), mod),
                ECUmono = aux_d(c("ordermonocots", "countryECU", "ordermonocots:countryECU"), mod),
                USAmono = aux_d(c("ordermonocots", "countryUSA", "ordermonocots:countryUSA"), mod),
                ARGeudi = aux_d(NULL, mod),
                BOLeudi = aux_d("countryBOL", mod),
                ECUeudi = aux_d("countryECU", mod),
                USAeudi = aux_d("countryUSA", mod)
  )
  res <- cbind(ests, t(apply(ests, 1, aux_ci, mod)))
  colnames(res)[3:6] <- paste0("CI", c(0.025, 0.975, 0.25, 0.75))
  res
}
aux_plot <- function(mod, group = NULL, dat, sp = TRUE, sel_spec = NULL, 
  expand = c(-0.3, 0), ycountry = log(0.22), xlim = c(1,19)){
  group_code <- if (group == "Eudicots" | group == "") NULL else paste0("order", tolower(group)) 
  pars <- prep_pars(mod, group_code)
  aux_x <- as.numeric(factor(dat$gf)) + (as.numeric(factor(dat$country)) - 1) * 5
  # cols <- c("lightgreen", "darkgreen")
  cols <- c("blue", "red")
  labs <- c("Cushion", "Herb", "Herb - geophyte", "Woody plant")
  clabs <- c("Argentina", "Bolivia", "Ecuador", "USA")
  x_coor <- c(1:4,6:9,11:14,16:19)
  sel_obs <- if (group == "") TRUE else dat$order == tolower(group)
  sel_ar <- which(x_coor %in% names(table(aux_x[sel_obs])))
  
  par(mai = c(1.5, 0.8, 0.1, 0.1))
  plot(xlim, range(log(dat$X2C_pg)) + expand, type = "n", axes = FALSE, xlab = "", ylab = "")
  col_sp <- rep("grey", length(log(dat$X2C_pg)[sel_obs]))
  is_max <- rep(0, length(log(dat$X2C_pg)[sel_obs]))
  if (!is.null(sel_spec)) {
    gr <- aux_x[sel_obs]
    for (i in 1:length(unique(gr))) {
      id <- gr == (sort(unique(gr))[i])
      rsp <- dat$X2C_pg[sel_obs][id]
      so <- c(head(order(rsp), sel_spec[i * 2 - 1]), tail(order(rsp), sel_spec[i * 2]))
      col_sp[id][so] <- "black"
      is_max[id][tail(order(rsp), sel_spec[i * 2])] <- 1
    }
  }
  x_jit <- jitter(aux_x)[sel_obs]
  if (sp) points(x_jit, log(dat$X2C_pg)[sel_obs], col = col_sp)
  arrows(x_coor[sel_ar], pars[sel_ar, 3], y1 = pars[sel_ar, 4], pch = 16, col = cols[rep(c(1,2,2,1), each = 4)][sel_ar], code = 3, length = 0, lwd = 1)
  arrows(x_coor[sel_ar], pars[sel_ar, 5], y1 = pars[sel_ar, 6], pch = 16, col = cols[rep(c(1,2,2,1), each = 4)][sel_ar], code = 3, length = 0, lwd = 3)
  points(x_coor[sel_ar], pars[sel_ar, "Estimate"], pch = 16, col = cols[rep(c(1,2,2,1), each = 4)][sel_ar])
  box(bty = "l")
  axis(2, labels = c(0.3,1,3,10,30,100), at = log(c(0.3,1,3,10,30,100)), las = 2)
  axis(1, labels = rep(labs, 4)[sel_ar], at = x_coor[sel_ar], las = 2, tick = FALSE)
  text(c(2.5,7.5,12.5,17.5), ycountry, clabs, col = cols[c(1,2,2,1)])
  text(1, log(100), group, cex = 2, adj = 0)
  if (!is.null(sel_spec)) 
    data.frame(X = x_jit, Y = log(dat$X2C_pg)[sel_obs], col = col_sp, sp = dat$species[sel_obs], is_max = is_max) else pars
}
aux_plot_mgf <- function(mod, dat, sp = TRUE, plot = TRUE){
  pars <- prep_pars_mgf(mod)
  # cols <- c("lightgreen", "darkgreen")
  cols <- c("blue", "red")
  clabs <- c("Argentina", "Bolivia", "Ecuador", "USA")
  
  if (plot) {
    par(mai = c(1, 0.8, 0.1, 0.1))
    plot(c(0.5,4.5), range(log(dat$X2C_pg)), type = "n", axes = FALSE, xlab = "", ylab = "Genome size (pg)")
    if (sp) points(jitter(as.numeric(factor(dat$country))), log(dat$X2C_pg), col = "grey", pch = (1:2)[1 + (dat$order == "monocots")])
    arrows(1:4, pars[, 3], y1 = pars[, 4], pch = 16, col = cols[c(1,2,2,1)], code = 3, length = 0, lwd = 1)
    arrows(1:4, pars[, 5], y1 = pars[, 6], pch = 16, col = cols[c(1,2,2,1)], code = 3, length = 0, lwd = 3)
    points(1:4, pars[, "Estimate"], pch = 16, col = cols[c(1,2,2,1)])
    box(bty = "l")
    axis(2, labels = c(0.3,1,3,10,30,100), at = log(c(0.3,1,3,10,30,100)), las = 2)
    axis(1, labels = clabs, at = 1:4, las = 2, tick = FALSE, col = cols[c(1,2,2,1)])
  }
  pars
}
aux_plot_me <- function(mod, dat, sp = TRUE){
  pars <- prep_pars_me(mod)
  aux_x <- as.numeric(factor(dat$country)) + (as.numeric(factor(dat$order)) - 1) * 5
  cols <- c("blue", "red")
  clabs <- c("Argentina", "Bolivia", "Ecuador", "USA")
  x_coor <- c(1:4,6:9)
  
  par(mai = c(0.4, 0.8, 0.1, 0.1))
  plot(c(0.5,9.5), range(log(dat$X2C_pg)) + c(-0.3,0), type = "n", axes = FALSE, xlab = "", ylab = "Genome size (pg)")
  if (sp) points(jitter(aux_x), log(dat$X2C_pg), col = "grey")
  arrows(x_coor, pars[, 3], y1 = pars[, 4], col = cols[c(1,2,2,1)], code = 3, length = 0, lwd = 1)
  arrows(x_coor, pars[, 5], y1 = pars[, 6], col = cols[c(1,2,2,1)], code = 3, length = 0, lwd = 3)
  points(x_coor, pars[, "Estimate"], pch = 16, col = cols[c(1,2,2,1)])
  box(bty = "l")
  axis(2, labels = c(0.3,1,3,10,30,100), at = log(c(0.3,1,3,10,30,100)), las = 2)
  axis(1, labels = c("Eudicots", "Monocots"), at = c(2.5,7.5), tick = FALSE)
  text(x_coor, log(0.2), clabs, col = cols[c(1,2,2,1)], cex = 0.8)
  pars
}

# png("figures/Fig2_country.png", width = 4800, height = 4800, res = 720)
round(exp(aux_plot_mgf(mod2_country, gsm2)), 2)[, c(1,3,4)]
legend("topright", pch = 1:2, legend = c("Eudicots", "Monocots"), bty = "n")

# png("figures/Fig3_gfcountry.png", width = 4800, height = 4800, res = 720)
round(exp(aux_plot(mod2_gfcountry, "", gsm2)), 2)[, c(1,3,4)]

# figure S1
cname <- function(x) gsub("_", " ", sub("[1-9]$", "", x))
# png("figures/FigS1_selspecies.png", width = 4800, height = 4800, res = 720)
set.seed(10)
sdat <- aux_plot(mod2_gfcountry, "", gsm2, expand = c(-0.5,0.5), ycountry = log(0.17), xlim = c(0.2,19.8),
  sel_spec = c(0,0,1,1,1,1,1,1, 1,0,0,1,0,1,1,1, 0,1,1,1,1,1,1,0, 1,1,1,1,0,1,1,0))
sdatB <- sdat[sdat$col == "black", ]
adj_aux <- data.frame(rbind(rep(0.5, nrow(sdatB)), c(1.5,-1.0)[sdatB$is_max + 1]))
invisible(Map(text, sdatB$X, sdatB$Y, cname(sdatB$sp), adj = adj_aux, srt = 0, cex = 0.7))

#_