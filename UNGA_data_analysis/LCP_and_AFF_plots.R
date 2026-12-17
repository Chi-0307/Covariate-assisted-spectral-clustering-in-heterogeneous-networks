##========DESCRIPTION OF THE CODE===============================================
## It loads the unga metric function. Unga metric function gives affiliation plots and LCP plots.
## It preloads the basic het-cov,hom-cov,het and hom functions, each of which produces a cluster map i.e a clustering of the countries into 3 clusters
## This code produces LCP plots for BRICS,SCO,LA(for each of the methods).
## Also produces plots for Affiliation for the above mentioned organizations(for each of the methods).
## calculating affiliations and lc proportions for different years for different institutions(say, sco, eu, brics etc.)
###############################################################################
# UNGA clustering: BRICS, SCO, and LA only
# Years: 1990-2000
# K = 3
# Methods:
#   1. Multi-Cov-SC
#   2. Uni-Cov-SC
#   3. Multi-SC
#   4. Uni-SC
#
# Outputs: 9 plots displayed
###############################################################################
library(future)
library(future.apply)
library(parallel)
# 
source("UNGA_data_analysis/unga_metrics.R")
source("UNGA_data_analysis/Helpers.R")

n_workers <- max(1L, parallel::detectCores() - 1L)
plan(multisession, workers = n_workers)

years <- 1990:2000

###############################################################################
# GROUP DEFINITIONS
###############################################################################

## BRICS
brics_countries <- c(
  "BRAZIL", "RUSSIA", "INDIA", "CHINA"
)

## SCO
sco_countries <- c(
  "CHINA", "RUSSIA", "KAZAKHSTAN",
  "KYRGYZSTAN", "TAJIKISTAN", "UZBEKISTAN"
)

## LA countries
la_countries <- c(
  "ARGENTINA", "BOLIVIA", "BRAZIL", "CHILE",
  "COLOMBIA", "ECUADOR", "MEXICO", "PARAGUAY",
  "PERU", "URUGUAY", "VENEZUELA", "CUBA", "PANAMA"
)



## Reference countries
reference_countries <- c("RUSSIA", "CHINA")

###############################################################################
# 1. UNI-COV-SC: HOM-COV
###############################################################################

results_gdp_homcov_90_00 <- future_lapply(years, function(yr) {
  
  hom_cov_unga_final(
    input_year = yr,
    similarity_measure = "cosine",
    threshold = "q2",
    K = 3,
    wdi_indicators = "NY.GDP.PCAP.CD",
    include_hdi = "no"
  )
  
})


###############################################################################
# 2. UNI-SC: HOM-NO-COV
###############################################################################

results_gdp_homnocov_90_00 <- future_lapply(years, function(yr) {
  
  hom_unga_clustering(
    input_year = yr,
    similarity_measure = "cosine",
    threshold = "q2",
    K = 3
  )
  
})


###############################################################################
# 3. MULTI-COV-SC: HET-COV
###############################################################################

results_gdp_hetcov_90_00 <- future_lapply(years, function(yr) {
  
  het_cov_unga_final(
    input_year = yr,
    K = 3,
    method = "het_yes_cov",
    wdi_indicators = "NY.GDP.PCAP.CD",
    include_hdi = "no"
  )
  
})


###############################################################################
# 4. MULTI-SC: HET-NO-COV
###############################################################################

results_gdp_hetnocov_90_00 <- future_lapply(years, function(yr) {
  
  het_cov_unga_final(
    input_year = yr,
    K = 3,
    method = "het_no_cov",
    wdi_indicators = "NY.GDP.PCAP.CD",
    include_hdi = "no"
  )
  
})


## Stop parallel execution after clustering
plan(sequential)


###############################################################################
# COLLECT CLUSTERING RESULTS
###############################################################################

cluster_results <- list(
  
  "Multi-Cov-SC" = results_gdp_hetcov_90_00,
  
  "Uni-Cov-SC" = results_gdp_homcov_90_00,
  
  "Multi-SC" = results_gdp_hetnocov_90_00,
  
  "Uni-SC" = results_gdp_homnocov_90_00
  
)


###############################################################################
# DIAGNOSTIC: group members matched in each method's cluster map, per year
# (checks country-name matching and that |G_y| is the same across methods)
###############################################################################

diag_tbl <- do.call(rbind, lapply(names(cluster_results), function(m) {
  do.call(rbind, lapply(seq_along(years), function(i) {
    cm <- cluster_results[[m]][[i]]
    cn <- toupper(trimws(as.character(cm$country)))
    cl <- as.character(cm$cluster)
    ok <- !is.na(cn) & cn != "" & !is.na(cl) & cl != ""
    data.frame(method = m, year = years[i],
               BRICS = sum(brics_countries %in% cn[ok]),
               SCO   = sum(sco_countries   %in% cn[ok]),
               LA    = sum(la_countries    %in% cn[ok]),
               has_RUSSIA = "RUSSIA" %in% cn[ok],
               has_CHINA  = "CHINA"  %in% cn[ok])
  }))
}))
print(diag_tbl)

# missing_sco <- sapply(seq_along(years), function(i) {
#   cn <- toupper(trimws(as.character(cluster_results[[1]][[i]]$country)))
#   paste(setdiff(sco_countries, cn), collapse = ", ")
# })
# names(missing_sco) <- years
# print(missing_sco)

###############################################################################
# CALCULATE LCP AND AFF FOR EACH GROUP AND METHOD
###############################################################################

calculate_group_metrics <- function(cluster_maps, group_members) {
  
  yearly_metrics <- lapply(seq_along(years), function(i) {
    
    unga_proportion_metrics(
      member_country_list = group_members,
      cluster_map = cluster_maps[[i]],
      affiliation_countries = reference_countries
    )
    
  })
  
  data.frame(
    
    year = years,
    
    LCP = vapply(
      yearly_metrics,
      function(x) x$prop_lc,
      numeric(1)
    ),
    
    AFF_China = vapply(
      yearly_metrics,
      function(x) x$prop_ch,
      numeric(1)
    ),
    
    AFF_Russia = vapply(
      yearly_metrics,
      function(x) x$prop_rus,
      numeric(1)
    )
    
  )
  
}


###############################################################################
# BRICS METRICS
###############################################################################

brics_metrics <- lapply(
  cluster_results,
  calculate_group_metrics,
  group_members = brics_countries
)


###############################################################################
# SCO METRICS
###############################################################################

sco_metrics <- lapply(
  cluster_results,
  calculate_group_metrics,
  group_members = sco_countries
)


###############################################################################
# LATIN AMERICA METRICS
###############################################################################

la_metrics <- lapply(
  cluster_results,
  calculate_group_metrics,
  group_members = la_countries
)


###############################################################################
# PLOTTING FUNCTIONS
###############################################################################

method_colours <- c(
  
  "Multi-Cov-SC" = "red3",
  
  "Uni-Cov-SC" = "royalblue1",
  
  "Multi-SC" = "tan4",
  
  "Uni-SC" = "limegreen"
  
)


method_symbols <- c(
  
  "Multi-Cov-SC" = 16,
  
  "Uni-Cov-SC" = 17,
  
  "Multi-SC" = 15,
  
  "Uni-SC" = 18
  
)


plot_group_metric <- function(group_name,
                              group_metrics,
                              metric_name,
                              y_axis_label) {
  
  method_names <- names(group_metrics)
  
  first_method <- method_names[1]
  
  ## First method
  plot(
    
    x = group_metrics[[first_method]]$year,
    
    y = group_metrics[[first_method]][[metric_name]],
    
    type = "o",
    
    pch = method_symbols[first_method],
    
    lwd = 2,
    
    col = method_colours[first_method],
    
    ylim = c(0, 1),
    
    xlab = "Year",
    
    ylab = y_axis_label,
    
    cex.lab = 0.7,
    
    main = paste(group_name, "-", y_axis_label)
    
  )
  
  
  ## Remaining methods
  for (method in method_names[-1]) {
    
    lines(
      
      x = group_metrics[[method]]$year,
      
      y = group_metrics[[method]][[metric_name]],
      
      type = "o",
      
      pch = method_symbols[method],
      
      lwd = 2,
      
      col = method_colours[method]
      
    )
    
  }
  
  
  ## Legend
  # legend(
  #   
  #   "bottomleft",
  #   
  #   legend = method_names,
  #   
  #   col = method_colours[method_names],
  #   
  #   pch = method_symbols[method_names],
  #   
  #   lwd = 1.2,
  #   
  #   cex = 0.75,
  #   
  #   x.intersp = 0.5,
  #   
  #   y.intersp = 0.8,
  #   
  #   bty = "n"
  #   
  # )
  
  invisible(NULL)
  
}

######### START PLOTTING ######################################################

###############################################################################
# BRICS PLOTS
###############################################################################

## Plot 1: BRICS LCP

plot_group_metric(
  
  group_name = "BRICS",
  
  group_metrics = brics_metrics,
  
  metric_name = "LCP",
  
  y_axis_label = "Largest Cluster Proportion"
  
)


## Plot 2: BRICS China affiliation

plot_group_metric(
  
  group_name = "BRICS",
  
  group_metrics = brics_metrics,
  
  metric_name = "AFF_China",
  
  y_axis_label = "Affiliation(China)"
  
)


## Plot 3: BRICS Russia affiliation

plot_group_metric(
  
  group_name = "BRICS",
  
  group_metrics = brics_metrics,
  
  metric_name = "AFF_Russia",
  
  y_axis_label = "Affiliation(Russia)"
  
)


###############################################################################
# SCO PLOTS
###############################################################################

## Plot 4: SCO LCP

plot_group_metric(
  
  group_name = "SCO",
  
  group_metrics = sco_metrics,
  
  metric_name = "LCP",
  
  y_axis_label = "Largest Cluster Proportion"
  
)


## Plot 5: SCO China affiliation

plot_group_metric(
  
  group_name = "SCO",
  
  group_metrics = sco_metrics,
  
  metric_name = "AFF_China",
  
  y_axis_label = "Affiliation(China)"
  
)


## Plot 6: SCO Russia affiliation

plot_group_metric(
  
  group_name = "SCO",
  
  group_metrics = sco_metrics,
  
  metric_name = "AFF_Russia",
  
  y_axis_label = "Affiliation(Russia)"
  
)


###############################################################################
# LA PLOT
###############################################################################

## Plot 7: Latin America LCP

plot_group_metric(
  
  group_name = "Latin America",
  
  group_metrics = la_metrics,
  
  metric_name = "LCP",
  
  y_axis_label = "Largest Cluster Proportion"
  
)


# ## Plot 8: Latin America China affiliation
# 
# plot_group_metric(
#   
#   group_name = "Latin America",
#   
#   group_metrics = la_metrics,
#   
#   metric_name = "AFF_China",
#   
#   y_axis_label = "Affiliation(China)"
#   
# )
# 
# 
# ## Plot 9: Latin America Russia affiliation
# 
# plot_group_metric(
# 
#   group_name = "Latin America",
# 
#   group_metrics = la_metrics,
# 
#   metric_name = "AFF_Russia",
# 
#   y_axis_label = "Affiliation(Russia)"
# 
# )


###############################################################################
# plots displayed one by one 
###############################################################################

