
###############################################################################
# LCP AND AFF FUNCTION
###############################################################################

unga_proportion_metrics <- function(member_country_list,
                                    cluster_map,
                                    affiliation_countries) {
  
  country_names <- toupper(trimws(as.character(cluster_map$country)))
  cluster_labels <- as.character(cluster_map$cluster)
  
  members <- unique(toupper(trimws(as.character(member_country_list))))
  
  affiliation_countries <- unique(
    toupper(trimws(as.character(affiliation_countries)))
  )
  
  ## Keep valid country-cluster assignments
  valid <- !is.na(country_names) & country_names != "" &
    !is.na(cluster_labels) & cluster_labels != ""
  
  full_map <- data.frame(
    country = country_names[valid],
    cluster = cluster_labels[valid],
    stringsAsFactors = FALSE
  )
  
  ## One cluster assignment per country
  if (anyDuplicated(full_map$country)) {
    stop("cluster_map must have only one cluster assignment per country.")
  }
  
  ## Group members present in UNGA data in year y
  group_map <- full_map[
    full_map$country %in% members,
    ,
    drop = FALSE
  ]
  
  n_members_y <- nrow(group_map)
  
  ## Handle no observed group members
  if (n_members_y == 0L) {
    return(list(
      prop_us = NA_real_,
      prop_ch = NA_real_,
      prop_rus = NA_real_,
      prop_lc = NA_real_
    ))
  }
  
  ###########################################################################
  ## LARGEST CLUSTER PROPORTION
  ###########################################################################
  
  cluster_sizes <- table(group_map$cluster)
  
  prop_lc <- as.numeric(max(cluster_sizes) / n_members_y)
  
  ###########################################################################
  ## REFERENCE COUNTRY AFFILIATION
  ###########################################################################
  
  calculate_aff <- function(reference_country) {
    
    if (!(reference_country %in% affiliation_countries)) {
      return("not_applicable")
    }
    
    ## Identify reference country using FULL cluster map
    ref_row <- full_map[
      full_map$country == reference_country,
      ,
      drop = FALSE
    ]
    
    if (nrow(ref_row) == 0L) {
      return(NA_real_)
    }
    
    ref_cluster <- ref_row$cluster[1]
    
    ## Proportion of group members in reference country's cluster
    as.numeric(
      sum(group_map$cluster == ref_cluster) / n_members_y
    )
  }
  
  prop_usa <- calculate_aff("UNITED STATES")
  prop_china <- calculate_aff("CHINA")
  prop_russia <- calculate_aff("RUSSIA")
  
  return(list(
    prop_us = prop_usa,
    prop_ch = prop_china,
    prop_rus = prop_russia,
    prop_lc = prop_lc
  ))
}

