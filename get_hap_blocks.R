################################################################################
# This script contains code to estimate haplotype blocks in the DO using the
# 36-state genoprobs. It does this by crawling along the probabilities,
# looking for markers which are highly correlated with the current marker.
# The first marker to show low correlation with the current marker is taken
# to be the end of one haplotype block.
# The first function estimates haplotype blocks for ONE SAMPLE on ONE
# CHROMOSOME.
# The second function accepts a qtl2-style genoprobs object and at qtl2-style
# marker map and estimates the haplotype blocks for all samples on all 
# chromosomes.
# The functions are currently SLOW.
# 
# Daniel Gatti
# dan.gatti@jax.org
# 2025-01-16

##########
# Estimate the haplotype blocks for ONE SAMPLE on ONE CHROMOSOME.
# This function crawls along the probability correlation matrix and
# searches for haplotype blocks by finding markers which are highly
# correlated with the first marker in the block. 
# Arguments:
# probs: numeric matrix containing the 36-state genoprobs for
#        one sample on one chromosome. Genotype states in rows
#        and markers in columns. Dimensions must have dimnames.
# mkrs: numeric vector containing the marker positions for the
#       markers in probs. Must be named. Markers must already 
#       be in the same order as probs.
# cor_thr: numeric value indicating the correlation with the proximal 
#          genoprobs at which the end of a hplotype block will be called. 
#          Default = 0.5. 
# alt_prob_thr: numeric value indicating the mean block probability below which
#               alternate genotypes will be listed. Default = 0.9.
#
# Returns: data.frame with one row per haplotype block containing:
#   prox_marker: character string containing the proximal marker.
#   dist_marker: character string containing the distal marker.
#   prox_pos: numeric value containing the proximal marker position.
#   dist_pos: numeric value containing the distal marker position.
#   gt: character string containing the genotype with the highest probability.
#   mean_prob: numeric value containing the mean block probability for the 
#              genotype in "gt".
#   prox_idx: numeric value containing the proximal marker index.
#   dist_idx: numeric value containing the distal marker index.
#   alt_gt: charater string containing other genotype with high probabilities.
#           Each genotype separated by a ";".
#   alt_prob: numeric values containing the mean block probability for the
#             alternate strains listed in "alt_gt". Values separated by ":".
get_blocks_1sample = function(probs, mkrs, cor_thr = 0.5, alt_prob_thr = 0.9) {

  states  = rownames(probs)
  markers = colnames(probs)
  n_mkr   = length(markers)
  blocks  = list()
  prox    = 1

  # While the proximal index is less than the number of markers.
  while(prox < n_mkr) {

    # Correlate with a window of distal markers, doubling it until a marker
    # below cor_thr is found or the chromosome ends, so the cost scales with
    # the block length rather than the chromosome length.
    # w is the number of markers to corrrelate with the current marker.
    w = 200
    repeat {
      # Get the correlation range.
      rng = prox:min(prox + w - 1, n_mkr)
      # Select the markers which are correlated with the current marker.
      wh  = which(cor(probs[,prox], probs[,rng])[1,] < cor_thr)
      
      if(length(wh) > 0 | max(rng) == n_mkr) break
      w = w * 2
    } # repeat

    # Increment the distance index.
    dist = if(length(wh) == 0) n_mkr else min(wh) + prox - 2

    if(prox != dist) {
      # Get the mean probability for each genotype state.
      rm_probs = sort(rowMeans(probs[,prox:dist]), decreasing = TRUE)
      # Get the number of genotype states which are greater than the alt prob threshold.
      num_gt   = min(which(cumsum(rm_probs) >= alt_prob_thr))
      alt      = 2:num_gt

      # Build the return value.
      blocks[[length(blocks) + 1]] = data.frame(prox_marker = markers[prox],
                                               dist_marker = markers[dist],
                                               prox_pos    = mkrs[prox],
                                               dist_pos    = mkrs[dist],
                                               gt          = names(rm_probs)[1],
                                               mean_prob   = rm_probs[[1]],
                                               prox_idx    = prox,
                                               dist_idx    = dist,
                                               alt_gt      = if(num_gt > 1) paste(names(rm_probs)[alt], collapse = ';') else NA_character_,
                                               alt_prob    = if(num_gt > 1) paste(round(rm_probs[alt], 4), collapse = ';') else NA_character_)
    } # if(prox != dist)

    prox = dist + 1
  } # while(prox < n_mkr)

  # Return the blocks.
  do.call(rbind, blocks)
  
} # get_blocks_1sample()


##########
# This function estimates the haplotype blocks in the DO for all samples
# on all chromosomes.
# Arguments:
# probs: list which is a qtl2-style genoprobs object. Each list element
#        is a 3-dimensional array with samples in rows, 36 genotype states
#        in columns, and markers in slices. All dimensions must have dimnames.
#        The list element names are chromosomes. Marker names must match 
#        those in "map".
# map: list which is a qtl2-style marker map. Each list element is a numeric
#      vector containing marker positions in Mb. The vector names must be
#      marker names. The list element names are chromosomes. Marker names
#      must match those in "probs".
# cor_thr: numeric value indicating the correlation with the proximal 
#          genoprobs at which the end of a hplotype block will be called. 
#          Default = 0.5. 
# alt_prob_thr: numeric value indicating the mean block probability below which
#               alternate genotypes will be listed. Default = 0.9.
# NOTE: I tried to parallelize this with foreach and doParallel, but the
# workers couldn't find the get_blocks_1sample() function even though it
# was in the environment when I called %dopar%.
get_hap_blocks = function(probs, map, cor_thr = 0.5, alt_prob_thr = 0.9) {

  # Verify that probs and map have the same length.
  if(length(probs) != length(map)) {
    stop(paste0('get_hap_blocks: probs (', length(probs), ') and map (',
         length(map), ') must have the same length.'))
  } # if(length(probs) != length(map)

  # Verify that probs and map have the same chromsome names.
  if(!all(names(probs) == names(map))) {
    stop(paste0('get_hap_blocks: probs and map must have the same chromosome ',
         'names in the same order.'))
  } # if(!all(names(probs) == names(map)))

  # Verify that we have a 36-state genoprobs object.
  if(ncol(probs[[1]]) != 36) {
    stop('get_hap_blocks: This function only works with the 36-state genoprobs.')
  } # if(ncol(probs[[1]]) != 36)

  # Verify that the markers are the same between probs and map.
  for(chr in seq_along(probs)) {

    if(!all(names(map[[chr]]) == dimnames(probs[[chr]])[[3]])) {
      stop(paste0('get_hap_blocks: Markers do not match between probs and map',
                  ' on chromosome', names(map)[chr]))
    } # if(!all(names(map[[chr]]) == dimnames(probs[[chr]])[[3]]))

  } # for(chr)

  # Estimate haplotype blocks for all samples on all chromosomes.
  hap_blocks = setNames(vector('list', length(probs)), names(probs))

  for(chr in seq_along(probs)) {

    t1 = proc.time()
    message(paste('CHR:', chr))

    for(sample in 1:nrow(probs[[chr]])) {

      sample_blocks = get_blocks_1sample(probs[[chr]][sample,,], map[[chr]], 
                                         cor_thr, alt_prob_thr)
      sample_blocks = cbind(id  = rownames(probs[[chr]])[sample], 
                            chr = names(probs)[chr], 
                            sample_blocks)

      hap_blocks[[chr]] = rbind(hap_blocks[[chr]], sample_blocks)

    } # for(sample)

    message(proc.time()[3] - t1[3])

  } # for(chr)

  # Combine the haplotype blocks from all chromosomes.
  hap_blocks           = do.call(rbind, hap_blocks)
  rownames(hap_blocks) = NULL
  
  return(hap_blocks)

} # get_hap_blocks()


