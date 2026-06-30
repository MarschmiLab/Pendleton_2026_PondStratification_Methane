require(extraDistr)

rarefy_sample <- function(otu_vector, steps, iterations, sample_id){
  
  total <- sum(otu_vector)
  
  depths <- seq.int(from = 1, to = total, length.out = steps) %>% floor()
  
  map(depths, \(d){
    
    counts <- extraDistr::rmvhyper(iterations, otu_vector, d)
    
    rel_counts <- counts / d
    
    hill1 = exp(
      (rel_counts * log(rel_counts)) %>% 
      rowSums(na.rm = TRUE)*(-1)
      )
    
    hill2 = 1 / rowSums(rel_counts * rel_counts)
    
    data.frame(sample_id = sample_id,
               depth = d,
               hill0 = rowSums(counts != 0),
               hill1 = hill1,
               hill2 = hill2)
  }) %>%
    bind_rows()
}

fast_rarefaction_curves <- function(physeq, iterations, steps){
  df <- physeq %>%
    otu_table() %>% 
    data.frame()
  
  map2(df, colnames(df), \(x,y)rarefy_sample(x, iterations = iterations, steps = steps, sample_id = y)) %>%
    bind_rows()
  
}

