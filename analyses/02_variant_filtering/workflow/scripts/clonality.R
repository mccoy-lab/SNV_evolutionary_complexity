#!/usr/bin/env Rscript
# Clonality of each clone from its somatic VAFs, by binomial mixture modelling
#
# The mixture model is Sequoia's (Coorens et al. 2024, build_phylogeny.R --mixmodel)
#   - per clone, the PASS autosomal SNVs where it has more than min_alt - 1 alt reads (Sequoia: NV > 3)
#   - a binomial mixture of 1 to max_components components, truncated below min_alt alt reads, fit by EM from
#     k-means starting values; the number of components is chosen by BIC
#   - the major component is the one with the largest mixture weight (shortTL); the clone is clonal when that
#     component's VAF is above min_vaf (shortTL: 0.40). Clones with min_sites or fewer sites are not fit and,
#     as in shortTL, not kept.
#
# Usage: Rscript clonality.R <counts.tsv.gz> <samples.txt> <settings.json> <table.tsv> <clonal.txt> <plot.pdf>
#   counts: chrom, pos, sample, nv, nr (no header), one row per PASS autosomal site and clone with nv >= min_alt

suppressMessages({
  library(data.table)
  library(ggplot2)
  library(cowplot)
  library(colorspace)
})

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 6)
parse_flat_json <- function(txt) {
  # flat JSON object of numbers -> named list (avoids a jsonlite dependency)
  txt <- gsub("[{}\" ]", "", txt)
  kv <- strsplit(strsplit(txt, ",")[[1]], ":")
  setNames(lapply(kv, function(x) as.numeric(x[2])), vapply(kv, `[`, "", 1))
}
cfg <- parse_flat_json(args[3])
min_alt <- cfg$min_alt
log_msg <- function(...) message(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " clonality: ", ...)

#----------------------------------
# Mixture model 
#----------------------------------
binom_mix = function(x,size,nrange=1:3,criterion="BIC",maxit=5000,tol=1e-6, mode="Full"){
  ## Perform the EM algorithm for different numbers of components
  ## Select best fit using the Bayesian Information Criterion (BIC)
  ## or the Akaike information criterion (AIC)
  i=1
  results = list()
  BIC_vec = c()
  AIC_vec = c()

  for (n in nrange){
    ## Initialise EM algorithm with values from kmeans clustering
    init = kmeans(x/size,n)
    prop_init = init$size/length(x)
    p_init = init$centers

    results[[i]] = em.algo(x,size,prop.vector_inits = prop_init,p.vector_inits=p_init,nclust=n,maxit,tol,binom_mode=mode)
    BIC_vec = c(BIC_vec,results[[i]]$BIC)
    AIC_vec = c(AIC_vec,results[[i]]$AIC)
    i=i+1
  }
  if (criterion=="BIC"){
    results[[which.min(BIC_vec)]]$BIC_vec=BIC_vec
    return(results[[which.min(BIC_vec)]])
  }
  if (criterion=="AIC"){
    return(results[[which.min(AIC_vec)]])
  }
}

dbinomtrunc = function(x, size, prob, minx=4) {
  dbinom(x, size, prob) / pbinom(minx-0.1, size, prob, lower.tail=F)
}

estep = function(x,size,p.vector,prop.vector,ncomp, mode){
  ## p.vector = vector of probabilities for the individual components
  ## prop.vector = vector of proportions for the individual components
  ## ncomp = number of components
  p.mat_estep = matrix(0,ncol=ncomp,nrow=length(x))
  for (i in 1:ncomp){
    if(mode=="Truncated") p.mat_estep[,i]=prop.vector[i]*dbinomtrunc(x,size,prob=p.vector[i],minx=min_alt)
    if(mode=="Full") p.mat_estep[,i]=prop.vector[i]*dbinom(x,size,prob=p.vector[i])
  }
  norm = rowSums(p.mat_estep) ## normalise the probabilities
  p.mat_estep = p.mat_estep/norm
  LL = sum(log(norm)) ## log-likelihood

  ## classification of observations to specific components (too crude?)
  which_clust = rep(1,length(x))
  if(ncomp>1){
    which_clust = apply(p.mat_estep, 1, which.max)
  }

  list("posterior"=p.mat_estep,
       "LL"=LL,
       "Which_cluster"=which_clust)
}

mstep = function(x,size,e.step){
  # estimate proportions
  prop.vector_temp = colMeans(e.step$posterior)
  # estimate probabilities
  p.vector_temp = colSums(x/size*e.step$posterior) / colSums(e.step$posterior)

  list("prop"=prop.vector_temp,
       "p"=p.vector_temp)
}

em.algo = function(x,size,prop.vector_inits,p.vector_inits,maxit=5000,tol=1e-6,nclust,binom_mode){
  ## prop.vector_inits =  initial values for the mixture proportions
  ## p.vector_inits =  initial values for the probabilities

  # Initiate EM
  flag = 0
  e.step = estep(x,size,p.vector = p.vector_inits,prop.vector = prop.vector_inits,ncomp=nclust,mode=binom_mode)
  m.step = mstep(x,size,e.step)
  prop_cur = m.step[["prop"]]
  p_cur = m.step[["p"]]
  cur.LL = e.step[["LL"]]
  LL.vector = e.step[["LL"]]

  # Iterate between expectation and maximisation steps
  for (i in 2:maxit){
    e.step = estep(x,size,p.vector = p_cur,prop.vector = prop_cur,ncomp=nclust,mode=binom_mode)
    m.step = mstep(x,size,e.step)
    prop_new = m.step[["prop"]]
    p_new = m.step[["p"]]

    LL.vector = c(LL.vector,e.step[["LL"]])
    LL.diff = abs((cur.LL - e.step[["LL"]]))
    which_clust = e.step[["Which_cluster"]]
    # Stop iteration if the difference between the current and new log-likelihood is less than a tolerance level
    if(LL.diff < tol){ flag = 1; break}

    # Otherwise continue iteration
    prop_cur = prop_new; p_cur = p_new; cur.LL = e.step[["LL"]]

  }
  if(!flag) warning("Didn't converge\n")

  BIC = log(length(x))*nclust*2-2*cur.LL
  AIC = 4*nclust-2*cur.LL
  list("LL"=LL.vector,
       "prop"=prop_cur,
       "p"=p_cur,
       "BIC"=BIC,
       "AIC"=AIC,
       "n"=nclust,
       "Which_cluster"=which_clust)
}

#----------------------------------
# Fit each clone
#----------------------------------
samples <- readLines(args[2])
counts <- fread(cmd = paste("gzip -dc", shQuote(args[1])), header = FALSE,
                col.names = c("chrom", "pos", "sample", "nv", "nr"), colClasses = list(character = 1:3))
if (nrow(counts) == 0) counts <- data.table(chrom = character(), pos = character(), sample = character(),
                                            nv = integer(), nr = integer())
counts <- counts[nv >= min_alt & nr >= nv & nr > 0]
log_msg(nrow(counts), " clone-site counts with >= ", min_alt, " alt reads, ", length(samples), " clones")

fits <- list()
for (s in samples) {
  d <- counts[sample == s]
  n_sites <- nrow(d)
  if (n_sites <= cfg$min_sites) {
    fits[[s]] <- data.table(sample = s, n_sites = n_sites, n_components = NA_integer_, component = NA_integer_,
                            prop = NA_real_, vaf = NA_real_, major = NA, clonal = FALSE, status = "too_few_sites")
    log_msg(s, ": ", n_sites, " sites, too few to fit (not kept)")
    next
  }
  # k-means starting values are random: seed each clone so its fit does not depend on the others
  set.seed(cfg$seed)
  # k-means needs at least as many distinct VAFs as components
  nrange <- seq_len(min(cfg$max_components, length(unique(d$nv / d$nr))))
  res <- binom_mix(d$nv, d$nr, mode = "Truncated", nrange = nrange)
  major <- which.max(res$prop)
  clonal <- res$p[major] > cfg$min_vaf
  fits[[s]] <- data.table(sample = s, n_sites = n_sites, n_components = res$n, component = seq_len(res$n),
                          prop = res$prop, vaf = res$p, major = seq_len(res$n) == major, clonal = clonal,
                          status = ifelse(clonal, "clonal", "non_clonal"))
  log_msg(s, ": ", n_sites, " sites, ", res$n, " component(s), major VAF ", round(res$p[major], 3),
          " (weight ", round(res$prop[major], 2), ") -> ", ifelse(clonal, "clonal", "NON-CLONAL"))
}
tab <- rbindlist(fits)
fwrite(tab, args[4], sep = "\t", na = "NA", quote = FALSE)
kept <- unique(tab[clonal == TRUE, sample])
writeLines(kept, args[5])
log_msg(length(kept), " of ", length(samples), " clones kept; removed: ",
        paste(setdiff(samples, kept), collapse = " "))

#----------------------------------
# Plot: per clone, VAF histogram with the fitted components (truncated binomial at the clone's median depth)
#----------------------------------
greys <- sequential_hcl(7, palette = "Grays")
comp_col <- c(major = "#D99C4C", minor = "#201158")
dens <- rbindlist(lapply(split(tab[!is.na(component)], by = "sample"), function(f) {
  d <- counts[sample == f$sample[1]]
  depth <- round(median(d$nr))
  k <- min_alt:depth
  rbindlist(lapply(seq_len(nrow(f)), function(i) {
    pr <- dbinomtrunc(k, depth, f$vaf[i], minx = min_alt)
    # density on the VAF scale, weighted by the component's share: bin width 1/depth
    data.table(sample = f$sample[i], vaf = k / depth, density = f$prop[i] * pr * depth,
               role = ifelse(f$major[i], "major", "minor"), component = f$component[i])
  }))
}))
lab <- tab[, .(label = if (status[1] == "too_few_sites") sprintf("%s\n%d sites: not fit", sample[1], n_sites[1])
               else sprintf("%s\n%d sites, major VAF %.2f%s", sample[1], n_sites[1], vaf[major %in% TRUE],
                            ifelse(clonal[1], "", "  NON-CLONAL"))), by = sample]
counts[, clone := factor(sample, levels = samples, labels = lab$label[match(samples, lab$sample)])]
dens[, clone := factor(sample, levels = samples, labels = lab$label[match(samples, lab$sample)])]
blank <- data.table(clone = factor(lab$label[match(samples, lab$sample)], levels = levels(counts$clone)))

g <- ggplot(counts, aes(nv / nr)) +
  geom_blank(data = blank, inherit.aes = FALSE) +
  geom_histogram(aes(y = after_stat(density)), binwidth = 0.025, boundary = 0, fill = greys[5],
                 colour = "white", linewidth = 0.2) +
  geom_line(data = dens, aes(vaf, density, colour = role, group = component), linewidth = 0.6) +
  geom_vline(xintercept = cfg$min_vaf, linetype = "dashed", linewidth = 0.3, colour = greys[2]) +
  facet_wrap(~clone, ncol = 6, drop = FALSE, scales = "free_y") +
  scale_colour_manual(values = comp_col, name = "Component") +
  scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1), expand = c(0, 0)) +
  labs(x = "VAF (PASS autosomal SNVs, clone alt reads >= min_alt)", y = "Density",
       title = "Clonality: binomial mixture of each clone's somatic VAFs",
       subtitle = sprintf("Clones whose major component has VAF <= %.2f (dashed) are removed", cfg$min_vaf)) +
  theme_cowplot(font_size = 8) +
  theme(strip.background = element_blank(), strip.text = element_text(hjust = 0, face = "bold", size = 6),
        legend.position = "bottom")
n_rows <- ceiling(length(samples) / 6)
pdf(args[6], width = 12, height = 1.8 * n_rows + 1.5)
print(g)
invisible(dev.off())
