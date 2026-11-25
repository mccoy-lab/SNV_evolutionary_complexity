#!/usr/bin/env Rscript
# Add bootstrap support to a tree, root it on the outgroup, then drop the outgroup tip.
#
# USAGE: root_and_prune.R <in.nwk> <support.nwk> <outgroup> <out.rooted.nwk> <out.pruned.nwk>
#   in.nwk:         tree with the final branch lengths
#   support.nwk:    same topology with support values as node labels (RAxML-NG supportFBP, MPBoot treefile)
#   out.rooted.nwk: rooted, outgroup kept, support as node labels
#   out.pruned.nwk: rooted, outgroup dropped (input to stochastic character mapping)

suppressPackageStartupMessages({
    library(ape)
    library(phangorn)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5) stop("usage: root_and_prune.R <in.nwk> <support.nwk> <outgroup> <out.rooted.nwk> <out.pruned.nwk>")
in_tree <- args[1]; support_tree <- args[2]; outgroup <- args[3]; out_rooted <- args[4]; out_pruned <- args[5]

tree <- read.tree(in_tree)
support <- read.tree(support_tree)
if (!outgroup %in% tree$tip.label) stop(sprintf("outgroup '%s' is not a tip of %s", outgroup, in_tree))
if (!setequal(tree$tip.label, support$tip.label)) stop("the tree and the support tree have different tips")
if (RF.dist(tree, support, rooted = FALSE) != 0) stop("the tree and the support tree have different topologies")

# Support of each split of the tree, from the matching split of the support tree
tree$node.label <- NULL
tree <- addConfidences(tree, support)
support_value <- suppressWarnings(as.numeric(tree$node.label))   # labels may come back as text; "" -> NA
tree$node.label <- ifelse(is.na(support_value), "", as.character(round(support_value)))

# edgelabel = TRUE: support belongs to splits, so it moves with them when the root changes
rooted <- root(tree, outgroup = outgroup, resolve.root = TRUE, edgelabel = TRUE)
rooted$node.label[is.na(rooted$node.label)] <- ""   # the new root node has no support
write.tree(rooted, out_rooted)

pruned <- drop.tip(rooted, outgroup)
pruned$node.label[is.na(pruned$node.label)] <- ""
if (!is.rooted(pruned)) stop("tree is unrooted after dropping the outgroup")
write.tree(pruned, out_pruned)

message(sprintf("%s: %d tips rooted on %s; %d tips after dropping it; support from %s",
                in_tree, Ntip(rooted), outgroup, Ntip(pruned), support_tree))
