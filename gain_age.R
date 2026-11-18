#!/usr/bin/env Rscript
# Age of a trait from a PastML ancestral-state reconstruction.
#
# Given a phylogeny and the marginal probabilities PastML inferred for a binary character, this
# finds where the trait was GAINED and measures, for every tip that carries it, how far it sits
# below the gain - in the branch-length units of the tree.
#
#   present        a node carries the trait when P(state) >= --threshold. Tips are not inferred:
#                  they keep their observed state from --tips.
#   gain           a present node whose parent is absent, or a present root. A tree can have
#                  several; they are all reported.
#   largest gain   the gain covering the most present tips. The age of a tip is its depth minus
#                  the depth of that gain, so tips outside it get NA.
#   stem variants  the same ages plus the branch leading INTO the node, i.e. the oldest the trait
#                  could be if it appeared right after the parent node.
#
# Usage:
#   Rscript gain_age.R --tree TREE.nwk --marginal MARGINAL.tab --tips TIPS.csv --out DIR
#
#   --tree       Newick with INTERNAL NODE LABELS. Use the named tree PastML writes
#                (named.tree_*.nwk): its labels are what the marginal table is keyed on.
#   --marginal   PastML marginal probabilities, tab-separated, first column 'node' and one
#                column per state (marginal_probabilities.character_*.model_*.tab).
#   --tips       Observed tip states, comma-separated, columns id,state (PastML's input metadata).
#   --out        Output directory. Written there:
#                  tip_ages.tsv   one row per tip carrying the trait
#                  gains.tsv      one row per gain
#                  summary.tsv    one row for the whole tree
#   --state      Which state counts as "present". Default "1".
#   --threshold  Minimum probability for an internal node to count as present. Default 0.5.
#   --id-col / --state-col   Column names in --tips. Default "id" and the second column.
#
# Needs R with ape (tested with ape 5.8-1 on R 4.5.2).

suppressMessages(library(ape))

args <- commandArgs(trailingOnly = TRUE)
get <- function(flag, default = NULL) {
    i <- match(flag, args)
    if (is.na(i)) return(default)
    if (i == length(args)) stop(flag, " needs a value")
    args[i + 1]
}
if (length(args) == 0 || "--help" %in% args || "-h" %in% args) {
    cat(paste(readLines(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))[2:34],
              collapse = "\n"), "\n")
    quit(status = 0)
}
TREE  <- get("--tree");     MARG <- get("--marginal")
TIPS  <- get("--tips");     OUT  <- get("--out", ".")
STATE <- get("--state", "1")
THRESHOLD <- as.numeric(get("--threshold", "0.5"))
ID_COL <- get("--id-col", "id"); STATE_COL <- get("--state-col", NA)
for (f in c(TREE, MARG, TIPS)) if (is.null(f) || !file.exists(f)) stop("missing or unreadable file: ", f)
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

tree <- read.tree(TREE)
if (is.null(tree$node.label) || !any(nzchar(tree$node.label)))
    stop("the tree has no internal node labels; use PastML's named.tree_*.nwk")

marg <- read.delim(MARG, check.names = FALSE, colClasses = c(node = "character"))
if (!STATE %in% names(marg))
    stop("state '", STATE, "' is not a column of ", MARG, "; columns: ", paste(names(marg), collapse = ", "))
p <- setNames(marg[[STATE]], marg$node)

tips <- read.csv(TIPS, colClasses = "character")
if (is.na(STATE_COL)) STATE_COL <- setdiff(names(tips), ID_COL)[1]
obs <- setNames(as.numeric(tips[[STATE_COL]] == STATE), tips[[ID_COL]])
p[names(obs)] <- obs                       # tips keep their observed state, never the inferred one

n_tips <- Ntip(tree)
node_names <- c(tree$tip.label, tree$node.label)
missing <- setdiff(node_names, names(p))
if (length(missing)) stop(length(missing), " node(s) of the tree are absent from the marginal table, e.g. ",
                          paste(head(missing, 3), collapse = ", "))
present <- p[node_names] >= THRESHOLD
depth <- node.depth.edgelength(tree)
tips_under <- function(node) if (node <= n_tips) node else
    match(extract.clade(tree, node)$tip.label, tree$tip.label)
# branch leading INTO a node from its parent; 0 at the root
stem_length <- function(node) if (node == n_tips + 1) 0 else tree$edge.length[tree$edge[, 2] == node]

present_tips <- which(present[1:n_tips])
if (!length(present_tips)) stop("no tip carries state '", STATE, "'")
mrca <- if (length(present_tips) == 1) present_tips else getMRCA(tree, present_tips)

gains <- tree$edge[present[tree$edge[, 2]] & !present[tree$edge[, 1]], 2]
if (present[n_tips + 1]) gains <- c(gains, n_tips + 1)
size <- sapply(gains, function(g) sum(present[tips_under(g)]))
big <- gains[which.max(size)]
in_big <- present_tips %in% tips_under(big)

write.table(data.frame(
    node = node_names[gains], P = round(p[node_names[gains]], 4),
    tips_present = size, tips_in_clade = sapply(gains, function(g) length(tips_under(g))),
    stem_length = round(sapply(gains, stem_length), 6),
    is_largest = gains == big)[order(-size), ],
    file.path(OUT, "gains.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

write.table(data.frame(
    tips_present = length(present_tips), gains = length(gains), gains_3plus_tips = sum(size >= 3),
    largest_gain_node = node_names[big], largest_gain_P = round(p[node_names[big]], 4),
    largest_gain_tips = sum(in_big),
    largest_gain_pct = round(100 * sum(in_big) / length(present_tips), 1),
    MRCA_node = node_names[mrca], MRCA_P = round(p[node_names[mrca]], 4),
    MRCA_tips = length(present_tips), threshold = THRESHOLD, state = STATE),
    file.path(OUT, "summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

write.table(data.frame(
    tip = tree$tip.label[present_tips],
    age_MRCA = round(depth[present_tips] - depth[mrca], 6),
    age_MRCA_stem = round(depth[present_tips] - depth[mrca] + stem_length(mrca), 6),
    in_largest_gain = in_big,
    age_largest_gain = ifelse(in_big, round(depth[present_tips] - depth[big], 6), NA),
    age_largest_gain_stem = ifelse(in_big, round(depth[present_tips] - depth[big] + stem_length(big), 6), NA)),
    file.path(OUT, "tip_ages.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

cat(sprintf("%d tips with state '%s'; %d gain(s); largest %s (P=%.4f) covering %d tips -> %s\n",
            length(present_tips), STATE, length(gains), node_names[big],
            p[node_names[big]], sum(in_big), OUT))
