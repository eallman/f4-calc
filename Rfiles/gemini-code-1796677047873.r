# Step 1: Extract and cache f2-statistics from EIGENSTRAT (or PLINK) files
f2_dir <- "toy_data/f2_cache"
extract_f2(
  pref = "toy_data/toy",
  outdir = f2_dir,
  blgsize = 0.05,       # Block jackknife size in Morgans (use 0.05 for real data)
  overwrite = TRUE
)

# Load precomputed f2 blocks into memory
f2_blocks <- f2_from_precomp(f2_dir)

# Step 2: Test for admixture using f3-statistics: f3(PopC; PopA, PopB)
# A significantly negative Z-score (< -3) confirms PopC is admixed between PopA and PopB
f3_res <- f3(f2_blocks, pop1 = "PopC", pop2 = "PopA", pop3 = "PopB")
print(f3_res)

# Step 3: Run an f4-statistic (ABBA-BABA test): f4(Outgroup, PopB; PopA, PopC)
# Tests whether PopB shares excess alleles with PopC relative to PopA
f4_res <- f4(f2_blocks, pop1 = "Outgroup", pop2 = "PopB", pop3 = "PopA", pop4 = "PopC")
print(f4_res)

# Step 4: Estimate admixture proportions with qpAdm
# Models Target (PopC) as a mixture of Sources (PopA, PopB) relative to Right/Outgroup pops
qpadm_res <- qpadm(
  data = f2_blocks,
  left = c("PopA", "PopB"),
  right = c("Outgroup"),
  target = "PopC"
)
print(qpadm_res$weights) # Should recover ~0.70 for PopA and ~0.30 for PopB

# Step 5: Automatically search and fit an Admixture Graph (qpGraph)
graph_search <- find_graphs(
  data = f2_blocks,
  numadmix = 1,          # Allow 1 admixture event
  outpop = "Outgroup",
  stop_gen = 10
)

# Plot the best-fitting graph
best_graph <- graph_search %>% slice_min(score, n = 1) %>% pull(graph) %>% .[[1]]
plot_graph(best_graph)