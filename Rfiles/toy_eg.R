setwd("~/Documents/work/f4-calc/Rfiles")

library(admixtools)
library(dplyr) # Needed for %>% and slice_min in Step 5

dir.create("toy_data", showWarnings = FALSE)
set.seed(42)

n_snps <- 2000
# CHANGED: Replaced "Outgroup" with two distinct outgroups ("PopC" and "PopE")
pops <- c(
  rep("PopC", 5),
  rep("PopE", 5),
  rep("PopD", 5),
  rep("PopB", 5),
  rep("PopA", 5)
)
n_ind <- length(pops)

# 1. Create .ind file (SampleID, Sex, Population)
ind_df <- data.frame(
  id = paste0("Ind_", 1:n_ind),
  sex = "U",
  pop = pops
)
write.table(ind_df, "toy_data/toy.ind", row.names = FALSE, col.names = FALSE, quote = FALSE, sep = "\t")

# 2. Create .snp file (SNP_ID, Chromosome, Genetic_Pos_Morgans, Physical_Pos_bp, Ref, Alt)
snp_df <- data.frame(
  id = paste0("rs", 1:n_snps),
  chr = 1,
  morgans = seq(0.001, 0.2, length.out = n_snps),
  pos = seq(1000, 200000, length.out = n_snps),
  ref = "A",
  alt = "G"
)
write.table(snp_df, "toy_data/toy.snp", row.names = FALSE, col.names = FALSE, quote = FALSE, sep = "\t")

# 3. Simulate allele frequencies and .geno file (0, 1, or 2 reference alleles per individual)
p_anc  <- runif(n_snps, 0.2, 0.8)
# p_out1 <- pmin(pmax(p_anc + rnorm(n_snps, 0, 0.15), 0.01), 0.99)
p_C <- pmin(pmax(p_anc + rnorm(n_snps, 0, 0.15), 0.01), 0.99)

# CHANGED: Simulate PopD before PopE so PopE shares drift with PopD
p_D    <- pmin(pmax(p_anc + rnorm(n_snps, 0, 0.10), 0.01), 0.99)
# p_out2 <- pmin(pmax(p_D   + rnorm(n_snps, 0, 0.10), 0.01), 0.99)
p_E <- pmin(pmax(p_D   + rnorm(n_snps, 0, 0.10), 0.01), 0.99)
p_B    <- pmin(pmax(p_anc + rnorm(n_snps, 0, 0.10), 0.01), 0.99)

# PopA is 70% PopD and 30% PopB
p_A    <- 0.7 * p_E + 0.3 * p_B

# CHANGED: Updated freq_list to include PopC and PopE
freq_list <- list(
  PopC = p_C,
  PopE = p_E,
  PopD = p_D,
  PopB = p_B,
  PopA = p_A
)

geno_mat <- sapply(pops, function(p) {
  rbinom(n_snps, size = 2, prob = freq_list[[p]])
})

# EIGENSTRAT .geno format has NO delimiters between individuals
writeLines(apply(geno_mat, 1, paste0, collapse = ""), "toy_data/toy.geno")

# Now analyze data
# Step 1: Extract and cache f2-statistics from EIGENSTRAT (or PLINK) files
f2_dir <- "toy_data/f2_cache"
if (dir.exists(f2_dir)) {
  unlink(f2_dir, recursive = TRUE)
}

extract_f2(
  pref = "toy_data/toy",
  outdir = f2_dir,
  blgsize = 0.05,       # Block jackknife size in Morgans (use 0.05 for real data)
  overwrite = TRUE
)

# Load precomputed f2 blocks into memory
f2_blocks <- f2_from_precomp(f2_dir)

# Step 2: Test for admixture using f3-statistics: f3(PopA; PopD, PopB)
# A significantly negative Z-score (< -3) confirms PopA is admixed between PopD and PopB
f3_res <- f3(f2_blocks, pop1 = "PopA", pop2 = "PopD", pop3 = "PopB")
print(f3_res)

# Step 3: Run an f4-statistic (ABBA-BABA test): f4(PopC, PopB; PopD, PopA)
# CHANGED: Updated "Outgroup" to "PopC"
f4_res <- f4(f2_blocks, pop1 = "PopC", pop2 = "PopB", pop3 = "PopD", pop4 = "PopA")
print(f4_res)

# Step 4: Estimate admixture proportions with qpAdm
# CHANGED: Passed both PopC and PopE to right
qpadm_res <- qpadm(
  data = f2_blocks,
  left = c("PopD", "PopB"),
  right = c("PopC", "PopE"),
  target = "PopA"
)
print(qpadm_res$weights)   # Should recover ~0.70 for PopD and ~0.30 for PopB

# Step 5: Automatically search and fit an Admixture Graph (qpGraph)
# CHANGED: Updated outpop to "PopC"
graph_search <- find_graphs(
  data = f2_blocks,
  numadmix = 1,          # Allow 1 admixture event
  outpop = "PopC",
  stop_gen = 10
)

# Plot the best-fitting graph
best_graph <- graph_search %>% slice_min(score, n = 1) %>% pull(graph) %>% .[[1]]
plot_graph(best_graph)
