setwd("~/Documents/work/f4-calc/Rfiles")

library(admixtools)

dir.create("toy_data", showWarnings = FALSE)
set.seed(42)

n_snps <- 2000
pops <- c(rep("Outgroup", 5), rep("PopA", 5), rep("PopB", 5), rep("PopC", 5))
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
p_anc <- runif(n_snps, 0.2, 0.8)
p_out <- pmin(pmax(p_anc + rnorm(n_snps, 0, 0.15), 0.01), 0.99)
p_A   <- pmin(pmax(p_anc + rnorm(n_snps, 0, 0.10), 0.01), 0.99)
p_B   <- pmin(pmax(p_anc + rnorm(n_snps, 0, 0.10), 0.01), 0.99)
# PopC is 70% PopA and 30% PopB
p_C   <- 0.7 * p_A + 0.3 * p_B

freq_list <- list(Outgroup = p_out, PopA = p_A, PopB = p_B, PopC = p_C)

geno_mat <- sapply(pops, function(p) {
  rbinom(n_snps, size = 2, prob = freq_list[[p]])
})

# EIGENSTRAT .geno format has NO delimiters between individuals
writeLines(apply(geno_mat, 1, paste0, collapse = ""), "toy_data/toy.geno")


# Now analyze data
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
