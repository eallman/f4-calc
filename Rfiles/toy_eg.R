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