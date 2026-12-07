
### HIGH DIMENSIONAL STATISTICS MINI REPORT CODE

## Generating data for one simulation initially

set.seed(123)

generate_data <- function() {
  n_per_cluster <- 50 #number of observations in each cluster
  K <- 3 #number of clusters 
  n <- n_per_cluster * K #150 observations in total
  p <- 500 #150<500 so n<p
  
  # True cluster centres - at points of an equilateral triangle
  centres <- rbind(
    c(4, 0),
    c(-2, 2 * sqrt(3)),
    c(-2, -2 * sqrt(3))
  )
  
  # True clusters
  labels <- rep(1:K, each = n_per_cluster) #repeat values 1,2,3 fifty times 
  
  # 2 informative variables (for the clusters)
  info_vars <- centres[labels, ] + matrix(rnorm(n * 2, sd = 0.5), nrow = n)
  
  # 498 low-variance nuisance variables
  vars <- matrix(
    rnorm(n * (p - 2), sd = 0.5),
    nrow = n
  )
  
  # 3 high-variance nuisance variables
  high_var <- matrix(
    rnorm(n * 3, sd = 5),
    nrow = n
  )
  
  # Scenario A: all nuisance variables have low variance
  X_A <- cbind(info_vars, vars)
  
  # Scenario B: 3 nuisance variables have high variance
  X_B <- cbind(
    info_vars,
    high_var,
    vars[, 4:(p - 2)] #discard first 3 columns 
  )
  
  # put scenarios together
  list(
    A = X_A,
    B = X_B,
    labels = labels
  )
}

data <- generate_data()


##############################################################################
## Checking the generated data (additional)

# Check dimensions - should be 150x500
dim(data$A)
dim(data$B)


# Check the true cluster sizes
table(data$labels)

# Check the variance of each variable
var_A <- apply(data$A, 2, var)
var_B <- apply(data$B, 2, var)

# Look at the first few variances
head(var_A) # first two variables should be larger than the rest
head(var_B) # variables 3,4,5 should be larger than the rest

# Compare the largest variances
sort(var_A, decreasing = TRUE)[1:10]
sort(var_B, decreasing = TRUE)[1:10]

##############################################################################


## Performing PCA, variables centred but not standardised 

# PCA for Scenario A
pca_A <- prcomp(data$A, center = TRUE, scale. = FALSE)

# PCA for Scenario B
pca_B <- prcomp(data$B, center = TRUE, scale. = FALSE)


##############################################################################
## Looking at PCA results (additional)

summary_A <- summary(pca_A)
summary_B <- summary(pca_B)

# Variance explained by each PC 
var_explained_A <- pca_A$sdev^2
var_explained_B <- pca_B$sdev^2

# Proportion of variance explained by a specific PC
summary_A$importance
pve_A <- summary_A$importance[2,]
summary_B$importance
pve_B <- summary_B$importance[2,]

# Cumulative proportion of variance explained
cum_pve_A <- summary_A$importance[3,]
cum_pve_B <- summary_B$importance[3,]

# First 10 principal components
round(pve_A[1:10], 4)
round(pve_B[1:10], 4)

# Cumulative variance explained by the first 10 PCs
round(cum_pve_A[1:10], 4)
round(cum_pve_B[1:10], 4)


# Scree plots for both scenarios 
library(factoextra)

fviz_eig(pca_A, ncp = 30, addlabels = TRUE) +
  ggtitle("Scree plot - Scenario A")

fviz_eig(pca_B, ncp = 30, addlabels = TRUE) +
  ggtitle("Scree plot - Scenario B")

# Cumulative variance plots
par(mfrow = c(1, 2))

plot(
  cum_pve_A,
  type = "l",
  xlab = "Number of principal components",
  ylab = "Cumulative variance explained",
  main = "Scenario A",
  ylim = c(0, 1)
)

plot(
  cum_pve_B,
  type = "l",
  xlab = "Number of principal components",
  ylab = "Cumulative variance explained",
  main = "Scenario B",
  ylim = c(0, 1)
)

par(mfrow = c(1, 1))

##############################################################################


# Loadings for the first 5 PCs
round(pca_A$rotation[1:5, 1:5], 4)
round(pca_B$rotation[1:5, 1:5], 4) # can see loadings are large (in magnitude) for variable 1 in PC4, and variable 2 in PC5


## K-means clustering (for one data simulation)

library(mclust)

# Function that runs K-means clustering and calculates Adjusted Rand Index
cluster_ari <- function(x, true_labels) {
  km <- kmeans(x, centers = 3, nstart = 50) #set nstart=50 to get a clustering with a low within-cluster variation
  ari <- adjustedRandIndex(true_labels, km$cluster)
  return(ari)
}


# K-means using all 500 original variables
ari_A_original <- cluster_ari(data$A, data$labels)
ari_B_original <- cluster_ari(data$B, data$labels)

ari_A_original
ari_B_original


# K-means using different sets of PCs

# Number of principal components to retain
d_values <- c(1, 2, 3, 5, 10, 20, 50, 100, 149)

# Store the ARI results
results_A <- numeric(length(d_values))
results_B <- numeric(length(d_values))

# K-means for each set of retained PCs
for (i in seq_along(d_values)) {
  d <- d_values[i]
  
  results_A[i] <- cluster_ari(pca_A$x[, 1:d], data$labels)
  
  results_B[i] <- cluster_ari(pca_B$x[, 1:d], data$labels)
}

# Put results into a table
results <- data.frame(
  PCs_retained = d_values,
  ARI_A = results_A,
  ARI_B = results_B
)

results


# K-means using only the two informative variables - expect both to have perfect agreement
ari_A_info <- cluster_ari(data$A[, 1:2], data$labels)
ari_B_info <- cluster_ari(data$B[, 1:2], data$labels)

ari_A_info
ari_B_info


# K-means using PCs 4 and 5 only in Scenario B
ari_B_info_pcs <- cluster_ari(pca_B$x[, 4:5], data$labels)

ari_B_info_pcs


# Add results together
comparison <- data.frame(
  Method = c("Original data", 
             paste("First", d_values, "PCs"),  
             "Informative variables only",
             "PCs 4 and 5 only"),
  Scenario_A = c(ari_A_original, results_A, ari_A_info, NA),
  Scenario_B = c(ari_B_original, results_B, ari_B_info, ari_B_info_pcs)
)

comparison


# Plot the results

plot(
  d_values,
  results_A,
  type = "b",
  col="blue",
  ylim = c(-0.5, 1),
  xlab = "Number of PCs retained",
  ylab = "Adjusted Rand Index",
  main = "PCA and clustering performance"
)

lines(
  d_values,
  results_B,
  type = "b",
  col="red",
  lty = 2
)

legend(
  "bottomright",
  legend = c("Scenario A", "Scenario B"),
  col=c("blue", "red"),
  lty = c(1, 2),
  pch = 1
)


##############################################################################

## Now repeat this for several different data simulations 

# Function to run one complete simulation
run_simulation <- function() {
  
  # Generate a new dataset
  sim_data <- generate_data()
  
  # Perform PCA
  pca_A <- prcomp(sim_data$A, center = TRUE, scale. = FALSE)
  pca_B <- prcomp(sim_data$B, center = TRUE, scale. = FALSE)
  
  # K-means on the original data
  ari_A_original <- cluster_ari(sim_data$A, sim_data$labels)
  ari_B_original <- cluster_ari(sim_data$B, sim_data$labels)
  
  # K-means using different numbers of PCs
  results_A <- numeric(length(d_values))
  results_B <- numeric(length(d_values))
  
  for (i in seq_along(d_values)) {
    d <- d_values[i]
    results_A[i] <- cluster_ari(pca_A$x[, 1:d], sim_data$labels)
    results_B[i] <- cluster_ari(pca_B$x[, 1:d], sim_data$labels)
  }
  
  # K-means using only the informative variables
  ari_A_info <- cluster_ari(sim_data$A[, 1:2], sim_data$labels)
  ari_B_info <- cluster_ari(sim_data$B[, 1:2], sim_data$labels)
  
  # K-means using PCs 4 and 5 in Scenario B
  ari_B_info_pcs <- cluster_ari(pca_B$x[, 4:5], sim_data$labels)
  
  # Return all results
  return(c(
    A_original = ari_A_original,
    B_original = ari_B_original,
    setNames(results_A, paste0("A_PC", d_values)),
    setNames(results_B, paste0("B_PC", d_values)),
    A_informative = ari_A_info,
    B_informative = ari_B_info,
    B_PC4_5 = ari_B_info_pcs)
  )
}

# Repeat the function

# Number of simulation repetitions
N <- 50

# Set seed for reproducibility
set.seed(456)

# Run the simulation 50 times
simulation_results <- as.data.frame(
  t(replicate(N, run_simulation()))
)

# Inspect the results
head(simulation_results)


## Summarise performance for each simulation


# Columns corresponding to each method
A_columns <- c(
  "A_original",
  paste0("A_PC", d_values),
  "A_informative"
)

B_columns <- c(
  "B_original",
  paste0("B_PC", d_values),
  "B_informative",
  "B_PC4_5"
)

# Calculate means and standard deviations
A_means <- sapply(A_columns, function(x) {
  mean(simulation_results[[x]])}
)

A_sds <- sapply(A_columns, function(x) {
  sd(simulation_results[[x]])}
)

B_means <- sapply(B_columns, function(x) {
  mean(simulation_results[[x]])
})

B_sds <- sapply(B_columns, function(x) {
  sd(simulation_results[[x]])
})

# Create a summary table
summary_table <- data.frame(
  Method = c(
    "Original data",
    paste("First", d_values, "PCs"),
    "Informative variables only",
    "PCs 4 and 5 only"
  ),
  Scenario_A_mean = c(A_means, NA),
  Scenario_A_sd = c(A_sds, NA),
  Scenario_B_mean = B_means,
  Scenario_B_sd = B_sds
)

summary_table


# Plot the results

# Extract mean ARIs for the PCA methods
A_pc_means <- A_means[paste0("A_PC", d_values)]
B_pc_means <- B_means[paste0("B_PC", d_values)]

# Extract standard deviations
A_pc_sds <- A_sds[paste0("A_PC", d_values)]
B_pc_sds <- B_sds[paste0("B_PC", d_values)]



# Scenario A: mean ARI 

plot(
  d_values,
  A_pc_means,
  type = "b",
  col = "blue",
  ylim = c(0, 1.1),
  xlab = "Number of PCs retained",
  ylab = "Mean Adjusted Rand Index",
  main = "Scenario A"
)
abline(h = 0, lty = 2, col = "grey") # line at 0



# Scenario B: mean ARI 

plot(
  d_values,
  B_pc_means,
  type = "b",
  col = "red",
  ylim = c(-0.05, 0.05),
  xlab = "Number of PCs retained",
  ylab = "Mean Adjusted Rand Index",
  main = "Scenario B (zoomed in)"
)
abline(h = 0, lty = 2, col = "grey") # line at 0





# ## Saving plots from R
# 
# pdf(file="scenario_A.pdf", height=7, width=8)
# 
# plot(
#   d_values,
#   A_pc_means,
#   type = "b",
#   col = "blue",
#   ylim = c(0, 1.1),
#   xlab = "Number of PCs retained",
#   ylab = "Mean Adjusted Rand Index",
#   main = "Scenario A"
# )
# abline(h = 0, lty = 2, col = "grey") # line at 0
# 
# dev.off()
# 
# 
# pdf(file="scenario_B.pdf", height=7, width=8)
# 
# plot(
#   d_values,
#   B_pc_means,
#   type = "b",
#   col = "red",
#   ylim = c(-0.05, 0.05),
#   xlab = "Number of PCs retained",
#   ylab = "Mean Adjusted Rand Index",
#   main = "Scenario B (zoomed in)"
# )
# abline(h = 0, lty = 2, col = "grey") # line at 0
# 
# dev.off()


