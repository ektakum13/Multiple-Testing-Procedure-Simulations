set.seed(123)
# Parameters
m <- 10
alpha <- 0.05
n_sim <- 1e3

# Function to manually apply Holm’s adjustment
holm_adjust <- function(pvals) 
{
  m <- length(pvals)
  
  # Step 1: Order p-values from smallest to largest
  o <- order(pvals)
  p_sorted <- pvals[o]
  
  # Step 2: Apply Holm’s formula
  adj_sorted <- numeric(m)
  for (i in seq_len(m)) {
    adj_sorted[i] <- (m - i + 1) * p_sorted[i]
}
  
  # Step 3: Ensure monotonicity
  adj_sorted <- cummax(adj_sorted)
  
  # Step 4: Cap at 1 and return to original order
  adj <- pmin(adj_sorted, 1)
  adj_final <- numeric(m)
  adj_final[o] <- adj
  
  return(adj_final)
}
m= 10
# function for one simulation
simulate_once <- function(m, alpha) {
  pvals <- runif(m)
  
  # 1. Holm’s procedure (manual)
  adj_pvals <- holm_adjust(pvals)
  holm_reject <- any(adj_pvals <= alpha)
  
  # 2. Naive test
  naive_reject <- any(pvals <= alpha)
  
  return(c(holm = holm_reject, naive = naive_reject))
}

# Run simulation
results <- replicate(n_sim, simulate_once(m, alpha))
FWER <- rowMeans(results)
FWER




# Strong FWER

set.seed(123)

# Parameters
m <- 10       # number of hypotheses
alpha <- 0.05
n_sim <- 1e3  # more sims for stability

# Holm adjustment (manual, simplified)
holm_adjust <- function(pvals) {
  m <- length(pvals)
  o <- order(pvals)
  p_sorted <- pvals[o]
  adj_sorted <- (m:1) * p_sorted
  adj_sorted <- cummax(adj_sorted)     # ensure monotonicity
  adj_sorted <- pmin(adj_sorted, 1)    # cap at 1
  adj <- numeric(m)
  adj[o] <- adj_sorted
  adj
}

# Simulation for strong FWER (some nulls true, some false)
simulate_once <- function(m, alpha, true_nulls) {
  # true nulls: Uniform(0,1); false nulls: small p-values (signal)
  pvals <- c(runif(true_nulls), runif(m - true_nulls, 0, 0.01))
  
  # Holm
  holm_reject <- any(holm_adjust(pvals)[1:true_nulls] <= alpha)
  
  # Naive
  naive_reject <- any(pvals[1:true_nulls] <= alpha)
  
  c(holm = holm_reject, naive = naive_reject)
}

# Run under different configurations of true nulls
true_nulls_list <- c(10, 8, 5, 2)  # full null to partial nulls
for (true_nulls in true_nulls_list) {
  results <- replicate(n_sim, simulate_once(m, alpha, true_nulls))
  FWER <- rowMeans(results)
  cat("True nulls =", true_nulls, 
      "→ FWER (Holm):", round(FWER["holm"], 4), 
      " | No adjustment:", round(FWER["naive"], 4), "\n")
}

