# 01b_automaton_memory.R
# Exhaustive check of the memory length of the detection automaton (Section on finite memory).
# Output: output/validation/automaton_memory.csv
source("R/functions_runs.R")
memtime <- function(d, g, Tmax = 22) {
  A <- automaton(d, g); K <- length(A$states)
  S <- matrix(seq_len(K), 1, K)                   # rows: distinct reachable state-vectors
  for (T in 1:Tmax) {
    S <- unique(rbind(matrix(A$nxt[cbind(as.vector(S), 1)], nrow(S)), matrix(A$nxt[cbind(as.vector(S), 2)], nrow(S))))
    if (all(apply(S, 1, function(r) length(unique(r)) == 1))) return(T)
  }
  NA
}
res <- expand.grid(d = c(1, 3, 5, 7, 10), g = 0:5); res$memory <- mapply(memtime, res$d, res$g, MoreArgs = list(Tmax = 30))
res$formula <- ifelse(res$g == 0, res$d, 2 * res$d + res$g - 1)
write.csv(res, "output/validation/automaton_memory.csv", row.names = FALSE); print(res); stopifnot(all(res$memory == res$formula))
