# cl_recalibrate.R -- recalibration of the decision model from closed-loop data, and re-solution
#  (1) A^(NoAction) is estimated from the true regime sequences of randomised fault schedules
#      (mode "random" of cl_sim.R, No Intervention, calibration seeds 600001..600000+N_CAL, disjoint from
#      the decoder training seeds 11-20, the repair seeds 400001-400500 and the evaluation seeds 500001-501000),
#      with the Laplace smoothing of the paper (eps = 1e-3).
#  (2) O is the confusion matrix of the causal decoder on the same calibration runs.
#  (3) rho_{a,s} is the censored geometric MLE of the measured repair experiment (repair_summary.csv, mode
#      "random"); actions that never repaired a regime get rho = 0.
#  (4) The MDP (value iteration) and the POMDP (PBVI, 500 iterations, MDP warm start, belief set of the paper)
#      are re-solved under the reward of the paper and under the fidelity reward
#      R_fid(a, s) = r(s) - c(a), r(Nominal) = 1, r(other) = -1, c = 0.1 for every intervention.
#  (5) Original and recalibrated controllers run in closed loop on the evaluation seeds of Table 6
#      (common random numbers). Reported per controller: fraction of time in Nominal, discounted return under
#      both rewards, fraction of faults repaired per type. The Markov model of each variant also predicts the
#      fraction of time in Nominal (per-sample simulator, 1,000 trajectories), to compare with the closed loop.
# Writes output/closed_loop/recalibration_{model.rds,closed_loop.csv,summary.txt}
suppressPackageStartupMessages({ library(parallel) })
local({ r <- Sys.getenv("DTMDP_ROOT"); if (!nzchar(r)) { r <- getwd()
  while (!file.exists(file.path(r, "R", "paths.R")) && dirname(r) != r) r <- dirname(r) }
  source(file.path(r, "R", "paths.R")) })
cl_code <- repo_path("analyses", "closed_loop")
cl_dir  <- dirname(out_path("closed_loop", "x"))
Sys.setenv(DTMDP_REUSE_MATRICES = "1")
suppressPackageStartupMessages({ library(depmixS4); library(clue); library(expm) })
invisible(capture.output(load_core()))          # value_iteration, pbvi_solve, belief_pts, sim_ps, ctl_* (paper model)
source(file.path(cl_code, "cl_sim.R"))           # ST, ACT, make_world, run_twin, make_ctrl, load_setup
N_CAL  <- as.integer(Sys.getenv("CL_N_CAL", nq(500L, 20L)))
N_EVAL <- as.integer(Sys.getenv("CL_N", nq(1000L, 20L)))
N_MM   <- nq(1000L, 100L)
cost_fid <- 0.1
S0 <- load_setup(file.path(cl_dir, "setup.rds"), as.numeric(Sys.getenv("CL_DEC_EPS", "1e-3")))
cfg <- cfg_override(cl_cfg_default)
ncore <- as.integer(Sys.getenv("DTMDP_CORES", min(10L, max(1L, detectCores() - 2L))))

# ---------------- (1)-(2) calibration runs, No Intervention, randomised schedule
cal_one <- function(seed) {
  W <- make_world(seed, S$pipe_params, cfg)
  o <- run_twin(W, S, make_ctrl("NoAction", S), cfg, mode = "random", record = TRUE)
  list(s = o$s, z = o$z) }
cl <- makeCluster(ncore)
clusterExport(cl, c("cl_dir", "cl_code"))
invisible(clusterEvalQ(cl, { source(file.path(cl_code, "cl_sim.R"))
  S <- load_setup(file.path(cl_dir, "setup.rds"), as.numeric(Sys.getenv("CL_DEC_EPS", "1e-3")))
  cfg <- cfg_override(cl_cfg_default); NULL }))
cal <- parLapply(cl, 600000L + seq_len(N_CAL), cal_one)
Ncnt <- matrix(0, 4, 4, dimnames = list(states, states)); Ccnt <- Ncnt
for (x in cal) {
  n <- length(x$s)
  Ncnt <- Ncnt + table(factor(x$s[-n], 1:4), factor(x$s[-1], 1:4))
  Ccnt <- Ccnt + table(factor(x$s, 1:4), factor(x$z, 1:4)) }
A0_cal <- (Ncnt + 1e-3) / rowSums(Ncnt + 1e-3)           # Laplace smoothing as for the paper's A_NoAction
O_cal  <- Ccnt / rowSums(Ccnt)
dimnames(A0_cal) <- dimnames(O_cal) <- list(states, states)

# ---------------- (3) repair probabilities from the measured repair experiment
rs <- read.csv(file.path(cl_dir, "repair_summary.csv"))
rs <- rs[rs$mode == "random", ]
rho_cal <- rho; rho_cal[] <- 0
for (i in seq_len(nrow(rs))) { pr <- strsplit(rs$pair[i], "|", fixed = TRUE)[[1]]
  if (pr[1] %in% rownames(rho_cal) && pr[2] %in% colnames(rho_cal) && rho[pr[1], pr[2]] > 0)
    rho_cal[pr[1], pr[2]] <- rs$rho_hat_censored_MLE[i] }
build_A <- function(A0, rh) { Al <- list(); for (a in actions) { Al[[a]] <- A0
  for (s in 1:K) if (rh[a, s] > 0) { Al[[a]][s, ] <- (1 - rh[a, s]) * A0[s, ]; Al[[a]][s, 1] <- Al[[a]][s, 1] + rh[a, s] } }; Al }
A_cal <- build_A(A0_cal, rho_cal)
R_fid <- t(sapply(actions, function(a) c(1, -1, -1, -1) - if (a == "NoAction") 0 else cost_fid))
dimnames(R_fid) <- dimnames(R_mat)

# ---------------- (4) re-solve
solve_variant <- function(Al, O, R) {
  v <- value_iteration(Al, R, gamma_disc)
  msg <- capture.output(P <- pbvi_solve(Al, O, R, gamma_disc, belief_pts, max_horizon = 500, tol = 0.001, V_init = v$V))
  list(A = Al, O = O, R = R, vi = v, pomdp = P, msg = tail(msg, 1)) }
V <- list(
  "Original"                 = list(A = A, O = O_mat, R = R_mat, vi = vi, pomdp = pomdp, msg = "paper model"),
  "Recalibrated"             = solve_variant(A_cal, O_cal, R_mat),
  "Recalibrated, R_fid"      = solve_variant(A_cal, O_cal, R_fid))
mk_S <- function(v) { S <- S0; S$A <- v$A; S$A_NoAction <- v$A[["NoAction"]]; S$O_mat <- v$O; S$R_mat <- v$R; S$vi <- v$vi
  S$G_pomdp <- do.call(rbind, v$pomdp$Gamma); S$pomdp_actions <- v$pomdp$actions; S }
S_list <- lapply(V, mk_S)
saveRDS(list(A0_cal = A0_cal, O_cal = O_cal, rho_cal = rho_cal, counts = Ncnt, confusion_counts = Ccnt,
             R_fid = R_fid, variants = V, N_CAL = N_CAL), file.path(cl_dir, "recalibration_model.rds"))

# ---------------- (5) closed loop on the evaluation seeds of Table 6
r_fid_s <- c(1, -1, -1, -1)
# "POMDP+hold": the PBVI policy, but an intervention, once chosen, is held for its measured mean repair
# time (repair experiment, mode "random"; rounded up to whole samples); the belief is updated with the
# action actually applied. Actions that never repaired anything are held for one sample.
hold_n <- setNames(rep(1L, length(ACT)), ACT)
for (i in seq_len(nrow(rs))) { pr <- strsplit(rs$pair[i], "|", fixed = TRUE)[[1]]
  if (pr[2] %in% states && is.finite(rs$mean_T_rep_s[i])) hold_n[pr[1]] <- as.integer(ceiling(rs$mean_T_rep_s[i] / cfg$dt - 1e-9)) }
make_hold <- function(S, hold_n) { base <- make_ctrl("POMDP", S)
  list(init = function() list(bs = base$init(), a = 1L, left = 0L),
       act = function(st, z, s, k, info) {
         r <- base$act(st$bs, z, s, k, info)
         if (st$left > 0L) { a <- st$a; left <- st$left - 1L } else { a <- r$a; left <- if (a != 1L) hold_n[[a]] - 1L else 0L }
         r$st$a <- a
         list(a = a, st = list(bs = r$st, a = a, left = left)) }) }
eval_one <- function(seed, S_list) {
  W <- make_world(seed, S_list[[1]]$pipe_params, cfg); disc <- S_list[[1]]$gamma_disc^(0:(W$n - 1))
  rows <- list()
  for (vn in names(S_list)) for (cn in c("Oracle", "POMDP", "POMDP+hold", "Myopic", if (vn == "Original") "NoAction")) {
    S <- S_list[[vn]]
    ctrl <- if (cn == "POMDP+hold") make_hold(S, hold_n) else make_ctrl(cn, S)
    o <- run_twin(W, S, ctrl, cfg, mode = "random", record = TRUE)
    e <- o$eps; rf <- function(ty) { d <- e$type == ty; c(sum(d), sum(d & e$how == "repaired")) }
    rows[[length(rows) + 1]] <- data.frame(seed = seed, model = vn, controller = cn, fnom = o$fnom,
      ret_paper = sum(disc * S_list[["Original"]]$R_mat[cbind(o$a, o$s)]),
      ret_fid = sum(disc * (r_fid_s[o$s] - cost_fid * (o$a != 1L))),
      n_SN = rf("SensorNoisy")[1], rep_SN = rf("SensorNoisy")[2], n_DO = rf("DynamicsOff")[1], rep_DO = rf("DynamicsOff")[2],
      n_DR = rf("Drift")[1], rep_DR = rf("Drift")[2], acc_dec = o$acc_dec,
      t(setNames(tabulate(o$a, 6) / W$n, paste0("frac_", ACT)))) }
  do.call(rbind, rows) }
clusterExport(cl, c("cost_fid", "r_fid_s", "hold_n", "make_hold", "states"))
runs <- do.call(rbind, parLapply(cl, 500000L + seq_len(N_EVAL), eval_one, S_list = S_list))
stopCluster(cl)
write.csv(runs, file.path(cl_dir, "recalibration_closed_loop.csv"), row.names = FALSE)

# ---------------- Markov-model prediction of the fraction of time in Nominal (per-sample simulator)
mm_fnom <- function(v, cn) {
  if (cn == "POMDP+hold") return(NA_real_)    # holding is not part of the Markov model
  ctl <- switch(cn, Oracle = function() ctl_state(v$vi$policy),
    POMDP  = function() ctl_belief(alpha_choose(v$pomdp$Gamma, v$pomdp$actions), v$A, v$O),
    Myopic = function() ctl_belief(function(b) actions[which.max(v$R %*% b)], v$A, v$O),
    NoAction = function() ctl_state(setNames(rep("NoAction", K), states)))
  mean(sapply(1:N_MM, function(n) { set.seed(700000 + n)
    frac_in_nominal(sim_ps(ctl(), v$A, v$O, s0 = 1L, T_end = 20, R = v$R), 20) })) }

sink(file.path(cl_dir, "recalibration_summary.txt"), split = TRUE)
options(width = 200)
cat("Calibration runs:", N_CAL, " evaluation runs:", N_EVAL, "\n\nRecalibrated A^(NoAction) (rows: from):\n"); print(round(A0_cal, 5))
cat("\nMean sojourn (s) implied by the diagonal, original vs recalibrated:\n")
print(round(rbind(original = 0.02 / (1 - diag(A_NoAction)), recalibrated = 0.02 / (1 - diag(A0_cal))), 2))
cat("\nStationary distribution of A^(NoAction), original vs recalibrated:\n")
stat <- function(P) { e <- eigen(t(P)); x <- Re(e$vectors[, 1]); x / sum(x) }
print(round(rbind(original = stat(A_NoAction), recalibrated = stat(A0_cal)), 3))
cat("\nFraction of samples per regime in the calibration runs:\n"); print(round(rowSums(Ccnt) / sum(Ccnt), 3))
cat("\nRecalibrated O (causal decoder, rows true regime):\n"); print(round(O_cal, 3))
cat("\nRecalibrated rho (measured):\n"); print(round(rho_cal, 4))
for (vn in names(V)) cat(sprintf("\n%-22s MDP policy: %s | %s", vn, paste(V[[vn]]$vi$policy, collapse = ", "), V[[vn]]$msg))
cat("\n\nPOMDP action at the corner beliefs:\n")
for (vn in names(V)) cat(sprintf("%-22s %s\n", vn, paste(sapply(1:K, function(s) { b <- diag(K)[s, ]
  alpha_choose(V[[vn]]$pomdp$Gamma, V[[vn]]$pomdp$actions)(b) }), collapse = ", ")))
summ <- do.call(rbind, lapply(split(runs, list(runs$model, runs$controller), drop = TRUE), function(d) {
  v <- V[[d$model[1]]]
  data.frame(Model = d$model[1], Controller = d$controller[1], N = nrow(d),
    FracNominal = mean(d$fnom), SE_FracNominal = sd(d$fnom) / sqrt(nrow(d)),
    Predicted_FracNominal = mm_fnom(v, d$controller[1]),
    Return_paper = mean(d$ret_paper), SE_paper = sd(d$ret_paper) / sqrt(nrow(d)),
    Return_fid = mean(d$ret_fid), SE_fid = sd(d$ret_fid) / sqrt(nrow(d)),
    Rep_SN = sum(d$rep_SN) / sum(d$n_SN), Rep_DO = sum(d$rep_DO) / sum(d$n_DO), Rep_DR = sum(d$rep_DR) / sum(d$n_DR),
    t(colMeans(d[, grep("^frac_", names(d))]))) }))
summ <- summ[order(match(summ$Model, names(V)), -summ$FracNominal), ]
cat("\nClosed loop (evaluation seeds of Table 6) and Markov-model prediction of the fraction of time in Nominal:\n")
print(format(summ, digits = 3), row.names = FALSE)
# paired differences in the fraction of time in Nominal against the original POMDP
base <- runs$fnom[runs$model == "Original" & runs$controller == "POMDP"]
cat("\nPaired difference in fraction of time in Nominal vs the original POMDP (mean, SE):\n")
cat("Hold times (samples):", paste(names(hold_n), hold_n, sep = "=", collapse = ", "), "\n")
for (vn in names(V)) for (cn in c("POMDP", "POMDP+hold", "Myopic")) { if (vn == "Original" && cn == "POMDP") next; d <- runs$fnom[runs$model == vn & runs$controller == cn] - base
  cat(sprintf("  %-22s %-7s %+.4f (%.4f)\n", vn, cn, mean(d), sd(d) / sqrt(length(d)))) }
sink()
write.csv(summ, file.path(cl_dir, "recalibration_summary.csv"), row.names = FALSE)
