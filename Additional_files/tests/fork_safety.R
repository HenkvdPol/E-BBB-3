################################################################################
# Fork safety of simulate.R with an OpenMP-threaded BLAS
################################################################################

# Forked workers (doParallel on Linux) hang for ever, at 100% CPU, in an OpenMP-threaded
# BLAS (e.g. OpenBLAS in the EasyBuild R modules of clusters) once the main process has
# used that BLAS for a large matrix product before forking. simulate.R must not do so,
# even when OMP_NUM_THREADS is not set (sim.slurm sets it to 1).
#
# Run from the repository folder with such a BLAS, e.g. on Ubuntu:
#   sudo apt-get install libopenblas0-openmp
#   LD_PRELOAD=/usr/lib/x86_64-linux-gnu/openblas-openmp/libopenblas.so.0 \
#     Rscript Additional_files/tests/fork_safety.R --require-hang
# --require-hang: fail if the positive control does not hang (the BLAS is fork-safe, so
# the check of simulate.R would prove nothing). Exit status 1 if a check fails.

if(.Platform$OS.type != 'unix') stop('Forked workers exist on Unix only.')
needed <- c('Matrix', 'foreach', 'doParallel')
if(!all(vapply(needed, requireNamespace, logical(1), quietly = TRUE))) stop('Needs ', paste(needed, collapse = ', '))
require_hang <- '--require-hang' %in% commandArgs(TRUE)
root <- normalizePath('.')
if(!file.exists(file.path(root, 'simulate.R'))) stop('Run from the repository folder.')

failed <- FALSE
report <- function(test, ok, info = ''){
  cat(sprintf('  %-4s %s%s\n', if(ok) 'PASS' else 'FAIL', test, if(nzchar(info)) paste0('  [', info, ']') else ''))
  if(!ok) failed <<- TRUE
}

# One Rscript run, stopped after 'limit' seconds; the forked workers it leaves are killed
# too (they have the same command line, which contains 'marker').
run_limited <- function(dir, arguments, limit, marker){
  previous <- setwd(dir)
  on.exit(setwd(previous))
  log <- file.path(dir, paste0(marker, '.log'))
  status <- suppressWarnings(system2(file.path(R.home('bin'), 'Rscript'), arguments,
                                     stdout = log, stderr = log, timeout = limit))
  system2('pkill', c('-f', marker), stdout = FALSE, stderr = FALSE)
  return(list(status = status, log = readLines(log)))
}

Sys.unsetenv(c('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'))
Sys.setenv(SLURM_CPUS_PER_TASK = '2')
cat('BLAS/LAPACK in use:', La_library(), '\n')
work <- tempfile('fork_safety_')
dir.create(work)

# Positive control: a large matrix product in the main process, then in forked workers.
writeLines(c('A <- matrix(runif(500 * 500), 500)',
             'invisible(A %*% A)',
             'r <- parallel::mclapply(1:2, function(i) sum(A %*% A), mc.cores = 2, mc.preschedule = FALSE)',
             'cat("finished\\n")'),
           file.path(work, 'control_fork_hang.R'))
control <- run_limited(work, 'control_fork_hang.R', 30, 'control_fork_hang')
hangs <- control$status == 124
cat(sprintf('  Positive control: forked workers %s after the main process used this BLAS.\n',
            if(hangs) 'hang' else 'do not hang'))
if(require_hang) report('positive control: this BLAS hangs forked workers (the check below is informative)', hangs)

# simulate.R with use_cluster = TRUE: comparator calibration, then forked workers.
for(f in c('setting.R', 'additional_functions.R', 'simulate.R')) file.copy(file.path(root, f), work)
cat(paste0('\n# Small fork-safety settings: 2 baskets; R and n_calibration large enough for\n',
           '# multi-threaded matrix products in the calibration and in the workers.\n',
           "J <- 1; L <- 2; n_max <- 6; n_fixed <- 6; n_cap <- 10; look_every <- 2\n",
           "Platform <- list(events = data.frame(time = numeric(), action = character(), col = integer(), row = integer()), expansion = list(enabled = FALSE))\n",
           "Recruitment <- list(balanced = list(rate = c(1, 0.5), entry = c(0, 0)))\n",
           "Scenario <- list('global null' = c(p0, p0), 'mixed' = c(p1, p0))\n",
           "Models <- c('no borrowing', 'Bayesian: EXNEX')\n",
           "n_calibration <- 2000; keep_cell_files <- FALSE\n"),
    file = file.path(work, 'setting.R'), append = TRUE)
run <- run_limited(work, c('simulate.R', 'open', '200', '17', 'TRUE', 'fork-check'), 300, 'fork-check')
done <- run$status == 0 && file.exists(file.path(work, 'Result', 'open', 'fork-check', 'results.Rdata'))
report('simulate.R with forked workers completes without OMP_NUM_THREADS (no hang within 300 s)', done,
       if(run$status == 124) 'stopped after 300 s: hang' else paste('exit status', run$status))
if(!done) cat(tail(run$log, 20), sep = '\n')

# The cluster job limits every worker to one BLAS thread before R starts.
slurm <- readLines(file.path(root, 'Additional_files', 'slurm', 'sim.slurm'))
first_r <- min(grep('^Rscript', slurm))
report('sim.slurm exports OMP_NUM_THREADS=1 and OPENBLAS_NUM_THREADS=1 before Rscript',
       any(grepl('^export .*OMP_NUM_THREADS=1', slurm[seq_len(first_r)])) &&
         any(grepl('^export .*OPENBLAS_NUM_THREADS=1', slurm[seq_len(first_r)])))

unlink(work, recursive = TRUE)
if(failed) quit(status = 1)
cat('All fork-safety checks passed.\n')
