# Stockholm (Castro Dopico et al.) ELISA data for the batchmix 3.x rerun.
#
# Sourced by the fit and report scripts. Supersedes 20261213_0018, which
# kept every repeated control measurement as v2 did.
#
# Reproduces the v2 design of Scripts/Sweden/swedenModelling.R, with two
# changes: one measurement per control serum (see below), and Patient 4 is
# returned on the same plate-adjusted columns as the modelled data
# (log SPIKE, log RBD).
# Scripts/Sweden/swedenPatient4Validation.R used log OD.spike / log OD.rbd,
# the unadjusted optical densities, so the v2 correction mixed two scales.
#
# Data: adjusted-data.RData from github.com/chr1swallace/seroprevalence-paper,
# placed in <data_dir>. It holds one data.table, `m`.
#
# Design (as v2):
#   - drop Sample.ID 1 and 2 (two COVID+ patients; "poorly behaved" in v2);
#   - Patient 4 is held out of the fit and corrected afterwards;
#   - Historical controls are fixed as class 1 (seronegative), COVID patients
#     as class 2 (seropositive); everyone else is unlabelled;
#   - batch = the `group` column (7 levels, alphabetical as in v2);
#   - features are log(SPIKE) and log(RBD).
#
# Repeated control sera (decided 2026-12-13: keep one per serum). After the drop
# above, 309 Historical-control rows repeat a (group, Sample.ID) already
# present: 9 sera appear twice in 200702 and 100 sera four times in 201216.
# SPIKE and RBD differ between repeats, so these look like the same sera
# re-measured, not data-join copies. v2 treated all 418 rows as independent
# people, which overstates the information in the negative controls of batch
# 201216 (496 rows, 196 distinct sera). The first row per serum is kept, as
# in the batchmix package experiments; the row order carries no plate or run
# information, so "first" is arbitrary. DEDUPLICATE = FALSE reproduces v2.
# Patient 4's 24 rows share one Sample.ID by design and are never
# deduplicated.

DEDUPLICATE <- TRUE

FEATURES <- c("SPIKE", "RBD")

loadStockholm <- function(data_dir, deduplicate = DEDUPLICATE) {
  e <- new.env()
  load(file.path(data_dir, "adjusted-data.RData"), envir = e)
  m <- as.data.frame(e$m, stringsAsFactors = FALSE)

  m <- m[!m$Sample.ID %in% c("1", "2"), ]
  dup <- m$type != "Patient 4" & duplicated(m[, c("group", "type", "Sample.ID")])
  n_dup <- sum(dup)
  if (deduplicate) m <- m[!dup, ]

  batch_levels <- levels(factor(m$group))
  is_p4 <- m$type == "Patient 4"
  p4 <- m[is_p4, ]
  m <- m[!is_p4, ]

  X <- log(as.matrix(m[, FEATURES]))
  labels <- rep(NA_integer_, nrow(m))
  labels[m$type == "Historical controls"] <- 1L
  labels[m$type == "COVID"] <- 2L
  fixed <- as.integer(!is.na(labels))

  # Week of sampling for blood donors ("Wk14 100") and pregnant volunteers
  # ("P Wk17 1"); NA for controls.
  week <- rep(NA_integer_, nrow(m))
  sampled <- m$type %in% c("Blood donors", "Pregnant volunteers")
  week[sampled] <- as.integer(sub(".*Wk(\\d+).*", "\\1", m$Sample.ID[sampled]))
  stopifnot(!anyNA(week[sampled]))

  list(
    X = X,
    batch = as.integer(factor(m$group, levels = batch_levels)),
    batch_levels = batch_levels,
    labels = labels,
    fixed = fixed,
    type = m$type,
    week = week,
    sample_id = m$Sample.ID,
    n_duplicated_rows = n_dup,
    deduplicated = deduplicate,
    patient4 = list(
      X = log(as.matrix(p4[, FEATURES])),
      batch = as.integer(factor(p4$group, levels = batch_levels)),
      sample_id = p4$Sample.ID
    )
  )
}
