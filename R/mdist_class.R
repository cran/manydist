  MDist <- R6::R6Class("MDist",
                       public = list(
                         data     = NULL,
                         distance = NULL,
                         preset   = NULL,
                         params   = NULL,

                         initialize = function(distance, preset, data = NULL, params = list()) {
                           self$data     <- data
                           self$distance <- distance
                           self$preset   <- preset
                           self$params   <- params
                         },

                         print = function(show = NULL, ...) {
                           m <- as.matrix(self$distance)
                           cat("MDist object\n")
                           cat("  preset :", self$preset, "\n")
                           if (nrow(m) == ncol(m)) {
                             cat("  number of observations :", nrow(m), "\n")
                           } else {
                             cat("  number of training observations :", ncol(m), "\n")
                             cat("  number of test observations     :", nrow(m), "\n")
                           }

                           cat("  number of continuous variables   :", paste(self$params$cont_p, collapse = " x "), "\n")
                           cat("  number of categorical variables   :", paste(self$params$cat_p, collapse = " x "), "\n")

                           # Determine which parameters to show
                           keys <- show
                           if (is.null(keys)) keys <- private$param_keys_by_preset[[self$preset]]
                           if (is.null(keys)) keys <- names(self$params)
                           if (is.null(show) && !is.null(self$params$comm_eps)) {
                             keys <- union(keys, "comm_eps")
                           }

                           if (!identical(self$params$method_num, "pc_scores")) {
                             keys <- setdiff(keys, c("ncomp", "threshold", "retained_ncomp"))
                           }
                           if (is.null(self$params$threshold)) {
                             keys <- setdiff(keys, "threshold")
                           }

                           if (!is.null(self$params) && length(self$params) && length(keys)) {
                             cat("  parameters:\n")
                             for (k in keys) {
                               if (k %in% names(self$params)) {
                                 label <- private$pretty_labels[[k]] %||% k  # fallback to key name
                                 val   <- private$format_val(self$params[[k]])
                                 cat("    - ", label, ": ", val, "\n", sep = "")
                               }
                             }
                           }

                           # Optional small preview of the matrix
                           # if (nrow(m) > 0 && ncol(m) > 0) {
                           #   cat("\n  Preview of distance matrix:\n")
                           #   print(round(m[1:min(3, nrow(m)), 1:min(3, ncol(m))], 3))
                           # }
                           invisible(self)
                         },

                         to_dist = function() {
                           if (inherits(self$distance, "dist")) return(self$distance)
                           as.dist(self$distance)
                         },

                         summary = function(...) mdist_summary_impl(self, ...)
                       ),



                       private = list(

                         # which parameters to display for each preset
                         param_keys_by_preset = list(
                           gower              = c("commensurable"),
                           custom             = c("method_cat", "method_num", "commensurable", "ncomp", "threshold"),
                           euclidean          = c("method_num"),
                           unbiased_dependent = c("method_cat", "method_num", "commensurable"),
                           u_dep              = c("method_cat", "method_num", "commensurable"),
                           u_dep_bw = c(
                             "method_cat", "method_num", "commensurable",
                             "retained_ncomp", "numeric_block_mean",
                             "numeric_block_scale"
                           ),
                           u_indep            = c("method_cat", "method_num", "commensurable"),
                           u_mix              = c("method_cat", "method_num", "commensurable"),
                           hl                 = c("method_cat", "method_num", "commensurable"),
                           dkss               = character(0),
                           gudmm              = character(0),
                           mod_gower          = character(0)
                         ),

                         # mapping of internal parameter names to pretty labels
                         pretty_labels = list(
                           method_cat    = "categorical method",
                           method_num    = "numerical preprocessing",
                           commensurable = "commensurability adjustment",
                           comm_eps      = "minimum mean dissimilarity",
                           ncomp         = "number of principal components",
                           threshold     = "inertia threshold",
                           retained_ncomp = "retained principal components",
                           numeric_block_mean = "mean unscaled numerical block distance",
                           numeric_block_scale = "numerical block scale factor",
                           cont_p        = "number of continuous variables",
                           cat_p         = "number of categorical variables"
                         ),

                         # helper for formatting values cleanly
                         format_val = function(v) {
                           if (is.null(v)) return("NULL")
                           if (is.logical(v)) return(ifelse(v, "TRUE", "FALSE"))
                           if (length(v) > 1) return(paste(v, collapse = ", "))
                           as.character(v)
                         }
                       )
  )
