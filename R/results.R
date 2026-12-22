.legacy_result_catalog <- function() {
  list(
    i2 = list(
      label = "Size x I2 (Extended)", source_dir = "Estimation Results I2", file = "i2.RData", metric = "I-squared",
      cutoffs = c(0.33, 0.73), size_cutoffs = list(S = c(10, 100), M = c(10, 100), L = c(60, 200)),
      k_range = c(5, 800), population_tau = FALSE,
      description = "Grouped by mean estimated I-squared within each condition."
    ),
    tau = list(
      label = "Size x Tau (Extended)", source_dir = "Estimation Results Tau", file = "tau.RData", metric = "Tau",
      cutoffs = c(0.13, 0.23), size_cutoffs = list(S = c(10, 100), M = c(30, 100), L = c(30, 200)),
      k_range = c(5, 800), population_tau = FALSE,
      description = "Grouped by mean estimated tau within each condition."
    ),
    i2_ori = list(
      label = "Size x I2 (Carter)", source_dir = "Estimation Results I2 Ori", file = "i2_ori.RData", metric = "I-squared",
      cutoffs = c(0.370, 0.695), size_cutoffs = list(S = c(10, 30), M = c(10, 30), L = c(30, 60)),
      k_range = c(10, 100), population_tau = FALSE,
      description = "Grouped by mean estimated I-squared within each condition."
    ),
    tau_ori = list(
      label = "Size x Tau (Carter)", source_dir = "Estimation Results Tau Ori", file = "tau_ori.RData", metric = "Tau",
      cutoffs = c(0.126, 0.249), size_cutoffs = list(S = c(10, 30), M = c(30, 60), L = c(30, 60)),
      k_range = c(10, 100), population_tau = TRUE,
      description = "Grouped by the tau values used in the Carter simulation design."
    )
  )
}

.heterogeneity_rules <- function(config) {
  bounds <- format(config$cutoffs, trim = TRUE, scientific = FALSE)
  c(paste0(config$metric, " <= ", bounds[1]),
    paste0(bounds[1], " < ", config$metric, " <= ", bounds[2]),
    paste0(config$metric, " > ", bounds[2]))
}

.size_rules <- function(config, heterogeneity_code) {
  bounds <- config$size_cutoffs[[heterogeneity_code]]
  c(paste0(config$k_range[1], " <= K <= ", bounds[1]),
    paste0(bounds[1], " < K <= ", bounds[2]),
    paste0(bounds[2], " < K <= ", config$k_range[2]))
}

.classify_result_case <- function(k, i2, tau, config) {
  value <- if (config$metric == "I-squared") i2 else tau
  note <- if (isTRUE(config$population_tau)) {
    "The Carter tau groups use the tau values specified in the simulations. Your estimated tau is used as a proxy for matching; tau thresholds assume Cohen's d units."
  } else {
    paste0("Simulations are grouped by condition-level mean estimated ", config$metric,
           ". Your data are matched using their own estimate.")
  }
  info <- list(code = NA_character_, n_studies = k, i2 = i2, tau = tau,
               heterogeneity_metric = config$metric, heterogeneity_value = value,
               size_category = "Unknown", size_rule = "Unavailable",
               heterogeneity_category = "Unknown", heterogeneity_rule = "Unavailable", note = note)
  if (k < config$k_range[1] || k > config$k_range[2]) {
    info$note <- paste0("No matching simulation cell: this result set covers K = ",
                        config$k_range[1], "-", config$k_range[2], "; your data have K = ", k,
                        ". Bias tests are still reported, with performance rankings unavailable.")
    return(info)
  }
  if (!is.finite(value)) {
    info$note <- paste0(config$metric, " could not be estimated; performance rankings are unavailable.")
    return(info)
  }
  h <- 1L + sum(value > config$cutoffs)
  h_code <- c("S", "M", "L")[h]
  s <- 1L + sum(k > config$size_cutoffs[[h_code]])
  info$code <- paste0(c("S", "M", "L")[s], h_code)
  info$size_category <- c("Small", "Medium", "Large")[s]
  info$size_rule <- .size_rules(config, h_code)[s]
  info$heterogeneity_category <- c("Small", "Medium", "Large")[h]
  info$heterogeneity_rule <- .heterogeneity_rules(config)[h]
  info
}

# Four-set classification, ranking and recommendations shared with the app.
.result_ids <- c("tau_carter", "tau_extended", "i2_carter", "i2_extended")
.result_catalog <- function() {
  x <- .legacy_result_catalog()
  x <- x[c("tau_ori", "tau", "i2_ori", "i2")]
  names(x) <- .result_ids
  x
}
.match_result_set <- function(result_set) {
  if (!is.character(result_set) || length(result_set) != 1L || is.na(result_set))
    stop("`result_set` must be one of: ", paste(.result_ids, collapse=", "), call.=FALSE)
  aliases <- c(tau_ori="tau_carter", tau="tau_extended", i2_ori="i2_carter", i2="i2_extended")
  key <- tolower(trimws(result_set))
  if (key %in% names(aliases)) key <- unname(aliases[[key]])
  if (!key %in% .result_ids)
    stop("`result_set` must be one of: ", paste(.result_ids, collapse=", "), call.=FALSE)
  key
}
.result_cache <- new.env(parent=emptyenv())
.result_data <- function() {
  if (!exists("data",.result_cache,inherits=FALSE)) {
    file <- .pbias_extdata_file("performance_sets.rds")
    if (!nzchar(file) || !file.exists(file)) stop("Bundled four-set performance data are missing.")
    x <- readRDS(file)
    if (!setequal(names(x),.result_ids) || !all(vapply(x,length,integer(1))==81L))
      stop("Bundled four-set performance data are invalid.")
    .result_cache$data <- x
  }
  .result_cache$data
}

#' Show the recommendation table for a result set
#'
#' @param result_set One of \code{"tau_carter"} (default), \code{"tau_extended"},
#'   \code{"i2_carter"}, or \code{"i2_extended"}. App aliases \code{tau_ori},
#'   \code{tau}, \code{i2_ori}, and \code{i2} are also accepted.
#' @return A three-row data frame with observed settings, primary recommendations,
#'   and alternatives. Attributes record the selected set, label and limitations.
#' @details All tables use All Censoring / All QRP. Tau cutoffs assume standardized
#'   mean differences in Cohen's d units. Carter tau groups use the tau values
#'   specified in the simulations; estimated tau is used as a proxy for real data.
#'   The Extended I-squared reference rule retains its 0.60 recommendation split;
#'   display-cell cutoffs are 0.33 and 0.73. Other tables are compact descriptive
#'   summaries of cell-level performance, not independently validated rules.
#' @examples
#' pbias_guidance()
#' pbias_guidance("i2_extended")
#' @export
pbias_guidance <- function(result_set="tau_carter") {
  id <- .match_result_set(result_set)
  config <- .result_catalog()[[id]]
  if (id=="i2_extended") {
    settings <- c("I-squared < 0.60", "I-squared >= 0.60 and K <= 100", "I-squared >= 0.60 and K > 100")
    methods <- c("TESS","PSM3, when feasible","CALI20 or CALI15")
  } else if (id %in% c("tau_carter","i2_carter")) {
    k <- config$size_cutoffs$L[1]; high <- config$cutoffs[2]
    settings <- c(paste0("K <= ",k), paste0("K > ",k," and ",config$metric," <= ",high), paste0("K > ",k," and ",config$metric," > ",high))
    methods <- c("TESS","PSST","PSM3, when feasible")
  } else {
    high<-config$cutoffs[2];k<-config$size_cutoffs$L[1];large<-config$size_cutoffs$L[2]
    settings<-c(paste0("Tau <= ",high," or K <= ",k),paste0("Tau > ",high," and ",k," < K <= ",large),paste0("Tau > ",high," and K > ",large))
    methods<-c("TESS","PSM3, when feasible","CALI20 or CALI15")
  }
  x<-data.frame(`Observed setting`=settings,`Recommended method`=methods,
    Alternative=c("-","TESS","TESS"),check.names=FALSE,stringsAsFactors=FALSE)
  attr(x,"result_set")<-id
  attr(x,"label")<-config$label
  attr(x,"note")<-paste("All Censoring / All QRP. Tau cutoffs assume Cohen's d.",
    if(isTRUE(config$population_tau)) "Estimated tau is a proxy for the tau values specified in the Carter simulations." else "",
    "A marked method requires a valid p-value and at least 90% simulation applicability in the matching cell; otherwise an eligible alternative is used.")
  x
}

.result_rule <- function(case, result_set, usable=character()) {
  id<-.match_result_set(result_set);config<-.result_catalog()[[id]]
  k<-case$n_studies; h<-if(config$metric=="I-squared")case$i2 else case$tau
  index<-if(!is.finite(h)) NA_integer_ else if(id=="i2_extended") {
    if(h<.60)1L else if(k<=100)2L else 3L
  } else if(id %in% c("tau_carter","i2_carter")) {
    if(k<=config$size_cutoffs$L[1])1L else if(h<=config$cutoffs[2])2L else 3L
  } else {
    if(h<=config$cutoffs[2] || k<=config$size_cutoffs$L[1])1L else if(k<=config$size_cutoffs$L[2])2L else 3L
  }
  primary<-if(is.na(index))character() else if(index==1L)"TESS" else if(id %in% c("tau_carter","i2_carter") && index==2L)"PSST" else if(index==2L || id %in% c("tau_carter","i2_carter"))"PSM3" else c("CALI20","CALI15")
  alternative<-if(is.na(index) || index==1L)character() else "TESS"
  marked<-intersect(primary,usable);fallback<-length(marked)==0L
  if(fallback)marked<-intersect(alternative,usable)
  note<-if(!length(marked)) "No recommended or alternative method has both a valid result and an eligible simulation ranking for these data." else if(fallback) "The alternative is marked because the primary recommendation is not feasible for these data and simulation cell." else ""
  list(source=config$label,result_set=id,
    observed_setting=if(is.na(index))"Heterogeneity unavailable" else pbias_guidance(id)$`Observed setting`[index],
    primary_methods=primary,alternative_methods=alternative,marked_methods=marked,note=note)
}

#' Change a result set or ranking without rerunning the bias tests
#'
#' @param x A \code{pbias_result} returned by \code{pbias_table()}.
#' @param result_set Selected result set; see \code{pbias_guidance()}. \code{NULL}
#'   keeps the set recorded in \code{x}, or uses Carter tau for older objects.
#' @param ranking_metric \code{"logit_distance"} or \code{"balanced_accuracy"}.
#'   \code{NULL} keeps the metric recorded in \code{x}.
#' @param sort_by_rank Logical; \code{NULL} keeps the existing sorting choice.
#' @param performance Optional saved performance data frame for the selected cell,
#'   with Test, BA, Distance, FPR and col columns. Used by the app to retain the
#'   selected saved results as its ranking source; NULL uses the bundled tables.
#' @return A \code{pbias_result} with the selected case, performance values and
#'   recommendations. Numerical test p-values are unchanged.
#' @details Carter sets cover K from 10 to 100; Extended sets cover 5 to 800.
#'   Outside those ranges, bias tests remain available but rankings and markers
#'   are unavailable. Recommendations follow the selected three-case guidance
#'   table and may differ from the best method in an individual simulation cell.
#'   A primary must return a valid p-value and meet the matching cell's saved
#'   applicability threshold; an eligible alternative is used if no primary qualifies.
#'   No bias-decision flag is given to unranked methods or unavailable p-values.
#'   Older objects without tau estimates can use an I-squared set or be rerun.
#' @examples
#' d <- pbias_sample_data(1)
#' x <- pbias_table(d$eff,d$se,obs=d$obs)
#' y <- pbias_rerank(x,result_set="i2_extended")
#' identical(x$bias_summary,y$bias_summary)
#' @export
pbias_rerank <- function(x,result_set=NULL,ranking_metric=NULL,sort_by_rank=NULL,performance=NULL) {
  if(!inherits(x,"pbias_result") || !is.data.frame(x$bias_summary) ||
     !all(c("paper_method","p-value","status","note") %in% names(x$bias_summary)))
    stop("`x` must be a pbias_result returned by pbias_table().",call.=FALSE)
  if(is.null(result_set))result_set<-if(is.null(x$meta$result_set))"tau_carter" else x$meta$result_set
  id<-.match_result_set(result_set);config<-.result_catalog()[[id]]
  if(is.null(ranking_metric))ranking_metric<-if(is.null(x$meta$ranking_metric))"logit_distance" else x$meta$ranking_metric
  ranking_metric<-.match_ranking_metric(ranking_metric)
  if(is.null(sort_by_rank))sort_by_rank<-if(is.null(x$meta$sort_by_rank))TRUE else x$meta$sort_by_rank
  if(!is.logical(sort_by_rank) || length(sort_by_rank)!=1L || is.na(sort_by_rank))stop("`sort_by_rank` must be TRUE or FALSE.")
  h<-x$meta$heterogeneity
  if(is.null(h))h<-list(i2=x$case$i2,tau=x$case$tau)
  scalar<-function(z)if(is.numeric(z) && length(z)==1L)as.numeric(z) else NA_real_
  case<-.classify_result_case(x$meta$n_studies,scalar(h$i2),scalar(h$tau),config)
  case$tau<-scalar(h$tau)
  case$size_code<-if(is.na(case$code))NA_character_ else substr(case$code,1,1)
  case$heterogeneity_code<-if(is.na(case$code))NA_character_ else substr(case$code,2,2)
  if(!is.null(performance) && (!is.data.frame(performance) || !all(c("Test","BA","Distance","FPR","col") %in% names(performance))))
    stop("`performance` must be a saved cell table with Test, BA, Distance, FPR and col.")
  if(is.na(case$code)) performance<-NULL else if(is.null(performance))
    performance<-.result_data()[[id]][[paste0("AllAll",case$code)]]$FPTP
  b<-x$bias_summary;method<-as.character(b$paper_method);p<-b[["p-value"]]
  ba<-distance<-fpr<-rep(NA_real_,length(method));included<-rep(FALSE,length(method))
  if(!is.null(performance)) {
    labels<-as.character(performance$Test)
    labels[labels=="Begg"]<-"BEGG";labels[labels=="PUnif"]<-"PUNIF";labels[labels=="CALI5"]<-"CALI05"
    idx<-match(method,labels)
    included<-!is.na(idx) & !tolower(performance$col[idx]) %in% c("gray","grey","gray50","grey50","#f0a0a0","#b00020")
    included<-included & is.finite(performance$BA[idx]) & is.finite(performance$Distance[idx])
    ba[included]<-performance$BA[idx[included]]
    distance[included]<-performance$Distance[idx[included]]
    fpr[included]<-performance$FPR[idx[included]]
  }
  usable<-method[included & is.finite(p) & p>=0 & p<=1]
  dr<-.result_rule(case,id,usable)
  unavailable<-if(is.null(performance))"not available" else "Unranked*"
  alpha<-if(is.null(x$meta$alpha)).05 else x$meta$alpha
  decision_name<-paste0("Bias detected (p < ",format(alpha,trim=TRUE,scientific=FALSE),")")
  tab<-data.frame(Method=paste0(method,ifelse(method %in% dr$marked_methods,"***","")),
    `P-value`=mapply(.format_result_p,p,b$status,MoreArgs=list(digits=3),USE.NAMES=FALSE),
    `Balanced Accuracy`=ifelse(is.finite(ba),sprintf("%.3f",ba),unavailable),
    `Logit Distance`=ifelse(is.finite(distance),sprintf("%.3f",distance),unavailable),
    check.names=FALSE,stringsAsFactors=FALSE)
  tab[[decision_name]]<-ifelse(included & is.finite(p),ifelse(p<alpha,"Yes","No"),"")
  tab$Note<-ifelse(is.na(b$note) | grepl("^Counts:",b$note),"",b$note)
  if(isTRUE(sort_by_rank)) {
    metric<-if(ranking_metric=="balanced_accuracy")ba else distance
    tab<-tab[order(ifelse(is.finite(metric),-metric,Inf),ifelse(is.finite(fpr),fpr,Inf),method),,drop=FALSE]
  }
  rownames(tab)<-NULL
  x$publication_table<-tab;x$case<-case;x$decision_rule<-dr
  x$meta$result_set<-id;x$meta$performance_source<-config$label
  x$meta$ranking_metric<-ranking_metric;x$meta$ranking_metric_label<-.ranking_metric_label(ranking_metric)
  x$meta$sort_by_rank<-sort_by_rank
  x$meta$heterogeneity<-list(i2=scalar(h$i2),tau=scalar(h$tau))
  x
}
