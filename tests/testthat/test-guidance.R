test_that("Carter tau is the default and the four guidance tables match the app", {
  expect_equal(formals(pbias_table)$result_set,"tau_carter")
  expect_equal(pbias_guidance()$`Recommended method`,c("TESS","PSST","PSM3, when feasible"))
  expect_equal(pbias_guidance("tau_ori"),pbias_guidance("tau_carter"))
  for(id in c("tau_carter","tau_extended","i2_carter","i2_extended")) {
    g<-pbias_guidance(id)
    expect_equal(nrow(g),3L);expect_equal(attr(g,"result_set"),id)
    expect_false(any(grepl("Population",g$`Observed setting`)))
  }
  for(bad in list(NA_character_,NULL,1,character(),c("tau","i2"),"invalid"))
    expect_error(pbias_guidance(bad),"result_set")
})

test_that("all rule boundaries match their displayed inequalities", {
  r<-function(id,k,h)pbiasr:::.result_rule(list(n_studies=k,i2=h,tau=h),id)$primary_methods
  expect_equal(r("i2_extended",100,.5999),"TESS")
  expect_equal(r("i2_extended",100,.6),"PSM3")
  expect_equal(r("i2_extended",101,.6),c("CALI20","CALI15"))
  expect_equal(r("tau_carter",30,.4),"TESS")
  expect_equal(r("tau_carter",50,.249),"PSST")
  expect_equal(r("tau_carter",50,.249001),"PSM3")
  expect_equal(r("i2_carter",50,.695),"PSST")
  expect_equal(r("i2_carter",50,.695001),"PSM3")
  expect_equal(r("tau_extended",100,.23),"TESS")
  expect_equal(r("tau_extended",200,.230001),"PSM3")
  expect_equal(r("tau_extended",201,.230001),c("CALI20","CALI15"))
})

test_that("bundled cell counts and result sets match the reviewed designs", {
  cells<-c("SS","SM","SL","MS","MM","ML","LS","LM","LL")
  expected<-list(i2_extended=c(102,97,98,94,105,88,93,96,91),
    i2_carter=c(45,41,63,33,34,45,62,63,46),
    tau_extended=c(118,78,91,109,64,120,96,108,80),
    tau_carter=c(36,72,72,36,36,36,72,36,36))
  data<-pbiasr:::.result_data()
  for(id in names(expected)) {
    expect_length(data[[id]],81L)
    counts<-vapply(data[[id]][paste0("AllAll",cells)],function(x)as.numeric(x$nEXP),numeric(1))
    expect_equal(unname(counts),expected[[id]])
    expect_true(all(vapply(data[[id]],function(x)nrow(x$FPTP)==21L,logical(1))))
  }
})

test_that("every cell and ranking uses its selected saved performance unchanged", {
  d<-pbias_sample_data(k=50)
  raw<-suppressWarnings(pbias_table(d$eff,d$se,obs=d$obs))
  expect_equal(raw$meta$result_set,"tau_carter")
  expect_equal(raw$decision_rule$marked_methods,"PSST")
  configs<-pbiasr:::.result_catalog();data<-pbiasr:::.result_data()
  for(id in names(configs)) for(h in 1:3) for(s in 1:3) for(metric in c("logit_distance","balanced_accuracy")) {
    config<-configs[[id]];hc<-c("S","M","L")[h];sc<-c("S","M","L")[s]
    value<-c(config$cutoffs[1]/2,mean(config$cutoffs),config$cutoffs[2]+.1)[h]
    k<-c(config$k_range[1],config$size_cutoffs[[hc]][1]+1,config$size_cutoffs[[hc]][2]+1)[s]
    fixture<-raw;fixture$meta$n_studies<-k;fixture$meta$heterogeneity<-list(tau=value,i2=value)
    z<-pbias_rerank(fixture,result_set=id,ranking_metric=metric)
    expect_equal(z$case$code,paste0(sc,hc))
    expect_identical(z$bias_summary,raw$bias_summary)
    p<-data[[id]][[paste0("AllAll",sc,hc)]]$FPTP
    p$Test[p$Test=="Begg"]<-"BEGG";p$Test[p$Test=="PUnif"]<-"PUNIF";p$Test[p$Test=="CALI5"]<-"CALI05"
    t<-z$publication_table;m<-sub("\\*+$","",t$Method);j<-match(m,p$Test)
    included<-!tolower(p$col[j]) %in% c("gray","grey","gray50","grey50","#f0a0a0","#b00020")
    expect_equal(t$`Balanced Accuracy`[included],sprintf("%.3f",p$BA[j[included]]))
    expect_equal(t$`Logit Distance`[included],sprintf("%.3f",p$Distance[j[included]]))
    expect_true(all(t$`Balanced Accuracy`[!included]=="Unranked*"))
    expect_true(all(t$`Bias detected (p < 0.05)`[!included]==""))
    values<-if(metric=="balanced_accuracy")p$BA[j[included]] else p$Distance[j[included]]
    expect_true(all(diff(values)<=0))
    expect_true(all(z$decision_rule$marked_methods %in% m[included]))
  }
})

test_that("fallbacks require both valid p-values and eligible simulation performance", {
  d<-pbias_sample_data(k=50);raw<-suppressWarnings(pbias_table(d$eff,d$se,obs=d$obs))
  broken<-raw;broken$bias_summary[["p-value"]][broken$bias_summary$paper_method=="PSST"]<-NA_real_
  z<-pbias_rerank(broken)
  expect_equal(z$decision_rule$marked_methods,"TESS")
  p<-pbiasr:::.result_data()$tau_carter$AllAllMM$FPTP
  p$col[p$Test=="PSST"]<-"gray50"
  z<-pbias_rerank(raw,performance=p)
  expect_equal(z$decision_rule$marked_methods,"TESS")
  expect_identical(z$bias_summary,raw$bias_summary)
  broken$bias_summary[["p-value"]][broken$bias_summary$paper_method=="TESS"]<-NA_real_
  expect_length(pbias_rerank(broken)$decision_rule$marked_methods,0L)
  small<-raw;small$meta$n_studies<-5
  z<-pbias_rerank(small)
  expect_true(is.na(z$case$code));expect_length(z$decision_rule$marked_methods,0L)
  expect_true(all(z$publication_table$`Balanced Accuracy`=="not available"))
  expect_true(all(z$publication_table$`Bias detected (p < 0.05)`==""))
  expect_false(is.na(pbias_rerank(small,"tau_extended")$case$code))
  no_h<-raw;no_h$meta$heterogeneity<-list(i2=NA_real_,tau=NA_real_)
  expect_length(pbias_rerank(no_h)$decision_rule$marked_methods,0L)
  expect_error(pbias_rerank(raw,performance=data.frame(a=1)),"performance")
  expect_error(pbias_rerank(raw,sort_by_rank=NA),"sort_by_rank")
  expect_error(pbias_rerank(list()),"pbias_result")
})

test_that("app samples and Carter closest aliases are available without changing legacy data", {
  for(k in c(10,50,100)) {
    d<-pbias_sample_data(k=k)
    expect_equal(nrow(d),k)
    expect_true(all(is.finite(d$eff)&is.finite(d$se)&d$se>0))
  }
  expect_equal(nrow(pbias_sample_data(1)),80L)
  expect_equal(nrow(pbias_sample_data(2)),60L)
  expect_error(pbias_sample_data(k=20),"k.*10")
  expect_error(pbias_sample_data(1,k=10),"either")
  expect_equal(pbias_closest(65,.2,design="carter"),pbias_closest(65,.2,design="original"))
})

test_that("closest export metadata reports the actual installed release", {
  expect_equal(pbias_closest(65,.2)$meta$package_version,as.character(utils::packageVersion("pbiasr")))
})
