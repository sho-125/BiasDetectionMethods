# pbiasr

Run 21 publication-bias tests and compare them with the same simulation results
used by the [Shiny app](https://pbiasmethods-evidence.share.connect.posit.cloud/).
The GitHub repository is named **BiasDetectionMethods**; it installs the R package
named **pbiasr**.

```r
remotes::install_github("sho-125/BiasDetectionMethods")
library(pbiasr)

d <- pbias_sample_data(k = 50)  # same 50-study example as the app
x <- pbias_table(d$eff, d$se, obs = d$obs)
print(x)
x$decision_rule
```

## Result sets and the default

Version 0.5.0 defaults to **Size x Tau (Carter)**. All rankings use All Censoring /
All QRP. Censoring means publication selection; QRP means questionable research
practices. The saved simulation data classify a condition as biased if either
Censoring or QRP is present.

| `result_set` | Label | Conditions | K range | Heterogeneity cell cutoffs |
|---|---|---:|---|---|
| `"tau_carter"` | Size x Tau (Carter), default | 432 | 10–100 | 0.126, 0.249 |
| `"tau_extended"` | Size x Tau (Extended) | 864 | 5–800 | 0.13, 0.23 |
| `"i2_carter"` | Size x I2 (Carter) | 432 | 10–100 | 0.370, 0.695 |
| `"i2_extended"` | Size x I2 (Extended) | 864 | 5–800 | 0.33, 0.73 |

Carter covers K = 10, 30, 60 and 100. Extended also includes K = 5, 200, 400 and
800; it includes the Carter conditions. Size categories are defined separately
within heterogeneity groups, exactly as in the app's analysis scripts.

Tau cutoffs assume standardized mean differences in **Cohen's d units**. Select
an I-squared result set for log odds ratios, Fisher's z or other effect-size
scales. Carter tau groups use tau specified in the simulations; the user's ML
estimate is a proxy. Its estimation uncertainty is not incorporated in the lookup.

```r
pbias_guidance()  # the three-row Carter tau recommendation table
pbias_guidance("i2_extended")

# Choose another set when fitting:
y <- pbias_table(d$eff, d$se, obs = d$obs, result_set = "i2_extended")

# Or change the set/metric without refitting any of the 21 tests:
y <- pbias_rerank(x, result_set = "i2_extended",
                  ranking_metric = "balanced_accuracy")
identical(x$bias_summary, y$bias_summary)  # TRUE
```

App aliases `tau_ori`, `tau`, `i2_ori` and `i2` are accepted. For the previous
Extended I-squared recommendation, choose `result_set = "i2_extended"` explicitly;
its size/heterogeneity cells now follow the app's 0.33/0.73 definitions rather
than the older package's 0.29/0.60 grouping.

## Recommendations and interpretation

`***` follows the **selected result set's recommendation**, not the first row
of a cell-specific ranking. A marked primary must return a valid p-value and
meet the matching cell's saved 90% applicability/convergence threshold. If no
primary qualifies, a valid eligible alternative is marked. Outside the design's
K range, tests are reported but performance rankings and markers are unavailable.

The Extended I-squared reference recommendation still splits at I2 = 0.60; its
display cells split at 0.33 and 0.73. The other three tables are compact descriptive
performance summaries, not independently validated decision rules.

- `bias_summary` retains numeric p-values, status and notes for all 21 methods.
- `publication_table` includes Method, P-value, Balanced Accuracy, Logit Distance,
  a bias-decision flag and notes. Unranked methods retain their p-values but have
  blank decision flags; unavailable p-values also have no decision flag.
- `case` reports the matching cell, estimated tau and I-squared, and boundaries.
- `decision_rule` gives primary/alternative recommendations and marked methods.
- `meta` records the result set, ranking metric and heterogeneity used for matching.

Effect-size estimates are not reported. `obs` is optional but needed by EGGER4 /
EGGER5; without it those methods return explicit unavailable results.
Choose a method before inspecting p-values: selecting the smallest of 21 p-values
can produce misleading evidence even when the data were generated without bias.
Changing a result set does not change test p-values.

## Performance measures

The four bundled result sets are the app's saved simulation summaries. Balanced
Accuracy is `(TPR + TNR) / 2`. Distance averages condition-level logits:

```
Distance = 0.5 * mean_B(logit(r*[j])) + 0.5 * mean_U(logit(a*[j]))
logit(p) = log(p / (1 - p))
```

For biased conditions B, `r[j]` is the rejection rate among valid replications;
for unbiased conditions U, `a[j] = 1 - r[j]`. The saved analysis replaces missing
condition-level rates by zero and clips rates to `[0.0005, 0.9995]` before taking
logits. This differs from taking the logit of the displayed average TPR/FPR.
Missing-result penalties and the averaging order can produce negative Distance
with high Balanced Accuracy. One logit unit is the difference between rates of
50% and about 73%.

## Closest individual simulation conditions

```r
near <- pbias_closest(k = 65, tau = 0.2)
near$matches
near$summary

# Filter independently by QRP and Censoring:
near <- pbias_closest(65, 0.2, qrp = "without", censoring = "with")

# Carter subset; original remains a supported alias:
near <- pbias_closest(65, 0.2, design = "carter")
```

Closest matching retains **Extended / All QRP / All Censoring** defaults, as in
the app. It searches all eligible individual conditions: exact or bracketing K,
then exact or immediately bracketing mean estimated tau. All ties are retained.
QRP/Censoring levels are not pooled before selection. Matches can omit selected
bias types because closeness in tau determines the selection.

Mean tau and mean tau-squared average valid replications separately. `tau` is a
standard deviation; use `sqrt(tau2)` for an estimated variance. Biased conditions
provide TPR and unbiased conditions provide FPR; post-selection Balanced Accuracy
weights the two classes equally and requires valid rates in all contributing
matches. The summary is a descriptive neighbour comparison, not individual-case BA.

## Sample data and resources

`pbias_sample_data(k = 10)`, `k = 50` or `k = 100` return the fixed app examples.
Legacy `pbias_sample_data(1)`, `(2)`, `"SampleData1"`, `"SampleData2"` and `"all"`
retain the original packaged examples for compatibility. Supply either `k` or
`which`, not both.

The [OSF archive](https://osf.io/tvryp) contains the study's data and code. The
package is MIT licensed; consult the archive for data reuse terms. Paper and
methods references are available in the app's Methods guide.
