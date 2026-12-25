{smcl}
{* *! version 0.9.34  25dec2026}{...}
{viewerjumpto "Syntax" "nmadiag##syntax"}{...}
{viewerjumpto "Description" "nmadiag##description"}{...}
{viewerjumpto "Options" "nmadiag##options"}{...}
{viewerjumpto "Methods" "nmadiag##methods"}{...}
{viewerjumpto "Reading the HSROC" "nmadiag##hsroc"}{...}
{viewerjumpto "Postestimation commands" "nmadiag##postcmds"}{...}
{viewerjumpto "Forest plot" "nmadiag##forest"}{...}
{viewerjumpto "Fagan nomogram" "nmadiag##postest"}{...}
{viewerjumpto "Which model ran (F9)" "nmadiag##model"}{...}
{viewerjumpto "Examples" "nmadiag##examples"}{...}
{viewerjumpto "Stored results" "nmadiag##results"}{...}
{viewerjumpto "Author" "nmadiag##author"}{...}
{title:Title}

{phang}
{bf:nmadiag} {hline 2} Network meta-analysis of diagnostic test accuracy from 2x2 tables,
via pseudo-individual patient data and {helpb melogit}

{pstd}
Author: Ammarin Thakkinstian ({help nmadiag##author:details}).
{p_end}


{marker syntax}{...}
{title:Syntax}

{p 8 17 2}
{cmd:nmadiag} {it:TP FP FN TN} {ifin}{cmd:,}
{opt st:udy(varname)} {opt index_test(varname)} [{it:options}]

{synoptset 24 tabbed}{...}
{synopthdr}
{synoptline}
{syntab:Required}
{synopt:{opt st:udy(varname)}}study identifier (numeric or string){p_end}
{synopt:{opt index_test(varname)}}index test, positive integer codes; value labels are used in output{p_end}

{syntab:Model}
{synopt:{opt mod:el(name)}}random-effects model: {cmd:risxstudy} (default), {cmd:ris} or {cmd:ri}; see below{p_end}
{synopt:{opt nolr:test}}skip the default LR test vs {cmd:model(ri)}{p_end}

{syntab:Summary accuracy (bivariate model)}
{synopt:{opt sum:mary(list)}}any of {cmd:sens spec fp fn lrp lrn hsroc}, or {cmd:all}; default {cmd:all}{p_end}
{synopt:{opt nohsroc}}leave HSROC out of the default {cmd:summary(all)}{p_end}
{synopt:{opt auc(hsroc|sroc)}}area-type summary in the table: HSROC AUC (default) or the summary ROC value at sensitivity = specificity{p_end}
{synopt:{opt l:evel(#)}}confidence level; default {cmd:level(95)}{p_end}
{synopt:{opt log}}show the {cmd:melogit} iteration log (hidden by default){p_end}
{synopt:{opt nolog}}hide the iteration log; this is already the default, accepted for old code{p_end}
{synopt:{opt coef}}show the DOR and relative DOR tables as coefficients (log DOR, SE, CI) instead of DORs; any model{p_end}
{synopt:{opt meopt:ions(string)}}extra options passed to every {cmd:melogit} fit, e.g. {cmd:intmethod(laplace)} for speed{p_end}

{syntab:Extras (also postestimation commands; see {help nmadiag##postcmds:below})}
{synopt:{opt net:workmap}}network map with {cmd:network map}{p_end}
{synopt:{opt for:est}}forest plot of each test vs the reference standard (same as {helpb nmadiag##forest:nmadiag forest}){p_end}
{synopt:{opt rank}}SUCRA ranking of tests by DOR{p_end}
{synopt:{opt rep:s(#)}}number of replications for {opt rank}; default {cmd:reps(5000)}{p_end}
{synopt:{opt seed(#)}}random-number seed for {opt rank}{p_end}
{synopt:{opt incon:sistency}}design-by-treatment inconsistency test with {cmd:network meta i}{p_end}

{syntab:Saving}
{synopt:{opt saveipd(filename)}}save the expanded pseudo-IPD{p_end}
{synopt:{opt savedor(filename)}}save the study-level log DOR and SE{p_end}
{synopt:{opt replace}}overwrite files in {opt saveipd()} and {opt savedor()}{p_end}
{synoptline}
{p 4 6 2}
You supply only the 2x2 data: one row per study and index test, with the four cells in this
order: true positives, false positives, false negatives, true negatives (counts against the
reference standard). {cmd:nmadiag} builds the pseudo-IPD and fits all models itself; you do not
expand the data or run {cmd:melogit}.
{p_end}

{p 4 6 2}
Zero cells: if any cell of a 2x2 table is 0, 0.5 is added to all four cells of that table when
the study-level log DOR is calculated for the inconsistency test and the network map. The
{cmd:melogit} models use the observed counts, so they need no correction.
{p_end}

{p 4 6 2}
Test results: you do not supply a test-result variable. {cmd:nmadiag} creates {it:test_result}
itself, as {cmd:egen test_result = group(test Result)}, so each test has two categories:
negative (odd number) and positive (even number). The numbers follow the sorted order of the
tests in the analysed data (after any {it:if}/{it:in}). With the five example tests:
{p_end}

{col 9}{it:Test}{col 21}{it:negative}{col 33}{it:positive}
{col 9}{hline 32}
{col 9}1 PHQ-9{col 21}1{col 33}2
{col 9}2 PHQ-2{col 21}3{col 33}4
{col 9}3 HADS-D{col 21}5{col 33}6
{col 9}4 CES-D{col 21}7{col 33}8
{col 9}5 BDI-II{col 21}9{col 33}10

{p 4 6 2}
A run with one test (e.g. {cmd:if test==3}) always uses 1 = negative and 2 = positive.
{p_end}

{marker coefs}{...}
{p 4 6 2}
Reading the {cmd:melogit} output of {cmd:model(ris)} and {cmd:model(ri)}: category 1 (first
test, negative) is the base, so {cmd:_cons} is the log odds of the target condition in that
category, and each {cmd:i.test_result} coefficient is the log odds in that category minus that
in category 1. A test's log DOR is its positive coefficient minus its negative one: for test 1
it is the {cmd:2.test_result} coefficient itself; for test 2 it is {cmd:4.test_result} minus
{cmd:3.test_result}; and so on. Exponentiate to get the DOR that {cmd:nmadiag} reports.
{p_end}

{p 4 6 2}
The default {cmd:model(risxstudy)} reads differently: they use two indicators per test and no
constant. The first ({cmd:_dt_t}{it:j}) is the log odds of the target condition among test j
negatives; the second ({cmd:_dt_r}{it:j}) is test j's log DOR directly.
{p_end}


{marker description}{...}
{title:Description}

{pstd}
{cmd:nmadiag} performs a network meta-analysis of diagnostic test accuracy in one command, for
studies that each report one or more index tests, each as a full 2x2 table against the
reference standard. Starting from the 2x2 data in memory it:

{phang2}1. turns each 2x2 table into one record per participant (pseudo-IPD);{p_end}
{phang2}2. fits a mixed-effects logistic model with a random study intercept and a random slope of
Result for each test in each study (default {help nmadiag##dormodel:model(risxstudy)}) and reports the
diagnostic odds ratio (DOR) of each test, with an LR test of the random-effects structure;{p_end}
{phang2}3. compares every pair of tests by the relative DOR (DOR of test i / DOR of test j);{p_end}
{phang2}4. fits a bivariate model on the same pseudo-IPD and reports each test's summary
sensitivity, specificity, false-positive and false-negative rates, likelihood ratios, HSROC
curve and HSROC AUC;{p_end}
{phang2}5. optionally: inconsistency test, network map, forest plot and SUCRA ranking.{p_end}
{phang2}6. remembers the model; {helpb nmadiag##model:nmadiag model} (or F9) shows it later.{p_end}

{pstd}
The data in memory are left unchanged. Use {ifin} for subsets, such as one type of
reference standard or a same-cutoff sensitivity analysis. The output states which model was
fitted. Fagan nomograms are drawn afterwards with {helpb nmadiag##postest:nmadiag fagan}.


{marker options}{...}
{title:Options}

{dlgtab:Required}

{phang}
{opt study(varname)} identifies the study (numeric or string).

{phang}
{opt index_test(varname)} identifies the index test: positive integer codes, one per test.
If the variable has value labels (e.g. 1 "PHQ-9"), they are used in all output.

{dlgtab:Model}

{pstd}
Every model includes a random study effect (random intercept), which is the minimum for a
meta-analysis. If you type no {opt model()}, you get the default model. The output header
always names the model that was fitted, e.g. "Model: random intercept (study) + random slope
of Result (test x study)", followed by "Default model: yes" or "no".

{marker dormodel}{...}
{phang}
{bf:Default: model(risxstudy), random intercept (study) + random slope of Result (test x study).} Type nothing extra:{p_end}
{p 12 12 2}{cmd:. nmadiag TP FP FN TN, study(ID_new) index_test(test)}{p_end}
{pmore}
(the same as {cmd:model(risxstudy)}; the name says what is random: {bf:r}andom {bf:i}ntercept +
random {bf:s}lope, {bf:x} = per test x {bf:study}). In plain words, the model says three things:{p_end}
{p 12 15 2}1. Each test has its own pooled (average) DOR. These are the DORs that {cmd:nmadiag}
reports and compares.{p_end}
{p 12 15 2}2. Each study has its own baseline: the odds of the target condition among people
who test negative differ between studies, because populations, settings and reference
standards differ (the {it:random intercept}, at the study level).{p_end}
{p 12 15 2}3. Each test in each study has its own true DOR, scattered around that test's pooled
DOR (the {it:random slope of Result}, at the test-by-study level; Result = 1 for a positive
index test, so its slope is the log DOR). A study that reports two tests
gives each of them its own deviation; the two tests share only the study's baseline.{p_end}
{pmore}
This is the usual random-effects idea of a meta-analysis of the DOR, fitted to the 2x2 counts
directly (pseudo-IPD) instead of to log DORs with their SEs, so no continuity correction is needed.
Internally:{p_end}
{p 12 12 2}{cmd:melogit Depression} {it:cells}{cmd:, noconstant || study: || study#test: Result, noconstant}{p_end}
{pmore}
where {it:cells} are two indicators per test (see {help nmadiag##methods:Methods}).
In the {cmd:melogit} output, {cmd:var(_cons)} under {cmd:study} is the between-study variance of the
baseline log odds, and {cmd:var(Result)} under {cmd:study>_dt_stt} ({it:_dt_stt} numbers the
study-by-test groups) is the between-study variance of the log DOR, which plays the role of
tau-squared in a standard random-effects meta-analysis of log DORs. The same variance is used for
every test.{p_end}
{pmore}
Why it is the default: it lets each test's DOR vary between studies, so the confidence intervals
of the pooled and relative DORs reflect that heterogeneity; it treats studies with two or more
tests properly; and its results do not depend on how the tests are numbered. The LR test (below)
shows whether the random slope is needed beyond the random intercept.
With one test the test-by-study level is the study level, so the slope is fitted per study.
The fit can take minutes; see {help nmadiag##speed:Run time}.

{phang}
{bf:model(ris): random intercept + random slope on test_result.} {cmd:ris} is short for
{bf:r}andom-{bf:i}ntercept + random-{bf:s}lope. The model of the original do-file and the default up to
version 0.9.27. Each study has its own baseline and its own slope on the test-by-result code
{it:test_result}, entered as a number:{p_end}
{p 12 12 2}{cmd:. nmadiag TP FP FN TN, study(ID_new) index_test(test) model(ris)}{p_end}
{pmore}
Because the slope is on the numeric code 1 to 2K, all tests in a study share one shift, and the fit
depends on how the tests are numbered.

{phang}
{bf:model(ri): random intercept only.} Each study has its own baseline; every study shares each
test's DOR:{p_end}
{p 12 12 2}{cmd:. nmadiag TP FP FN TN, study(ID_new) index_test(test) model(ri)}{p_end}
{pmore}
No LR test is reported, as there is no smaller model to compare with.

{phang}
{bf:Old names still work.} {cmd:model(dor)} = {cmd:model(risxstudy)};
{cmd:model(random-intercept random-slope)} = {cmd:model(ris)};
{cmd:model(random-intercept)} = {cmd:model(ri)}. {cmd:model(study)} was removed in version 0.9.31.

{phang}
{opt nolrtest}. For {cmd:model(risxstudy)} and {cmd:model(ris)}, {cmd:nmadiag} also fits the
random-intercept model on the same data and reports a likelihood-ratio test, e.g.
"LR test: random-intercept+random-slope of Result (test x study) vs random-intercept" for the default.
The extra variance is tested at its boundary (0), so besides the usual chi2 p-value a
boundary-corrected p-value (50:50 mixture of chi2(0) and chi2(1), i.e. half the usual p) is shown.
The random-intercept fit is quick. {opt nolrtest} skips this test.

{marker speed}{...}
{phang}
{bf:Run time.} The default {cmd:model(risxstudy)} has two random-effect levels (study, and test within
study), and {cmd:melogit}'s default adaptive quadrature can then take several minutes. For a faster
fit use the Laplace approximation, which is usually accurate here because each study-by-test group
has many pseudo-IPD records (if in doubt, compare it once with the default fit):{p_end}
{p 12 12 2}{cmd:. nmadiag TP FP FN TN, study(ID_new) index_test(test) meoptions(intmethod(laplace))}{p_end}
{pmore}
{cmd:meoptions()} is passed to every {cmd:melogit} fit of the run (the DOR model, the random-intercept
model for the LR test and the bivariate model). {opt nolrtest} also saves one fit. {cmd:nmadiag}
does not switch to Laplace by itself for the DOR model; when no {cmd:meoptions()} is given with
{cmd:model(risxstudy)}, it prints a one-line reminder before fitting.

{phang}
{opt level(#)} sets the confidence level; default {cmd:level(95)}.

{phang}
{opt coef} shows the "Diagnostic odds ratio by test" and "Relative DOR" tables on the coefficient
(log) scale: the log DOR of each test and the difference in log DOR between two tests, with their
standard errors, confidence intervals and p-values. It works with every model ({cmd:risxstudy},
{cmd:ris}, {cmd:ri}); exp(coefficient) gives the DOR or relative DOR shown without {opt coef}. The
{cmd:melogit} coefficients themselves are shown again by {cmd:estimates replay _nmadiag}.

{phang}
{opt log} shows the {cmd:melogit} iteration log while the DOR model is fitted. By default the
iteration log is hidden: {cmd:nmadiag} prints "Fitting the model ...", fits quietly, then prints the
model summary (the same as {helpb nmadiag##model:nmadiag model}) followed by the {cmd:melogit}
coefficient table. With {opt log}, the iterations and the coefficient table appear as {cmd:melogit} runs, and the
model summary follows them.

{phang}
{opt nolog} hides the iteration log. This is the default already, so {opt nolog} changes nothing;
it is accepted so that older commands still run. {opt log} and {opt nolog} cannot be combined.

{phang}
{opt meoptions(string)} passes options to the internal {cmd:melogit} fits, e.g.
{cmd:meoptions(intpoints(3))}. Rarely needed.

{dlgtab:Summary accuracy}

{phang}
{opt summary(list)} chooses which summary measures are shown, from the bivariate model. The
default, {cmd:summary(all)}, shows all of them. Keywords: {cmd:sens} (sensitivity), {cmd:spec}
(specificity), {cmd:fp} (false-positive rate = 1 - specificity), {cmd:fn} (false-negative rate
= 1 - sensitivity), {cmd:lrp} (LR+), {cmd:lrn} (LR-), {cmd:hsroc} (HSROC AUC, HSROC parameters and
plot). Example: {cmd:summary(sens spec hsroc)}. The DOR results are always shown. Only the
summary tables are printed; the bivariate model itself is described under {help nmadiag##methods:Methods}.

{phang}
{opt nohsroc} leaves HSROC out of the default {cmd:summary(all)}.

{phang}
{opt auc(hsroc|sroc)} chooses the area-type summary in the summary table. {cmd:auc(hsroc)}, the default,
shows the HSROC AUC: the area under each test's whole HSROC curve. {cmd:auc(sroc)} shows instead the
summary ROC (SROC) value at the point where sensitivity = specificity, from the pooled DOR of the main
model: sqrt(DOR)/(1 + sqrt(DOR)), with its CI from the DOR limits. The two are different quantities
(see {help nmadiag##hsroc:Reading the HSROC}). This option changes only that column; the HSROC parameter
table and the HSROC plot ({helpb nmadiag##postcmds:nmadiag hsrocplot}) are unchanged.

{dlgtab:Extras}

{pstd}
Each of these can also be run after {cmd:nmadiag} as a postestimation command, without refitting
({help nmadiag##postcmds:see below}). The option and the postestimation command give the same result.

{phang}
{opt inconsistency} tests the consistency assumption (design-by-treatment interaction) with the
{cmd:network} package; {opt networkmap} draws the network map. Both need {cmd:ssc install network}.

{phang}
{opt forest} draws the forest plot of each test vs the reference standard (pooled DOR); it is the same plot as
{helpb nmadiag##forest:nmadiag forest} with its default {cmd:measure(dor)}.

{phang}
{opt rank} ranks the tests by DOR and reports SUCRA, mean rank and the probability of being best;
{opt reps(#)} sets the number of replications (default {cmd:reps(5000)}) and {opt seed(#)} the random-number seed.

{dlgtab:Saving}

{phang}
{opt saveipd(filename)} saves the pseudo-IPD, including the variables that nmadiag makes for the
model ({cmd:_dt_t1}, {cmd:_dt_r1}, ..., {cmd:_dt_stt}), so the {cmd:melogit} command that
{cmd:nmadiag model} shows can be run again on that file ({cmd:use} {it:filename}{cmd:, clear}, then the
command); {opt savedor(filename)} saves each study's log DOR
and SE (used for {opt inconsistency}); {opt replace} allows overwriting.


{marker methods}{...}
{title:Methods}

{pstd}
{bf:Pseudo-IPD.} Each 2x2 table becomes four cells (index test positive/negative x reference
positive/negative), expanded to one record per participant. Internally {it:Depression} = 1 for
reference-standard positive, {it:Result} = 1 for a positive index test, and
{it:test_result} = {cmd:group(test Result)}, coded 1 to 2K (test j: 2j-1 = negative, 2j = positive).

{pstd}
{bf:DOR models.} What {cmd:nmadiag} runs internally:{p_end}
{p 8 12 2}default, {cmd:model(risxstudy)}: {cmd:melogit Depression} {it:cells}{cmd:, noconstant || study: || study#test: Result, noconstant}
(one test: {cmd:|| study: Result}){p_end}
{p 8 12 2}{cmd:model(ris)}: {cmd:melogit Depression i.test_result || study: test_result}{p_end}
{p 8 12 2}{cmd:model(ri)}: {cmd:melogit Depression i.test_result || study:}{p_end}
{pmore}
In the last two, the log DOR of test j is {cmd:_b[2j.test_result] - _b[(2j-1).test_result]}
(for test 1, {cmd:_b[2.test_result]}). In the first, {it:cells} are two indicators per test
(test j; test j with a positive result) without a constant, a reparameterisation of
{cmd:i.test_result} with the same fit; the second indicator's coefficient is the log DOR.
Relative DORs are differences of log DORs ({cmd:lincom}). {cmd:melogit}'s "LR test vs. logistic
model" is replaced by the LR test against the random-intercept model.

{pstd}
{bf:Bivariate model.} Fitted quietly on the same pseudo-IPD:{p_end}
{p 8 12 2}{cmd:melogit Result} {it:sens_j spec_j}{cmd:, noconstant || study: dis nondis, noconstant cov(unstructured)}{p_end}
{pmore}
with the index test result as outcome, test-specific mean logit sensitivity and logit specificity,
and one bivariate normal random study effect on logit sensitivity and logit specificity shared by
all tests (the random study effect is the minimum structure; a further study-by-test level was
not estimable on the motivating data). CIs for sensitivity, specificity, FPR and FNR are on the
logit scale; for LR+ and LR- on the log scale (delta method). If the default integration fails,
the model is refitted once with {cmd:intmethod(laplace)} and the output says so; if it still
fails, a message gives the Stata error code and the DOR results are unaffected. Full results:
{cmd:estimates replay _nmadiag_biv}.

{pstd}
{bf:HSROC.} Because the covariance is shared, all tests have one shape (beta) and common
variances of accuracy and threshold; each test has its own accuracy (Lambda) and threshold
(Theta). These follow from the bivariate estimates as in Harbord et al. (2007) and {cmd:metandi}
(Harbord and Whiting 2009), for the HSROC model of Rutter and Gatsonis (2001) and the bivariate
model of Reitsma et al. (2005): beta = ln(sB/sA); Lambda = (sB/sA)^.5 muA + (sA/sB)^.5 muB;
Theta = .5[(sB/sA)^.5 muA - (sA/sB)^.5 muB]; var(alpha) = 2(sA sB + sAB);
var(theta) = .5(sA sB - sAB), where muA, muB are logit sensitivity and specificity and sA, sB,
sAB their between-study SDs and covariance. SEs use the delta method with a numerical Jacobian.
The test of beta = 0 tests a symmetric curve, the assumption behind an SROC from the pooled DOR.
The graph {cmd:nmadiag_hsroc} shows each test's curve,
logit(sens) = Lambda exp(-beta/2) + exp(-beta) logit(1 - spec), over that test's observed range of
1 - specificity, with its summary point ({cmd:graph display nmadiag_hsroc} redisplays it).

{pstd}
{bf:HSROC AUC.} The area under each test's HSROC curve, the integral over x from 0 to 1 of
invlogit(Lambda exp(-beta/2) + exp(-beta) logit(x)), computed numerically. It covers the whole
curve, including false-positive rates beyond those observed. With beta = 0 it equals
DOR((DOR-1) - ln DOR)/(DOR-1)^2. Its CI uses the delta method (including the covariance of Lambda
and beta) on the logit scale, so it stays within 0-1.

{pstd}
{bf:Inconsistency.} Each study's log DOR and SE are computed analytically (0.5 added to every cell
of a table with a zero cell), each test is set against a dummy reference node 0, and
{cmd:network meta c} and {cmd:network meta i} are run.
Studies that report two or more tests appear to {cmd:network} as multi-arm designs, so it prints
"The data contain multi-arm trials - this analysis in pairs format is wrong". The warning means that
the log DORs of two tests in the same study are treated as independent, although they come from the
same participants; their correlation cannot be estimated from separate 2x2 tables. The test is
therefore approximate: with a few multi-test studies it is usually somewhat conservative, and a
clearly non-significant result is unlikely to change. Report it as approximate.

{pstd}
{bf:Ranking.} {opt reps()} draws from the joint normal distribution of the K log DORs; tests are
ranked in each draw (rank 1 = highest DOR).


{marker hsroc}{...}
{title:Reading the HSROC (plain language)}

{pstd}
{bf:Why a curve?} Sensitivity and specificity pull against each other: a lower cut-off finds more
cases (higher sensitivity) but also more false positives (lower specificity). Studies use
different cut-offs and populations, so their (1 - specificity, sensitivity) points spread along
a curve. The hierarchical summary ROC (HSROC) curve is the curve that best describes this
spread for each test, allowing for differences between studies.

{pstd}
{bf:Summary point.} The average sensitivity and specificity of the test across studies (the
"Sens" and "Spec" columns). It is a point on the curve, not the whole curve.

{pstd}
{bf:HSROC AUC.} The area under the whole HSROC curve, with 1 - specificity running from 0 to 1.
It summarises accuracy over all cut-offs: 1 = perfect, 0.5 = no better than chance. The closer the
curve lies to the top-left corner, the larger the area. It describes the test, not one cut-off,
so report it together with the summary sensitivity and specificity.

{pstd}
{bf:Lambda (accuracy).} How far the curve sits from the chance line. When the curve is symmetric
(beta = 0), Lambda equals the log DOR along the curve; larger Lambda means a more accurate test.

{pstd}
{bf:Theta (threshold).} Where on its curve the average study sits. A higher Theta means the test
calls more people positive (a more lenient cut-off: higher sensitivity, lower specificity); a lower
Theta means a stricter cut-off.

{pstd}
{bf:beta (shape).} Whether accuracy changes along the curve. beta = 0 gives a symmetric curve on
which the DOR is the same at every cut-off; beta different from 0 means the DOR rises or falls as
the cut-off moves. {cmd:nmadiag} uses one beta shared by all tests, so the curves of different tests
have the same shape and differ only in Lambda; the test of beta = 0 is shown under the table.

{pstd}
{bf:var(alpha) and var(theta).} How much studies differ in accuracy and in threshold, beyond chance.

{pstd}
{bf:HSROC AUC is not the summary ROC value at sensitivity = specificity.} The summary ROC (SROC)
value often reported from a pooled DOR is a single point: where a symmetric summary ROC curve
crosses the line sensitivity = specificity. That value is sqrt(DOR)/(1 + sqrt(DOR)). The area
under the same symmetric curve is DOR*((DOR - 1) - ln(DOR))/(DOR - 1)^2, and for the same DOR the
area is always larger than the value at sensitivity = specificity. For example, with DOR = 20:

{phang2}{cmd:. display sqrt(20)/(1+sqrt(20))}{space 22}(SROC value at sensitivity = specificity: 0.817){p_end}
{phang2}{cmd:. display 20*((20-1)-ln(20))/(20-1)^2}{space 15}(area under the curve: 0.887){p_end}

{pstd}
{bf:Comparing with other commands.} Check what another command calls "AUC" before comparing.
In the {cmd:diagma} outputs we compared, the reported AUC and its confidence interval equalled
sqrt(DOR)/(1 + sqrt(DOR)) computed from its pooled DOR and DOR limits, that is, the summary ROC
value at sensitivity = specificity, not the area
under an HSROC curve. To compare like with like, put {cmd:diagma}'s DOR into the second
{cmd:display} line above, or compare it with {cmd:metandi}, which fits the single-test HSROC model.
Network estimates from {cmd:nmadiag} can also differ from single-test results because all tests are
analysed together and the curve shape is shared.


{marker postcmds}{...}
{title:Postestimation commands}

{pstd}
After {cmd:nmadiag}, these commands reuse the results of the last run; nothing is refitted, so they
are quick and can be run in any order, as often as needed.

{p2colset 5 34 36 2}{...}
{p2col:{cmd:nmadiag networkmap}}network map ({cmd:network} package){p_end}
{p2col:{cmd:nmadiag forest} [{cmd:,} {opt measure()}]}forest plot of all tests vs the reference standard; {help nmadiag##forest:details}{p_end}
{p2col:{cmd:nmadiag sroc}}table: summary ROC (SROC) value at sensitivity = specificity, from each pooled DOR{p_end}
{p2col:{cmd:nmadiag srocplot}}plot: symmetric SROC curves from the pooled DORs (graph {cmd:nmadiag_sroc}){p_end}
{p2col:{cmd:nmadiag hsroc}}table: area under the HSROC curve (HSROC AUC) of each test{p_end}
{p2col:{cmd:nmadiag hsrocplot}}plot: HSROC curves and summary points (graph {cmd:nmadiag_hsroc}){p_end}
{p2col:{cmd:nmadiag fagan, index_test()} [{opt prev()}]}Fagan nomogram for one test; {help nmadiag##postest:details}{p_end}
{p2col:{cmd:nmadiag rank} [{cmd:,} {opt reps(#)} {opt seed(#)}]}SUCRA ranking of the tests by DOR; default {cmd:reps(5000)}{p_end}
{p2col:{cmd:nmadiag incons}}design-by-treatment inconsistency test ({cmd:network} package){p_end}
{p2col:{cmd:nmadiag model}}which model ran (also F9); {help nmadiag##model:details}{p_end}
{p2colreset}{...}

{pstd}
{cmd:nmadiag networkmap} and {cmd:nmadiag incons} use each study's log DOR (the same data as {opt savedor()})
and need {cmd:ssc install network}. {cmd:networkmap} may also be typed {cmd:netmap}.
{cmd:nmadiag forest} is described {help nmadiag##forest:below}.

{pstd}
{bf:SROC vs HSROC.} The two {cmd:sroc} commands use the pooled DOR of the main model only. {cmd:nmadiag sroc}
gives sqrt(DOR)/(1 + sqrt(DOR)) with its CI (from the DOR limits): the point where a symmetric summary ROC
curve crosses sensitivity = specificity. {cmd:nmadiag srocplot} draws that symmetric curve
(logit(sensitivity) = ln(DOR) + logit(1 - specificity)) for each test, with the point marked. The two
{cmd:hsroc} commands use the bivariate model: {cmd:nmadiag hsroc} gives the area under the whole HSROC curve
and {cmd:nmadiag hsrocplot} draws the HSROC curves with the summary sensitivity and specificity. An SROC value
and an HSROC AUC are different quantities; see {help nmadiag##hsroc:Reading the HSROC}. {cmd:nmadiag sroc}
returns {cmd:r(sroc)} (DOR, SROC, lb, ub) and {cmd:nmadiag hsroc} returns {cmd:r(hsroc_auc)}.
{cmd:nmadiag hsroc} and {cmd:nmadiag hsrocplot} need a run whose bivariate model converged; the HSROC plot
is also drawn during the run when HSROC is in {opt summary()}.

{pstd}
{cmd:nmadiag fagan} is described {help nmadiag##postest:below}.

{pstd}
{cmd:nmadiag rank} draws {opt reps(#)} replications from the joint normal distribution of the K
log DORs of the main model and reports SUCRA, mean rank and P(best). The default is {cmd:reps(5000)};
set more, e.g. {cmd:nmadiag rank, reps(10000) seed(2026)}, for more stable SUCRA values (at least 100).
The number used is shown above the ranking table. Use {opt seed(#)} to make the ranking reproducible.
It returns {cmd:r(sucra)}, {cmd:r(rankprob)} and {cmd:r(reps)}.

{pstd}
{cmd:nmadiag incons} [{cmd:,} {opt savenet(filename)} {opt replace}] runs the
design-by-treatment inconsistency test and returns {cmd:r(inc_p)},
{cmd:r(inc_df)} and {cmd:r(inc_F)} or {cmd:r(inc_chi2)}. It may also be typed {cmd:inconsistency}.
{opt savenet(filename)} saves the network-format data, including the variables that the
{cmd:network} package makes ({cmd:_trtdiff_*}, {cmd:_trtdiff_*_des_*}); {opt replace} overwrites it.
After the run, {cmd:nmadiag incons} prints the {cmd:network} package's own commands for both models
(also in {cmd:r(cmd_c)} and {cmd:r(cmd_i)}). To rerun one yourself, for example to work with the
coefficients: {cmd:use} {it:filename}{cmd:, clear}, then type the printed command.

{pstd}
{bf:Coefficients of the main model.} The {cmd:melogit} results of the last run are stored;
{cmd:estimates replay _nmadiag} shows its coefficients again (log odds; see
{help nmadiag##coefs:reading the coefficients}), and {cmd:estimates restore _nmadiag} makes them the
active estimates for {cmd:lincom}, {cmd:test} or {cmd:nlcom}.

{pstd}
{cmd:nmadiag model} is described {help nmadiag##model:below}.


{marker forest}{...}
{title:Postestimation: forest plot of all tests vs the reference standard}

{p 8 17 2}
{cmd:nmadiag forest} [{cmd:,} {opt meas:ure(dor|sens|spec|auc)}]

{pstd}
{cmd:nmadiag forest} draws one forest plot (graph {cmd:nmadiag_forest}) with one row per index test.
Each row compares that test with the reference standard: the test name, its number of studies
("N studies") and subjects ("n subjects", the sum of TP + FP + FN + TN over that test's studies), its pooled estimate as a square with the {it:level}% CI, and the estimate and CI printed at
the right. There is no overall diamond, because pooling different tests has no meaning. Nothing is
refitted: the values come from the last {cmd:nmadiag} run. The rows are tests vs the reference
standard, not tests vs each other; for comparisons between tests, use the Relative DOR table.

{phang}
{opt measure()} chooses what is shown:

{p2colset 9 22 24 2}{...}
{p2col:{cmd:dor}}pooled DOR from the main {cmd:melogit} model, on a log scale, with a dashed line at
DOR = 1 (default){p_end}
{p2col:{cmd:sens}}summary sensitivity from the bivariate model{p_end}
{p2col:{cmd:spec}}summary specificity from the bivariate model{p_end}
{p2col:{cmd:auc}}HSROC AUC (area under each test's HSROC curve){p_end}
{p2colreset}{...}

{pstd}
{cmd:sens}, {cmd:spec} and {cmd:auc} need the bivariate model of the last run to have converged;
otherwise {cmd:nmadiag forest} stops with an error and {cmd:measure(dor)} is still available.
The plotted values are returned in {cmd:r(forest)} (estimate, lb, ub; one row per test).
The {opt forest} option of {cmd:nmadiag} draws the same DOR plot at the end of a run.


{marker postest}{...}
{title:Postestimation: Fagan nomogram}

{p 8 17 2}
{cmd:nmadiag fagan}{cmd:,} {opt index_test(code|label)} [{opt prev(#)}]

{pstd}
{cmd:nmadiag fagan} draws a Fagan nomogram for the chosen test (graph {cmd:nmadiag_fagan}{it:j},
where {it:j} is the test's position) from the summary LR+ and LR- of the last {cmd:nmadiag} run, and lists
the post-test probabilities (post-test odds = pre-test odds x LR). Nothing is refitted. It needs a
previous {cmd:nmadiag} run whose bivariate model converged (the default {cmd:summary(all)}, or any
summary() measure); otherwise it stops with an error.

{phang}
{opt prev(#)} sets the pre-test probability, strictly between 0 and 1. By default it is the overall
proportion of reference-standard positives (Depression = 1) in the records analysed by the last {cmd:nmadiag} run (after any
{it:if}/{it:in}), one value for every test so the nomograms are comparable. The value used is shown
in the table and on each plot.

{phang}
{opt index_test(code|label)} is required: the test to draw, given by its code (e.g. {cmd:index_test(1)}) or its value
label (e.g. {cmd:index_test(PHQ-9)}). Without it, {cmd:nmadiag fagan} stops and lists the tests of the last run.

{pstd}
{cmd:nmadiag fagan} stores {cmd:r(fagan)}: pre-test probability, LR+, post-test (+), LR-,
post-test (-) for the chosen test. {cmd:nmadiag} keeps what it needs in the matrix {cmd:nmadiag_lr}
and the globals {cmd:$NMADIAG_prev}, {cmd:$NMADIAG_codes} and {cmd:$NMADIAG_labels}, which are
replaced at each {cmd:nmadiag} run.


{marker model}{...}
{title:Which model ran: nmadiag model (F9)}

{p 8 17 2}
{cmd:nmadiag model}

{pstd}
{cmd:nmadiag model} describes the model of the last {cmd:nmadiag} run in plain words: the command
typed, the model and whether it is the default, the study and test variables, the numbers of
tables, studies, tests and records, convergence and log likelihood, the LR test (this model
vs random intercept), whether the bivariate model converged, and the
{cmd:melogit} command run internally. If {cmd:nmadiag} has not been run in this session, it says so.

{pstd}
{bf:During a run.} The same summary is printed automatically right after the model is fitted,
above the {cmd:melogit} coefficient table, so users see which model ran before its results.

{pstd}
{bf:F9.} After a run, {cmd:nmadiag} assigns {cmd:nmadiag model} to the F9 key
({cmd:global F9 "nmadiag model;"}; the semicolon presses Enter), but only if F9 is not already
defined, so your own F9 setting is kept. A command that the {cmd:network} package left on F9
({cmd:mvmeta} or {cmd:metareg} on {cmd:_trtdiff_*} variables) is not kept: it does not run on your
data, so {cmd:nmadiag} replaces it with {cmd:nmadiag model}. Each run ends with one line, "Press F9 to see the melogit
model", with a clickable link as well; if F9 is already in use, the line says "Click nmadiag model
to see the melogit model" instead. The summary starts with the {cmd:melogit} command that was fitted. Stata reacts to F9 only when it is idle, so
press it after the command has finished, not while it is running. To undo:
{cmd:macro drop F9}.

{pstd}
{bf:F9 after nmadiag incons and nmadiag networkmap.} The {cmd:network} package stores its own
{cmd:mvmeta}/{cmd:metareg} command on F9 (and its test on F8). From version 0.9.33,
{cmd:nmadiag incons} prints those commands, and {opt savenet(filename)} saves the data they need. Those commands use the study-level
log DOR data that {cmd:nmadiag} makes for a moment inside the command, so on your own data they stop
with "variable logDOR not found" (r(111)). From version 0.9.32, {cmd:nmadiag} puts F7, F8 and F9 back
as they were after every {cmd:network} call, so F9 still runs {cmd:nmadiag model}.

{pstd}
{bf:The melogit command shown.} It uses variables that {cmd:nmadiag} makes inside the run
({cmd:_dt_t1}, {cmd:_dt_r1}, ..., {cmd:_dt_stt}), so it does not run on your 2x2 data. To run it
yourself, add {opt saveipd(filename)}; {cmd:nmadiag model} then names the saved file to {cmd:use}.


{marker examples}{...}
{title:Examples}

{pstd}
{bf:Example data.} {cmd:nmadiag_example.dta} holds {bf:simulated} data (made up, not real studies):
46 studies, 5 index tests labelled Test A to Test E, 57 2x2 tables (26, 10, 4, 13 and 4 per
test); 35 studies report one test and 11 report two. One table has a zero cell. Variables: {cmd:study}, {cmd:test}, {cmd:TP}, {cmd:FP}, {cmd:FN}, {cmd:TN}.
Get it with {cmd:net get} (into the current folder) or open it straight from GitHub:{p_end}
{phang2}{cmd:. net get nmadiag, from("https://raw.githubusercontent.com/ammarintha/STATA-CEB-RAMA/main/nmadiag/")}{p_end}
{phang2}{cmd:. use nmadiag_example, clear}{p_end}
{pstd}or{p_end}
{phang2}{cmd:. use "https://raw.githubusercontent.com/ammarintha/STATA-CEB-RAMA/main/nmadiag/nmadiag_example.dta", clear}{p_end}

{pstd}Main analysis (default model){p_end}
{phang2}{cmd:. nmadiag TP FP FN TN, study(study) index_test(test)}{p_end}

{pstd}All extras in one run{p_end}
{phang2}{cmd:. nmadiag TP FP FN TN, study(study) index_test(test) inconsistency networkmap forest rank seed(2026)}{p_end}

{pstd}Faster fit of the default model (Laplace approximation){p_end}
{phang2}{cmd:. nmadiag TP FP FN TN, study(study) index_test(test) meoptions(intmethod(laplace))}{p_end}

{pstd}Random intercept + random slope on test_result (default up to 0.9.27){p_end}
{phang2}{cmd:. nmadiag TP FP FN TN, study(study) index_test(test) model(ris)}{p_end}

{pstd}Random intercept only{p_end}
{phang2}{cmd:. nmadiag TP FP FN TN, study(study) index_test(test) model(ri)}{p_end}

{pstd}A subset with {it:if}, e.g. Tests A to C only{p_end}
{phang2}{cmd:. nmadiag TP FP FN TN if test<=3, study(study) index_test(test)}{p_end}


{pstd}Fit once, then run the extras as postestimation commands (no refitting){p_end}
{phang2}{cmd:. nmadiag TP FP FN TN, study(study) index_test(test)}{p_end}
{phang2}{cmd:. nmadiag networkmap}{p_end}
{phang2}{cmd:. nmadiag forest}{p_end}
{phang2}{cmd:. nmadiag sroc}{space 13}(summary ROC value at Se = Sp, from the pooled DOR){p_end}
{phang2}{cmd:. nmadiag srocplot}{p_end}
{phang2}{cmd:. nmadiag hsroc}{space 12}(area under the HSROC curve){p_end}
{phang2}{cmd:. nmadiag hsrocplot}{p_end}
{phang2}{cmd:. nmadiag fagan, index_test(1)}{p_end}
{phang2}{cmd:. nmadiag rank, seed(2026)}{space 10}(default 5000 replications){p_end}
{phang2}{cmd:. nmadiag rank, reps(10000) seed(2026)}{p_end}
{phang2}{cmd:. nmadiag incons}{p_end}
{phang2}{cmd:. nmadiag model}{space 12}(or press F9){p_end}

{pstd}One test only (a single-test meta-analysis), e.g. Test A{p_end}
{phang2}{cmd:. nmadiag TP FP FN TN if test==1, study(study) index_test(test)}{p_end}
{phang2}{cmd:. nmadiag hsroc}{p_end}
{phang2}{cmd:. nmadiag fagan, index_test(1)}{p_end}

{pstd}
With one test, {cmd:nmadiag} gives the DOR, the LR test, sensitivity, specificity, LRs, HSROC and SROC,
the plots, the forest plot and the Fagan nomogram. The parts that compare tests (Relative DOR, {cmd:rank},
{cmd:incons}, {cmd:networkmap}) are skipped with a note, and the postestimation commands for them say that
two or more tests are needed. With one test, {cmd:model(risxstudy)} fits its random slope at the study level. The result
does not depend on the test's code: the test-by-result groups are always numbered 1 (negative) and
2 (positive) when only one test is analysed.

{pstd}Summary ROC value at sensitivity = specificity in place of the HSROC AUC{p_end}
{phang2}{cmd:. nmadiag TP FP FN TN, study(ID_new) index_test(test) auc(sroc)}{p_end}

{pstd}Forest plot of all tests vs the reference standard (no refitting){p_end}
{phang2}{cmd:. nmadiag forest}{p_end}
{phang2}{cmd:. nmadiag forest, measure(sens)}{p_end}

{pstd}Which model did the last run use? (or press F9){p_end}
{phang2}{cmd:. nmadiag model}{p_end}

{pstd}Fagan nomograms after {cmd:nmadiag} (no refitting){p_end}
{phang2}{cmd:. nmadiag fagan, index_test(1)}{p_end}
{phang2}{cmd:. nmadiag fagan, prev(0.2) index_test(PHQ-9)}{p_end}

{pstd}Only sensitivity, specificity and HSROC{p_end}
{phang2}{cmd:. nmadiag TP FP FN TN, study(ID_new) index_test(test) summary(sens spec hsroc)}{p_end}

{marker results}{...}
{title:Stored results}

{pstd}{cmd:nmadiag} stores the following in {cmd:r()}:

{synoptset 20 tabbed}{...}
{p2col 5 20 24 2: Scalars}{p_end}
{synopt:{cmd:r(K)}}number of tests{p_end}
{synopt:{cmd:r(N_studies)}}number of studies{p_end}
{synopt:{cmd:r(N_tables)}}number of 2x2 tables{p_end}
{synopt:{cmd:r(N_ipd)}}number of pseudo-IPD records{p_end}
{synopt:{cmd:r(lr_chi2)}, {cmd:r(lr_df)}}LR statistic and df (default LR test){p_end}
{synopt:{cmd:r(lr_p)}}naive LR p-value (default LR test){p_end}
{synopt:{cmd:r(lr_p_boundary)}}boundary-corrected LR p-value, 1 df (default LR test){p_end}
{synopt:{cmd:r(inc_p)}}p-value of the inconsistency test ({opt inconsistency}){p_end}
{synopt:{cmd:r(inc_F)}, {cmd:r(inc_df)}}F statistic and df of that test{p_end}

{p2col 5 20 24 2: Matrices}{p_end}
{synopt:{cmd:r(dor)}}lnDOR, se, DOR, lb, ub, p, one row per test{p_end}
{synopt:{cmd:r(hsroc)}}sens, spec (with CIs), Lambda, Theta (with se, CIs), HSROC AUC (with CI), one row per test{p_end}
{synopt:{cmd:r(hsroc_shape)}}beta (with p for beta = 0), var(alpha), var(theta){p_end}
{synopt:{cmd:r(lr)}}LR+, LR- with CIs, one row per test{p_end}
{synopt:{cmd:r(pairs)}}relative DOR: lnRDOR, se, RDOR, lb, ub, z, p, one row per pair{p_end}
{synopt:{cmd:r(sucra)}}SUCRA, mean rank, P(best) ({opt rank}){p_end}
{synopt:{cmd:r(rankprob)}}probability of each rank ({opt rank}){p_end}

{p2col 5 20 24 2: Macros}{p_end}
{synopt:{cmd:r(model)}}{cmd:risxstudy} (default), {cmd:ris} or {cmd:ri}{p_end}
{synopt:{cmd:r(tests)}}test codes{p_end}
{synopt:{cmd:r(testlabels)}}test labels{p_end}

{pstd}{cmd:nmadiag forest} returns {cmd:r(forest)} (matrix) and {cmd:r(measure)}.

{pstd}
The {cmd:melogit} fits are kept as {cmd:_nmadiag} (DOR model), {cmd:_nmadiag_ri} (random intercept, for the LR test) and {cmd:_nmadiag_biv} (bivariate model).


{title:References}

{phang}Fagan TJ. Nomogram for Bayes's theorem. {it:N Engl J Med} 1975;293(5):257.
doi:10.1056/NEJM197507312930513{p_end}
{phang}Harbord RM, Deeks JJ, Egger M, Whiting P, Sterne JAC. A unification of models for meta-analysis
of diagnostic accuracy studies. {it:Biostatistics} 2007;8(2):239-251. doi:10.1093/biostatistics/kxl004{p_end}
{phang}Harbord RM, Whiting P. metandi: meta-analysis of diagnostic accuracy using hierarchical
logistic regression. {it:Stata Journal} 2009;9(2):211-229. doi:10.1177/1536867X0900900203{p_end}
{phang}Reitsma JB, Glas AS, Rutjes AWS, Scholten RJPM, Bossuyt PM, Zwinderman AH. Bivariate analysis of
sensitivity and specificity produces informative summary measures in diagnostic reviews.
{it:J Clin Epidemiol} 2005;58(10):982-990. doi:10.1016/j.jclinepi.2005.02.022{p_end}
{phang}Rutter CM, Gatsonis CA. A hierarchical regression approach to meta-analysis of diagnostic test
accuracy evaluations. {it:Stat Med} 2001;20(19):2865-2884. doi:10.1002/sim.942{p_end}


{marker author}{...}
{title:Author}

{pstd}
Ammarin Thakkinstian, PhD{break}
Department of Clinical Epidemiology and Biostatistics{break}
Faculty of Medicine Ramathibodi Hospital{break}
Mahidol University{break}
Bangkok, Thailand{break}
Email: {browse "mailto:ammarin.tha@mahidol.ac.th":ammarin.tha@mahidol.ac.th}
{p_end}
