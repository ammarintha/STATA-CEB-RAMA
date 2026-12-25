*! nmadiag 0.9.34  25dec2026
*! Author: Ammarin Thakkinstian
*! Network meta-analysis of diagnostic test accuracy from study-level 2x2 tables
*! Packages the pseudo-IPD (expand) + melogit workflow of the Diagnostic NMA do-files

program define nmadiag, rclass
    version 16

    * postestimation subcommand: nmadiag fagan [, prev(#) index_test(...)]
    gettoken sub rest : 0, parse(" ,")
    if "`sub'" == "fagan" {
        nmadiag_fagan `rest'
        return add
        exit
    }
    if "`sub'" == "model" {
        nmadiag_model
        exit
    }
    if "`sub'" == "forest" {
        nmadiag_forest `rest'
        return add
        exit
    }
    if "`sub'" == "rank" {
        nmadiag_rank `rest'
        return add
        exit
    }
    if inlist("`sub'", "incons", "inconsistency") {
        nmadiag_incons `rest'
        return add
        exit
    }
    if inlist("`sub'", "networkmap", "netmap") {
        nmadiag_netmap `rest'
        exit
    }
    if "`sub'" == "sroc" {
        nmadiag_sroc `rest'
        return add
        exit
    }
    if "`sub'" == "hsroc" {
        nmadiag_hsroc `rest'
        return add
        exit
    }
    if "`sub'" == "srocplot" {
        nmadiag_srocplot `rest'
        exit
    }
    if "`sub'" == "hsrocplot" {
        nmadiag_hsrocplot `rest'
        exit
    }
    local cmdline `"nmadiag `0'"'

    * clear stored results from an earlier run (used by nmadiag fagan)
    capture matrix drop nmadiag_lr
    capture matrix drop nmadiag_dor
    capture matrix drop nmadiag_pair
    capture matrix drop nmadiag_ss
    capture matrix drop nmadiag_n
    capture matrix drop nmadiag_lnb
    capture matrix drop nmadiag_lnV
    capture matrix drop nmadiag_frange
    capture frame drop nmadiag_sdor
    macro drop NMADIAG_*

    syntax varlist(min=4 max=4 numeric) [if] [in] ,  ///
        STudy(varname) index_test(varname numeric)    ///
        [ MODel(string)                               ///
          INCONsistency NETworkmap FORest RANK        ///
          REPs(integer 5000) SEED(string) COEF        ///
          SAVEIPD(string) SAVEDOR(string) REPLACE     ///
          noLRtest noHSROC SUMmary(string) AUC(string) Level(cilevel) NOLOG LOG MEOPTions(string) ]

    * ---------------------------------------------------------------
    * Checks
    * ---------------------------------------------------------------
    * model(): accept the long names with or without comma/hyphens
    local m = lower(subinstr(subinstr(subinstr(`"`model'"', ",", "", .), "-", "", .), " ", "", .))
    local isdefault = ("`m'" == "")
    * names: risxstudy (default; old name dor), ris (old long form
    * random-intercept random-slope), ri (old long form random-intercept)
    if inlist("`m'", "", "risxstudy", "dor")                             local model "risxstudy"
    else if inlist("`m'", "randominterceptrandomslope", "ris", "original") local model "ris"
    else if inlist("`m'", "randomintercept", "ri")                       local model "ri"
    else {
        di as err "model() must be {bf:risxstudy} (default), {bf:ris} or {bf:ri}"
        exit 198
    }
    * summary(): any of sens spec lrp lrn hsroc, or all (default = all)
    local summary = lower(`"`summary'"')
    if `"`summary'"' == "" local summary "all"
    local ssens 0
    local sspec 0
    local slrp  0
    local slrn  0
    local sfp   0
    local sfn   0
    local shs   0
    foreach w of local summary {
        if "`w'" == "all" {
            local ssens 1
            local sspec 1
            local slrp  1
            local slrn  1
            local sfp   1
            local sfn   1
            local shs   1
        }
        else if inlist("`w'", "sens", "sen", "sensitivity") local ssens 1
        else if inlist("`w'", "spec", "specificity")        local sspec 1
        else if inlist("`w'", "lrp", "lr+", "plr")          local slrp  1
        else if inlist("`w'", "lrn", "lr-", "nlr")          local slrn  1
        else if inlist("`w'", "lr", "lrs") {
            local slrp 1
            local slrn 1
        }
        else if inlist("`w'", "fp", "fpr")                  local sfp   1
        else if inlist("`w'", "fn", "fnr")                  local sfn   1
        else if "`w'" == "hsroc"                            local shs   1
        else {
            di as err "summary() may contain {bf:all}, {bf:sens}, {bf:spec}, {bf:fp}, {bf:fn}, {bf:lrp}, {bf:lrn}, {bf:hsroc}"
            exit 198
        }
    }
    if "`hsroc'" != "" local shs 0
    * auc(): which area-type summary goes in the table (default HSROC AUC)
    local auc = lower(strtrim(`"`auc'"'))
    if "`auc'" == "" local auc hsroc
    if !inlist("`auc'", "hsroc", "sroc") {
        di as err "auc() must be {bf:hsroc} (area under the HSROC curve, default) or {bf:sroc} (summary ROC value at sensitivity = specificity)"
        exit 198
    }
    local dobiv = (`ssens' | `sspec' | `sfp' | `sfn' | `slrp' | `slrn' | `shs')

    * LR test vs random intercept runs by default for random-slope models
    local dolr = ("`lrtest'" == "" & "`model'" != "ri")
    * it replaces melogit's own "LR test vs. logistic model" line
    local melr "nolrtest"   // never show melogit's LR test vs no random effects (MA needs at least the random intercept)
    if `reps' < 100 {
        di as err "reps() must be at least 100"
        exit 198
    }
    if "`inconsistency'`networkmap'" != "" {
        capture which network
        if _rc {
            di as err "options inconsistency and networkmap need the {bf:network} package"
            di as err "install it with: {stata ssc install network}"
            exit 199
        }
    }

    tokenize `varlist'
    local tp `1'
    local fp `2'
    local fn `3'
    local tn `4'

    marksample touse, novarlist
    markout `touse' `tp' `fp' `fn' `tn'
    markout `touse' `study', strok
    markout `touse' `index_test'

    quietly count if `touse'
    if r(N) == 0 error 2000

    capture assert `index_test' == int(`index_test') & `index_test' > 0 if `touse'
    if _rc {
        di as err "index_test() must hold positive integer codes (e.g. 1 = PHQ-9, 2 = PHQ-2, ...)"
        exit 459
    }
    foreach v of local varlist {
        capture assert `v' >= 0 & `v' == int(`v') if `touse'
        if _rc {
            di as err "`v' must hold non-negative integer counts"
            exit 459
        }
    }

    * test codes and labels, captured before the data are reshaped
    quietly levelsof `index_test' if `touse', local(tcodes)
    local K : word count `tcodes'
    * one test (e.g. if test==1): a single-test meta-analysis; the
    * network-only parts (relative DOR, rank, inconsistency, map) are skipped
    local single = (`K' == 1)
    * with one test the test x study level is the study level
    local onelevel = (`single' & "`model'" == "risxstudy")
    local vlab : value label `index_test'
    local j 0
    foreach t of local tcodes {
        local ++j
        if "`vlab'" != "" local lab`j' : label `vlab' `t'
        else              local lab`j' "Test `t'"
        local code`j' `t'
        local rn `"`rn' "`lab`j''""'
        local rnshort `rnshort' t`t'
    }

    local cilab = "`level'%"

    preserve
    quietly keep if `touse'

    * study id as a numeric code (study() may be a string)
    tempvar stid
    capture confirm numeric variable `study'
    if _rc quietly egen long `stid' = group(`study')
    else    quietly gen double `stid' = `study'

    quietly keep `stid' `index_test' `tp' `fp' `fn' `tn'
    rename `stid' _dt_st
    rename `index_test' _dt_test
    rename (`tp' `fp' `fn' `tn') (_dt_T11 _dt_T10 _dt_T01 _dt_T00)

    capture isid _dt_st _dt_test
    if _rc {
        di as err "study() and index_test() must identify the rows: one 2x2 table per study and test"
        exit 459
    }

    quietly levelsof _dt_st, local(slist)
    local nstudies : word count `slist'
    local nrows = _N

    * studies and records per test (for nmadiag forest)
    tempname NN
    matrix `NN' = J(`K', 2, .)
    matrix colnames `NN' = studies records
    forvalues j = 1/`K' {
        quietly count if _dt_test == `code`j''
        matrix `NN'[`j',1] = r(N)
        tempvar rtot
        quietly gen double `rtot' = _dt_T11 + _dt_T10 + _dt_T01 + _dt_T00 if _dt_test == `code`j''
        quietly summarize `rtot', meanonly
        matrix `NN'[`j',2] = r(sum)
        drop `rtot'
    }
    matrix rownames `NN' = `rnshort'

    * ---------------------------------------------------------------
    * Study-level log DOR (used for inconsistency and network map)
    * Analytic log DOR and SE; +0.5 to every cell when any cell is 0.
    * Without zero cells this equals logit Depression i.Result [fw=T].
    * ---------------------------------------------------------------
    tempfile wide studydor
    quietly save `wide'

    quietly {
        gen byte _dt_cc = (_dt_T11==0 | _dt_T10==0 | _dt_T01==0 | _dt_T00==0)
        foreach c in 11 10 01 00 {
            gen double _dt_c`c' = _dt_T`c' + 0.5*_dt_cc
        }
        gen double logDOR = ln(_dt_c11*_dt_c00/(_dt_c10*_dt_c01))
        gen double se     = sqrt(1/_dt_c11 + 1/_dt_c10 + 1/_dt_c01 + 1/_dt_c00)
        gen int t1 = 0
        gen int t2 = _dt_test
        rename _dt_st study
        rename _dt_test test
        rename _dt_cc zerocell
        keep study test t1 t2 logDOR se zerocell
        label var logDOR   "log diagnostic odds ratio"
        label var se       "SE of log DOR"
        label var zerocell "0.5 added to all cells"
        save `studydor'
        * kept for nmadiag incons / nmadiag networkmap (no refitting)
        capture frame drop nmadiag_sdor
        frame put _all, into(nmadiag_sdor)
    }
    if `"`savedor'"' != "" {
        quietly save `"`savedor'"', `replace'
        di as txt "(study-level log DOR saved to " as res `"`savedor'"' as txt ")"
    }

    * ---------------------------------------------------------------
    * Pseudo-IPD: reshape the 2x2 tables and expand
    * ---------------------------------------------------------------
    quietly {
        use `wide', clear
        reshape long _dt_T1 _dt_T0, i(_dt_st _dt_test) j(Depression)
        reshape long _dt_T, i(_dt_st _dt_test Depression) j(Result)
        drop if missing(_dt_T) | _dt_T == 0
        expand _dt_T
        drop _dt_T
        egen int test_result = group(_dt_test Result)
        rename _dt_st  study
        rename _dt_test test
        label var Depression  "Reference standard positive"
        label var Result      "Index test positive"
        label var test_result "group(test Result)"
    }
    local nipd = _N

    * ---------------------------------------------------------------
    * Mixed-effects logistic model
    *   ris     : melogit Depression i.test_result || study: test_result
    *             (the original do-file's model; test_result is the
    *              group(test Result) code, entered as a numeric slope)
    *   ri      : melogit Depression i.test_result || study:
    *   risxstudy: random study intercept + random slope on Result (0/1)
    *             per test x study (default since 0.9.28; old name dor);
    *             with one test, the slope is at the study level
    * For risxstudy the fixed part is cell-means coded (two indicators per
    * test, no constant), a reparameterisation of i.test_result.
    * ld`j' holds the expression for the log DOR of test j.
    * ---------------------------------------------------------------
    if inlist("`model'", "ris", "ri") {
        quietly levelsof test_result, local(trlev)
        if `: word count `trlev'' != 2*`K' {
            di as err "model(`model') needs both test results (positive and negative) for every test"
            exit 459
        }
        * group(test Result): test j -> codes 2j-1 (negative), 2j (positive)
        local ld1 "_b[2.test_result]"
        forvalues j = 2/`K' {
            local ld`j' "_b[`=2*`j''.test_result] - _b[`=2*`j'-1'.test_result]"
        }
        local fixcmd "i.test_result"
        if "`model'" == "ris" {
            local recmd  "|| study: test_result"
            local mdesc  "random intercept (study) + random slope (test result)"
            local lrlab  "random-intercept+random-slope vs random-intercept"
        }
        else {
            local recmd  "|| study:"
            local mdesc  "random intercept (study) only"
        }
    }
    else {
        local fixcmd
        forvalues j = 1/`K' {
            quietly gen byte _dt_t`j' = (test == `code`j'')
            quietly gen byte _dt_r`j' = (test == `code`j'') * Result
            local fixcmd `fixcmd' _dt_t`j' _dt_r`j'
            local ld`j' "_b[_dt_r`j']"
        }
        local fixcmd "`fixcmd', noconstant"
        if `onelevel' {
            local recmd "|| study: Result"
            local mdesc "random intercept (study) + random slope of Result (test x study; one test, so study)"
            local lrlab "random-intercept+random-slope of Result (test x study) vs random-intercept"
        }
        else {
            quietly egen long _dt_stt = group(study test)
            local recmd "|| study: || _dt_stt: Result, noconstant"
            local mdesc "random intercept (study) + random slope of Result (test x study)"
            local lrlab "random-intercept+random-slope of Result (test x study) vs random-intercept"
        }
    }
    * pseudo-IPD saved after the model variables (_dt_*) are made, so the
    * melogit command shown by nmadiag model runs on the saved file
    if `"`saveipd'"' != "" {
        quietly save `"`saveipd'"', `replace'
        di as txt "(pseudo-IPD saved to " as res `"`saveipd'"' as txt ")"
        global NMADIAG_m_ipd `"`saveipd'"'
    }
    else global NMADIAG_m_ipd
    * global melogit options go after the last random-effects equation
    if strpos("`recmd'", ",") local comma
    else                      local comma ","

    * iteration log hidden by default; option log shows it (nolog accepted, same as default)
    if "`log'" != "" & "`nolog'" != "" {
        di as err "options log and nolog may not be combined"
        exit 198
    }
    if "`model'" == "risxstudy" & !`onelevel' & `"`meoptions'"' == "" {
        di _n as txt "(model(risxstudy) has two random-effect levels and can take several minutes;" ///
           _n "  for a faster fit add {cmd:meoptions(intmethod(laplace))}, see {help nmadiag##speed:help nmadiag})"
    }
    if "`log'" == "" {
        di _n as txt "Fitting the model ..."
        quietly melogit Depression `fixcmd' `recmd'`comma' level(`level') nolog `melr' `meoptions'
    }
    else {
        di _n as txt "Fitting the model (iteration log shown) ..."
        noisily melogit Depression `fixcmd' `recmd'`comma' level(`level') `melr' `meoptions'
    }
    estimates store _nmadiag
    * remember the model for nmadiag model (F9)
    global NMADIAG_m_cmdline `"`cmdline'"'
    global NMADIAG_m_desc    "`mdesc'"
    global NMADIAG_m_lrlab   "`lrlab'"
    global NMADIAG_m_def     = `isdefault'
    global NMADIAG_m_name    "`model'"
    global NMADIAG_m_mecmd   "melogit Depression `fixcmd' `recmd'"
    global NMADIAG_m_study   "`study'"
    global NMADIAG_m_test    "`index_test'"
    global NMADIAG_m_N       "`nrows' tables, `nstudies' studies, `K' tests, `nipd' records"
    global NMADIAG_m_conv    = e(converged)
    global NMADIAG_m_ll      = e(ll)
    global NMADIAG_m_time    "`c(current_date)' `c(current_time)'"

    * ---------------------------------------------------------------
    * LR test: this model vs random intercept only (same fixed part,
    * same sample). Variances are tested on the boundary (= 0), so the
    * naive chi2 p-value is conservative; with 1 df the correct null is
    * a 50:50 mixture of chi2(0) and chi2(1), i.e. p/2.
    * ---------------------------------------------------------------
    if `dolr' {
        quietly melogit Depression `fixcmd' || study:, level(`level') `meoptions'
        estimates store _nmadiag_ri
        quietly lrtest _nmadiag _nmadiag_ri
        local lrchi2 = r(chi2)
        local lrdf   = r(df)
        local lrp    = r(p)
        global NMADIAG_m_lr "chi2(`lrdf') = `: di %9.2f `lrchi2'', Prob > chi2 = `: di %6.4f `lrp''"
        if `lrdf' == 1 {
            local lrpb = `lrp'/2
            global NMADIAG_m_lrb "`: di %6.4f `lrpb''"
            return scalar lr_p_boundary = `lrpb'
        }
        return scalar lr_chi2 = `lrchi2'
        return scalar lr_df   = `lrdf'
        return scalar lr_p    = `lrp'
        quietly estimates restore _nmadiag
    }

    * model summary (same as nmadiag model / F9), then the melogit table
    nmadiag_model, inrun
    if "`log'" == "" melogit, level(`level') nolrtest

    * ---------------------------------------------------------------
    * DOR per test (lincom)
    * ---------------------------------------------------------------
    tempname DOR PAIR b V
    matrix `DOR' = J(`K', 6, .)
    matrix colnames `DOR' = lnDOR se DOR lb ub p
    matrix rownames `DOR' = `rnshort'

    forvalues j = 1/`K' {
        quietly lincom `ld`j'', level(`level')
        local est = r(estimate)
        local s   = r(se)
        local lo  = r(lb)
        local hi  = r(ub)
        matrix `DOR'[`j',1] = `est'
        matrix `DOR'[`j',2] = `s'
        matrix `DOR'[`j',3] = exp(`est')
        matrix `DOR'[`j',4] = exp(`lo')
        matrix `DOR'[`j',5] = exp(`hi')
        matrix `DOR'[`j',6] = r(p)
    }

    * keep what nmadiag forest needs (persists after this command)
    matrix nmadiag_dor = `DOR'
    matrix nmadiag_n   = `NN'
    global NMADIAG_codes  `tcodes'
    global NMADIAG_labels `"`rn'"'
    global NMADIAG_level  `level'
    global NMADIAG_K      `K'


    * ---------------------------------------------------------------
    * Pairwise relative DOR (test i vs test j, i < j)
    * ---------------------------------------------------------------
    if !`single' {
    local npair = `K'*(`K'-1)/2
    matrix `PAIR' = J(`npair', 7, .)
    matrix colnames `PAIR' = lnRDOR se RDOR lb ub z p
    local prn
    local r 0
    forvalues i = 1/`=`K'-1' {
        forvalues j = `=`i'+1'/`K' {
            local ++r
            quietly lincom (`ld`i'') - (`ld`j''), level(`level')
            matrix `PAIR'[`r',1] = r(estimate)
            matrix `PAIR'[`r',2] = r(se)
            matrix `PAIR'[`r',3] = exp(r(estimate))
            matrix `PAIR'[`r',4] = exp(r(lb))
            matrix `PAIR'[`r',5] = exp(r(ub))
            matrix `PAIR'[`r',6] = r(estimate)/r(se)
            matrix `PAIR'[`r',7] = r(p)
            local prn `prn' t`code`i''_vs_t`code`j''
        }
    }
    matrix rownames `PAIR' = `prn'
    matrix nmadiag_pair = `PAIR'
    }
    _nmadiag_tables, `coef'

    * ---------------------------------------------------------------
    * Ranking: SUCRA from the joint normal of the K log DORs
    * ---------------------------------------------------------------
    * joint normal of the K log DORs, kept for nmadiag rank
    tempname bb VV
    local nlx
    forvalues j = 1/`K' {
        local nlx `nlx' (l`j': `ld`j'')
    }
    quietly nlcom `nlx'
    matrix `bb' = r(b)
    matrix `VV' = r(V)
    matrix nmadiag_lnb = `bb'
    matrix nmadiag_lnV = `VV'


    * ---------------------------------------------------------------
    * Bivariate model: HSROC (default; skip with nohsroc) and summary()
    * Bivariate model on the same pseudo-IPD, outcome = index test result:
    *   melogit Result <logit sens_j> <logit spec_j>, noconstant
    *           || study: dis nondis, noconstant cov(unstructured)
    *   _dt_se_j =  1 for test j, reference positive  -> _b = logit sens_j
    *   _dt_sp_j = -1 for test j, reference negative  -> _b = logit spec_j
    *   dis = 1 if reference positive; nondis = -1 if reference negative,
    *   so the study random effects are on logit sens and logit spec.
    * One 2x2 covariance shared by all tests (random study effect is the
    * minimum; a study#test level was singular on the motivating data),
    * hence one common shape beta. Conversion (Harbord et al. 2007; metandi):
    *   beta     = ln(sB/sA)
    *   Lambda_j = (sB/sA)^.5 muA_j + (sA/sB)^.5 muB_j
    *   Theta_j  = .5[(sB/sA)^.5 muA_j - (sA/sB)^.5 muB_j]
    *   s2alpha  = 2(sA sB + sAB) ; s2theta = .5(sA sB - sAB)
    * Curve: logit(sens) = Lambda exp(-beta/2) + exp(-beta) logit(1-spec)
    * ---------------------------------------------------------------
    if `dobiv' {
        quietly {
            gen byte _dt_dis =  Depression
            gen byte _dt_nd  = -(1 - Depression)
            local bvx
            forvalues j = 1/`K' {
                gen byte _dt_se`j' =  (test == `code`j'') * Depression
                gen byte _dt_sp`j' = -(test == `code`j'') * (1 - Depression)
                local bvx `bvx' _dt_se`j' _dt_sp`j'
            }
            * observed 1-specificity range per test, for the curves
            tempvar nfp nnd fpr
            bysort study test: egen double `nfp' = total(Result * (1 - Depression))
            by study test:     egen double `nnd' = total(1 - Depression)
            gen double `fpr' = `nfp'/`nnd'
            forvalues j = 1/`K' {
                summarize `fpr' if test == `code`j'', meanonly
                local flo`j' = max(r(min), 0.005)
                local fhi`j' = min(r(max), 0.995)
            }
        }
        * fitted quietly: only the summary tables are reported
        local bvcmd melogit Result `bvx', noconstant || study: _dt_dis _dt_nd, ///
            noconstant covariance(unstructured) nolrtest level(`level') nolog `meoptions'
        capture quietly `bvcmd'
        local bvrc = _rc
        local hsok = (`bvrc' == 0)
        if `hsok' local hsok = (e(converged) == 1)
        local bvnote
        if !`hsok' {
            * retry once with the Laplace approximation
            if `bvrc' di as txt "(bivariate model: default integration failed, r(`bvrc'); retrying with Laplace)"
            else      di as txt "(bivariate model: default integration did not converge; retrying with Laplace)"
            capture quietly `bvcmd' intmethod(laplace)
            local bvrc = _rc
            local hsok = (`bvrc' == 0)
            if `hsok' local hsok = (e(converged) == 1)
            if `hsok' local bvnote "Laplace approximation"
        }
        if !`hsok' global NMADIAG_m_biv "did not converge / failed"
        else if "`bvnote'" != "" global NMADIAG_m_biv "converged (Laplace approximation)"
        else global NMADIAG_m_biv "converged (adaptive quadrature)"
        if !`hsok' {
            if `bvrc' di as err "Bivariate model failed (melogit error r(`bvrc')); summary() and HSROC are not shown."
            else      di as err "Bivariate model did not converge; summary() and HSROC are not shown."
            di as err "The DOR results above are not affected."
        }
        else {
            estimates store _nmadiag_biv
            if "`bvnote'" != "" di as txt "(bivariate model fitted with the Laplace approximation)"
            tempname HS HSb HSV SH
            * locate the parameters in e(b) by name (robust to naming/order)
            local cnames : colfullnames e(b)
            local iA 0
            local iB 0
            local iC 0
            local k 0
            foreach c of local cnames {
                local ++k
                local cl = lower("`c'")
                if strpos("`cl'", "cov(") & strpos("`cl'", "_dt_dis[") & strpos("`cl'", "_dt_nd[") local iC `k'
                else if strpos("`cl'", "var(_dt_dis[")  local iA `k'
                else if strpos("`cl'", "var(_dt_nd[")   local iB `k'
            }
            local idx
            forvalues j = 1/`K' {
                local idx `idx' `=colnumb(e(b), "Result:_dt_se`j'")'
            }
            forvalues j = 1/`K' {
                local idx `idx' `=colnumb(e(b), "Result:_dt_sp`j'")'
            }
            local idx `idx' `iA' `iB' `iC'
            local hsconv 1
            local badidx 0
            foreach i of local idx {
                if `i' == 0 | `i' >= . local badidx 1
            }
            if `badidx' {
                di as err "HSROC: could not find the bivariate parameters in e(b); HSROC is not shown."
                di as err "       Parameter names found: `cnames'"
                local hsconv 0
            }
            else {
                * delta method in Mata (numerical Jacobian)
                capture noisily mata: _nmadiag_hsroc("e(b)", "e(V)", "`idx'", `K', "`HSb'", "`HSV'")
                if _rc {
                    local hsconv 0
                    di as err "HSROC: conversion failed (r(`=_rc')); HSROC is not shown."
                    di as err "       The other results are not affected."
                }
            }
        }
        if `hsok' {
            local zc = invnormal(1 - (1 - `level'/100)/2)

            * per test: sens, spec (CI from logit scale), Lambda, Theta
            matrix `HS' = J(`K', 17, .)
            matrix colnames `HS' = sens sens_lb sens_ub spec spec_lb spec_ub ///
                                   Lambda Lambda_se Lambda_lb Lambda_ub ///
                                   Theta Theta_se Theta_lb Theta_ub AUC AUC_lb AUC_ub
            matrix rownames `HS' = `rnshort'
            forvalues j = 1/`K' {
                quietly estimates restore _nmadiag_biv
                quietly lincom _b[_dt_se`j'], level(`level')
                matrix `HS'[`j',1] = invlogit(r(estimate))
                matrix `HS'[`j',2] = invlogit(r(lb))
                matrix `HS'[`j',3] = invlogit(r(ub))
                local mA`j' = r(estimate)
                quietly lincom _b[_dt_sp`j'], level(`level')
                matrix `HS'[`j',4] = invlogit(r(estimate))
                matrix `HS'[`j',5] = invlogit(r(lb))
                matrix `HS'[`j',6] = invlogit(r(ub))
                local mB`j' = r(estimate)
                if !`hsconv' continue
                local cL = 3 + 2*`j' - 1
                local cT = 3 + 2*`j'
                local L  = `HSb'[1,`cL']
                local Ls = sqrt(`HSV'[`cL',`cL'])
                local T  = `HSb'[1,`cT']
                local Ts = sqrt(`HSV'[`cT',`cT'])
                matrix `HS'[`j',7]  = `L'
                matrix `HS'[`j',8]  = `Ls'
                matrix `HS'[`j',9]  = `L' - `zc'*`Ls'
                matrix `HS'[`j',10] = `L' + `zc'*`Ls'
                matrix `HS'[`j',11] = `T'
                matrix `HS'[`j',12] = `Ts'
                matrix `HS'[`j',13] = `T' - `zc'*`Ts'
                matrix `HS'[`j',14] = `T' + `zc'*`Ts'
                local Lam`j' = `L'
                * HSROC AUC, CI on the logit scale (stays within 0-1)
                local cA = 3 + 2*`K' + `j'
                local A  = `HSb'[1,`cA']
                local As = sqrt(`HSV'[`cA',`cA'])
                local lA = logit(`A')
                local lAs = `As'/(`A'*(1-`A'))
                matrix `HS'[`j',15] = `A'
                matrix `HS'[`j',16] = invlogit(`lA' - `zc'*`lAs')
                matrix `HS'[`j',17] = invlogit(`lA' + `zc'*`lAs')
            }
            * shared parameters
          if `hsconv' {
            local beta  = `HSb'[1,1]
            local betas = sqrt(`HSV'[1,1])
            local betap = 2*normal(-abs(`beta'/`betas'))
            local s2a   = `HSb'[1,2]
            local s2t   = `HSb'[1,3]
            matrix `SH' = (`beta', `betas', `beta'-`zc'*`betas', `beta'+`zc'*`betas', `betap' \ ///
                           `s2a', sqrt(`HSV'[2,2]), ., ., . \ ///
                           `s2t', sqrt(`HSV'[3,3]), ., ., .)
            matrix rownames `SH' = beta s2alpha s2theta
            matrix colnames `SH' = b se lb ub p
          }

            * likelihood ratios: delta method on the log scale
            quietly estimates restore _nmadiag_biv
            tempname LR
            matrix `LR' = J(`K', 6, .)
            matrix colnames `LR' = LRpos LRpos_lb LRpos_ub LRneg LRneg_lb LRneg_ub
            matrix rownames `LR' = `rnshort'
            forvalues j = 1/`K' {
                local a "_b[_dt_se`j']"
                local b "_b[_dt_sp`j']"
                quietly nlcom (lrpos: ln(invlogit(`a')) - ln(invlogit(-(`b')))) ///
                              (lrneg: ln(invlogit(-(`a'))) - ln(invlogit(`b')))
                tempname lb lV
                matrix `lb' = r(b)
                matrix `lV' = r(V)
                matrix `LR'[`j',1] = exp(`lb'[1,1])
                matrix `LR'[`j',2] = exp(`lb'[1,1] - `zc'*sqrt(`lV'[1,1]))
                matrix `LR'[`j',3] = exp(`lb'[1,1] + `zc'*sqrt(`lV'[1,1]))
                matrix `LR'[`j',4] = exp(`lb'[1,2])
                matrix `LR'[`j',5] = exp(`lb'[1,2] - `zc'*sqrt(`lV'[2,2]))
                matrix `LR'[`j',6] = exp(`lb'[1,2] + `zc'*sqrt(`lV'[2,2]))
            }

          * summary tables with the requested measures (est and CI),
          * two measures per table to fit 80 columns
          local msel
          if `ssens' local msel `msel' sens
          if `sspec' local msel `msel' spec
          if `sfp'   local msel `msel' fp
          if `sfn'   local msel `msel' fn
          if `slrp'  local msel `msel' lrp
          if `slrn'  local msel `msel' lrn
          if `shs' & "`auc'" == "hsroc" & `hsconv' local msel `msel' auc
          if `shs' & "`auc'" == "sroc" local msel `msel' sroc
          local nm : word count `msel'
          if `nm' > 0 di _n as txt "Summary accuracy by test (bivariate model), `cilab' CI"
          forvalues g = 1(2)`nm' {
            local mg : word `g' of `msel'
            if `g' < `nm' local mg `mg' `: word `=`g'+1' of `msel''
            local wd = 26*`: word count `mg''
            local hdr
            foreach m of local mg {
                if "`m'" == "sens" local mh "Sens"
                if "`m'" == "spec" local mh "Spec"
                if "`m'" == "fp"   local mh "FPR"
                if "`m'" == "fn"   local mh "FNR"
                if "`m'" == "lrp"  local mh "LR+"
                if "`m'" == "lrn"  local mh "LR-"
                if "`m'" == "auc"  local mh "HSROC AUC"
                if "`m'" == "sroc" local mh "SROC Se=Sp"
                if "`m'" == "auc"  local hdr `"`hdr' %9s "`mh'" %17s "[`cilab' CI]""'
                else if "`m'" == "sroc" local hdr `"`hdr' %10s "`mh'" %16s "[`cilab' CI]""'
                else               local hdr `"`hdr' %8s "`mh'" %18s "[`cilab' CI]""'
            }
            di as txt "{hline 20}{c TT}{hline `wd'}"
            di as txt %19s "Test" " {c |}" `hdr'
            di as txt "{hline 20}{c +}{hline `wd'}"
            forvalues j = 1/`K' {
                local row
                foreach m of local mg {
                    if "`m'" == "sens" local row `"`row' %8.3f `HS'[`j',1] "   " %6.3f `HS'[`j',2] " - " %6.3f `HS'[`j',3]"'
                    if "`m'" == "spec" local row `"`row' %8.3f `HS'[`j',4] "   " %6.3f `HS'[`j',5] " - " %6.3f `HS'[`j',6]"'
                    if "`m'" == "fp"   local row `"`row' %8.3f 1-`HS'[`j',4] "   " %6.3f 1-`HS'[`j',6] " - " %6.3f 1-`HS'[`j',5]"'
                    if "`m'" == "fn"   local row `"`row' %8.3f 1-`HS'[`j',1] "   " %6.3f 1-`HS'[`j',3] " - " %6.3f 1-`HS'[`j',2]"'
                    if "`m'" == "lrp"  local row `"`row' %8.2f `LR'[`j',1] "   " %6.2f `LR'[`j',2] " - " %6.2f `LR'[`j',3]"'
                    if "`m'" == "lrn"  local row `"`row' %8.3f `LR'[`j',4] "   " %6.3f `LR'[`j',5] " - " %6.3f `LR'[`j',6]"'
                    if "`m'" == "auc"  local row `"`row' %9.3f `HS'[`j',15] "  " %6.3f `HS'[`j',16] " - " %6.3f `HS'[`j',17]"'
                    if "`m'" == "sroc" local row `"`row' %10.3f sqrt(`DOR'[`j',3])/(1+sqrt(`DOR'[`j',3])) " " %6.3f sqrt(`DOR'[`j',4])/(1+sqrt(`DOR'[`j',4])) " - " %6.3f sqrt(`DOR'[`j',5])/(1+sqrt(`DOR'[`j',5]))"'
                }
                di as txt %19s abbrev("`lab`j''", 19) " {c |}" as res `row'
            }
            di as txt "{hline 20}{c BT}{hline `wd'}"
          }
          if `sfp' | `sfn' di as txt "FPR = 1 - specificity; FNR = 1 - sensitivity"
          if `shs' & "`auc'" == "hsroc" & `hsconv' di as txt "HSROC AUC = area under the whole HSROC curve (1 - specificity from 0 to 1)"
          if `shs' & "`auc'" == "sroc" di as txt "SROC Se=Sp = summary ROC value where sensitivity = specificity, from the pooled DOR of the main model: sqrt(DOR)/(1+sqrt(DOR))"

          if `shs' & `hsconv' {
            di _n as txt "HSROC parameters by test (shape shared across tests)"
            di as txt "{hline 20}{c TT}{hline 52}"
            di as txt %19s "Test" " {c |}" %8s "Lambda" %19s "[`cilab' CI]" ///
               %8s "Theta" %17s "[`cilab' CI]"
            di as txt "{hline 20}{c +}{hline 52}"
            forvalues j = 1/`K' {
                di as txt %19s abbrev("`lab`j''", 19) " {c |}" ///
                   as res %8.3f `HS'[`j',7] "  " %7.3f `HS'[`j',9] " " %7.3f `HS'[`j',10] ///
                   %8.3f `HS'[`j',11] "  " %7.3f `HS'[`j',13] " " %7.3f `HS'[`j',14]
            }
            di as txt "{hline 20}{c BT}{hline 52}"
            di as txt "  beta (shape, common) = " as res %7.3f `beta' as txt "  [" ///
               as res %6.3f `SH'[1,3] as txt ", " as res %6.3f `SH'[1,4] as txt "]"
            di as txt "  Test of symmetric curve (beta = 0): p = " as res %6.4f `betap'
            di as txt "  var(alpha) = " as res %7.3f `s2a' ///
               as txt "      var(theta) = " as res %7.3f `s2t'
            di as txt "  How to read these: {help nmadiag##hsroc:help nmadiag, Reading the HSROC}"

            * HSROC plot (also available later as nmadiag hsrocplot)
            tempname FR
            matrix `FR' = J(`K', 2, .)
            forvalues j = 1/`K' {
                matrix `FR'[`j',1] = `flo`j''
                matrix `FR'[`j',2] = `fhi`j''
            }
            matrix nmadiag_frange = `FR'
            global NMADIAG_beta = `beta'
            matrix nmadiag_ss = `HS'
            global NMADIAG_labels `"`rn'"'
            global NMADIAG_hsconv 1
            nmadiag_hsrocplot
          }


          * keep what nmadiag fagan needs (persists after this command)
          matrix nmadiag_lr = `LR'
          matrix nmadiag_ss = `HS'
          global NMADIAG_hsconv `hsconv'
          quietly summarize Depression, meanonly
          global NMADIAG_prev   = r(mean)
          global NMADIAG_codes  `tcodes'
          global NMADIAG_labels `"`rn'"'

            return matrix lr          = `LR'
            return matrix hsroc       = `HS'
            if `hsconv' return matrix hsroc_shape = `SH'
        }
        quietly estimates restore _nmadiag
    }

    restore

    * ---------------------------------------------------------------
    * Returned results
    * ---------------------------------------------------------------
    if !`single' return matrix pairs = `PAIR'
    return matrix dor   = `DOR'
    return scalar N_ipd     = `nipd'
    return scalar N_tables  = `nrows'
    return scalar N_studies = `nstudies'
    return scalar K         = `K'
    return scalar level     = `level'
    return local  model     "`model'"
    return local  tests     "`tcodes'"
    return local  testlabels `"`rn'"'
    return local  cmd       "nmadiag"

    * options = the same as the postestimation commands
    if `single' & "`rank'`networkmap'`inconsistency'" != "" {
        di _n as txt "(one test: rank, networkmap and inconsistency need two or more tests; skipped)"
        local rank
        local networkmap
        local inconsistency
    }
    if "`rank'" != "" {
        local seedopt
        if `"`seed'"' != "" local seedopt seed(`seed')
        nmadiag_rank, reps(`reps') `seedopt'
        return add
    }
    if "`networkmap'" != "" nmadiag_netmap
    if "`inconsistency'" != "" {
        nmadiag_incons
        return add
    }
    if "`forest'" != "" nmadiag_forest

    di _n as txt "melogit results (coefficients) stored as {stata estimates replay _nmadiag:_nmadiag}"
    * F9 shows the model of this run (only if the user has not defined F9)
    _nmadiag_setf9
    if `"$F9"' == "nmadiag model;" di as txt "Press F9 to see the melogit model (or click {stata nmadiag model:nmadiag model})"
    else di as txt "Click {stata nmadiag model:nmadiag model} to see the melogit model (F9 is in use)"
end

* ===================================================================
* F9 = nmadiag model, unless the user set F9 to something of their own.
* A command left on F9 by the network package (mvmeta/metareg on
* _trtdiff_* or _y* variables) is not the user's and does not run on
* the user's data, so nmadiag takes F9 back from it.
* ===================================================================
program define _nmadiag_setf9
    local f9 `"$F9"'
    local netf9 = strpos(`"`f9'"', "_trtdiff") | strpos(`"`f9'"', "mvmeta _y") | ///
                  strpos(`"`f9'"', "metareg _y") | strpos(`"`f9'"', "_des_")
    if `"`f9'"' == "" | `netf9' global F9 "nmadiag model;"
end

* run a network command; afterwards put back F7, F8 and F9 as they were
* (network stores its own mvmeta/metareg command there, which uses
* nmadiag's temporary data and gives r(111) on the user's data)
program define _nmadiag_netrun
    local f7 `"$F7"'
    local f8 `"$F8"'
    local f9 `"$F9"'
    capture noisily `0'
    local rc = _rc
    * keep the command network stored, so nmadiag incons can print it
    global NMADIAG_net_f9 `"$F9"'
    global F7 `"`f7'"'
    global F8 `"`f8'"'
    global F9 `"`f9'"'
    _nmadiag_setf9
    if `rc' exit `rc'
end

* ===================================================================
* DOR and relative DOR tables of the last run (no refitting)
*   default: DOR scale (exp); coef: coefficients (log DOR, SE, CI)
*   (option coef of the main command)
* ===================================================================
program define _nmadiag_tables
    syntax [, coef]
    capture confirm matrix nmadiag_dor
    if _rc | "$NMADIAG_codes" == "" {
        di as err "this needs a previous {cmd:nmadiag} run in this session; run {cmd:nmadiag} first."
        exit 301
    }
    tempname D P
    matrix `D' = nmadiag_dor
    local K = rowsof(`D')
    local rn `"$NMADIAG_labels"'
    local cilab "$NMADIAG_level%"
    local z = invnormal(1 - (1 - $NMADIAG_level/100)/2)
    forvalues j = 1/`K' {
        local lab`j' : word `j' of `rn'
    }
    if "`coef'" != "" {
        di _n as txt "log DOR by test (coefficients)"
        di as txt "{hline 20}{c TT}{hline 51}"
        di as txt %19s "Test" " {c |}" %9s "Coef." %9s "Std. err." %22s "[`cilab' conf. interval]" %9s "P>|z|"
        di as txt "{hline 20}{c +}{hline 51}"
        forvalues j = 1/`K' {
            local b = `D'[`j',1]
            local s = `D'[`j',2]
            di as txt %19s abbrev("`lab`j''", 19) " {c |}" ///
               as res %9.4f `b' %9.4f `s' "   " %9.4f `b'-`z'*`s' " " %9.4f `b'+`z'*`s' ///
               "  " %7.3f `D'[`j',6]
        }
        di as txt "{hline 20}{c BT}{hline 51}"
    }
    else {
        di _n as txt "Diagnostic odds ratio by test"
        di as txt "{hline 20}{c TT}{hline 42}"
        di as txt %19s "Test" " {c |}" %9s "DOR" %22s "[`cilab' conf. interval]" %9s "P>|z|"
        di as txt "{hline 20}{c +}{hline 42}"
        forvalues j = 1/`K' {
            di as txt %19s abbrev("`lab`j''", 19) " {c |}" ///
               as res %9.2f `D'[`j',3] "   " %9.2f `D'[`j',4] " " %9.2f `D'[`j',5] ///
               "  " %7.3f `D'[`j',6]
        }
        di as txt "{hline 20}{c BT}{hline 42}"
    }
    capture confirm matrix nmadiag_pair
    if _rc {
        di _n as txt "(one test: relative DORs between tests do not apply)"
    }
    else {
        matrix `P' = nmadiag_pair
        local r 0
        if "`coef'" != "" {
            di _n as txt "log relative DOR (coefficient differences)"
            di as txt "{hline 30}{c TT}{hline 51}"
            di as txt %29s "Comparison" " {c |}" %9s "Coef." %9s "Std. err." %22s "[`cilab' conf. interval]" %9s "P>|z|"
            di as txt "{hline 30}{c +}{hline 51}"
        }
        else {
            di _n as txt "Relative DOR"
            di as txt "{hline 30}{c TT}{hline 42}"
            di as txt %29s "Comparison" " {c |}" %9s "RDOR" %22s "[`cilab' conf. interval]" %9s "P>|z|"
            di as txt "{hline 30}{c +}{hline 42}"
        }
        forvalues i = 1/`=`K'-1' {
            forvalues j = `=`i'+1'/`K' {
                local ++r
                local cmp = abbrev("`lab`i''", 13) + " vs " + abbrev("`lab`j''", 12)
                if "`coef'" != "" {
                    local b = `P'[`r',1]
                    local s = `P'[`r',2]
                    di as txt %29s "`cmp'" " {c |}" ///
                       as res %9.4f `b' %9.4f `s' "   " %9.4f `b'-`z'*`s' " " %9.4f `b'+`z'*`s' ///
                       "  " %7.3f `P'[`r',7]
                }
                else {
                    di as txt %29s "`cmp'" " {c |}" ///
                       as res %9.2f `P'[`r',3] "   " %9.2f `P'[`r',4] " " %9.2f `P'[`r',5] ///
                       "  " %7.3f `P'[`r',7]
                }
            }
        }
        if "`coef'" != "" di as txt "{hline 30}{c BT}{hline 51}"
        else              di as txt "{hline 30}{c BT}{hline 42}"
    }
    if "`coef'" != "" di as txt "(exp(Coef.) = DOR or relative DOR)"
end

* ===================================================================
* nmadiag model: describe the model of the last nmadiag run (F9)
* ===================================================================
program define nmadiag_model
    version 16
    syntax [, inrun]
    if `"$NMADIAG_m_desc"' == "" {
        di as err "nmadiag has not been run in this session (no model to show)."
        exit 301
    }
    local isdef = cond("$NMADIAG_m_def" == "1", "yes", "no")
    di _n as txt "{hline 72}"
    if "`inrun'" != "" di as txt "nmadiag: model summary (press F9 after the run to see it again)"
    else di as txt "nmadiag: model of the last run ($NMADIAG_m_time)"
    di as txt "{hline 72}"
    di as txt "melogit model: " as res "$NMADIAG_m_mecmd"
    di as txt "               (study = $NMADIAG_m_study; Depression = reference positive)"
    if `"$NMADIAG_m_ipd"' != "" {
        di as txt "               (runs on the saved pseudo-IPD: " as res `"use "$NMADIAG_m_ipd", clear"' as txt ")"
    }
    else {
        di as txt "               (variables made by nmadiag inside the run; to rerun this command"
        di as txt "                yourself, add saveipd(filename) to nmadiag and use that file)"
    }
    di as txt "Command      : " as res `"$NMADIAG_m_cmdline"'
    di as txt "Model        : " as res "$NMADIAG_m_desc"
    di as txt "Default model: " as res "`isdef'"
    di as txt "Study, test  : " as res "$NMADIAG_m_study" as txt ", " as res "$NMADIAG_m_test"
    di as txt "Data         : " as res "$NMADIAG_m_N"
    di as txt "Converged    : " as res cond($NMADIAG_m_conv == 1, "yes", "no") ///
       as txt "    log likelihood = " as res %12.4f $NMADIAG_m_ll
    if `"$NMADIAG_m_lr"' != "" {
        di as txt "LR test      : " as res "$NMADIAG_m_lrlab"
        di as txt "               " as res "$NMADIAG_m_lr"
        if `"$NMADIAG_m_lrb"' != "" {
            di as txt "               boundary-corrected (50:50 chi2(0), chi2(1)): Prob > chi2 = " as res "$NMADIAG_m_lrb"
            di as txt "               (the extra variance is tested on its boundary, 0)"
        }
    }
    if `"$NMADIAG_m_biv"' != "" {
        di as txt "Bivariate    : " as res "$NMADIAG_m_biv"
    }
    di as txt "Other models : see {help nmadiag##options:help nmadiag}, option model()"
    di as txt "{hline 72}"
end

* ===================================================================
* nmadiag fagan: postestimation Fagan nomogram (no refitting)
*   uses LR+ and LR- of the last nmadiag run (matrix nmadiag_lr)
* ===================================================================
program define nmadiag_fagan, rclass
    version 16
    syntax [, PREV(real -1) index_test(string) ]

    capture confirm matrix nmadiag_lr
    if _rc | "$NMADIAG_codes" == "" {
        di as err "nmadiag fagan needs LR+ and LR- from a previous {cmd:nmadiag} run;"
        di as err "run {cmd:nmadiag} first (with summary(all), lrp/lrn or hsroc), and check that"
        di as err "its bivariate model converged."
        exit 301
    }
    if `prev' != -1 & (`prev' <= 0 | `prev' >= 1) {
        di as err "prev() must be between 0 and 1 (exclusive)"
        exit 198
    }
    tempname LR
    matrix `LR' = nmadiag_lr
    local tcodes $NMADIAG_codes
    local K : word count `tcodes'
    local rn `"$NMADIAG_labels"'
    forvalues j = 1/`K' {
        local lab`j' : word `j' of `rn'
        local code`j' : word `j' of `tcodes'
    }

    * which test: index_test() is required (code or label)
    local jsel
    if `"`index_test'"' == "" {
        di as err "nmadiag fagan needs index_test(): choose one test of the last nmadiag run:"
        forvalues j = 1/`K' {
            di as err "    index_test(`code`j'')  or  index_test(`lab`j'')"
        }
        exit 198
    }
    else {
        forvalues j = 1/`K' {
            if `"`index_test'"' == "`code`j''" | lower(`"`index_test'"') == lower("`lab`j''") local jsel `jsel' `j'
        }
        if "`jsel'" == "" {
            di as err `"index_test(`index_test') does not match a test code or label of the last nmadiag run"'
            exit 198
        }
    }
    local rnshort
    foreach j of local jsel {
        local rnshort `rnshort' t`code`j''
    }

    * Fagan nomogram per test: post-test odds = pre-test odds x LR
    * axes: left y = -logit(pre), right y = logit(post), middle y = ln(LR)/2
            * default pre-test probability: overall proportion with
            * Depression = 1 in the pseudo-IPD (one value for all tests)
            if `prev' == -1 {
                local prev = $NMADIAG_prev
                local prevsrc "overall % with Depression in the data"
            }
            else local prevsrc "set by prev()"
            local lpre = logit(`prev')
            local ptk "0.1 0.2 0.5 1 2 5 10 20 30 40 50 60 70 80 90 95 99 99.5 99.9"
            local lrk "0.001 0.002 0.005 0.01 0.02 0.05 0.1 0.2 0.5 1 2 5 10 20 50 100 200 500 1000"
            local axtxt
            foreach t of local ptk {
                local yl = -logit(`t'/100)
                local yr =  logit(`t'/100)
                local axtxt `axtxt' text(`yl' -0.04 "`t'", place(w) size(vsmall)) ///
                                    text(`yr' 2.04 "`t'", place(e) size(vsmall))
            }
            foreach t of local lrk {
                local ym = ln(`t')/2
                local axtxt `axtxt' text(`ym' 1.04 "`t'", place(e) size(vsmall))
            }
            local ymax = logit(0.999)
            local gnames
            di _n as txt "Fagan nomogram: pre-test probability = " as res %5.3f `prev' ///
               as txt " (`prevsrc')"
            di as txt "{hline 20}{c TT}{hline 36}"
            di as txt %19s "Test" " {c |}" %8s "LR+" %10s "Post(+)" %8s "LR-" %10s "Post(-)"
            di as txt "{hline 20}{c +}{hline 36}"
            tempname FG
            matrix `FG' = J(`: word count `jsel'', 5, .)
            matrix colnames `FG' = prev LRpos post_pos LRneg post_neg
            matrix rownames `FG' = `rnshort'
            local r 0
            foreach j of local jsel {
                local ++r
                local lp  = `LR'[`j',1]
                local ln_ = `LR'[`j',4]
                local pp  = invlogit(`lpre' + ln(`lp'))
                local pn  = invlogit(`lpre' + ln(`ln_'))
                matrix `FG'[`r',1] = `prev'
                matrix `FG'[`r',2] = `lp'
                matrix `FG'[`r',3] = `pp'
                matrix `FG'[`r',4] = `ln_'
                matrix `FG'[`r',5] = `pn'
                di as txt %19s abbrev("`lab`j''", 19) " {c |}" ///
                   as res %8.2f `lp' %10.3f `pp' %8.3f `ln_' %10.3f `pn'
                local y0  = -`lpre'
                local yp  = logit(`pp')
                local yn  = logit(`pn')
                twoway (pci `ymax' 0 -`ymax' 0, lcolor(black)) ///
                       (pci `=ln(1000)/2' 1 `=ln(0.001)/2' 1, lcolor(black)) ///
                       (pci `ymax' 2 -`ymax' 2, lcolor(black)) ///
                       (pci `y0' 0 `yp' 2, lcolor(maroon) lwidth(medthick)) ///
                       (pci `y0' 0 `yn' 2, lcolor(navy) lwidth(medthick) lpattern(dash)), ///
                       `axtxt' ///
                       xscale(range(-0.5 2.5) off) yscale(range(`=-`ymax'-0.5' `=`ymax'+1') off) ylabel(none) xlabel(none) ///
                       text(`=`ymax'+0.6' 0 "Pre-test (%)", size(small)) ///
                       text(`=`ymax'+0.6' 1 "Likelihood ratio", size(small)) ///
                       text(`=`ymax'+0.6' 2 "Post-test (%)", size(small)) ///
                       legend(order(4 "LR+ = `: di %5.2f `lp'', post-test `: di %4.1f 100*`pp''%" ///
                                    5 "LR- = `: di %5.3f `ln_'', post-test `: di %4.1f 100*`pn''%") ///
                              rows(2) size(small)) ///
                       title("Fagan nomogram: `lab`j''", size(medium)) ///
                       note("Pre-test probability = `: di %4.1f 100*`prev''% (`prevsrc')") ///
                       plotregion(style(none)) name(nmadiag_fagan`j', replace)
                local gnames `gnames' nmadiag_fagan`j'
            }
            di as txt "{hline 20}{c BT}{hline 36}"
            return matrix fagan = `FG'

end

version 16
mata:
void _nmadiag_sucra(string scalar bname, string scalar Vname, real scalar R,
                   string scalar rpname, string scalar sucname)
{
    real matrix   V, L, D, RK, P
    real rowvector b
    real scalar   K, i, k

    b = st_matrix(bname)
    V = st_matrix(Vname)
    K = cols(b)
    L = cholesky(V)
    if (hasmissing(L)) {
        errprintf("covariance of log DORs is not positive definite\n")
        exit(error(506))
    }
    D  = rnormal(R, K, 0, 1) * L' :+ b
    RK = J(R, K, 1)
    for (k = 1; k <= K; k++) {
        for (i = 1; i <= K; i++) {
            if (i != k) RK[., k] = RK[., k] + (D[., i] :> D[., k])
        }
    }
    P = J(K, K, 0)
    for (k = 1; k <= K; k++) {
        for (i = 1; i <= K; i++) {
            P[k, i] = mean(RK[., k] :== i)
        }
    }
    st_matrix(rpname, P)
    st_matrix(sucname, ((K :- mean(RK)') :/ (K - 1), mean(RK)', P[., 1]))
}

real scalar _nmadiag_auc(real scalar L, real scalar beta)
{
    real colvector u, x, f
    real scalar n
    // area under the whole HSROC curve, x = 1 - spec from 0 to 1,
    // on the logit scale: x = invlogit(u), dx = x(1-x) du
    u = range(-50, 50, 0.01)
    x = invlogit(u)
    f = invlogit(L*exp(-beta/2) :+ exp(-beta):*u) :* x :* (1 :- x)
    n = rows(u)
    return(sum(f[|1 \ n-1|] + f[|2 \ n|]) / 2 * 0.01)
}

real rowvector _nmadiag_hsfun(real rowvector p, real scalar K)
{
    real rowvector muA, muB, out
    real scalar vA, vB, cAB, wB, wA, j
    muA = p[1..K]
    muB = p[(K+1)..(2*K)]
    vA  = p[2*K+1]
    vB  = p[2*K+2]
    cAB = p[2*K+3]
    wB  = (vB/vA)^0.25
    wA  = (vA/vB)^0.25
    out = (0.5*ln(vB/vA), 2*(sqrt(vA*vB) + cAB), 0.5*(sqrt(vA*vB) - cAB))
    for (j = 1; j <= K; j++) {
        out = out, (wB*muA[j] + wA*muB[j], 0.5*(wB*muA[j] - wA*muB[j]))
    }
    for (j = 1; j <= K; j++) {
        out = out, _nmadiag_auc(out[3+2*j-1], out[1])
    }
    return(out)
}

void _nmadiag_hsroc(string scalar bname, string scalar Vname, string scalar idxs,
                    real scalar K, string scalar outb, string scalar outV)
{
    real rowvector b, idx, p, f0, pp, pm
    real matrix V, Vp, Jac
    real scalar i, h

    b   = st_matrix(bname)
    V   = st_matrix(Vname)
    idx = strtoreal(tokens(idxs))
    p   = b[idx]
    Vp  = V[idx, idx]
    if (p[2*K+1] <= 0 | p[2*K+2] <= 0) {
        errprintf("a between-study variance of logit sens or spec is 0\n")
        exit(error(498))
    }
    f0 = _nmadiag_hsfun(p, K)
    Jac = J(cols(f0), cols(p), 0)
    for (i = 1; i <= cols(p); i++) {
        h  = 1e-6 * max((1, abs(p[i])))
        pp = p; pp[i] = pp[i] + h
        pm = p; pm[i] = pm[i] - h
        Jac[., i] = ((_nmadiag_hsfun(pp, K) - _nmadiag_hsfun(pm, K)) / (2*h))'
    }
    st_matrix(outb, f0)
    st_matrix(outV, Jac * Vp * Jac')
}

end

* ===================================================================
* nmadiag forest: postestimation forest plot, one row per index test,
*   each test vs the reference standard (no refitting)
*   measure(dor)  pooled DOR from the main melogit model (default)
*   measure(sens|spec|auc)  from the bivariate / HSROC model
* ===================================================================
program define nmadiag_forest, rclass
    version 16
    syntax [, MEASure(string) ]

    capture confirm matrix nmadiag_dor
    if _rc | "$NMADIAG_codes" == "" {
        di as err "nmadiag forest needs a previous {cmd:nmadiag} run in this session; run {cmd:nmadiag} first."
        exit 301
    }
    local measure = lower(strtrim(`"`measure'"'))
    if "`measure'" == "" local measure dor
    if inlist("`measure'", "sensitivity") local measure sens
    if inlist("`measure'", "specificity") local measure spec
    if inlist("`measure'", "hsroc", "hsrocauc") local measure auc
    if !inlist("`measure'", "dor", "sens", "spec", "auc") {
        di as err "measure() must be dor, sens, spec or auc"
        exit 198
    }
    if "`measure'" != "dor" {
        capture confirm matrix nmadiag_ss
        if _rc {
            di as err "measure(`measure') needs the bivariate model of the last {cmd:nmadiag} run,"
            di as err "which was not fitted or did not converge; measure(dor) is available."
            exit 301
        }
        if "`measure'" == "auc" & "$NMADIAG_hsconv" != "1" {
            di as err "measure(auc) needs the HSROC results of the last {cmd:nmadiag} run, which are not available."
            exit 301
        }
    }

    tempname E NN
    matrix `NN' = nmadiag_n
    local tcodes $NMADIAG_codes
    local K : word count `tcodes'
    local rn `"$NMADIAG_labels"'
    local lev $NMADIAG_level
    if "`lev'" == "" local lev 95
    if "`measure'" == "dor"  {
        matrix `E' = nmadiag_dor[1..., 3..5]
        local mname "Diagnostic odds ratio"
        local src "pooled DOR of each test from the main melogit model"
    }
    if "`measure'" == "sens" {
        matrix `E' = nmadiag_ss[1..., 1..3]
        local mname "Sensitivity"
        local src "summary sensitivity of each test from the bivariate model"
    }
    if "`measure'" == "spec" {
        matrix `E' = nmadiag_ss[1..., 4..6]
        local mname "Specificity"
        local src "summary specificity of each test from the bivariate model"
    }
    if "`measure'" == "auc"  {
        matrix `E' = nmadiag_ss[1..., 15..17]
        local mname "HSROC AUC"
        local src "area under each test's HSROC curve (bivariate model)"
    }
    matrix colnames `E' = est lb ub

    preserve
    quietly {
        drop _all
        set obs `K'
        gen int y = `K' - _n + 1
        gen double est = .
        gen double lb  = .
        gen double ub  = .
        gen str60 txt  = ""
        gen str12 nst  = ""
        gen str12 nrec = ""
        capture label drop _nmfy
        forvalues j = 1/`K' {
            local lab : word `j' of `rn'
            replace est = `E'[`j',1] in `j'
            replace lb  = `E'[`j',2] in `j'
            replace ub  = `E'[`j',3] in `j'
            replace nst  = string(`NN'[`j',1], "%9.0f") in `j'
            replace nrec = string(`NN'[`j',2], "%12.0fc") in `j'
            label define _nmfy `=`K'-`j'+1' "`lab'", add
        }
        label values y _nmfy
        if "`measure'" == "dor" {
            replace txt = string(est, "%5.2f") + " (" + string(lb, "%5.2f") + ", " + string(ub, "%5.2f") + ")"
            gen double xe = ln(est)
            gen double xl = ln(lb)
            gen double xu = ln(ub)
        }
        else {
            replace txt = string(est, "%5.3f") + " (" + string(lb, "%5.3f") + ", " + string(ub, "%5.3f") + ")"
            gen double xe = est
            gen double xl = lb
            gen double xu = ub
        }
        summarize xl, meanonly
        local xmin = r(min)
        summarize xu, meanonly
        local xmax = r(max)
        if "`measure'" == "dor" {
            local xmin = min(`xmin', 0)
            local xlab
            foreach v in 0.5 1 2 5 10 20 50 100 200 500 1000 {
                if ln(`v') >= `xmin' - 0.01 & ln(`v') <= `xmax' + 0.01 local xlab `xlab' `=ln(`v')' "`v'"
            }
            local refline xline(0, lcolor(gs10) lpattern(dash))
            local xtitle "`mname' vs reference standard (`lev'% CI, log scale)"
        }
        else {
            local xmin = max(0, floor(`xmin'*10)/10)
            local xmax = min(1, ceil(`xmax'*10)/10)
            local xlab
            forvalues k = `=round(`xmin'*10)'/`=round(`xmax'*10)' {
                local xlab `xlab' `=`k'/10' "`: di %3.1f `k'/10'"
            }
            local refline
            local xtitle "`mname' vs reference standard (`lev'% CI)"
        }
        local W = `xmax' - `xmin'
        gen double xs = `xmin' - 0.55*`W'
        gen double xr = `xmin' - 0.25*`W'
        gen double xt = `xmax' + 0.06*`W'
        local xhi = `xmax' + 0.75*`W'
        local xlo = `xmin' - 0.70*`W'
        local yh = `K' + 0.9
    }
    local ys = min(12, max(3, 1.6 + 0.45*`K'))
    twoway (rcap xl xu y, horizontal lcolor(navy)) ///
           (scatter y xe, msymbol(square) mcolor(navy) msize(medium)) ///
           (scatter y xs, msymbol(none) mlabel(nst) mlabpos(0) mlabcolor(black) mlabsize(small)) ///
           (scatter y xr, msymbol(none) mlabel(nrec) mlabpos(0) mlabcolor(black) mlabsize(small)) ///
           (scatter y xt, msymbol(none) mlabel(txt) mlabpos(3) mlabgap(0) mlabcolor(black) mlabsize(small)), ///
           `refline' ///
           text(`yh' `=`xmin' - 0.55*`W'' "N studies", size(small)) ///
           text(`yh' `=`xmin' - 0.25*`W'' "n subjects", size(small)) ///
           text(`yh' `=`xmax' + 0.06*`W'' "`mname' (`lev'% CI)", place(e) size(small)) ///
           ylabel(1/`K', valuelabel angle(0) noticks nogrid labsize(small)) ///
           yscale(range(0.4 `=`K' + 1.3')) ///
           xlabel(`xlab', labsize(small)) xscale(range(`xlo' `xhi')) ///
           xtitle("`xtitle'", size(small)) ytitle("") legend(off) ///
           title("`mname' of each index test vs the reference standard", size(medium)) ///
           note("Source: `src'; not refitted." ///
                "Each row compares one test with the reference standard; for comparisons between tests see Relative DOR.", size(vsmall)) ///
           graphregion(color(white)) xsize(8) ysize(`ys') name(nmadiag_forest, replace)
    restore

    matrix colnames `E' = `measure' lb ub
    matrix rownames `E' = `: rownames nmadiag_dor'
    return matrix forest = `E'
    return local measure "`measure'"
end

* ===================================================================
* nmadiag rank: SUCRA ranking from the last run (no refitting)
* ===================================================================
program define nmadiag_rank, rclass
    version 16
    syntax [, REPs(integer 5000) SEED(string) ]
    capture confirm matrix nmadiag_lnb
    if _rc | "$NMADIAG_codes" == "" {
        di as err "nmadiag rank needs a previous {cmd:nmadiag} run in this session; run {cmd:nmadiag} first."
        exit 301
    }
    if "$NMADIAG_K" == "1" {
        di as err "nmadiag rank needs two or more tests; the last {cmd:nmadiag} run had one test."
        exit 198
    }
    if `reps' < 100 {
        di as err "reps() must be at least 100"
        exit 198
    }
    tempname bb VV RP SUC
    return scalar reps = `reps'
    matrix `bb' = nmadiag_lnb
    matrix `VV' = nmadiag_lnV
    local tcodes $NMADIAG_codes
    local K : word count `tcodes'
    local rn `"$NMADIAG_labels"'
    local rnshort
    local cn
    forvalues j = 1/`K' {
        local rnshort `rnshort' t`: word `j' of `tcodes''
        local cn `cn' rank`j'
    }
    if `"`seed'"' != "" set seed `seed'
    mata: _nmadiag_sucra("`bb'", "`VV'", `reps', "`RP'", "`SUC'")
    matrix rownames `RP'  = `rnshort'
    matrix colnames `RP'  = `cn'
    matrix rownames `SUC' = `rnshort'
    matrix colnames `SUC' = SUCRA meanrank Pbest

    local repnote = cond(`reps' == 5000, "default; change with reps(#)", "set by reps()")
    di _n as txt "Ranking (higher DOR = better): " as res %9.0fc `reps' as txt " replications (`repnote')"
    di as txt "{hline 20}{c TT}{hline 30}"
    di as txt %19s "Test" " {c |}" %9s "SUCRA" %11s "Mean rank" %10s "P(best)"
    di as txt "{hline 20}{c +}{hline 30}"
    forvalues j = 1/`K' {
        local lab : word `j' of `rn'
        di as txt %19s abbrev("`lab'", 19) " {c |}" ///
           as res %9.3f `SUC'[`j',1] %11.2f `SUC'[`j',2] %10.3f `SUC'[`j',3]
    }
    di as txt "{hline 20}{c BT}{hline 30}"
    return matrix rankprob = `RP'
    return matrix sucra    = `SUC'
end

* ===================================================================
* nmadiag incons / nmadiag networkmap: network package on the
*   study-level log DORs of the last run (no refitting of nmadiag)
* ===================================================================
program define _nmadiag_netdata
    version 16
    capture confirm frame nmadiag_sdor
    if _rc | "$NMADIAG_codes" == "" {
        di as err "this needs a previous {cmd:nmadiag} run in this session; run {cmd:nmadiag} first."
        exit 301
    }
    if "$NMADIAG_K" == "1" {
        di as err "the inconsistency test and network map need two or more tests; the last {cmd:nmadiag} run had one test."
        exit 198
    }
    capture which network
    if _rc {
        di as err "this needs the {bf:network} package; install it with: {stata ssc install network}"
        exit 199
    }
    tempfile tf
    frame nmadiag_sdor: quietly save `tf'
    quietly use `tf', clear
    di _n as txt "{hline 72}"
    di as txt "Study-level log DOR vs dummy reference node 0 (network package)"
    _nmadiag_netrun network import, study(study) treat(t1 t2) effect(logDOR) stderr(se) ref(0)
end

program define nmadiag_netmap
    version 16
    syntax
    preserve
    _nmadiag_netdata
    _nmadiag_netrun network map
    restore
end

program define nmadiag_incons, rclass
    version 16
    syntax [, SAVEnet(string) REPLACE]
    preserve
    _nmadiag_netdata
    _nmadiag_netrun network meta c, force eform
    local cmd_c `"$NMADIAG_net_f9"'
    _nmadiag_netrun network meta i, force
    local cmd_i `"$NMADIAG_net_f9"'
    * savenet(): the network-format data with the variables that the
    * network package made, so its commands can be rerun by the user
    if `"`savenet'"' != "" {
        quietly save `"`savenet'"', `replace'
    }

    * joint test of the design-by-treatment interaction terms
    local inc
    local cn : colnames e(b)
    foreach c of local cn {
        if strpos("`c'", "_des_") local inc `inc' `c'
    }
    if "`inc'" != "" {
        quietly test `inc'
        local incdf = r(df)
        if r(F) < . {
            return scalar inc_F = r(F)
            return scalar inc_df_r = r(df_r)
        }
        if r(chi2) < . return scalar inc_chi2 = r(chi2)
        return scalar inc_p  = r(p)
        return scalar inc_df = `incdf'
        di _n as txt "Design-by-treatment inconsistency: p = " as res %6.4f r(p)
    }
    restore
    return local cmd_c `"`cmd_c'"'
    return local cmd_i `"`cmd_i'"'
    di _n as txt "(F9 kept as " as res `"$F9"' as txt "; the network package's own commands are below)"
    di as txt "Consistency model  : " as res `"`cmd_c'"'
    di as txt "Inconsistency model: " as res `"`cmd_i'"'
    if `"`savenet'"' != "" {
        di as txt "To rerun them: " as res `"use "`savenet'", clear"' ///
           as txt ", then the command above"
        di as txt "(network data saved to " as res `"`savenet'"' as txt ")"
    }
    else {
        di as txt "They run only on the network data; to rerun them yourself use"
        di as txt "  {cmd:nmadiag incons, savenet(}{it:filename}{cmd:)} and {cmd:use} that file."
    }
end

* ===================================================================
* nmadiag hsrocplot: HSROC curves and summary points of the last run
* ===================================================================
program define nmadiag_hsrocplot
    version 16
    syntax
    capture confirm matrix nmadiag_frange
    if _rc | "$NMADIAG_hsconv" != "1" {
        di as err "nmadiag hsrocplot needs the HSROC results of a previous {cmd:nmadiag} run in this session;"
        di as err "run {cmd:nmadiag} first (with summary(all) or hsroc), and check that its bivariate model converged."
        exit 301
    }
    tempname HS FR
    matrix `HS' = nmadiag_ss
    matrix `FR' = nmadiag_frange
    local beta = $NMADIAG_beta
    local rn `"$NMADIAG_labels"'
    local K = rowsof(`HS')
    local cols "navy maroon forest_green dkorange teal purple olive_teal cranberry"
    local gcmd
    local leg
    local gi 0
    forvalues j = 1/`K' {
        local lab : word `j' of `rn'
        local c : word `=mod(`j'-1, 8)+1' of `cols'
        local sx = 1 - `HS'[`j',4]
        local sy = `HS'[`j',1]
        local L = `HS'[`j',7]
        local gcmd `gcmd' (function y = invlogit(`L'*exp(-`beta'/2) + exp(-`beta')*logit(x)), ///
            range(`=`FR'[`j',1]' `=`FR'[`j',2]') lcolor(`c') lwidth(medthick)) ///
            (scatteri `sy' `sx', msymbol(O) msize(large) mcolor(`c'))
        local gi = `gi' + 2
        local leg `leg' `=`gi'-1' "`lab'"
    }
    twoway `gcmd', ///
        xscale(range(0 1)) yscale(range(0 1)) ///
        xlabel(0(.2)1, format(%3.1f)) ylabel(0(.2)1, format(%3.1f) angle(0)) ///
        xtitle("1 - specificity") ytitle("Sensitivity") aspectratio(1) ///
        legend(order(`leg') rows(1) size(small)) ///
        title("HSROC curves by test", size(medium)) ///
        note("Curves drawn over each test's observed range of 1 - specificity; dots = summary points") ///
        name(nmadiag_hsroc, replace)
end

* ===================================================================
* nmadiag sroc: summary ROC (SROC) value at sensitivity = specificity
*   from each test's pooled DOR (main model): sqrt(DOR)/(1+sqrt(DOR))
* ===================================================================
program define nmadiag_sroc, rclass
    version 16
    syntax
    capture confirm matrix nmadiag_dor
    if _rc | "$NMADIAG_codes" == "" {
        di as err "nmadiag sroc needs a previous {cmd:nmadiag} run in this session; run {cmd:nmadiag} first."
        exit 301
    }
    tempname D S
    matrix `D' = nmadiag_dor
    local rn `"$NMADIAG_labels"'
    local K = rowsof(`D')
    local lev $NMADIAG_level
    if "`lev'" == "" local lev 95
    matrix `S' = J(`K', 4, .)
    matrix colnames `S' = DOR SROC lb ub
    matrix rownames `S' = `: rownames nmadiag_dor'
    di _n as txt "Summary ROC (SROC) value at sensitivity = specificity, from the pooled DOR (main model)"
    di as txt "{hline 20}{c TT}{hline 39}"
    di as txt %19s "Test" " {c |}" %9s "DOR" %10s "SROC" %20s "[`lev'% CI]"
    di as txt "{hline 20}{c +}{hline 39}"
    forvalues j = 1/`K' {
        local lab : word `j' of `rn'
        matrix `S'[`j',1] = `D'[`j',3]
        forvalues c = 3/5 {
            matrix `S'[`j',`c'-1] = sqrt(`D'[`j',`c'])/(1 + sqrt(`D'[`j',`c']))
        }
        di as txt %19s abbrev("`lab'", 19) " {c |}" as res %9.2f `S'[`j',1] %10.3f `S'[`j',2] ///
           "     " %6.3f `S'[`j',3] " - " %6.3f `S'[`j',4]
    }
    di as txt "{hline 20}{c BT}{hline 39}"
    di as txt "SROC = sqrt(DOR)/(1 + sqrt(DOR)): the point where the symmetric summary ROC curve"
    di as txt "crosses sensitivity = specificity (CI from the DOR limits). It is not the area under"
    di as txt "the HSROC curve; for that use {cmd:nmadiag hsroc}. Plot: {cmd:nmadiag srocplot}."
    return matrix sroc = `S'
end

* ===================================================================
* nmadiag hsroc: area under each test's HSROC curve (bivariate model)
* ===================================================================
program define nmadiag_hsroc, rclass
    version 16
    syntax
    capture confirm matrix nmadiag_ss
    if _rc | "$NMADIAG_hsconv" != "1" {
        di as err "nmadiag hsroc needs the HSROC results of a previous {cmd:nmadiag} run in this session;"
        di as err "run {cmd:nmadiag} first (with summary(all) or hsroc), and check that its bivariate model converged."
        exit 301
    }
    tempname H
    matrix `H' = nmadiag_ss[1..., 15..17]
    matrix colnames `H' = HSROC_AUC lb ub
    local rn `"$NMADIAG_labels"'
    local K = rowsof(`H')
    local lev $NMADIAG_level
    if "`lev'" == "" local lev 95
    di _n as txt "Area under the HSROC curve (HSROC AUC), bivariate model"
    di as txt "{hline 20}{c TT}{hline 30}"
    di as txt %19s "Test" " {c |}" %10s "HSROC AUC" %20s "[`lev'% CI]"
    di as txt "{hline 20}{c +}{hline 30}"
    forvalues j = 1/`K' {
        local lab : word `j' of `rn'
        di as txt %19s abbrev("`lab'", 19) " {c |}" as res %10.3f `H'[`j',1] ///
           "     " %6.3f `H'[`j',2] " - " %6.3f `H'[`j',3]
    }
    di as txt "{hline 20}{c BT}{hline 30}"
    di as txt "HSROC AUC = area under the whole HSROC curve (1 - specificity from 0 to 1)."
    di as txt "It is not the summary ROC value at sensitivity = specificity; for that use {cmd:nmadiag sroc}."
    di as txt "Plot: {cmd:nmadiag hsrocplot}."
    return matrix hsroc_auc = `H'
end

* ===================================================================
* nmadiag srocplot: symmetric summary ROC curve implied by each pooled
*   DOR (main model), with the sensitivity = specificity point marked
* ===================================================================
program define nmadiag_srocplot
    version 16
    syntax
    capture confirm matrix nmadiag_dor
    if _rc | "$NMADIAG_codes" == "" {
        di as err "nmadiag srocplot needs a previous {cmd:nmadiag} run in this session; run {cmd:nmadiag} first."
        exit 301
    }
    tempname D
    matrix `D' = nmadiag_dor
    local rn `"$NMADIAG_labels"'
    local K = rowsof(`D')
    local cols "navy maroon forest_green dkorange teal purple olive_teal cranberry"
    local gcmd
    local leg
    local gi 0
    forvalues j = 1/`K' {
        local lab : word `j' of `rn'
        local c : word `=mod(`j'-1, 8)+1' of `cols'
        local lnd = `D'[`j',1]
        local q = sqrt(`D'[`j',3])/(1 + sqrt(`D'[`j',3]))
        local gcmd `gcmd' (function y = invlogit(`lnd' + logit(x)), range(0.001 0.999) lcolor(`c') lwidth(medthick)) ///
            (scatteri `q' `=1-`q'', msymbol(O) msize(large) mcolor(`c'))
        local gi = `gi' + 2
        local leg `leg' `=`gi'-1' "`lab'"
    }
    twoway `gcmd' (function y = 1 - x, range(0 1) lcolor(gs10) lpattern(dash)), ///
        xscale(range(0 1)) yscale(range(0 1)) ///
        xlabel(0(.2)1, format(%3.1f)) ylabel(0(.2)1, format(%3.1f) angle(0)) ///
        xtitle("1 - specificity") ytitle("Sensitivity") aspectratio(1) ///
        legend(order(`leg') rows(1) size(small)) ///
        title("Summary ROC (SROC) curves from the pooled DOR", size(medium)) ///
        note("Symmetric curves with constant DOR (main model); dots = SROC value where sensitivity = specificity (dashed line)." ///
             "For the HSROC curves from the bivariate model, use nmadiag hsrocplot.", size(vsmall)) ///
        name(nmadiag_sroc, replace)
end
