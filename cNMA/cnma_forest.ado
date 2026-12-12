*! cnma_forest version 2.4  08dec2026  Ammarin Thakkinstian
*! Forest plot for cNMA — components, observed combos, unobserved combos
*! Unified: handles all measures (md, smd, or, rr, hr, rd)
*! New: combo(A B [, C D ...]) option for unobserved combinations
*! v2.1: fix forest_green→dkgreen, precompute xlabel step, fix exit code
*! v2.2: fix r(198) — word count `"`combos'"' treats entire string as 1 token

program define cnma_forest
    syntax [, COMBinations COMBO(string asis) SAVEgraph(string) eform ///
              LEVel(cilevel) TItle(string) name(string asis) ]

    if `"`e(cmd)'"' != "cnma" {
        di as err "Last estimation results not found or not from cnma"
        error 301
    }

    /* --- CI critical value ------------------------------------------------ */
    if "`level'" == "" local level = e(level)
    if missing(`level') local level = c(level)
    local alpha  = (100 - `level') / 100
    local z_crit = invnormal(1 - `alpha' / 2)

    /* --- e() scalars ------------------------------------------------------- */
    local ref    `"`e(reference)'"'
    local combos `"`e(combinations)'"'
    local meas   `"`e(measure)'"'

    tempname bmat Vmat
    matrix `bmat' = e(b)
    matrix `Vmat' = e(V)
    local cnames : colnames `bmat'
    local nc : word count `cnames'

    /* --- Filter out between-study variance params (tau, rho) ------------- */
    local comp_cnames ""
    foreach _cn of local cnames {
        if !inlist("`_cn'", "tau", "rho", "_tau", "_rho") {
            local comp_cnames "`comp_cnames' `_cn'"
        }
    }
    local comp_cnames = strtrim("`comp_cnames'")
    local nc_comp : word count `comp_cnames'

    /* --- Measure-aware x-axis title --------------------------------------- */
    local meas_lbl "Effect size"
    if "`meas'" == "md"    local meas_lbl "Mean Difference (MD)"
    if "`meas'" == "smd"   local meas_lbl "Standardized Mean Difference (SMD)"
    if "`meas'" == "or"    local meas_lbl "Log Odds Ratio (log-OR)"
    if "`meas'" == "rr"    local meas_lbl "Log Risk Ratio (log-RR)"
    if "`meas'" == "hr"    local meas_lbl "Log Hazard Ratio (log-HR)"
    if "`meas'" == "rd"    local meas_lbl "Risk Difference (RD)"
    /* -- eform: exponentiated labels for log-scale measures -------------- */
    if "`eform'" != "" {
        if "`meas'" == "or" local meas_lbl "Odds Ratio (OR)"
        if "`meas'" == "rr" local meas_lbl "Risk Ratio (RR)"
        if "`meas'" == "hr" local meas_lbl "Hazard Ratio (HR)"
        if inlist("`meas'", "md", "smd", "rd") {
            di as err "eform is only valid for log-scale measures (or, rr, hr)."
            exit 198
        }
    }

    /* --- Parse combo() option: "A B [, C D ...]" ---------------------- */
    /* Each comma-delimited group = one unobserved combination              */
    local nuncombos 0
    if `"`combo'"' != "" {
        local craw `"`combo'"'
        local cidx  0
        while `"`craw'"' != "" {
            local ++cidx
            local cpos = strpos(`"`craw'"', ",")
            if `cpos' > 0 {
                local grp  = strtrim(substr(`"`craw'"', 1, `cpos'-1))
                local craw = strtrim(substr(`"`craw'"', `cpos'+1, .))
            }
            else {
                local grp  = strtrim(`"`craw'"')
                local craw ""
            }
            local uncombo_`cidx' `"`grp'"'
        }
        local nuncombos = `cidx'
    }

    /* --- Row count -------------------------------------------------------- */
    local nobs_combos 0
    if "`combinations'" != "" {
        local nobs_combos : word count `combos'
    }
    local nrows = `nc_comp' + `nobs_combos' + `nuncombos' + 1   // +1 = reference

    /* --- Build dataset ---------------------------------------------------- */
    preserve
    clear
    qui set obs `nrows'
    qui gen str80 label   = ""
    qui gen double est    = .
    qui gen double lb     = .
    qui gen double ub     = .
    qui gen int    rowtype = 0  // 1=comp 2=obs-combo 3=unobs-combo 4=ref
    qui gen double ypos   = .

    local row 0

    /* -- Components -------------------------------------------------------- */
    forvalues i = 1/`nc_comp' {
        local ++row
        local comp : word `i' of `comp_cnames'
        local est_v = `bmat'[1, `i']
        local se_v  = sqrt(`Vmat'[`i', `i'])
        qui replace label   = "`comp'"  in `row'
        qui replace est     = `est_v'   in `row'
        qui replace lb      = `est_v' - `z_crit' * `se_v' in `row'
        qui replace ub      = `est_v' + `z_crit' * `se_v' in `row'
        qui replace rowtype = 1         in `row'
        qui replace ypos    = `nrows' + 1 - `row' in `row'
    }

    /* -- Observed combinations --------------------------------------------- */
    if "`combinations'" != "" & `"`combos'"' != "" {
        foreach combo_i of local combos {
            local ++row
            /* parse underscore-delimited component names */
            local parts ""
            local t2 "`combo_i'"
            while length("`t2'") > 0 {
                local us = strpos("`t2'", "_")
                if `us' == 0 {
                    local parts `parts' `t2'
                    local t2 ""
                }
                else {
                    local parts `parts' `= substr("`t2'", 1, `us'-1)'
                    local t2 = substr("`t2'", `us'+1, .)
                }
            }
            local est2 0
            local var2 0
            local pidx_list ""
            foreach part of local parts {
                local pidx 0
                local j 0
                foreach cn of local cnames {
                    local ++j
                    if "`cn'" == "`part'" local pidx `j'
                }
                local pidx_list `pidx_list' `pidx'
            }
            local np : word count `pidx_list'
            forvalues i = 1/`np' {
                local pi : word `i' of `pidx_list'
                if `pi' > 0 {
                    local est2 = `est2' + `bmat'[1, `pi']
                    forvalues j = 1/`np' {
                        local pj : word `j' of `pidx_list'
                        if `pj' > 0 local var2 = `var2' + `Vmat'[`pi', `pj']
                    }
                }
            }
            local se2    = sqrt(max(0, `var2'))
            local clabel = subinstr("`combo_i'", "_", "+", .)
            qui replace label   = "`clabel'" in `row'
            qui replace est     = `est2'     in `row'
            qui replace lb      = `est2' - `z_crit' * `se2' in `row'
            qui replace ub      = `est2' + `z_crit' * `se2' in `row'
            qui replace rowtype = 2          in `row'
            qui replace ypos    = `nrows' + 1 - `row' in `row'
        }
    }

    /* -- Unobserved combinations (from combo() option) -------------------- */
    if `nuncombos' > 0 {
        forvalues cidx = 1/`nuncombos' {
            local ++row
            local grp `"`uncombo_`cidx''"'
            local est2 0
            local var2 0
            local pidx_list ""
            foreach part of local grp {
                local pidx 0
                local j 0
                foreach cn of local cnames {
                    local ++j
                    if "`cn'" == "`part'" local pidx `j'
                }
                if `pidx' == 0 {
                    di as err "Component '`part'' not found in e(b)."
                    di as err "Available components: `cnames'"
                    restore
                    error 111
                }
                local pidx_list `pidx_list' `pidx'
            }
            local np : word count `pidx_list'
            forvalues i = 1/`np' {
                local pi : word `i' of `pidx_list'
                local est2 = `est2' + `bmat'[1, `pi']
                forvalues j = 1/`np' {
                    local pj : word `j' of `pidx_list'
                    local var2 = `var2' + `Vmat'[`pi', `pj']
                }
            }
            local se2 = sqrt(max(0, `var2'))
            /* Build label: "A+B+C" */
            local clabel ""
            foreach part of local grp {
                if `"`clabel'"' == "" local clabel "`part'"
                else                  local clabel "`clabel'+`part'"
            }
            qui replace label   = "`clabel'" in `row'
            qui replace est     = `est2'     in `row'
            qui replace lb      = `est2' - `z_crit' * `se2' in `row'
            qui replace ub      = `est2' + `z_crit' * `se2' in `row'
            qui replace rowtype = 3          in `row'
            qui replace ypos    = `nrows' + 1 - `row' in `row'
        }
    }

    /* -- Reference row ----------------------------------------------------- */
    local ++row
    qui replace label   = "`ref' (ref)" in `row'
    qui replace est     = 0             in `row'
    qui replace lb      = 0             in `row'
    qui replace ub      = 0             in `row'
    qui replace rowtype = 4             in `row'
    qui replace ypos    = 1             in `row'

    local ntotal = `row'

    /* --- Y-axis labels ---------------------------------------------------- */
    local ylabel_str ""
    forvalues r = 1/`ntotal' {
        local lbl = label[`r']
        local yp  = ypos[`r']
        if !missing(`yp') {
            local ylabel_str `"`ylabel_str' `yp' "`lbl'""'
        }
    }

    /* --- eform: exponentiate est, lb, ub --------------------------------- */
    if "`eform'" != "" {
        qui replace est = exp(est) if rowtype != 4
        qui replace lb  = exp(lb)  if rowtype != 4
        qui replace ub  = exp(ub)  if rowtype != 4
        /* reference row: show at 1 */
        qui replace est = 1 if rowtype == 4
        qui replace lb  = 1 if rowtype == 4
        qui replace ub  = 1 if rowtype == 4
    }

    /* --- Title ------------------------------------------------------------ */
    if `"`title'"' == "" local title "Component Effects vs. `ref'"

    /* --- X-axis range ----------------------------------------------------- */
    qui su lb, meanonly
    local axis_min = r(min)
    qui su ub, meanonly
    local axis_max = r(max)
    local axis_pad = (`axis_max' - `axis_min') * 0.10
    local axis_min = `axis_min' - `axis_pad'
    local axis_max = `axis_max' + `axis_pad'

    /* --- Pre-compute xlabel step (avoid inline = expr in graph command) --- */
    /* BUG FIX v2.1: inline `= expr` inside xlabel can fail in some contexts */
    local xrange = `axis_max' - `axis_min'
    if `xrange' <= 0 {
        local axis_min = `axis_min' - 1
        local axis_max = `axis_max' + 1
        local xrange = 2
    }
    local xstep = round(`xrange' / 4, 0.001)
    if `xstep' <= 0 local xstep = 0.1

    /* --- Legend: show only used row types --------------------------------- */
    local has_obs   = (`nobs_combos'  > 0)
    local has_unobs = (`nuncombos' > 0)
    local leg_order `"2 "Component""'
    if `has_obs'   local leg_order `"`leg_order' 3 "Obs. combination""'
    if `has_unobs' local leg_order `"`leg_order' 4 "Unobs. combination""'
    local ref_plot = 2 + `has_obs' + `has_unobs' + 1
    local leg_order `"`leg_order' `ref_plot' "Reference""'

    /* --- Graph name option ------------------------------------------------ */
    local grname ""
    if `"`name'"' != "" local grname `"name(`name')"'

    /* --- Forest plot ------------------------------------------------------ */
    /* BUG FIX v2.1: replaced invalid color forest_green with dkgreen        */
    local xnull = cond("`eform'" != "", 1, 0)
    twoway ///
        (rcap lb ub ypos if rowtype != 4, ///
            horizontal lcolor(navy) lwidth(medium)) ///
        (scatter ypos est if rowtype == 1, ///
            mcolor(navy) msymbol(D) msize(medium)) ///
        (scatter ypos est if rowtype == 2, ///
            mcolor(dkorange) msymbol(S) msize(medium)) ///
        (scatter ypos est if rowtype == 3, ///
            mcolor(dkgreen) msymbol(T) msize(medium)) ///
        (scatter ypos est if rowtype == 4, ///
            mcolor(gs10) msymbol(O) msize(medium)) ///
        , xline(`xnull', lcolor(gs8) lpattern(dash)) ///
          ylabel(`ylabel_str', angle(0) labsize(small)) ///
          xlabel(`axis_min'(`xstep')`axis_max', format(%6.3f)) ///
          xtitle(`"`meas_lbl' (vs. `ref')"') ///
          ytitle("") ///
          title(`"`title'"', size(medium)) ///
          legend(order(`leg_order') cols(2) size(small)) ///
          scheme(s1color) `grname'

    if `"`savegraph'"' != "" graph save `"`savegraph'"', replace

    restore
end
