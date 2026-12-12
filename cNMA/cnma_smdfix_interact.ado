*! cnma_smdfix_interact v1.9 — post-estimation command for cnma_smdfix / cnma_smdfix_test
*! version 1.14  10dec2026  Ammarin Thakkinstian
capture program drop cnma_smdfix_interact
program define cnma_smdfix_interact
    syntax [anything] [, LEVel(real 95) noLRtest ]

    // Accept cnma directly; also accept cnma_precomputed (or failed estimates-
    // restore fallback) when cnma_smdfix_test sets the _cnma_pci_* globals.
    local _is_pc = ("${cnma_pci_combos}" != "")
    if !inlist("`e(cmd)'", "cnma", "cnma_precomputed") & !`_is_pc' error 301

    // ---- Get all_combos early (needed to validate user input) ----
    if `_is_pc' {
        local all_combos `"${cnma_pci_combos}"'
    }
    else {
        local all_combos `"`e(combinations)'"'
    }

    if `"`all_combos'"' == "" {
        di as txt "No observed combinations -- interaction test not applicable."
        capture macro drop cnma_pci_combos cnma_pci_comps cnma_pci_nonref ///
            cnma_pci_ref cnma_pci_cf cnma_pci_meth cnma_pci_ll_cNMA cnma_pci_bscov ///
            cnma_pci_tau2cNMA cnma_pci_I2cNMA
        exit 0
    }

    // ---- Parse which combos the user wants to free ----
    local free_combos ""
    if `"`anything'"' == "" | lower(`"`anything'"') == "_all" {
        local free_combos "`all_combos'"
    }
    else {
        foreach req of local anything {
            local found 0
            foreach c of local all_combos {
                if "`c'" == "`req'" {
                    local found 1
                    local free_combos `"`free_combos' `req'"'
                }
            }
            if !`found' {
                di as err "Combination '`req'' not found in e(combinations): `all_combos'"
                capture macro drop cnma_pci_combos cnma_pci_comps cnma_pci_nonref ///
                    cnma_pci_ref cnma_pci_cf cnma_pci_meth cnma_pci_ll_cNMA cnma_pci_bscov ///
                    cnma_pci_tau2cNMA cnma_pci_I2cNMA
                exit 198
            }
        }
    }
    local n_free : word count `free_combos'

    // ---- Get model parameters: from globals (cnma_precomputed) or e() (cnma) ----
    if `_is_pc' {
        local meth      `"${cnma_pci_meth}"'
        local comps     `"${cnma_pci_comps}"'
        local nonref    `"${cnma_pci_nonref}"'
        local ref       `"${cnma_pci_ref}"'
        local cf        `"${cnma_pci_cf}"'
        local y_varlist `"${cnma_pci_nonref}"'
        local ll_cNMA    = ${cnma_pci_ll_cNMA}
        local bscov_opt  `"${cnma_pci_bscov}"'
        local tau2_cNMA  = ${cnma_pci_tau2cNMA}
        local I2_cNMA    = ${cnma_pci_I2cNMA}
        // Clear globals now that we have them
        capture macro drop cnma_pci_combos cnma_pci_comps cnma_pci_nonref ///
            cnma_pci_ref cnma_pci_cf cnma_pci_meth cnma_pci_ll_cNMA cnma_pci_bscov ///
            cnma_pci_tau2cNMA cnma_pci_I2cNMA
    }
    else {
        local meth      `"`e(method_test)'"'
        local comps     `"`e(components)'"'
        local nonref    `"`e(nonref_list)'"'
        local ref       `"`e(reference)'"'
        local cf        `"`e(contrasts_file)'"'
        local y_varlist `"`e(nonref_list)'"'  // nonref_list mirrors _y_ col order
        local ll_cNMA   = e(ll_cNMA)
        local bscov_opt "bscovariance(exch 0.5)"
        local tau2_cNMA = cond(!missing(e(tau2_cNMA)), e(tau2_cNMA), .)
        local I2_cNMA   = .   // not stored in e() for cnma path
    }

    if "`level'" == "" local level = e(level)
    if missing(`level') local level = c(level)
    local alpha  = (100 - `level') / 100
    local z_crit = invnormal(1 - `alpha' / 2)

    // Reconstruct y_varlist as space-separated _y_TREAT names
    // Convert hyphens to underscores: variable names use underscores
    local y_vars ""
    foreach nr of local nonref {
        local _nr_v = subinstr("`nr'", "-", "_", .)
        local y_vars "`y_vars' _y_`_nr_v'"
    }

    if `"`cf'"' == "" | !fileexists(`"`cf'"') {
        di as err "Augmented contrast dataset not found. Re-run cnma."
        exit 498
    }

    // Determine mvmeta method
    local mvmeta_meth = cond("`meth'" == "ml", "ml", "reml")
    local _meth_opt_int = cond("`mvmeta_meth'" == "ml", "ml", "")

    preserve
    qui use `"`cf'"', clear
    capture drop __*     // remove frozen tempvar names from saved file

    // ---- Compute typical within-study variance (for I²) ----
    // Use COMPONENT treatments only (not combinations): combination treatments
    // have no direct data in cnma_precomputed — all their _S values are
    // augmented/indirect and would inflate s2_typical to millions.
    // Also apply adaptive threshold (min × 1000) within each component to
    // exclude any augmented rows that exist for component treatments too.
    local _ss = 0
    local _ns = 0
    local _p_y : word count `comps'
    forvalues _j = 1/`_p_y' {
        local _yj : word `_j' of `comps'
        if substr("`_yj'", 1, 3) == "_y_" {
            local _yvar "`_yj'"
            local _sfx = substr("`_yj'", 4, .)
        }
        else {
            // Convert hyphens to underscores: component names like anti-inf
            // are stored as _y_anti_inf in the contrasts file
            local _sfx = subinstr("`_yj'", "-", "_", .)
            local _yvar "_y_`_sfx'"
        }
        local _svar ""
        capture confirm variable _S_`_sfx'_`_sfx'
        if _rc == 0 {
            local _svar "_S_`_sfx'_`_sfx'"
        }
        else {
            capture confirm variable _S_`_j'_`_j'
            if _rc == 0 local _svar "_S_`_j'_`_j'"
        }
        if "`_svar'" == "" continue
        // First pass: get minimum to set adaptive threshold
        capture qui sum `_svar' if !missing(`_yvar')
        if _rc | r(N) == 0 continue
        local _threshold = r(min) * 1000
        // Second pass: sum only genuine within-study variances
        capture qui sum `_svar' if !missing(`_yvar') & `_svar' <= `_threshold'
        if !_rc & r(N) > 0 {
            local _ss = `_ss' + r(sum)
            local _ns = `_ns' + r(N)
        }
    }
    local s2_typical = cond(`_ns' > 0, `_ss' / `_ns', .)

    // Rebuild ALL additivity constraints, then drop those for free_combos
    // Constraint expression for combo C1_C2: [_y_C1_C2]_cons - [_y_C1]_cons - [_y_C2]_cons = 0
    local con_nums_int ""
    local con_n_int = 0

    foreach combo of local all_combos {
        // Is this combo in the free list?
        local is_free 0
        foreach fc of local free_combos {
            if "`fc'" == "`combo'" local is_free 1
        }
        if `is_free' continue   // skip -- free this constraint

        // Build constraint expression
        local parts ""
        local t2 "`combo'"
        while length("`t2'") > 0 {
            local us = strpos("`t2'", "_")
            if `us'==0 {
                local parts `parts' `t2'
                local t2 ""
            }
            else {
                local parts `parts' `=substr("`t2'",1,`us'-1)'
                local t2=substr("`t2'",`us'+1,.)
            }
        }
        // Convert hyphens to underscores for valid variable names
        local _vcombo_int = subinstr("`combo'", "-", "_", .)
        local con_expr "[_y_`_vcombo_int']_cons"
        foreach part of local parts {
            local _vpart_int = subinstr("`part'", "-", "_", .)
            local con_expr "`con_expr' - [_y_`_vpart_int']_cons"
        }
        local ++con_n_int
        constraint define `con_n_int' `con_expr' = 0
        local con_nums_int "`con_nums_int' `con_n_int'"
    }

    // Run interaction model (cNMA with freed combos)
    if `con_n_int' > 0 {
        qui mvmeta _y _S, vars(`y_vars') constraints(`con_nums_int') ///
            `bscov_opt' longparm suppress(uv mm) ///
            `_meth_opt_int'
    }
    else {
        // All combos freed = unconstrained sNMA
        qui mvmeta _y _S, vars(`y_vars') ///
            `bscov_opt' longparm suppress(uv mm) ///
            `_meth_opt_int'
    }
    if `con_n_int' > 0 constraint drop `con_nums_int'

    local ll_int  = e(ll)
    local tau2_int = .
    tempname _Sig_int
    capture matrix `_Sig_int' = e(Sigma)
    capture local tau2_int = `_Sig_int'[1,1]

    // ---- Compute I² for the interaction model ----
    local I2_int = cond(!missing(`tau2_int') & !missing(`s2_typical') & ///
        (`tau2_int' + `s2_typical') > 0, ///
        `tau2_int' / (`tau2_int' + `s2_typical') * 100, .)

    // LR test: interaction model vs additive cNMA
    local LR_int  = .
    local p_LR_int = .
    if "`lrtest'" != "nolrtest" & !missing(`ll_cNMA') & !missing(`ll_int') {
        local LR_int   = 2 * (`ll_int' - `ll_cNMA')
        local p_LR_int = chi2tail(`n_free', `LR_int')
    }

    // Extract estimates for freed combos from this interaction model run
    tempname b_int V_int
    matrix `b_int' = e(b)
    matrix `V_int' = e(V)
    local cnames_int : colfullnames `b_int'

    restore

    /* -- Display ----------------------------------------------------------- */
    di _n as txt "{hline 78}"
    di as txt " Component Interaction Model"
    di as txt "{hline 78}"
    di as txt "  Method    : " as res upper("`meth'") ///
              as txt "   Reference : " as res "`ref'"
    di as txt "  Freed combos: " as res "`free_combos'"
    di as txt "  Remaining additivity constraints: " ///
              as res `= wordcount("`all_combos'") - `n_free''
    di as txt "{hline 78}"

    // Per freed combo: delta = b_combo_free - sum(b_components)
    // Get component estimates from interaction model (components still additive)
    di as txt "  Interaction effects (delta = freed combo - sum of components):"
    di as txt "  " %-22s "Combination" %10s "delta" %9s "SE" ///
              %9s "z" %10s "p-value" %20s "[`level'% CI]"
    di as txt "  {hline 82}"

    foreach combo of local free_combos {
        // Find combo col in b_int
        local combo_col = 0
        local col = 0
        foreach cn of local cnames_int {
            local ++col
            local tname = substr("`cn'", 4, strpos("`cn'", ":") - 4)
            if "`tname'" == "`combo'" local combo_col `col'
        }

        // Find component cols
        local parts ""
        local t2 "`combo'"
        while length("`t2'") > 0 {
            local us = strpos("`t2'", "_")
            if `us'==0 {
                local parts `parts' `t2'
                local t2 ""
            }
            else {
                local parts `parts' `=substr("`t2'",1,`us'-1)'
                local t2=substr("`t2'",`us'+1,.)
            }
        }
        local part_cols ""
        foreach part of local parts {
            local pcol = 0
            local col = 0
            foreach cn of local cnames_int {
                local ++col
                local tname = substr("`cn'", 4, strpos("`cn'", ":") - 4)
                if "`tname'" == "`part'" local pcol `col'
            }
            local part_cols `part_cols' `pcol'
        }

        // delta = b_combo - sum(b_comps)
        local delta = cond(`combo_col'>0, `b_int'[1,`combo_col'], .)
        local np : word count `part_cols'
        forvalues i = 1/`np' {
            local pi : word `i' of `part_cols'
            if `pi' > 0 local delta = `delta' - `b_int'[1, `pi']
        }

        // var(delta)
        local var_d = cond(`combo_col'>0, `V_int'[`combo_col',`combo_col'], 0)
        forvalues i = 1/`np' {
            local pi : word `i' of `part_cols'
            if `pi'==0 continue
            local var_d = `var_d' + `V_int'[`pi',`pi'] - 2*`V_int'[`combo_col',`pi']
            forvalues j = 1/`np' {
                if `j'<=`i' continue
                local pj : word `j' of `part_cols'
                if `pj'==0 continue
                local var_d = `var_d' + 2*`V_int'[`pi',`pj']
            }
        }
        local se_d  = sqrt(max(0, `var_d'))
        local z_d   = cond(`se_d'>0, `delta'/`se_d', .)
        local p_d   = cond(!missing(`z_d'), 2*(1-normal(abs(`z_d'))), .)
        local lb_d  = `delta' - `z_crit'*`se_d'
        local ub_d  = `delta' + `z_crit'*`se_d'
        local clabel = subinstr("`combo'", "_", " + ", .)

        di as txt "  " %-22s "`clabel'" ///
            as res %10.4f `delta' %9.4f `se_d' %9.3f `z_d' ///
            %10.4f `p_d' "  " %9.4f `lb_d' " to " %9.4f `ub_d'
    }

    di as txt "  {hline 82}"
    di _n as txt "  Model comparison (interaction vs additive cNMA):"
    di as txt "  " %-28s "Model" %12s "log-lik" %8s "tau^2" %9s "I^2(%)" %6s "df"
    di as txt "  {hline 65}"
    di as txt "  " %-28s "cNMA (additive)" ///
              as res %12.4f `ll_cNMA' ///
              as res %8.4f cond(missing(`tau2_cNMA'), ., `tau2_cNMA') ///
              as res %9.1f cond(missing(`I2_cNMA'), ., `I2_cNMA')
    di as txt "  " %-28s "Interaction model" ///
              as res %12.4f `ll_int' ///
              as res %8.4f cond(missing(`tau2_int'), ., `tau2_int') ///
              as res %9.1f cond(missing(`I2_int'), ., `I2_int') ///
              as res %6.0f `n_free'

    if "`lrtest'" != "nolrtest" & !missing(`LR_int') {
        local methlab = cond("`meth'"=="reml","REML (approx.)","ML")
        di as txt "  {hline 65}"
        di as txt "  LR test (`methlab'): " ///
            as res %6.3f `LR_int' as txt "  (chi^2(" as res `n_free' as txt "), p=" ///
            as res %6.4f `p_LR_int' as txt ")"
        if `p_LR_int' < 0.05 {
            di as txt "  * Interaction(s) statistically significant at 5%."
        }
        else {
            di as txt "  * Interaction(s) not statistically significant at 5%."
        }
    }
    di as txt "{hline 78}"
    di as txt "  delta > 0: combination more effective than sum of components"
    di as txt "  delta < 0: combination less effective than sum of components"
    if "`meth'" == "reml" {
        di as txt "  Note: Both models treat treatment effects as fixed and study"
        di as txt "        deviations as random (tau^2).  The LR test is approximate"
        di as txt "        under REML because sNMA and cNMA have different numbers"
        di as txt "        of free treatment-effect parameters; REML partials these"
        di as txt "        out before estimating tau^2, making the likelihoods not"
        di as txt "        strictly comparable.  Use method(ml) for an exact test."
    }
end
