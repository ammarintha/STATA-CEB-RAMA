*! cnma_smdfix_test  --  Test the additivity (component) assumption
*! post-estimation command for cnma_smdfix / cnma_precomputed
*! version 1.28  10dec2026  Ammarin Thakkinstian
*! v1.28: pre-convert hyphens in nonref global; v1.27: fix y_avail inline expr (two-step subinstr); v1.26: hyphen->underscore fix when building _y_/_S_ varnames from comp names

/* ============================================================================
   cnma_smdfix_test  --  Test the additivity (component) assumption

   For cnma / cnma_dicho: reads test statistics from stored e() scalars.
   For cnma_precomputed : runs the test models itself (data still in memory).
   ============================================================================ */
capture program drop cnma_smdfix_test
program define cnma_smdfix_test
    syntax [, INTeract(string) LEVel(cilevel) METhod(string) ]
    if !inlist("`e(cmd)'", "cnma", "cnma_dicho", "cnma_precomputed") error 301

    // ---- method() option: override e(method_test) ----
    // method(fe)   = Q-diff test only (fast; skips ML models)
    // method(ml)   = LR test only
    // method(both) = both tests (default)

    // ---- Save ALL needed e() values before any mvmeta call overwrites them ----
    local meth      `"`e(method_test)'"'
    if "`method'" != "" local meth "`method'"
    local ref       `"`e(reference)'"'
    local comps     `"`e(components)'"'
    local combos    `"`e(combinations)'"'
    local nc_disp   = e(n_comp)
    local n_combos  : word count `combos'

    // Initialise test locals as missing
    local LR_add       .
    local df_LR_add    .
    local p_LR_add     .
    local ll_sNMA      .
    local ll_cNMA      .
    local tau2_sNMA_ml .
    local tau2_cNMA_ml .
    local Q_nma_fe     .
    local df_nma_fe    .
    local Q_cnma_fe    .
    local df_cnma_fe   .
    local Q_add        .
    local df_add       .
    local p_add        .
    local s2_typical   .
    local I2_sNMA      .
    local I2_cNMA      .

    /* ------------------------------------------------------------------ */
    /* cnma_precomputed: run test models here (data & _y_/_S_ still in mem) */
    /* ------------------------------------------------------------------ */
    local _from_precomputed 0
    // Also enter precomputed branch if subcmd is empty but contrasts_file is set
    // (happens after old cnma_interact that did not store subcmd)
    local _subcmd_ok = (inlist("`e(subcmd)'", "precomputed", "interact") | ///
        ("`e(subcmd)'" == "" & `"`e(contrasts_file)'"' != ""))
    if `_subcmd_ok' {
        local _from_precomputed 1

        local y_vars    `"`e(y_vars)'"'
        local bscov_opt `"`e(bscov_opt)'"'
        local obs_comb  `"`e(obs_combos)'"'   // only observed combos
        local cf_path   `"`e(contrasts_file)'"'
        local comps     `"`e(components)'"'
        local nonref    `"`e(nonref_list)'"'
        // cnma_precomputed may not store e(nonref_list); build from comps+obs_comb
        if "`nonref'" == "" {
            foreach c of local comps {
                local nonref "`nonref' `c'"
            }
            foreach c of local obs_comb {
                local nonref "`nonref' `c'"
            }
        }
        local ref       `"`e(reference)'"'

        // ---- Save cnma_precomputed estimates (restore after models run) ----
        local _est_save_ "_cnma_pc_save_"
        capture estimates drop `_est_save_'
        estimates store `_est_save_'

        // ---- Load wide-format data (cnma_precomputed restores user data) ----
        preserve
        if `"`cf_path'"' == "" {
            di as err "No contrasts file found — re-run cnma_precomputed first"
            restore
            exit 498
        }
        capture qui use `"`cf_path'"', clear
        if _rc != 0 {
            di as err "Cannot load contrasts file — re-run cnma_precomputed first"
            restore
            exit 498
        }

        // If y_vars / obs_comb missing (e.g. after old cnma_interact), infer from file
        if `"`y_vars'"' == "" {
            qui ds _y_*
            local y_vars `r(varlist)'  // e.g. _y_FES _y_TMShigh ...
        }
        if `"`obs_comb'"' == "" {
            // First try e(combinations) stored by cnma_interact
            local obs_comb `"`e(combinations)'"'
        }
        if `"`obs_comb'"' == "" {
            // Last resort: keep only y_vars entries that look like combinations
            // (treatment name contains _ after stripping _y_ prefix)
            foreach _v of local y_vars {
                local _c = substr("`_v'", 4, .)
                if strpos("`_c'", "_") > 0 local obs_comb "`obs_comb' `_c'"
            }
        }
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

        // ---- Rebuild additivity constraints ----
        local con_n 0
        local con_nums ""
        foreach combo of local obs_comb {
            // Convert hyphens in combo name to underscores for valid varname
            local vcombo_ml = subinstr("`combo'", "-", "_", .)
            local parts ""
            local tmp "`combo'"
            while length("`tmp'") > 0 {
                local us = strpos("`tmp'", "_")
                if `us' == 0 {
                    local parts `parts' `tmp'
                    local tmp ""
                }
                else {
                    local parts `parts' `=substr("`tmp'", 1, `us'-1)'
                    local tmp = substr("`tmp'", `us'+1, .)
                }
            }
            local con_expr "[_y_`vcombo_ml']_cons"
            foreach part of local parts {
                local vpart_ml = subinstr("`part'", "-", "_", .)
                local con_expr "`con_expr' - [_y_`vpart_ml']_cons"
            }
            local ++con_n
            constraint define `con_n' `con_expr' = 0
            local con_nums "`con_nums' `con_n'"
        }

        local n_comb_lrt : word count `obs_comb'
        local df_LR_add = `n_comb_lrt'

        // ---- LR test via ML (skipped when method(fe)) ----
        if inlist("`meth'", "ml", "both") {
            // Try ml with current bscov_opt; if fails, try restricted options
            foreach _bscov_try in `"`bscov_opt'"' "bscov(exchangeable)" "bscov(diagonal)" {
                capture qui mvmeta _y _S, vars(`y_vars') ml `_bscov_try' ///
                    iterate(50) longparm suppress(uv mm)
                if _rc == 0 {
                    local bscov_opt_used `"`_bscov_try'"'
                    continue, break
                }
            }
            local _rc_mla = _rc
            if `_rc_mla' == 0 {
                local ll_sNMA = e(ll)
                capture {
                    tempname Sg
                    matrix `Sg' = e(Sigma)
                    local tau2_sNMA_ml = `Sg'[1,1]
                }
            }
            capture qui mvmeta _y _S, vars(`y_vars') constraints(`con_nums') ///
                ml `bscov_opt_used' iterate(50) longparm suppress(uv mm)
            local _rc_mlb = _rc
            if `_rc_mlb' == 0 {
                local ll_cNMA = e(ll)
                capture {
                    tempname Sg
                    matrix `Sg' = e(Sigma)
                    local tau2_cNMA_ml = `Sg'[1,1]
                }
            }
            if `ll_sNMA' < . & `ll_cNMA' < . {
                local LR_add   = max(0, 2*(`ll_sNMA'-`ll_cNMA'))
                local p_LR_add = chi2tail(`df_LR_add', `LR_add')
            }
        }

        // ---- Compute I² = tau²/(tau²+s²_typical) ----
        local I2_sNMA = cond(!missing(`tau2_sNMA_ml') & !missing(`s2_typical') & ///
            (`tau2_sNMA_ml' + `s2_typical') > 0, ///
            `tau2_sNMA_ml' / (`tau2_sNMA_ml' + `s2_typical') * 100, .)
        local I2_cNMA = cond(!missing(`tau2_cNMA_ml') & !missing(`s2_typical') & ///
            (`tau2_cNMA_ml' + `s2_typical') > 0, ///
            `tau2_cNMA_ml' / (`tau2_cNMA_ml' + `s2_typical') * 100, .)
        // Pass ll/tau2/I2 to cnma_interact via globals (survive estimates restore)
        global cnma_test_ll_sNMA   = `ll_sNMA'
        global cnma_test_ll_cNMA   = `ll_cNMA'
        global cnma_test_tau2_sNMA = `tau2_sNMA_ml'
        global cnma_test_tau2_cNMA = `tau2_cNMA_ml'
        global cnma_test_I2_sNMA   = `I2_sNMA'
        global cnma_test_I2_cNMA   = `I2_cNMA'

        // ---- Q-difference test via FE (closed-form GLS — fast) ----
        // Only check component _y_* vars — combo vars may have model-predicted
        // (non-missing) values in cnma_precomputed's contrasts file, so using
        // "varlist _y_*" would incorrectly treat them as having direct evidence.
        local y_avail ""
        foreach c of local comps {
            // Convert hyphens to underscores: variable names use underscores
            local _sfx_cv = subinstr("`c'", "-", "_", .)
            local cv "_y_`_sfx_cv'"
            capture confirm variable `cv'
            if _rc == 0 {
                capture qui count if !missing(`cv')
                if _rc == 0 & r(N) > 0 local y_avail `y_avail' `cv'
            }
        }

        // Build FE constraints only for combos with direct evidence
        // Use constraint numbers after ML set to avoid conflicts
        local con_n_fe = `con_n'
        local con_nums_fe ""
        local df_fe_add 0
        foreach combo of local obs_comb {
            // Convert hyphens in combo name to underscores for valid varname
            local _vcombo_fe = subinstr("`combo'", "-", "_", .)
            local _cv "_y_`_vcombo_fe'"
            local _in_av : list _cv in y_avail
            if `_in_av' {
                local _parts ""
                local _tmp "`combo'"
                while length("`_tmp'") > 0 {
                    local _us = strpos("`_tmp'", "_")
                    if `_us' == 0 {
                        local _parts `_parts' `_tmp'
                        local _tmp ""
                    }
                    else {
                        local _parts `_parts' `=substr("`_tmp'", 1, `_us'-1)'
                        local _tmp = substr("`_tmp'", `_us'+1, .)
                    }
                }
                local _con_expr "[_y_`_vcombo_fe']_cons"
                foreach _part of local _parts {
                    local _vpart_fe = subinstr("`_part'", "-", "_", .)
                    local _con_expr "`_con_expr' - [_y_`_vpart_fe']_cons"
                }
                local ++con_n_fe
                constraint define `con_n_fe' `_con_expr' = 0
                local con_nums_fe "`con_nums_fe' `con_n_fe'"
                local ++df_fe_add
            }
        }
        local df_add = `df_fe_add'

        if "`y_avail'" != "" {
            capture qui mvmeta _y _S, vars(`y_avail') fixed
            local _rc_fea = _rc
            if `_rc_fea' == 0 {
                local Q_nma_fe  = e(Q)
                local df_nma_fe = e(df_Q)
            }
            if `_rc_fea' == 0 & `df_fe_add' > 0 {
                capture qui mvmeta _y _S, vars(`y_avail') ///
                    constraints(`con_nums_fe') fixed longparm
                local _rc_feb = _rc
                if `_rc_feb' == 0 {
                    local Q_cnma_fe  = e(Q)
                    local df_cnma_fe = e(df_Q)
                }
            }
            else if `_rc_fea' == 0 & `df_fe_add' == 0 {
                local Q_cnma_fe  = `Q_nma_fe'
                local df_cnma_fe = `df_nma_fe'
            }
        }
        if `Q_nma_fe' < . & `Q_cnma_fe' < . & `df_add' > 0 {
            local Q_add = max(0, `Q_cnma_fe'-`Q_nma_fe')
            local p_add = chi2tail(`df_add', `Q_add')
        }

        if "`con_nums_fe'" != "" capture constraint drop `con_nums_fe'
        capture constraint drop `con_nums'
        restore   // restore user's original data

        // ---- Restore cnma_precomputed e() so post-est commands work ----
        capture estimates restore `_est_save_'
        capture estimates drop `_est_save_'
        // Persist ll/tau2 so cnma_interact can read them from e()
        capture ereturn scalar ll_sNMA   = `ll_sNMA'
        capture ereturn scalar ll_cNMA   = `ll_cNMA'
        capture ereturn scalar tau2_sNMA = `tau2_sNMA_ml'
        capture ereturn scalar tau2_cNMA = `tau2_cNMA_ml'
    }

    /* ------------------------------------------------------------------ */
    /* cnma / cnma_dicho: read test statistics from stored e() scalars     */
    /* ------------------------------------------------------------------ */
    else {
        local LR_add       = e(LR_add)
        local df_LR_add    = e(df_LR_add)
        local p_LR_add     = e(p_LR_add)
        local ll_sNMA      = e(ll_sNMA)
        local ll_cNMA      = e(ll_cNMA)
        local tau2_sNMA_ml = e(tau2_sNMA)
        local tau2_cNMA_ml = e(tau2_cNMA)
        local I2_sNMA      = e(I2_sNMA)
        local I2_cNMA      = e(I2_cNMA)
        local Q_nma_fe     = e(Q_nma_fe)
        local df_nma_fe    = e(df_nma_fe)
        local Q_cnma_fe    = e(Q_cnma_fe)
        local df_cnma_fe   = e(df_cnma_fe)
        local Q_add        = e(Q_add)
        local df_add       = e(df_add)
        local p_add        = e(p_add)
    }

    /* ------------------------------------------------------------------ */
    /* Display                                                              */
    /* ------------------------------------------------------------------ */
    di _n as txt "{hline 78}"

    /* -- LR test (reml / ml / both) ---------------------------------------- */
    if inlist("`meth'", "reml", "ml", "both") {

        if missing(`LR_add') {
            if "`meth'" == "both" {
                di as txt "  (LR test not available — ML did not converge)"
            }
            else {
                di as err "LR test statistics not available. Re-run cnma_smdfix."
                exit 498
            }
        }
        else {
            local methlab = upper("`meth'")
            if "`meth'" == "reml" {
                local note "(note: approximate under REML — use method(ml) for an exact test)"
            }
            else {
                local note ""
            }

            di as txt " Test additive assumption H0: sNMA = cNMA"
            di as txt "{hline 78}"
            di as txt "  Reference  : " as res "`ref'"
            di as txt "  Components : " as res "`comps'"
            di as txt "  Combos     : " as res "`combos'"
            di as txt "{hline 78}"
            di as txt "  " %-28s "Model" %12s "log-lik" %8s "tau^2" %9s "I^2(%)" %6s "df" %10s "p-value"
            di as txt "  {hline 77}"
            di as txt "  " %-28s "sNMA (unconstrained)" ///
                      as res %12.4f `ll_sNMA' ///
                      as res %8.4f cond(missing(`tau2_sNMA_ml'), ., `tau2_sNMA_ml') ///
                      as res %9.1f cond(missing(`I2_sNMA'), ., `I2_sNMA') ///
                      as res %6.0f `nc_disp' + `n_combos'
            di as txt "  " %-28s "cNMA (additive)" ///
                      as res %12.4f `ll_cNMA' ///
                      as res %8.4f cond(missing(`tau2_cNMA_ml'), ., `tau2_cNMA_ml') ///
                      as res %9.1f cond(missing(`I2_cNMA'), ., `I2_cNMA') ///
                      as res %6.0f `nc_disp'
            di as txt "  {hline 77}"
            di as txt "  " %-28s "LR test (additivity)" ///
                      as res %12.3f `LR_add' ///
                      as txt %8s "--" ///
                      as txt %9s "--" ///
                      as res %6.0f `df_LR_add' ///
                      as res %10.4f `p_LR_add'
            di as txt "{hline 78}"
        }
    }

    /* -- FE-GLS Q-difference ----------------------------------------------- */
    if !inlist("`meth'", "reml", "ml") | "`meth'" == "both" {

        if !missing(`df_add') & `df_add' == 0 {
            if "`meth'" == "both" {
                di as txt "  (FE-GLS Q test: no combination treatments with direct data)"
            }
        }
        else if missing(`Q_nma_fe') {
            if "`meth'" == "both" {
                di as txt "  (FE-GLS Q test not available)"
            }
            else {
                di as err "FE-GLS Q statistics not available. Re-run cnma_smdfix with method(fegls)."
                exit 498
            }
        }
        else {
            if "`meth'" == "both" di _n as txt "{hline 78}"
            di as txt " Test additive assumption H0: sNMA = cNMA"
            di as txt "{hline 78}"
            di as txt "  Reference  : " as res "`ref'"
            di as txt "  Components : " as res "`comps'"
            di as txt "  Combos     : " as res "`combos'"
            di as txt "{hline 78}"
            di as txt "  " %-30s "Model" %10s "Q" %6s "df" %12s "p-value"
            di as txt "  {hline 62}"
            di as txt "  " %-30s "NMA (unconstrained FE)" ///
                      as res %10.3f `Q_nma_fe'  as res %6.0f `df_nma_fe'
            di as txt "  " %-30s "cNMA (additive FE)" ///
                      as res %10.3f `Q_cnma_fe' as res %6.0f `df_cnma_fe'
            di as txt "  {hline 62}"
            di as txt "  " %-30s "Difference (additivity test)" ///
                      as res %10.3f `Q_add'  as res %6.0f `df_add' ///
                      as res %12.4f `p_add'
            di as txt "{hline 78}"
        }
    }

    /* -- optional: test specified interactions --------------------------------- */
    if `"`interact'"' != "" {
        di _n
        if "`level'" == "" local level = c(level)
        // For cnma_precomputed: pass values via globals to cnma_smdfix_interact
        if "`_from_precomputed'" == "1" {
            global cnma_pci_combos  "`obs_comb'"
            global cnma_pci_comps   "`comps'"
            // Convert hyphens->underscores so cnma_smdfix_interact gets valid varname stems
            local _nonref_safe = subinstr("`nonref'", "-", "_", .)
            global cnma_pci_nonref  "`_nonref_safe'"
            global cnma_pci_ref     "`ref'"
            global cnma_pci_cf      "`cf_path'"
            global cnma_pci_meth    "ml"
            global cnma_pci_ll_cNMA  = `ll_cNMA'
            global cnma_pci_bscov    "`bscov_opt'"
            global cnma_pci_tau2cNMA = `tau2_cNMA_ml'
            global cnma_pci_I2cNMA   = `I2_cNMA'
        }
        capture program drop cnma_smdfix_interact
        cnma_smdfix_interact `interact', level(`level')
        // Clean up globals in case cnma_smdfix_interact didn't
        capture macro drop cnma_pci_combos cnma_pci_comps cnma_pci_nonref
        capture macro drop cnma_pci_ref cnma_pci_cf cnma_pci_meth
        capture macro drop cnma_pci_ll_cNMA cnma_pci_bscov cnma_pci_tau2cNMA cnma_pci_I2cNMA
    }

    di as txt "{hline 78}"
end
