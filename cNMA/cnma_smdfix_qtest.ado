*! cnma_smdfix_qtest v1.3 — post-estimation Cochran Q tests for heterogeneity/consistency
*! version 1.3  21nov2026  Ammarin Thakkinstian
*! Strategy: run sNMA fixed to get e(Q); if mvmeta doesn't return e(Q), fall back
*!   to y'Wy - b'V-1b formula.  Derive cNMA and interaction Q values via Wald tests.
*! Options: interact(combo_list|all)
program define cnma_smdfix_qtest
    syntax [, INTeract(string asis) ]
    if "`e(cmd)'" != "cnma" error 301

    local nonref    `"`e(nonref_list)'"'
    local allcombos `"`e(combinations)'"'
    local cf        `"`e(contrasts_file)'"'
    local ref       `"`e(reference)'"'
    local comps     `"`e(components)'"'

    // ---- Build y_vars and position lookup (position = column in e(b)) ----
    local y_vars ""
    local k = 0
    foreach nr of local nonref {
        local ++k
        local y_vars "`y_vars' _y_`nr'"
        local ypos_`nr' = `k'
    }
    local n_nonref = `k'
    local n_combos : word count `allcombos'

    // ---- Validate interact() option ----
    local free_list ""
    if `"`interact'"' != "" {
        if lower(`"`interact'"') == "all" {
            local free_list "`allcombos'"
        }
        else {
            foreach cb of local interact {
                local found 0
                foreach ac of local allcombos {
                    if "`ac'" == "`cb'" local found 1
                }
                if !`found' {
                    di as err "Combination '`cb'' not found in e(combinations): `allcombos'"
                    exit 198
                }
                local free_list "`free_list' `cb'"
            }
        }
        if `"`free_list'"' == "" {
            di as err "No combinations available to free for interact()."
            exit 198
        }
    }
    local n_free : word count `free_list'

    if `"`cf'"' == "" | !fileexists(`"`cf'"') {
        di as err "Augmented contrast dataset not found. Re-run cnma_smdfix."
        exit 498
    }

    // ============================================================
    // 1. Run sNMA fixed (no longparm) — returns e(Q) and e(df_Q)
    // ============================================================
    preserve
    qui use `"`cf'"', clear
    capture drop __*

    qui mvmeta _y _S, vars(`y_vars') fixed

    local Q_sNMA  = e(Q)
    local df_sNMA = e(Q_df)
    if missing(`df_sNMA') capture local df_sNMA = e(Qdf)
    if missing(`df_sNMA') capture local df_sNMA = e(df_Q)

    // Save sNMA betas and covariance for Wald computations and Q fallback
    tempname b_sNMA V_sNMA
    matrix `b_sNMA' = e(b)
    matrix `V_sNMA' = e(V)

    // Fall back: compute Q = y'Wy - b'V-1b when mvmeta doesn't return e(Q)
    if missing(`Q_sNMA') | missing(`df_sNMA') {
        local yWy = 0
        local n_obs_total = 0
        tempname yi_v Si_v Wi_v qi_v bVb

        forvalues i = 1/`=_N' {
            local obs_vars ""
            local kobs = 0
            foreach yv of local y_vars {
                local tmp = `yv'[`i']
                if !missing(`tmp') {
                    local ++kobs
                    local obs_vars "`obs_vars' `yv'"
                }
            }
            if `kobs' == 0 continue
            local n_obs_total = `n_obs_total' + `kobs'

            matrix `yi_v' = J(1, `kobs', 0)
            matrix `Si_v' = J(`kobs', `kobs', 0)

            local r = 0
            foreach yv1 of local obs_vars {
                local ++r
                matrix `yi_v'[1, `r'] = `yv1'[`i']
                local t1 = substr("`yv1'", 4, .)
                local c2 = 0
                foreach yv2 of local obs_vars {
                    local ++c2
                    local t2 = substr("`yv2'", 4, .)
                    local sname "_S_`t1'_`t2'"
                    local sv = .
                    capture local sv = `sname'[`i']
                    if _rc | missing(`sv') {
                        local sname "_S_`t2'_`t1'"
                        capture local sv = `sname'[`i']
                        if _rc  local sv = 0
                        if missing(`sv') local sv = 0
                    }
                    matrix `Si_v'[`r', `c2'] = `sv'
                }
            }

            matrix `Si_v' = 0.5 * (`Si_v' + `Si_v'')   // force exact symmetry
            matrix `Wi_v' = syminv(`Si_v')
            matrix `qi_v' = `yi_v' * `Wi_v' * `yi_v''
            local yWy = `yWy' + `qi_v'[1,1]
        }

        matrix `bVb' = `b_sNMA' * syminv(`V_sNMA') * `b_sNMA''
        local Q_sNMA  = max(0, `yWy' - `bVb'[1,1])
        if missing(`df_sNMA') local df_sNMA = `n_obs_total' - `n_nonref'
    }

    local p_sNMA  = chi2tail(`df_sNMA', `Q_sNMA')
    local I2_sNMA = max(0, (`Q_sNMA' - `df_sNMA') / `Q_sNMA') * 100

    restore

    // ============================================================
    // 2. Wald test for ALL additivity constraints → Q_add, Q_cNMA
    //    For fixed-effects normal models: LRT = Wald (exactly).
    //    Q_cNMA = Q_sNMA + W_all;  df_cNMA = df_sNMA + n_combos
    // ============================================================
    local Q_add = 0

    if `n_combos' > 0 {
        tempname Cmat_all c_all CVC_all W_all
        matrix `Cmat_all' = J(`n_combos', `n_nonref', 0)

        local row_c = 0
        foreach combo of local allcombos {
            local ++row_c
            // +1 for the combo column
            matrix `Cmat_all'[`row_c', `ypos_`combo''] = 1
            // -1 for each component part
            local t2 "`combo'"
            while length("`t2'") > 0 {
                local us = strpos("`t2'", "_")
                if `us'==0 {
                    local part "`t2'"
                    local t2 ""
                }
                else {
                    local part `=substr("`t2'",1,`us'-1)'
                    local t2=substr("`t2'",`us'+1,.)
                }
                matrix `Cmat_all'[`row_c', `ypos_`part''] = -1
            }
        }

        matrix `c_all'   = `Cmat_all' * `b_sNMA''
        matrix `CVC_all' = `Cmat_all' * `V_sNMA' * `Cmat_all''
        matrix `W_all'   = `c_all'' * syminv(`CVC_all') * `c_all'
        local Q_add = `W_all'[1,1]
    }

    local df_add  = `n_combos'
    local p_add   = chi2tail(`df_add', `Q_add')
    local Q_cNMA  = `Q_sNMA' + `Q_add'
    local df_cNMA = `df_sNMA' + `df_add'
    local p_cNMA  = chi2tail(`df_cNMA', `Q_cNMA')
    local I2_cNMA = max(0, (`Q_cNMA' - `df_cNMA') / `Q_cNMA') * 100

    // ============================================================
    // 3. Interaction model (optional)
    //    Wald for REMAINING constraints → Q_int = Q_sNMA + W_remaining
    //    Q_intdiff = Q_cNMA - Q_int = W_all - W_remaining
    // ============================================================
    local Q_int      = .
    local df_int     = .
    local p_int      = .
    local I2_int     = .
    local Q_intdiff  = .
    local df_intdiff = .
    local p_intdiff  = .

    if `"`free_list'"' != "" {
        local n_remaining = `n_combos' - `n_free'
        local W_remaining = 0

        if `n_remaining' > 0 {
            tempname Cmat_rem c_rem CVC_rem W_rem
            matrix `Cmat_rem' = J(`n_remaining', `n_nonref', 0)

            local row_r = 0
            foreach combo of local allcombos {
                // skip freed combos
                local is_free 0
                foreach fc of local free_list {
                    if "`fc'" == "`combo'" local is_free 1
                }
                if `is_free' continue

                local ++row_r
                matrix `Cmat_rem'[`row_r', `ypos_`combo''] = 1

                local t2 "`combo'"
                while length("`t2'") > 0 {
                    local us = strpos("`t2'", "_")
                    if `us'==0 {
                        local part "`t2'"
                        local t2 ""
                    }
                    else {
                        local part `=substr("`t2'",1,`us'-1)'
                        local t2=substr("`t2'",`us'+1,.)
                    }
                    matrix `Cmat_rem'[`row_r', `ypos_`part''] = -1
                }
            }

            matrix `c_rem'   = `Cmat_rem' * `b_sNMA''
            matrix `CVC_rem' = `Cmat_rem' * `V_sNMA' * `Cmat_rem''
            matrix `W_rem'   = `c_rem'' * syminv(`CVC_rem') * `c_rem'
            local W_remaining = `W_rem'[1,1]
        }

        local Q_int      = `Q_sNMA' + `W_remaining'
        local df_int     = `df_sNMA' + `n_remaining'
        local p_int      = chi2tail(`df_int', `Q_int')
        local I2_int     = max(0, (`Q_int' - `df_int') / `Q_int') * 100

        local Q_intdiff  = `Q_cNMA' - `Q_int'
        local df_intdiff = `n_free'
        local p_intdiff  = chi2tail(`df_intdiff', `Q_intdiff')
    }

    // ============================================================
    // Display
    // ============================================================
    di _n as txt "{hline 78}"
    di as txt " Cochran Q Tests for Heterogeneity and Consistency"
    di as txt "{hline 78}"
    di as txt "  Reference : " as res "`ref'"
    di as txt "  Components: " as res "`comps'"
    if `"`free_list'"' != "" {
        di as txt "  Freed combo(s): " as res "`free_list'"
    }
    di as txt "{hline 78}"
    di as txt "  " %-32s "Model" %8s "Q" %5s "df" %10s "p-value" %10s "I^2 (%)"
    di as txt "  {hline 67}"
    di as txt "  " %-32s "sNMA (unconstrained)" ///
              as res %8.3f `Q_sNMA' %5.0f `df_sNMA' %10.4f `p_sNMA' %10.1f `I2_sNMA'
    di as txt "  " %-32s "cNMA (additive)" ///
              as res %8.3f `Q_cNMA' %5.0f `df_cNMA' %10.4f `p_cNMA' %10.1f `I2_cNMA'
    if `"`free_list'"' != "" {
        di as txt "  " %-32s "Interaction (freed combos)" ///
                  as res %8.3f `Q_int' %5.0f `df_int' %10.4f `p_int' %10.1f `I2_int'
    }
    di as txt "  {hline 67}"
    di as txt "  " %-32s "Additivity (cNMA - sNMA)" ///
              as res %8.3f `Q_add' %5.0f `df_add' %10.4f `p_add'
    if `"`free_list'"' != "" {
        di as txt "  " %-32s "Interaction (cNMA - freed)" ///
                  as res %8.3f `Q_intdiff' %5.0f `df_intdiff' %10.4f `p_intdiff'
    }
    di as txt "{hline 78}"
    di as txt "  Notes:"
    di as txt "    Q  = Cochran's Q (fixed effects); tests H0: no heterogeneity/inconsistency"
    di as txt "    df = number of independent contrasts minus free parameters"
    di as txt "    I^2 = max(0, (Q - df) / Q) * 100%  (Higgins & Thompson 2002)"
    di as txt "    Q captures both between-study heterogeneity and inconsistency together."
    di as txt "    sNMA: all treatments estimated freely (components + combinations)"
    di as txt "    cNMA: combination effects constrained = sum of component effects"
    di as txt "    Additivity row: Wald test for additivity constraints"
    di as txt "                    (df = number of combination treatments)."
    if `"`free_list'"' != "" {
        di as txt "    Interaction row: tests non-additivity for the freed combo(s)"
        di as txt "                     (df = number of freed combinations)."
    }
    di as txt "{hline 78}"
end
