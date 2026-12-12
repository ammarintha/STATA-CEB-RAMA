*! cnma_smdfix_rank v1.3 — P-score + SUCRA ranking after cnma_smdfix / cnma_precomputed
*! version 1.3  02dec2026  Ammarin Thakkinstian
*! Matches cnma_rank structure: P-score, SUCRA (simulation), mean rank, graph.
*! Observed combos always shown automatically.
*! combo(name1 name2)   adds ONE unobserved combination name1+name2.
*! combo(a b | c d)     adds multiple unobserved combos (pipe-separated).
*! combo(all)           auto-generates all pairwise unobserved combinations.
*! reps(#)              number of MVN simulation draws for SUCRA (default 200).
*! seed(#)              random-number seed for reproducibility (default -1 = no set).
*! higherisbetter / lowerisbetter   direction (default: higher = better).
*! noSUCRA              skip SUCRA computation and bar chart.
*! noGraph              skip bar chart only (SUCRA still displayed).
*! savegraph(filename)  save bar chart to file.
*! name(graphname)      name the graph window.

program define cnma_smdfix_rank, rclass
    syntax [, Reps(integer 200) BEtter(string) SAVEgraph(string) ///
              name(string asis) noSUCRA noGraph SEed(integer -1) ///
              COMBO(string asis) HIGHERisbetter LOWERisbetter ]
    if !inlist("`e(cmd)'", "cnma", "cnma_precomputed") error 301

    // ── Direction ──────────────────────────────────────────────────────────
    if "`higherisbetter'" != "" & "`lowerisbetter'" != "" {
        di as err "Specify higherisbetter or lowerisbetter, not both."
        exit 198
    }
    if "`better'" == "" {
        local better = cond("`lowerisbetter'" != "", "small", "large")
    }
    if !inlist("`better'", "large", "small") {
        di as err "better() must be 'large' or 'small'"
        exit 198
    }

    if `seed' >= 0 set seed `seed'

    local comps  `"`e(components)'"'
    local combos `"`e(combinations)'"'
    local ref    `"`e(reference)'"'

    tempname bmat Vmat
    matrix `bmat' = e(b)
    matrix `Vmat' = e(V)
    local cnames : colnames `bmat'
    local nc = colsof(`bmat')

    // ── Filter e(b) to pure components only ───────────────────────────────
    // Always run unconditionally — no e(cmd) check needed.
    // For regular cnma this is a no-op (all columns match e(components)).
    // For cnma_precomputed it removes combinations + tau + rho that
    // mvmeta stores alongside the component fixed effects in e(b).
    local cnames_ok ""
    local idx_ok   ""
    local c 0
    foreach cn of local cnames {
        local ++c
        local is_comp 0
        foreach comp of local comps {
            if "`cn'" == "`comp'" local is_comp 1
        }
        if `is_comp' {
            local cnames_ok "`cnames_ok' `cn'"
            local idx_ok   "`idx_ok' `c'"
        }
    }
    local nc_ok : word count `cnames_ok'
    if `nc_ok' > 0 & `nc_ok' < `nc' {
        tempname bmat2 Vmat2
        mata: st_matrix("`bmat2'", st_matrix("`bmat'")[1, strtoreal(tokens("`idx_ok'"))])
        mata: st_matrix("`Vmat2'", st_matrix("`Vmat'")[strtoreal(tokens("`idx_ok'")), strtoreal(tokens("`idx_ok'"))])
        matrix `bmat' = `bmat2'
        matrix `Vmat' = `Vmat2'
        local cnames "`cnames_ok'"
        local nc = `nc_ok'
    }

    // ── Parse combo() option ───────────────────────────────────────────────
    local nuc = 0

    if `"`combo'"' != "" {

        // combo(all): auto-generate all pairwise unobserved combinations
        if lower(`"`combo'"') == "all" {
            forvalues i = 1/`nc' {
                local ci : word `i' of `cnames'
                forvalues j = `=`i'+1'/`nc' {
                    local cj : word `j' of `cnames'
                    local cand1 "`ci'_`cj'"
                    local cand2 "`cj'_`ci'"
                    local is_obs 0
                    foreach ob of local combos {
                        if "`ob'" == "`cand1'" | "`ob'" == "`cand2'" local is_obs 1
                    }
                    if !`is_obs' {
                        local ++nuc
                        local ucname`nuc'  "`ci'_`cj'"
                        local uclabel`nuc' "`ci' + `cj'"
                    }
                }
            }
            if `nuc' == 0 {
                di as txt "combo(all): all pairwise combinations are already observed."
            }
        }

        // combo(a b | c d ...): pipe-separated list of unobserved combos
        else {
            local remaining `"`combo'"'
            local done = 0
            while !`done' {
                local pipe_pos = strpos(`"`remaining'"', "|")
                if `pipe_pos' > 0 {
                    local thiscombo = strtrim(substr(`"`remaining'"', 1, `pipe_pos' - 1))
                    local remaining = strtrim(substr(`"`remaining'"', `pipe_pos' + 1, .))
                }
                else {
                    local thiscombo = strtrim(`"`remaining'"')
                    local remaining ""
                    local done = 1
                }
                if strtrim(`"`thiscombo'"') != "" {
                    foreach tok of local thiscombo {
                        local found = 0
                        foreach comp of local cnames {
                            if "`comp'" == "`tok'" local found = 1
                        }
                        if !`found' {
                            di as err "combo(): component '`tok'' not found in e(components)"
                            di as err "  Known components: `cnames'"
                            exit 198
                        }
                    }
                    local ++nuc
                    local ucname`nuc'  = subinstr(strtrim(`"`thiscombo'"'), " ", "_", .)
                    local uclabel`nuc' = subinstr(strtrim(`"`thiscombo'"'), " ", " + ", .)
                }
            }
        }
    }

    // ── Build combined combo list (observed + unobserved) ─────────────────
    local all_combos "`combos'"
    forvalues i = 1/`nuc' {
        local all_combos "`all_combos' `ucname`i''"
    }
    local all_combos = strtrim("`all_combos'")
    local ncombo_obs : word count `combos'
    local ncombo_all : word count `all_combos'
    local n_all2 = 1 + `nc' + `ncombo_all'

    // ── Build combo indicator matrix via Mata ─────────────────────────────
    tempname combo_Z
    if `ncombo_all' > 0 {
        local combo_str ""
        foreach combo of local all_combos {
            local combo_str "`combo_str'|`combo'"
        }
        local comp_str ""
        foreach cn of local cnames {
            local comp_str "`comp_str'|`cn'"
        }
        mata: _cnmasmd_buildZ("`combo_str'", "`comp_str'", `ncombo_all', `nc', "`combo_Z'")
    }

    // ── Compute P-scores, SUCRA, mean rank via Mata ───────────────────────
    tempname rank_mat
    local nosucra_flag = cond("`sucra'" == "nosucra", 1, 0)
    if `ncombo_all' > 0 {
        mata: _cnmasmd_rank("`bmat'", "`Vmat'", "`combo_Z'", `reps', "`better'", `nosucra_flag', "`rank_mat'")
    }
    else {
        mata: _cnmasmd_rank("`bmat'", "`Vmat'", "", `reps', "`better'", `nosucra_flag', "`rank_mat'")
    }

    // ── Display ───────────────────────────────────────────────────────────
    local sucra_lbl = cond(`nosucra_flag', "P-score", "SUCRA")
    di _n as txt "{hline 78}"
    di as txt " Treatment Rankings  (Component Network Meta-Analysis, SMD)"
    if `nuc' > 0 {
        di as txt " [includes `nuc' unobserved combination(s), predicted from additive model]"
    }
    di as txt "{hline 78}"
    di as txt "  Reference  : " as res "`ref'"
    di as txt "  Direction  : better = " as res "`better'" as txt " values"
    if !`nosucra_flag' {
        local seedlbl = cond(`seed' >= 0, "  seed = `seed'", "")
        di as txt "  SUCRA reps : " as res `reps' as txt "`seedlbl'"
    }
    di as txt "{hline 78}"
    di as txt "  " %-24s "Treatment" %10s "P-score" %10s "`sucra_lbl'" %10s "Mean rank"
    di as txt "  {hline 57}"

    // Reference
    di as txt "  " %-24s "`ref' (ref)" ///
              as res %10.4f `rank_mat'[1,1] ///
              as res %10.4f `rank_mat'[1,2] ///
              as res %10.2f `rank_mat'[1,3]

    // Components
    di as txt "  {hline 57}"
    di as txt "  Components:"
    forvalues i = 1/`nc' {
        local comp : word `i' of `cnames'
        di as txt "  " %-24s "`comp'" ///
                  as res %10.4f `rank_mat'[`i'+1, 1] ///
                  as res %10.4f `rank_mat'[`i'+1, 2] ///
                  as res %10.2f `rank_mat'[`i'+1, 3]
    }

    // Observed combos
    if `ncombo_obs' > 0 {
        di as txt "  {hline 57}"
        di as txt "  Combinations (additive, observed):"
        local ki = 0
        foreach combo of local combos {
            local ++ki
            local clabel = subinstr("`combo'", "_", " + ", .)
            local r = `nc' + 1 + `ki'
            di as txt "  " %-24s "`clabel'" ///
                      as res %10.4f `rank_mat'[`r', 1] ///
                      as res %10.4f `rank_mat'[`r', 2] ///
                      as res %10.2f `rank_mat'[`r', 3]
        }
    }

    // Unobserved combos
    if `nuc' > 0 {
        di as txt "  {hline 57}"
        di as txt "  Combinations (additive, unobserved*):"
        forvalues i = 1/`nuc' {
            local r = `nc' + 1 + `ncombo_obs' + `i'
            di as txt "  " %-24s "`uclabel`i''" ///
                      as res %10.4f `rank_mat'[`r', 1] ///
                      as res %10.4f `rank_mat'[`r', 2] ///
                      as res %10.2f `rank_mat'[`r', 3]
        }
    }

    di as txt "  {hline 57}"
    di as txt "{hline 78}"
    di as txt "  P-score: mean Pr(treatment i is better than a randomly chosen comparator)"
    if !`nosucra_flag' {
        di as txt "  SUCRA  : Surface Under Cumulative RAnking curve (simulation, `reps' reps)"
    }
    di as txt "  Combination effects = sum of component effects (additive model)"
    if `nuc' > 0 {
        di as txt "  * Unobserved combination: effect predicted from additive model"
        di as txt "    Use combo(a b | c d) to specify, or combo(all) for all pairwise unobserved"
    }
    di as txt "{hline 78}"

    // ── SUCRA bar chart ───────────────────────────────────────────────────
    if "`graph'" != "nograph" & !`nosucra_flag' {
        preserve
        clear
        qui set obs `n_all2'
        qui gen str40 trt     = ""
        qui gen double sucra_v = .

        qui replace trt     = "`ref'"          in 1
        qui replace sucra_v = `rank_mat'[1, 2] in 1

        forvalues i = 1/`nc' {
            local comp : word `i' of `cnames'
            qui replace trt     = "`comp'"              in `=`i'+1'
            qui replace sucra_v = `rank_mat'[`i'+1, 2]  in `=`i'+1'
        }

        if `ncombo_obs' > 0 {
            local ki = 0
            foreach combo of local combos {
                local ++ki
                local clabel2 = subinstr("`combo'", "_", "+", .)
                local r = `nc' + 1 + `ki'
                qui replace trt     = "`clabel2'"         in `r'
                qui replace sucra_v = `rank_mat'[`r', 2]  in `r'
            }
        }

        if `nuc' > 0 {
            forvalues i = 1/`nuc' {
                local r = `nc' + 1 + `ncombo_obs' + `i'
                local clabel2 = subinstr("`ucname`i''", "_", "+", .)
                qui replace trt     = "`clabel2'*"        in `r'
                qui replace sucra_v = `rank_mat'[`r', 2]  in `r'
            }
        }

        gsort -sucra_v

        local grname ""
        if `"`name'"' != "" local grname `"name(`name')"'

        local note_str ""
        if `nuc' > 0 {
            local note_str `"note("* Unobserved combination (additive model)", size(vsmall))"'
        }

        graph hbar sucra_v, ///
            over(trt, sort(sucra_v) descending label(angle(0))) ///
            ytitle("SUCRA") ///
            title("SUCRA Rankings (SMD)", size(medium)) ///
            bar(1, fcolor(navy%70) lcolor(navy)) ///
            yline(0.5, lcolor(gs8) lpattern(dash)) ///
            scheme(s1color) `grname' `note_str'

        if `"`savegraph'"' != "" graph save `"`savegraph'"', replace

        restore
    }

    // ── Return values ─────────────────────────────────────────────────────
    return scalar n_treat = `n_all2'
    return local  better  = "`better'"
    return local  ref     = "`ref'"
end


/* ============================================================
   Mata: _cnmasmd_buildZ
   Build combo indicator matrix Z (ncombo × nc).
   Named _cnmasmd_* to avoid conflicts with cnma_rank Mata functions.
   combo_str: combos separated by "|", each combo's parts separated by "_"
   comp_str:  component names separated by "|"
   ============================================================ */
mata:
void _cnmasmd_buildZ(string scalar combo_str,
                     string scalar comp_str,
                     real scalar   ncombo,
                     real scalar   nc,
                     string scalar out_name)
{
    combos = tokens(combo_str, "|")
    combos = select(combos, combos :!= "|" :& combos :!= "")
    comps  = tokens(comp_str,  "|")
    comps  = select(comps,  comps  :!= "|" :& comps  :!= "")

    Z = J(ncombo, nc, 0)
    for (k = 1; k <= ncombo; k++) {
        parts = tokens(combos[k], "_")
        parts = select(parts, parts :!= "_" :& parts :!= "")
        for (p = 1; p <= cols(parts); p++) {
            for (j = 1; j <= nc; j++) {
                if (parts[p] == comps[j]) Z[k, j] = 1
            }
        }
    }
    st_matrix(out_name, Z)
}
end


/* ============================================================
   Mata: _cnmasmd_rank
   Compute P-score (closed form) + SUCRA (MVN simulation) + mean rank.

   Arguments:
     bmat_name    — Stata matrix e(b), 1 × nc (component estimates vs ref)
     Vmat_name    — Stata matrix e(V), nc × nc (covariance of components)
     Zcombo_name  — combo indicator matrix (ncombo × nc), or "" if none
     reps         — MVN simulation draws for SUCRA
     direction    — "large" (higher = better) or "small" (lower = better)
     nosucra      — 1: skip simulation, copy P-score into SUCRA column
     out_name     — output matrix (n_all × 3): pscore | sucra | mean_rnk
   ============================================================ */
mata:
void _cnmasmd_rank(string scalar bmat_name,
                   string scalar Vmat_name,
                   string scalar Zcombo_name,
                   real scalar   reps,
                   string scalar direction,
                   real scalar   nosucra,
                   string scalar out_name)
{
    b    = st_matrix(bmat_name)      // 1 × nc
    V    = st_matrix(Vmat_name)      // nc × nc
    nc   = cols(b)

    real scalar sign
    if (direction == "large") sign =  1
    else                      sign = -1

    ncombo  = 0
    Z_combo = J(0, nc, 0)
    if (Zcombo_name != "") {
        Z_combo = st_matrix(Zcombo_name)
        ncombo  = rows(Z_combo)
    }

    n_all = 1 + nc + ncombo

    // mu_full: 1 × n_all  (ref = 0, components = b, combos = Z*b')
    if (ncombo == 0) {
        mu_full = (0, b)
    }
    else {
        mu_full = (0, b, (Z_combo * b')')
    }

    // V_full: n_all × n_all  (block structure via delta method)
    if (ncombo == 0) {
        V_full = (J(1, n_all, 0)) \ (J(nc, 1, 0), V)
    }
    else {
        ZV     = Z_combo * V
        V_full = (J(1, n_all, 0)) \
                 (J(nc, 1, 0),     V,              ZV') \
                 (J(ncombo, 1, 0), ZV, ZV * Z_combo')
    }
    V_full = makesymmetric(V_full)

    // -----------------------------------------------------------------
    // P-scores (closed form)
    //   P_i = 1/(T-1) * sum_{j!=i} Phi( sign*(mu_i - mu_j) / SE_ij )
    //   SE_ij = sqrt( Var(mu_i) + Var(mu_j) - 2*Cov(mu_i,mu_j) )
    // -----------------------------------------------------------------
    mu_col  = mu_full'                              // n_all × 1
    Vd      = diagonal(V_full)                      // n_all × 1
    ones    = J(n_all, 1, 1)

    D       = sign :* (mu_col * ones' - ones * mu_full)   // D[i,j] = sign*(mu_i - mu_j)
    Vd_mat  = Vd * ones'                                   // [i,j] = Vd[i]
    Var_m   = Vd_mat + Vd_mat' - 2 :* V_full
    Var_m   = Var_m :* (Var_m :> 0)                       // floor numerical noise
    SE_m    = sqrt(Var_m :+ 1e-12)

    Phi_m   = normal(D :/ SE_m)
    for (i = 1; i <= n_all; i++) Phi_m[i, i] = 0
    pscore  = rowsum(Phi_m) :/ (n_all - 1)

    // -----------------------------------------------------------------
    // SUCRA via MVN simulation (Cholesky decomposition)
    // -----------------------------------------------------------------
    if (nosucra) {
        sucra    = pscore
        mean_rnk = J(n_all, 1, .)
    }
    else {
        Lmat   = cholesky(makesymmetric(V) + 1e-9 * I(nc))
        Z_draw = rnormal(nc, reps, 0, 1)         // nc × reps
        B_all  = b' :+ Lmat * Z_draw             // nc × reps (component draws)

        if (ncombo == 0) {
            Mu_all = J(1, reps, 0) \ B_all
        }
        else {
            Mu_all = J(1, reps, 0) \ B_all \ (Z_combo * B_all)
        }
        Eff_all = sign :* Mu_all                 // n_all × reps (higher = better)

        rank_acc = J(n_all, 1, 0)
        for (r = 1; r <= reps; r++) {
            ord_r = order(Eff_all[, r], -1)      // descending: rank 1 = best
            rnk_r = J(n_all, 1, 0)
            for (k = 1; k <= n_all; k++) rnk_r[ord_r[k]] = k
            rank_acc = rank_acc + rnk_r
        }
        mean_rnk = rank_acc / reps
        sucra    = (n_all :- mean_rnk) :/ (n_all - 1)
    }

    st_matrix(out_name, (pscore, sucra, mean_rnk))
}
end
