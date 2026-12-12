*! cnma_smdfix_forest v1.6 — post-estimation forest plot for cnma_smdfix
*! version 1.6  07dec2026  Ammarin Thakkinstian
*! Observed combos always shown by default (no option needed)
*! Options: combo(list|all) — also show unobserved combos (additive prediction)
*!          interact(combo_list|all) — use interaction model for freed combos
program define cnma_smdfix_forest
    syntax [, INTeract(string asis) COMBO(string asis) ///
              SAVEgraph(string) LEVel(cilevel) TItle(string) name(string asis) ]
    if !inlist("`e(cmd)'", "cnma", "cnma_precomputed") error 301

    if "`level'" == "" local level = e(level)
    if missing(`level') local level = c(level)
    local alpha  = (100 - `level') / 100
    local z_crit = invnormal(1 - `alpha' / 2)

    local ref       `"`e(reference)'"'
    local comps     `"`e(components)'"'
    local allcombos `"`e(combinations)'"'
    local nonref    `"`e(nonref_list)'"'
    local cf        `"`e(contrasts_file)'"'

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

    // ---- Parse combo() for unobserved combinations ----
    local unobs_list ""   // space-sep list of combo names (components joined by _)
    if `"`combo'"' != "" {
        local nc_comps : word count `comps'

        if lower(`"`combo'"') == "all" {
            // Generate all pairwise unobserved combos not in e(combinations)
            forvalues i = 1/`nc_comps' {
                forvalues j = `=`i'+1'/`nc_comps' {
                    local ci : word `i' of `comps'
                    local cj : word `j' of `comps'
                    local cname "`ci'_`cj'"
                    local already 0
                    foreach ac of local allcombos {
                        if "`ac'" == "`cname'" | "`ac'" == "`cj'_`ci'" local already 1
                    }
                    if !`already' local unobs_list "`unobs_list' `cname'"
                }
            }
            if `"`unobs_list'"' == "" {
                di as txt "Note: combo(all) — no unobserved pairwise combinations found."
            }
        }
        else {
            // Parse pipe-separated groups: "FES NMES | TMShigh rPMS"
            local remaining `"`combo'"'
            local done 0
            while !`done' {
                local ppos = strpos(`"`remaining'"', "|")
                if `ppos' > 0 {
                    local grp = strtrim(substr(`"`remaining'"', 1, `ppos' - 1))
                    local remaining = strtrim(substr(`"`remaining'"', `ppos' + 1, .))
                }
                else {
                    local grp = strtrim(`"`remaining'"')
                    local done 1
                }

                if `"`grp'"' == "" continue

                // Validate each component in this group
                foreach part of local grp {
                    local is_comp 0
                    foreach c of local comps {
                        if "`c'" == "`part'" local is_comp 1
                    }
                    if !`is_comp' {
                        di as err "Component '`part'' not found in e(components): `comps'"
                        exit 198
                    }
                }

                // Build combo name: join with _
                local cname = subinstr(strtrim(`"`grp'"'), " ", "_", .)

                // Skip if already in observed combinations (with note)
                local already_obs 0
                foreach ac of local allcombos {
                    if "`ac'" == "`cname'" local already_obs 1
                }
                if `already_obs' {
                    di as txt "Note: `cname' is an observed combination — use combinations option to show observed combos."
                }
                else {
                    // Check for duplicate in unobs_list
                    local dup 0
                    foreach uc of local unobs_list {
                        if "`uc'" == "`cname'" local dup 1
                    }
                    if !`dup' local unobs_list "`unobs_list' `cname'"
                }
            }
        }
    }
    local n_unobs : word count `unobs_list'

    // ---- Get estimates ----
    tempname bmat Vmat
    matrix `bmat' = e(b)
    matrix `Vmat' = e(V)
    local cnames : colnames `bmat'
    local nc : word count `cnames'

    // If interact(), re-run interaction model to get updated betas
    if `"`free_list'"' != "" {
        if `"`cf'"' == "" | !fileexists(`"`cf'"') {
            di as err "Augmented contrast dataset not found. Re-run cnma_smdfix."
            exit 498
        }

        local y_vars ""
        foreach nr of local nonref {
            local y_vars "`y_vars' _y_`nr'"
        }

        preserve
        qui use `"`cf'"', clear
        capture drop __*

        local con_nums_int ""
        local con_n_int = 0
        foreach combo of local allcombos {
            local is_free 0
            foreach fc of local free_list {
                if "`fc'" == "`combo'" local is_free 1
            }
            if `is_free' continue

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
            local con_expr "[_y_`combo']_cons"
            foreach part of local parts {
                local con_expr "`con_expr' - [_y_`part']_cons"
            }
            local ++con_n_int
            constraint define `con_n_int' `con_expr' = 0
            local con_nums_int "`con_nums_int' `con_n_int'"
        }

        if `con_n_int' > 0 {
            qui mvmeta _y _S, vars(`y_vars') constraints(`con_nums_int') ///
                fixed longparm suppress(uv mm)
            constraint drop `con_nums_int'
        }
        else {
            qui mvmeta _y _S, vars(`y_vars') fixed longparm suppress(uv mm)
        }

        matrix `bmat' = e(b)
        matrix `Vmat' = e(V)
        local cnames : colnames `bmat'
        local nc : word count `cnames'
        restore
    }

    // ---- Build display dataset ----
    preserve
    clear

    // Count rows: components + ALL observed combos (always) + unobserved combos + reference
    // Use comps count (not nc) to exclude variance parameters (tau, rho) from e(b)
    local n_obs_combos : word count `allcombos'
    local n_comps_trt  : word count `comps'
    local nrows = `n_comps_trt' + `n_obs_combos' + `n_unobs' + 1

    qui set obs `nrows'
    qui gen str80 label    = ""
    qui gen double est     = .
    qui gen double lb      = .
    qui gen double ub      = .
    qui gen int    iscomp  = 0
    qui gen int    isref   = 0
    qui gen int    isfree  = 0
    qui gen int    isunobs = 0
    qui gen double ypos    = .

    local row = 0

    // ---- Components ----
    // Iterate over comps only (not all cnames) to exclude variance parameters
    // such as tau, rho stored in e(b) by mvmeta random-effects models.
    foreach cn of local comps {
        // find column index for this cn in bmat
        local colidx 0
        local j 0
        foreach colname of local cnames {
            local ++j
            if "`colname'" == "`cn'" local colidx `j'
        }
        local ++row
        local est_v = `bmat'[1, `colidx']
        local se_v  = sqrt(`Vmat'[`colidx', `colidx'])
        qui replace label  = "`cn'"                      in `row'
        qui replace est    = `est_v'                     in `row'
        qui replace lb     = `est_v' - `z_crit'*`se_v'  in `row'
        qui replace ub     = `est_v' + `z_crit'*`se_v'  in `row'
        qui replace iscomp = 1                           in `row'
    }

    // ---- Observed Combinations (always shown) ----
    if `"`allcombos'"' != "" {
        foreach combo of local allcombos {
            local ++row

            local is_free 0
            foreach fc of local free_list {
                if "`fc'" == "`combo'" local is_free 1
            }

            local clabel = subinstr("`combo'", "_", "+", .)

            if `is_free' {
                // Use direct estimate from interaction model
                local colidx 0
                local j 0
                foreach colname of local cnames {
                    local ++j
                    if "`colname'" == "`combo'" local colidx `j'
                }
                if `colidx' > 0 {
                    local est2 = `bmat'[1, `colidx']
                    local se2  = sqrt(max(0, `Vmat'[`colidx', `colidx']))
                }
                else {
                    // Fallback: additive sum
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
                    local est2 = 0
                    local var2 = 0
                    foreach part of local parts {
                        local j 0
                        local pi 0
                        foreach cn of local cnames {
                            local ++j
                            if "`cn'" == "`part'" local pi `j'
                        }
                        local est2 = `est2' + `bmat'[1, `pi']
                        foreach part2 of local parts {
                            local j2 0
                            local pj 0
                            foreach cn of local cnames {
                                local ++j2
                                if "`cn'" == "`part2'" local pj `j2'
                            }
                            local var2 = `var2' + `Vmat'[`pi', `pj']
                        }
                    }
                    local se2 = sqrt(max(0, `var2'))
                }
                qui replace isfree = 1 in `row'
            }
            else {
                // Additive sum from component betas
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
                local est2 = 0
                local var2 = 0
                foreach part of local parts {
                    local j 0
                    local pi 0
                    foreach cn of local cnames {
                        local ++j
                        if "`cn'" == "`part'" local pi `j'
                    }
                    local est2 = `est2' + `bmat'[1, `pi']
                    foreach part2 of local parts {
                        local j2 0
                        local pj 0
                        foreach cn of local cnames {
                            local ++j2
                            if "`cn'" == "`part2'" local pj `j2'
                        }
                        local var2 = `var2' + `Vmat'[`pi', `pj']
                    }
                }
                local se2 = sqrt(max(0, `var2'))
            }

            qui replace label = "`clabel'"                in `row'
            qui replace est   = `est2'                    in `row'
            qui replace lb    = `est2' - `z_crit'*`se2'  in `row'
            qui replace ub    = `est2' + `z_crit'*`se2'  in `row'
        }
    }

    // ---- Unobserved Combinations (from combo() option) ----
    if `n_unobs' > 0 {
        foreach ucombo of local unobs_list {
            local ++row

            // Parse component names from combo name (split on _)
            local parts ""
            local t2 "`ucombo'"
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

            // Additive sum of component betas (delta method for variance)
            local est2 = 0
            local var2 = 0
            foreach part of local parts {
                local j 0
                local pi 0
                foreach cn of local cnames {
                    local ++j
                    if "`cn'" == "`part'" local pi `j'
                }
                if `pi' == 0 {
                    di as err "Component '`part'' not found in model estimates."
                    exit 198
                }
                local est2 = `est2' + `bmat'[1, `pi']
                foreach part2 of local parts {
                    local j2 0
                    local pj 0
                    foreach cn of local cnames {
                        local ++j2
                        if "`cn'" == "`part2'" local pj `j2'
                    }
                    local var2 = `var2' + `Vmat'[`pi', `pj']
                }
            }
            local se2 = sqrt(max(0, `var2'))

            local clabel = subinstr("`ucombo'", "_", "+", .) + " (pred)"
            qui replace label    = "`clabel'"               in `row'
            qui replace est      = `est2'                   in `row'
            qui replace lb       = `est2' - `z_crit'*`se2' in `row'
            qui replace ub       = `est2' + `z_crit'*`se2' in `row'
            qui replace isunobs  = 1                        in `row'
        }
    }

    // ---- Reference ----
    local ++row
    qui replace label  = "`ref' (ref)" in `row'
    qui replace est    = 0             in `row'
    qui replace lb     = 0             in `row'
    qui replace ub     = 0             in `row'
    qui replace isref  = 1             in `row'

    local ntotal = `row'

    // ---- Assign y-positions (first row = top; reference = bottom = 1) ----
    forvalues r = 1/`ntotal' {
        qui replace ypos = `ntotal' + 1 - `r' in `r'
    }

    // ---- Y-axis labels ----
    local ylabel_str ""
    forvalues r = 1/`ntotal' {
        local lbl = label[`r']
        local yp  = ypos[`r']
        if !missing(`yp') {
            local ylabel_str `"`ylabel_str' `yp' "`lbl'""'
        }
    }

    if "`title'" == "" {
        if `"`free_list'"' != "" {
            local title "Component/Combo Effects (interaction model)"
        }
        else {
            local title "Component and Combination Effects vs. `ref'"
        }
    }

    // ---- Axis range ----
    qui su lb, meanonly
    local axis_min = r(min)
    qui su ub, meanonly
    local axis_max = r(max)
    local axis_pad = (`axis_max' - `axis_min') * 0.1
    local axis_min = `axis_min' - `axis_pad'
    local axis_max = `axis_max' + `axis_pad'

    local grname ""
    if `"`name'"' != "" local grname `"name(`name')"'

    // ---- Determine which types are present ----
    local has_obs_combo = (`n_obs_combos' > 0)
    local has_free      = (`"`free_list'"'  != "")
    local has_unobs     = (`n_unobs' > 0)

    // ---- Plot — select twoway command based on data types present ----
    if `has_free' & `has_unobs' {
        // Components + observed (additive + freed) + unobserved + ref
        twoway ///
            (rcap lb ub ypos if isref==0, horizontal lcolor(navy) lwidth(medium)) ///
            (scatter ypos est if iscomp==1, mcolor(navy) msymbol(D) msize(medium)) ///
            (scatter ypos est if iscomp==0 & isref==0 & isfree==0 & isunobs==0, ///
                mcolor(dkorange) msymbol(S) msize(medium)) ///
            (scatter ypos est if isfree==1, mcolor(red) msymbol(T) msize(medium)) ///
            (scatter ypos est if isunobs==1, mcolor(forest_green) msymbol(T) msize(medium)) ///
            (scatter ypos est if isref==1,  mcolor(gs10) msymbol(O) msize(medium)) ///
            , xline(0, lcolor(gs8) lpattern(dash)) ///
              ylabel(`ylabel_str', angle(0) labsize(small)) ///
              xlabel(, format(%6.3f)) ///
              xtitle("Effect size (vs. `ref')") ytitle("") ///
              title("`title'", size(medium)) ///
              legend(order(2 "Component" 3 "Combo (additive)" 4 "Combo (freed)" ///
                           5 "Unobserved (predicted)" 6 "Reference") cols(3) size(small)) ///
              scheme(s1color) `grname'
    }
    else if `has_free' & !`has_unobs' {
        // Components + observed combos (additive + freed) + ref
        twoway ///
            (rcap lb ub ypos if isref==0, horizontal lcolor(navy) lwidth(medium)) ///
            (scatter ypos est if iscomp==1, mcolor(navy) msymbol(D) msize(medium)) ///
            (scatter ypos est if iscomp==0 & isref==0 & isfree==0, ///
                mcolor(dkorange) msymbol(S) msize(medium)) ///
            (scatter ypos est if isfree==1, mcolor(red) msymbol(T) msize(medium)) ///
            (scatter ypos est if isref==1,  mcolor(gs10) msymbol(O) msize(medium)) ///
            , xline(0, lcolor(gs8) lpattern(dash)) ///
              ylabel(`ylabel_str', angle(0) labsize(small)) ///
              xlabel(, format(%6.3f)) ///
              xtitle("Effect size (vs. `ref')") ytitle("") ///
              title("`title'", size(medium)) ///
              legend(order(2 "Component" 3 "Combo (additive)" 4 "Combo (freed)" 5 "Reference") ///
                     cols(2) size(small)) ///
              scheme(s1color) `grname'
    }
    else if !`has_free' & `has_unobs' & `has_obs_combo' {
        // Components + observed combos + unobserved combos + ref
        twoway ///
            (rcap lb ub ypos if isref==0, horizontal lcolor(navy) lwidth(medium)) ///
            (scatter ypos est if iscomp==1, mcolor(navy) msymbol(D) msize(medium)) ///
            (scatter ypos est if iscomp==0 & isref==0 & isunobs==0, ///
                mcolor(dkorange) msymbol(S) msize(medium)) ///
            (scatter ypos est if isunobs==1, mcolor(forest_green) msymbol(T) msize(medium)) ///
            (scatter ypos est if isref==1,  mcolor(gs10) msymbol(O) msize(medium)) ///
            , xline(0, lcolor(gs8) lpattern(dash)) ///
              ylabel(`ylabel_str', angle(0) labsize(small)) ///
              xlabel(, format(%6.3f)) ///
              xtitle("Effect size (vs. `ref')") ytitle("") ///
              title("`title'", size(medium)) ///
              legend(order(2 "Component" 3 "Observed combo" 4 "Unobserved (predicted)" 5 "Reference") ///
                     cols(2) size(small)) ///
              scheme(s1color) `grname'
    }
    else if !`has_free' & `has_unobs' & !`has_obs_combo' {
        // Components + unobserved combos only + ref
        twoway ///
            (rcap lb ub ypos if isref==0, horizontal lcolor(navy) lwidth(medium)) ///
            (scatter ypos est if iscomp==1, mcolor(navy) msymbol(D) msize(medium)) ///
            (scatter ypos est if isunobs==1, mcolor(forest_green) msymbol(T) msize(medium)) ///
            (scatter ypos est if isref==1,  mcolor(gs10) msymbol(O) msize(medium)) ///
            , xline(0, lcolor(gs8) lpattern(dash)) ///
              ylabel(`ylabel_str', angle(0) labsize(small)) ///
              xlabel(, format(%6.3f)) ///
              xtitle("Effect size (vs. `ref')") ytitle("") ///
              title("`title'", size(medium)) ///
              legend(order(2 "Component" 3 "Unobserved (predicted)" 4 "Reference") ///
                     cols(3) size(small)) ///
              scheme(s1color) `grname'
    }
    else if `has_obs_combo' & !`has_free' & !`has_unobs' {
        // Components + observed combos only + ref
        twoway ///
            (rcap lb ub ypos if isref==0, horizontal lcolor(navy) lwidth(medium)) ///
            (scatter ypos est if iscomp==1, mcolor(navy) msymbol(D) msize(medium)) ///
            (scatter ypos est if iscomp==0 & isref==0, mcolor(dkorange) msymbol(S) msize(medium)) ///
            (scatter ypos est if isref==1,  mcolor(gs10) msymbol(O) msize(medium)) ///
            , xline(0, lcolor(gs8) lpattern(dash)) ///
              ylabel(`ylabel_str', angle(0) labsize(small)) ///
              xlabel(, format(%6.3f)) ///
              xtitle("Effect size (vs. `ref')") ytitle("") ///
              title("`title'", size(medium)) ///
              legend(order(2 "Component" 3 "Combination" 4 "Reference") ///
                     cols(3) size(small)) ///
              scheme(s1color) `grname'
    }
    else {
        // Components only + ref (default, no combo options)
        twoway ///
            (rcap lb ub ypos if isref==0, horizontal lcolor(navy) lwidth(medium)) ///
            (scatter ypos est if iscomp==1, mcolor(navy) msymbol(D) msize(medium)) ///
            (scatter ypos est if isref==1,  mcolor(gs10) msymbol(O) msize(medium)) ///
            , xline(0, lcolor(gs8) lpattern(dash)) ///
              ylabel(`ylabel_str', angle(0) labsize(small)) ///
              xlabel(, format(%6.3f)) ///
              xtitle("Effect size (vs. `ref')") ytitle("") ///
              title("`title'", size(medium)) ///
              legend(order(2 "Component" 3 "Reference") cols(2) size(small)) ///
              scheme(s1color) `grname'
    }

    if `"`savegraph'"' != "" graph save `"`savegraph'"', replace

    restore
end
