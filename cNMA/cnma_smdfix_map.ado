*! cnma_smdfix_map v1.0 — post-estimation command for cnma_smdfix
*! version 1.0  21nov2026  Ammarin Thakkinstian
program define cnma_smdfix_map
    syntax [, SAVEgraph(string) name(string asis) TItle(string) ///
              noLAbel SHape(string) ]
    if "`e(cmd)'" != "cnma" error 301

    local comps  `"`e(components)'"'
    local combos `"`e(combinations)'"'
    local ref    `"`e(reference)'"'
    local nc : word count `comps'

    if `nc' < 2 {
        di as err "Need at least 2 components for a network map."
        exit 498
    }

    /* ------------------------------------------------------------------
       Build edge weights purely from e(combinations) -- no data needed.
       Uses LINEAR INDEX eidx = (ci-1)*nc + cj to avoid triple-nested
       macro expansion.  nw_ci = node weight, ew_eidx = edge weight.
    ------------------------------------------------------------------ */
    forvalues ci = 1/`nc' {
        forvalues cj = 1/`nc' {
            if `cj' <= `ci' continue
            local eidx = (`ci' - 1) * `nc' + `cj'
            local ew_`eidx' = 0
        }
        local nw_`ci' = 0
    }

    local n_combos : word count `combos'
    forvalues k = 1/`n_combos' {
        local combo_k : word `k' of `combos'
        forvalues ci = 1/`nc' {
            local comp_ci : word `ci' of `comps'
            if strpos("_`combo_k'_", "_`comp_ci'_") > 0 {
                local nw_`ci' = `nw_`ci'' + 1
                forvalues cj = 1/`nc' {
                    if `cj' <= `ci' continue
                    local comp_cj : word `cj' of `comps'
                    if strpos("_`combo_k'_", "_`comp_cj'_") > 0 {
                        local eidx = (`ci' - 1) * `nc' + `cj'
                        local ew_`eidx' = `ew_`eidx'' + 1
                    }
                }
            }
        }
    }

    // Max edge/node weight for scaling
    local max_edge = 1
    forvalues ci = 1/`nc' {
        forvalues cj = 1/`nc' {
            if `cj' <= `ci' continue
            local eidx = (`ci' - 1) * `nc' + `cj'
            if `ew_`eidx'' > `max_edge' local max_edge = `ew_`eidx''
        }
    }
    local max_node = 1
    forvalues ci = 1/`nc' {
        if `nw_`ci'' > `max_node' local max_node = `nw_`ci''
    }

    /* ------------------------------------------------------------------
       Node positions: equally spaced on unit circle
    ------------------------------------------------------------------ */
    forvalues ci = 1/`nc' {
        local angle = (`ci' - 1) * 360 / `nc'
        local px_`ci' = cos(`angle' * c(pi) / 180)
        local py_`ci' = sin(`angle' * c(pi) / 180)
    }

    /* ------------------------------------------------------------------
       Node marker symbol
    ------------------------------------------------------------------ */
    if "`shape'" == "" local shape "O"
    if "`shape'" == "pentagon"  local shape "Oh"
    if "`shape'" == "hexagon"   local shape "Dh"
    if "`shape'" == "diamond"   local shape "D"
    if "`shape'" == "triangle"  local shape "T"
    if "`shape'" == "square"    local shape "S"

    /* ------------------------------------------------------------------
       Count edges then build graph dataset
    ------------------------------------------------------------------ */
    local n_edges = 0
    forvalues ci = 1/`nc' {
        forvalues cj = 1/`nc' {
            if `cj' <= `ci' continue
            local eidx = (`ci' - 1) * `nc' + `cj'
            if `ew_`eidx'' > 0 local ++n_edges
        }
    }
    local n_edge_rows = max(1, `n_edges')

    preserve
    clear

    qui set obs `= `n_edge_rows' + `nc' + 1'
    qui gen double ey1    = .
    qui gen double ex1    = .
    qui gen double ey2    = .
    qui gen double ex2    = .
    qui gen double nx     = .
    qui gen double ny     = .
    qui gen double ns     = .
    qui gen str80  nlabel = ""
    qui gen int    isnode = 0
    qui gen int    isref  = 0

    // Edge rows
    local row = 0
    forvalues ci = 1/`nc' {
        forvalues cj = 1/`nc' {
            if `cj' <= `ci' continue
            local eidx = (`ci' - 1) * `nc' + `cj'
            if `ew_`eidx'' == 0 continue
            local ++row
            qui replace ey1 = `py_`ci'' in `row'
            qui replace ex1 = `px_`ci'' in `row'
            qui replace ey2 = `py_`cj'' in `row'
            qui replace ex2 = `px_`cj'' in `row'
        }
    }

    // Reference node at centre
    local ref_row = `n_edge_rows' + 1
    qui replace nx     = 0   in `ref_row'
    qui replace ny     = 0   in `ref_row'
    qui replace ns     = 8   in `ref_row'
    qui replace nlabel = "`ref' (ref)" in `ref_row'
    qui replace isnode = 1   in `ref_row'
    qui replace isref  = 1   in `ref_row'

    // Component nodes
    forvalues ci = 1/`nc' {
        local nrow = `n_edge_rows' + 1 + `ci'
        local comp_ci : word `ci' of `comps'
        qui replace nx     = `px_`ci''                        in `nrow'
        qui replace ny     = `py_`ci''                        in `nrow'
        qui replace ns     = max(4, 8 * `nw_`ci'' / `max_node') in `nrow'
        qui replace nlabel = "`comp_ci'"                      in `nrow'
        qui replace isnode = 1                                in `nrow'
    }

    if "`title'" == "" local title "Component Network Map"
    local grname ""
    if `"`name'"' != "" local grname `"name(`name')"'

    local label_opt ""
    if "`label'" != "nolabel" {
        local label_opt `"mlabel(nlabel) mlabpos(12) mlabsize(small) mlabcolor(black)"'
    }

    // Edge lines (one pcspike per edge, variable width)
    local spike_cmds ""
    local row2 = 0
    forvalues ci = 1/`nc' {
        forvalues cj = 1/`nc' {
            if `cj' <= `ci' continue
            local eidx = (`ci' - 1) * `nc' + `cj'
            if `ew_`eidx'' == 0 continue
            local ++row2
            local lw_num = max(0.3, 3 * `ew_`eidx'' / `max_edge')
            local spike_cmds `"`spike_cmds' (pcspike ey1 ex1 ey2 ex2 if _n==`row2', lcolor(navy) lwidth(`lw_num'))"'
        }
    }

    twoway ///
        `spike_cmds' ///
        (scatter ny nx if isref==1, mcolor(cranberry) msymbol(`shape') msize(vlarge) ///
            `label_opt') ///
        (scatter ny nx if isnode==1 & isref==0, mcolor(navy) msymbol(`shape') msize(large) ///
            `label_opt') ///
        , xlabel(-1.5 1.5, nolabels noticks) ylabel(-1.5 1.5, nolabels noticks) ///
          xtitle("") ytitle("") ///
          title("`title'", size(medium)) ///
          subtitle("Edge width proportional to number of combination treatments", size(vsmall)) ///
          legend(off) aspect(1) scheme(s1color) `grname'

    if `"`savegraph'"' != "" graph save `"`savegraph'"', replace

    restore
end
