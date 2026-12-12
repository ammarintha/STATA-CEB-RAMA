*! cnma_map version 2.1  10dec2026  Ammarin Thakkinstian
*! Network map plot for cNMA -- post-estimation after cnma
*! v2.1: navy comp-comp edges bold solid (direct comparison); collinear edges offset perpendicularly
*! v2.0: offset navy comp-comp edges perpendicularly when collinear through ref
*! v1.8: draw cranberry ref-edges first, navy comp-comp edges on top
*! v1.7: Path 3 -- long-format data in memory for precomputed data (e(t2var))
*! v1.6: fallback to nonref_list topology for dicho (long-format contrasts file)
program define cnma_map
    syntax [, SAVEgraph(string) name(string asis) TItle(string) ///
              noLAbel LAYout(string) ]
    if "`e(cmd)'" != "cnma" error 301
    if "`layout'" == "" local layout "pentagon"
    if !inlist("`layout'", "pentagon", "hexagon") {
        di as err "layout() must be 'pentagon' or 'hexagon'"
        exit 198
    }

    local comps    `"`e(components)'"'
    local ref      `"`e(reference)'"'
    local nc : word count `comps'

    if `nc' < 2 {
        di as err "Need at least 2 components for a network map."
        exit 498
    }

    // Node positions
    if "`layout'" == "pentagon" {
        local px_ref = 0
        local py_ref = 0
        forvalues ci = 1/`nc' {
            local angle = 90 + (`ci' - 1) * 360 / `nc'
            local px_`ci' = cos(`angle' * _pi / 180)
            local py_`ci' = sin(`angle' * _pi / 180)
        }
    }
    else {
        local n_total = `nc' + 1
        local px_ref = cos(90 * _pi / 180)
        local py_ref = sin(90 * _pi / 180)
        forvalues ci = 1/`nc' {
            if `ci' == 1 local vpos = 1
            else         local vpos = `nc' - `ci' + 2
            local angle = 90 - `vpos' * 360 / `n_total'
            local px_`ci' = cos(`angle' * _pi / 180)
            local py_`ci' = sin(`angle' * _pi / 180)
        }
    }

    // Initialise edge/node weights to zero
    forvalues ci = 1/`nc' {
        forvalues cj = 1/`nc' {
            if `cj' <= `ci' continue
            local edge_`ci'_`cj' = 0
        }
        local edge_ref_`ci' = 0
        local node_`ci'     = 0
    }
    local node_ref = 0

    /* ------------------------------------------------------------------
       Edge detection: try wide-format _y_* first (md/smd contrasts file)
       If not found, fall back to e(nonref_list) topology (dicho)
    ------------------------------------------------------------------ */
    local got_yvars = 0
    local cf `"`e(contrasts_file)'"'

    if `"`cf'"' != "" {
        preserve
        qui use `"`cf'"', clear
        capture qui ds _y_*
        if _rc == 0 & `"`r(varlist)'"' != "" {
            local yvar_list `"`r(varlist)'"'
            local got_yvars = 1
            local n_studies = _N

            // Phase 1: _has_* indicators per component
            forvalues ci = 1/`nc' {
                local comp_ci : word `ci' of `comps'
                qui gen byte _has_`ci' = 0
                foreach yv of local yvar_list {
                    local trt = substr("`yv'", 4, .)
                    local comp_sn = strtoname("`comp_ci'", 0)
                    if strpos("_`trt'_", "_`comp_sn'_") > 0 {
                        qui replace _has_`ci' = 1 if !missing(`yv')
                    }
                }
                qui su _has_`ci', meanonly
                local node_`ci' = r(sum)
            }

            // Phase 2: component-component edges
            forvalues ci = 1/`nc' {
                forvalues cj = 1/`nc' {
                    if `cj' <= `ci' continue
                    qui gen byte _edge_`ci'_`cj' = _has_`ci' & _has_`cj'
                    qui su _edge_`ci'_`cj', meanonly
                    local edge_`ci'_`cj' = r(sum)
                }
            }

            // Phase 3: ref-component edges
            forvalues ci = 1/`nc' {
                local edge_ref_`ci' = `node_`ci''
            }
            local node_ref = `n_studies'
        }
        restore
    }

    // ── Path 3: long-format data in memory (precomputed data flow) ──────────
    // Uses e(t1var)/e(t2var)/e(studyvar) stored by cnma_precomputed.
    // Runs only when Path 1 found no _y_* variables and those ereturn macros exist.
    if !`got_yvars' & `"`e(t2var)'"' != "" {
        local _t1v    `"`e(t1var)'"'
        local _t2v    `"`e(t2var)'"'
        local _studyv `"`e(studyvar)'"'
        local _refval `"`e(reference)'"'

        preserve
        capture confirm variable `_t2v'
        if _rc == 0 {
            // Build a single "active treatment" column from t1/t2 pair
            tempvar _trt_p3
            qui gen str256 `_trt_p3' = ""
            // Orientation A: t2 is the non-reference arm
            qui replace `_trt_p3' = `_t2v' if `_t2v' != "`_refval'"
            // Orientation B: t1 is the non-reference arm (t2 == ref)
            qui replace `_trt_p3' = `_t1v' if `_t1v' != "`_refval'" & `_t2v' == "`_refval'"
            // Keep only rows with an active treatment
            qui drop if missing(`_trt_p3') | `_trt_p3' == ""
            qui keep `_studyv' `_trt_p3'

            // For each row, mark which components this treatment contains
            forvalues ci = 1/`nc' {
                local comp_ci : word `ci' of `comps'
                local comp_sn = strtoname("`comp_ci'", 0)
                qui gen byte _has_`ci' = ///
                    strpos("_" + subinstr(`_trt_p3', "-", "_", .) + "_", ///
                           "_`comp_sn'_") > 0
            }

            // Collapse to study level: was component ci present in ANY arm?
            qui collapse (max) _has_*, by(`_studyv')

            // Count nodes and edges (same logic as Path 1 Phases 2-3)
            local n_studies = _N
            local node_ref  = `n_studies'
            forvalues ci = 1/`nc' {
                qui su _has_`ci', meanonly
                local node_`ci'      = r(sum)
                local edge_ref_`ci'  = r(sum)
            }
            forvalues ci = 1/`nc' {
                forvalues cj = 1/`nc' {
                    if `cj' <= `ci' continue
                    qui gen byte _edge_`ci'_`cj' = _has_`ci' & _has_`cj'
                    qui su _edge_`ci'_`cj', meanonly
                    local edge_`ci'_`cj' = r(sum)
                }
            }
            local got_yvars = 1
        }
        restore
    }

    if !`got_yvars' {
        // Fallback: use e(nonref_list) for topology; equal weights
        local nonref_list `"`e(nonref_list)'"'
        if `"`nonref_list'"' == "" {
            di as err "Cannot determine network topology: e(nonref_list) is empty. Re-run cnma first."
            exit 498
        }
        foreach trt of local nonref_list {
            local trt_sn = strtoname("`trt'", 0)
            local ci_list ""
            forvalues ci = 1/`nc' {
                local comp_ci : word `ci' of `comps'
                local comp_sn = strtoname("`comp_ci'", 0)
                // Match by Stata name version OR exact string
                if strpos("_`trt_sn'_", "_`comp_sn'_") > 0 | ///
                   "`trt_sn'" == "`comp_sn'" {
                    local ci_list "`ci_list' `ci'"
                    local node_`ci' = `node_`ci'' + 1
                }
            }
            local n_in_trt : word count `ci_list'
            if `n_in_trt' == 1 {
                local ci_only : word 1 of `ci_list'
                local edge_ref_`ci_only' = `edge_ref_`ci_only'' + 1
                local node_ref = `node_ref' + 1
            }
            else if `n_in_trt' >= 2 {
                local node_ref = `node_ref' + 1
                forvalues a = 1/`n_in_trt' {
                    local ci_a : word `a' of `ci_list'
                    forvalues b = 1/`n_in_trt' {
                        if `b' <= `a' continue
                        local ci_b : word `b' of `ci_list'
                        local edge_`ci_a'_`ci_b' = `edge_`ci_a'_`ci_b'' + 1
                    }
                }
            }
        }
        // Any component still with 0 ref-edge but IS in nonref_list directly
        forvalues ci = 1/`nc' {
            if `edge_ref_`ci'' == 0 & `node_`ci'' > 0 {
                local edge_ref_`ci' = `node_`ci''
            }
        }
    }

    // Max edge weight for scaling
    local max_edge = 1
    forvalues ci = 1/`nc' {
        forvalues cj = 1/`nc' {
            if `cj' <= `ci' continue
            if `edge_`ci'_`cj'' > `max_edge' local max_edge = `edge_`ci'_`cj''
        }
        if `edge_ref_`ci'' > `max_edge' local max_edge = `edge_ref_`ci''
    }
    local max_node = max(1, `node_ref')
    forvalues ci = 1/`nc' {
        if `node_`ci'' > `max_node' local max_node = `node_`ci''
    }

    // Count edge rows
    local n_edges = 0
    forvalues ci = 1/`nc' {
        forvalues cj = 1/`nc' {
            if `cj' <= `ci' continue
            if `edge_`ci'_`cj'' == 0 continue
            local ++n_edges
        }
        if `edge_ref_`ci'' > 0 local ++n_edges
    }
    if `n_edges' == 0 local n_edges = 1

    preserve
    clear
    qui set obs `= `n_edges' + `nc' + 1'
    qui gen double ey1    = .
    qui gen double ex1    = .
    qui gen double ey2    = .
    qui gen double ex2    = .
    qui gen double lw     = .
    qui gen double emx    = .
    qui gen double emy    = .
    qui gen int    ecount = .
    qui gen double nx     = .
    qui gen double ny     = .
    qui gen double ns     = .
    qui gen str80  nlabel = ""
    qui gen int    isnode = 0
    qui gen int    isref_node = 0

    // Fill comp-comp edge rows.
    // If a comp-comp edge is collinear through ref (the two component nodes are
    // directly opposite each other: px_ci ≈ -px_cj AND py_ci ≈ -py_cj), the
    // navy line sits exactly on top of two cranberry ref-edges and is invisible.
    // Fix: offset such edges perpendicularly by 0.08 units so they sit beside
    // (not on top of) the cranberry lines.  Perpendicular to vector (px,py) is (-py,px).
    local row = 0
    forvalues ci = 1/`nc' {
        forvalues cj = 1/`nc' {
            if `cj' <= `ci' continue
            if `edge_`ci'_`cj'' == 0 continue
            local ++row

            // Detect collinearity through ref(0,0): ci and cj are antipodal
            local offx = 0
            local offy = 0
            if abs(`px_`ci'' + `px_`cj'') < 0.001 & abs(`py_`ci'' + `py_`cj'') < 0.001 {
                // Perpendicular direction (CCW 90° rotation of ci vector)
                local offx = -`py_`ci'' * 0.08
                local offy =  `px_`ci'' * 0.08
            }

            qui replace ey1    = `py_`ci'' + `offy'                       in `row'
            qui replace ex1    = `px_`ci'' + `offx'                       in `row'
            qui replace ey2    = `py_`cj'' + `offy'                       in `row'
            qui replace ex2    = `px_`cj'' + `offx'                       in `row'
            qui replace lw     = max(0.3, 3*`edge_`ci'_`cj''/`max_edge') in `row'
            // Label at midpoint of the (possibly offset) edge
            qui replace emx    = (`px_`ci''+`px_`cj'')/2 + `offx'        in `row'
            qui replace emy    = (`py_`ci''+`py_`cj'')/2 + `offy'        in `row'
            qui replace ecount = `edge_`ci'_`cj''                        in `row'
        }
    }
    forvalues ci = 1/`nc' {
        if `edge_ref_`ci'' == 0 continue
        local ++row
        qui replace ey1    = `py_ref'                                 in `row'
        qui replace ex1    = `px_ref'                                 in `row'
        qui replace ey2    = `py_`ci''                                in `row'
        qui replace ex2    = `px_`ci''                                in `row'
        qui replace lw     = max(0.3, 3*`edge_ref_`ci''/`max_edge')  in `row'
        qui replace emx    = (`px_ref'+`px_`ci'')/2                   in `row'
        qui replace emy    = (`py_ref'+`py_`ci'')/2                   in `row'
        qui replace ecount = `edge_ref_`ci''                          in `row'
    }

    qui gen str10 elabel = string(ecount) if ecount != .

    // Reference node
    local ref_row = `n_edges' + 1
    qui replace nx        = `px_ref'                               in `ref_row'
    qui replace ny        = `py_ref'                               in `ref_row'
    qui replace ns        = max(4, 8*`node_ref'/`max_node')        in `ref_row'
    qui replace nlabel    = "`ref' (ref)"                          in `ref_row'
    qui replace isnode    = 1                                       in `ref_row'
    qui replace isref_node= 1                                       in `ref_row'

    // Component nodes
    forvalues ci = 1/`nc' {
        local nrow = `n_edges' + 1 + `ci'
        local comp_ci : word `ci' of `comps'
        qui replace nx     = `px_`ci''                             in `nrow'
        qui replace ny     = `py_`ci''                             in `nrow'
        qui replace ns     = max(4, 8*`node_`ci''/`max_node')     in `nrow'
        qui replace nlabel = "`comp_ci'"                           in `nrow'
        qui replace isnode = 1                                      in `nrow'
    }

    if "`title'" == "" local title "Component Network Map (`layout')"
    local grname ""
    if `"`name'"' != "" local grname `"name(`name')"'
    local label_opt ""
    if "`label'" != "nolabel" {
        local label_opt `"mlabel(nlabel) mlabpos(12) mlabsize(small) mlabcolor(black)"'
    }

    // Build spike commands.
    // Comp-comp edges that were collinear through ref already have offset coords
    // in the dataset (see fill section above), so a simple per-row spike works.
    // Dataset fill order: comp-comp rows 1..n_cc, ref rows n_cc+1..n_edges.

    // Count comp-comp rows (needed to offset ref row numbers)
    local n_cc = 0
    forvalues ci = 1/`nc' {
        forvalues cj = 1/`nc' {
            if `cj' <= `ci' continue
            if `edge_`ci'_`cj'' == 0 continue
            local ++n_cc
        }
    }

    // Cranberry solid ref-edges (drawn first / bottom)
    local cranberry_spikes ""
    local row_ref = `n_cc'
    forvalues ci = 1/`nc' {
        if `edge_ref_`ci'' == 0 continue
        local ++row_ref
        local lw_val = max(0.3, 3*`edge_ref_`ci''/`max_edge')
        local cranberry_spikes `"`cranberry_spikes' (pcspike ey1 ex1 ey2 ex2 if _n==`row_ref', lcolor(cranberry%60) lwidth(`lw_val') lpattern(solid))"'
    }

    // Navy bold solid comp-comp edges (drawn second; offset coords handle collinearity)
    // Bold solid line signals "direct comparison" between component nodes.
    // Collinear edges are offset perpendicularly (see dataset fill above) so they
    // remain visible beside the cranberry ref-edges without needing a dash pattern.
    local navy_spikes ""
    local row_cc = 0
    forvalues ci = 1/`nc' {
        forvalues cj = 1/`nc' {
            if `cj' <= `ci' continue
            if `edge_`ci'_`cj'' == 0 continue
            local ++row_cc
            local lw_val = max(1.0, 3*`edge_`ci'_`cj''/`max_edge')
            local navy_spikes `"`navy_spikes' (pcspike ey1 ex1 ey2 ex2 if _n==`row_cc', lcolor(navy%90) lwidth(`lw_val') lpattern(solid))"'
        }
    }

    twoway ///
        `cranberry_spikes' ///
        `navy_spikes' ///
        (scatter emy emx if ecount!=., msymbol(none) ///
            mlabel(elabel) mlabsize(vsmall) mlabcolor(gs4) mlabpos(0)) ///
        (scatter ny nx if isref_node==1, mcolor(cranberry) msymbol(O) msize(vlarge) ///
            `label_opt') ///
        (scatter ny nx if isnode==1 & isref_node==0, mcolor(navy) msymbol(O) msize(large) ///
            `label_opt') ///
        , xlabel(-1.5 1.5, nolabels noticks) ylabel(-1.5 1.5, nolabels noticks) ///
          xscale(noline) yscale(noline) ///
          xtitle("") ytitle("") ///
          title("`title'", size(medium)) ///
          subtitle("Edge width prop. study co-occurrence  (cranberry=ref edges, navy bold=direct comp-comp, numbers=studies)", size(vsmall)) ///
          legend(off) aspect(1) scheme(s1color) `grname'

    if `"`savegraph'"' != "" graph save `"`savegraph'"', replace

    restore
end
