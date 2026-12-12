*! cnma version 2.5  07dec2026  Ammarin Thakkinstian  -- fix e(subcmd) for cnma md measure(smd)
*! Unified cNMA dispatcher
*!
*! Estimation syntax:
*!   cnma md  , study(var) [treat(var)|tvar(str)|trtlist(str)] y(str) sd(str) n(str) ref(cat) ...
*!              (wide/long raw arm-level data => computes MD via cnma_smdfix)
*!   cnma smd , study(var) [treat(var)|tvar(str)|trtlist(str)] y(str) sd(str) n(str) ref(cat) measure(smd) ...
*!              (wide/long raw arm-level data => computes SMD via cnma_smdfix)
*!   cnma dicho , study(var) [treat(var)|tvar(str)|trtlist(str)] y(str) [n(str)] ref(cat) measure(or|rr|rd|hr) ...
*!   cnma precomputed , study(var) t1(var) t2(var) y(var) se(var)|var(var) ref(cat) [measure(md|lnor|lnrr|lnhr)] ...
*!
*! Replay syntax:
*!   cnma [, level(#) noheader coef]
*!
*! Post-estimation: cnma_map, cnma_forest, cnma_test [, interact(a b | c d)], cnma_rank

program define cnma, eclass
    version 14.0

    /* -- Extract first token; tolerates both "cnma md , ..." and "cnma md, ..." */
    gettoken first : 0, parse(" ,")

    if inlist("`first'", "md", "smd", "dicho", "precomputed") {
        gettoken method 0 : 0, parse(" ,")

        if "`method'" == "md" {
            /* Wide/long raw arm-level data for MD.
               cnma_smdfix defaults to measure(md) when not specified.
               Override subcmd back to "md_raw" unless measure(smd) was
               explicitly passed — in that case cnma_smdfix already stored
               e(subcmd)=="smd" and we leave it alone. */
            cnma_smdfix `0'
            if !strpos(lower(`"`0'"'), "measure(smd)") {
                ereturn local subcmd "md_raw"
            }
        }
        else if "`method'" == "smd" {
            /* Inject measure(smd) if user omitted it */
            if !strpos(lower(`"`0'"'), "measure(") {
                cnma_smdfix `0' measure(smd)
            }
            else {
                cnma_smdfix `0'
            }
        }
        else if "`method'" == "dicho"       cnma_dicho `0'
        else if "`method'" == "precomputed" cnma_precomputed `0'
    }
    else {
        /* -- Replay: re-display last estimates ----------------------------- */
        if `"`e(cmd)'"' != "cnma" {
            di as err "Last estimation results not found or not from cnma"
            error 301
        }
        local sc   `"`e(subcmd)'"'
        local meas `"`e(measure)'"'

        /* subcmd=="md"     => cnma_md standalone (pre-computed t1/t2 contrasts)  */
        /* subcmd=="md_raw" => cnma md (wide/long raw data via cnma_smdfix)      */
        if      "`sc'"   == "md_raw"       cnma_smdfix `0'
        else if "`sc'"   == "md"           cnma_md `0'
        else if "`sc'"   == "smd"          cnma_smdfix `0'
        else if "`sc'"   == "dicho"        cnma_dicho `0'
        else if "`sc'"   == "precomputed"  cnma_precomputed `0'
        else if "`meas'" == "md"           cnma_smdfix `0'
        else if "`meas'" == "smd"          cnma_smdfix `0'
        else {
            di as err "Cannot determine estimation method from e()."
            di as err "Re-run estimation: cnma md | smd | dicho | precomputed"
            exit 301
        }
    }
end
