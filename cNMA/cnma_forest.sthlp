{smcl}
{* cnma_forest.sthlp  07dec2026  v2.3: eform option}{...}
{hline}
help for {cmd:cnma_forest}
{hline}

{title:Title}

{p 4 4 2}
{cmd:cnma_forest} {hline 2} Forest plot of component and combination effects
after {cmd:cnma}


{title:Syntax}

{p 8 16 2}
{cmd:cnma_forest} [{cmd:,}
    {opt comb:inations}
    {opt combo(complist [, complist ...])}
    {opt eform}
    {opt title(string)}
    {opt level(#)}
    {opt name(name [, replace])}
    {opt saveg:raph(filename)}
]


{title:Description}

{pstd}
{cmd:cnma_forest} draws a forest plot of estimated component (and optionally
combination) effects after {cmd:cnma md}, {cmd:cnma smd}, {cmd:cnma dicho},
or {cmd:cnma precomputed}.  It works for all measures: MD, SMD, log-OR,
log-RR, log-HR, and RD.


{title:Options}

{phang}
{opt combinations} includes all observed combinations stored in
{cmd:e(combinations)} in the forest plot.  Each combination effect is
computed as the sum of its component effects (additive model) and plotted
with its delta-method standard error.  Observed combinations are shown with
orange square markers ({c (}{c )}).

{phang}
{opt combo(complist [, complist ...])} adds one or more
{it:unobserved} combinations to the plot.  Each {it:complist} is a
space-delimited list of component names that form one combination.
Separate multiple combinations with commas.  The effect of each
unobserved combination is computed additively from the cNMA estimates.
Unobserved combinations are shown with green triangle markers.

{pmore}
Examples:{p_end}
{pmore2}
{cmd:combo(FES NMES)} {hline 2} adds unobserved combination FES+NMES{p_end}
{pmore2}
{cmd:combo(FES NMES, TMSlow rPMS)} {hline 2} adds two unobserved combinations

{phang}
{opt eform} exponentiates the estimates and confidence intervals before
plotting.  Valid only for log-scale measures ({opt measure(or)},
{opt measure(rr)}, {opt measure(hr)}).  With {opt eform}:{p_end}
{pmore2}{c -} the x-axis shows OR, RR, or HR (not log scale);{p_end}
{pmore2}{c -} the null-effect reference line is drawn at 1 (not 0);{p_end}
{pmore2}{c -} the x-axis title changes from {it:Log Odds Ratio (log-OR)} to
{it:Odds Ratio (OR)}, etc.{p_end}
{pmore}
{opt eform} is not valid with {opt measure(md)}, {opt measure(smd)}, or
{opt measure(rd)}.

{phang}
{opt title(string)} specifies a custom graph title.  Default is
{it:Component Effects vs. <reference>}.

{phang}
{opt level(#)} specifies the confidence level in percent.  Default is the
level stored in {cmd:e(level)}, or {cmd:c(level)} if missing.

{phang}
{opt name(name [, replace])} passes a name to the graph.

{phang}
{opt savegraph(filename)} saves the graph to {it:filename} using
{helpb graph save}.


{title:Remarks}

{pstd}
{cmd:cnma_forest} requires that the last estimation command was
{cmd:cnma}.  It reads {cmd:e(b)}, {cmd:e(V)}, {cmd:e(reference)},
{cmd:e(combinations)}, and {cmd:e(measure)}.

{pstd}
Combination effects (both observed and unobserved) are computed under the
additive model: the effect of a combination A+B equals the effect of A plus
the effect of B.  Standard errors are obtained via the delta method using the
full covariance matrix {cmd:e(V)}.

{pstd}
The x-axis title automatically reflects the measure: {it:Mean Difference (MD)},
{it:Standardized Mean Difference (SMD)}, {it:Log Odds Ratio (log-OR)}, etc.
When {opt eform} is specified, the title changes to {it:Odds Ratio (OR)},
{it:Risk Ratio (RR)}, or {it:Hazard Ratio (HR)}, and all values on the x-axis
are on the natural (exponentiated) scale with a null line at 1.


{title:Marker symbols}

{p2colset 8 32 32 2}
{p2col:{bf:Navy diamond}}{space 2}Component{p_end}
{p2col:{bf:Orange square}}{space 1}Observed combination ({opt combinations} option){p_end}
{p2col:{bf:Green triangle}}Unobserved combination ({opt combo()} option){p_end}
{p2col:{bf:Grey circle}}{space 2}Reference treatment{p_end}
{p2colreset}


{title:Examples}

{phang2}{cmd:. cnma md, study(id) tvar(treat) y(ymean) sd(ysd) n(nn) ref(Rehab) measure(smd)}{p_end}

{pstd}Basic forest plot (components only):{p_end}
{phang2}{cmd:. cnma_forest}{p_end}

{pstd}Components plus all observed combinations:{p_end}
{phang2}{cmd:. cnma_forest, combinations}{p_end}

{pstd}Components, observed combinations, and one unobserved combination:{p_end}
{phang2}{cmd:. cnma_forest, combinations combo(FES NMES)}{p_end}

{pstd}Multiple unobserved combinations:{p_end}
{phang2}{cmd:. cnma_forest, combinations combo(FES NMES, TMSlow rPMS)}{p_end}

{pstd}Binary outcome: plot OR on natural scale:{p_end}
{phang2}{cmd:. cnma dicho, study(study_id) treat(treat) d(d) n(n) ref(plac) measure(or)}{p_end}
{phang2}{cmd:. cnma_forest, eform}{p_end}

{pstd}Binary outcome with combinations on OR scale:{p_end}
{phang2}{cmd:. cnma_forest, combinations eform}{p_end}

{pstd}Save the graph:{p_end}
{phang2}{cmd:. cnma_forest, combinations combo(FES NMES) savegraph(myforest)}{p_end}


{title:Stored results}

{pstd}
{cmd:cnma_forest} does not store any results in {cmd:e()}.


{title:Author}

{pstd}
Ammarin Thakkinstian{break}
Department of Clinical Epidemiology and Biostatistics{break}
Mahidol University{p_end}


{title:Also see}

{psee}
{helpb cnma}, {helpb cnma_test}, {helpb cnma_rank}
{p_end}
