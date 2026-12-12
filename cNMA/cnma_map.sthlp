{smcl}
{* *! version 2.0  14nov2026}{...}
{vieweralsosee "cnma" "help cnma"}{...}
{vieweralsosee "cnma_test" "help cnma_test"}{...}
{vieweralsosee "cnma_rank" "help cnma_rank"}{...}
{title:Title}

{phang}{bf:cnma_map} {hline 2} Component network map after {cmd:cnma}


{title:Syntax}

{p 8 17 2}
{cmd:cnma_map}
[{cmd:,}
{it:options}]

{synoptset 26 tabbed}{...}
{synopthdr}
{synoptline}
{synopt:{opt ti:tle(string)}}graph title; default is {it:Component Network Map (layout)}{p_end}
{synopt:{opt sa:vegraph(filename)}}save graph to {it:filename}.gph{p_end}
{synopt:{opt name(name[, replace])}}Stata graph name; passed to {cmd:twoway}{p_end}
{synopt:{opt noLA:bel}}suppress node labels{p_end}
{synopt:{opt la:yout(topology)}}network topology: {bf:pentagon} (default) or {bf:hexagon}{p_end}
{synoptline}
{p2colreset}{...}


{title:Description}

{pstd}
{cmd:cnma_map} draws a component network map after {cmd:cnma}.
Components are shown as navy nodes; the reference treatment appears as a
cranberry node.  Edges are drawn between any pair of nodes that co-occur
in at least one study; edge width is proportional to the number of
studies in which that pair co-occurs.

{pstd}
{cmd:cnma_map} works with all data formats and may be called after
{cmd:cnma_test} or {cmd:cnma_rank} without re-running {cmd:cnma}.
It reads only from {cmd:e()} -- the original dataset does not need to be in memory.


{title:Options}

{phang}
{opt title(string)} sets the main graph title.

{phang}
{opt savegraph(filename)} saves the graph to {it:filename}{bf:.gph}.

{phang}
{opt name(name [, replace])} passes a name to Stata's {cmd:twoway}.

{phang}
{opt nolabel} suppresses node labels.

{phang}
{opt layout(topology)} controls the network topology.

{pmore}
{bf:pentagon} (default): component nodes are equally spaced on a circle;
the reference node is placed at the centre (0, 0).
Cranberry edges connect the reference to every component node.
Navy edges connect co-occurring component pairs.

{pmore}
{bf:hexagon}: all nodes (reference + components) are equally spaced on a
circle, with the reference at the top (90{c 176}).
Cranberry edges connect the reference to component nodes;
navy edges connect co-occurring component pairs.


{title:Remarks}

{pstd}
{cmd:cnma_map} requires that {cmd:cnma} has been run in the current session.
It reads {cmd:e(components)}, {cmd:e(combinations)}, and {cmd:e(reference)}.

{pstd}
Edge width is scaled so the thickest edge corresponds to the pair with the
highest study co-occurrence count.
Pairs that never co-occur produce no edge.

{pstd}
The subtitle reports the edge-colour key:
cranberry edges connect the reference to components;
navy edges connect component pairs.


{title:Examples}

{pstd}Basic use (pentagon layout, Rehab at centre):{p_end}
{phang2}{cmd:. cnma, study(studyid) treat(treat) y(y) sd(sd) n(n) ref(Rehab) measure(md)}{p_end}
{phang2}{cmd:. cnma_map}{p_end}

{pstd}Hexagon layout -- all nodes on circle:{p_end}
{phang2}{cmd:. cnma_map, layout(hexagon)}{p_end}

{pstd}Save graph with title:{p_end}
{phang2}{cmd:. cnma_map, layout(pentagon) savegraph(mymap) title("Stroke rehabilitation")}{p_end}

{pstd}Call after {cmd:cnma_test} -- no need to re-run {cmd:cnma}:{p_end}
{phang2}{cmd:. cnma_test}{p_end}
{phang2}{cmd:. cnma_map, layout(hexagon)}{p_end}


{title:Stored results}

{pstd}
{cmd:cnma_map} stores nothing in {cmd:e()} or {cmd:r()}.


{title:Author}

{pstd}
Ammarin Thakkinstian, Faculty of Medicine, Ramathibodi Hospital,
Mahidol University, Bangkok, Thailand.


{title:Also see}

{psee}
{helpb cnma}, {helpb cnma_test}, {helpb cnma_rank}
{p_end}
