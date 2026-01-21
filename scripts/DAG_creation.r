library(ggdag)
library(ggplot2)
library(DiagrammeRsvg)
library(rsvg)
library(ggdag)
library(DiagrammeR)
library(dagitty)
library(igraph)
library(ggraph)
library(DiagrammeR)
library(ggplot2)

plot_dag <- function(dag_obj, title = "DAG", filename = NULL) {
    # Plot with a minimal theme
    ggdag(dag_obj,
        text = TRUE,
        node_size = 0,
        text_size = 8, text_col = "black"
    ) +
        geom_dag_edges_link(
            arrow = grid::arrow(length = grid::unit(0.4, "cm"), type = "closed"),
            end_cap = ggraph::circle(-7, "mm")
        ) +
        # geom_dag_text(color = "black", size = 15, check_overlap = TRUE) +
        theme_minimal() +
        theme(
            axis.text = element_blank(),
            axis.title = element_blank(),
            panel.grid = element_blank(),
            plot.title = element_text(hjust = 0.5, size = 9, face = "bold")
        ) +
        ggtitle(title)
}


# Confounding
dag <- dagify(
    Y ~ A + U,
    A ~ U,
    exposure = "A",
    outcome = "Y",
  labels = c(
    A = "Treatment",
    Y = "Outcome",
    U = "Unobserved~Confounder"
  ),
    coords = list(x = c(U = 0, A = 0.1, Y = 0.2), y = c(U = 0.1, A = 0, Y = 0.1))
)


plot_dag(dag)


# collider
dag_collider <- dagify(
    Y ~ S,
    A ~ S,
    S ~ A + Y,
    exposure = "A", outcome = "Y",
    labels = c(A = "A", Y = "Y", S = "Collider"),
    coords = list(x = c(A = 0, Y = 0.3, S = 0.15), y = c(A = 0, Y = 0, S = 0.1))
)

plot_dag(dag_collider)

# instrumental variable
dag_instr <- dagify(
    Y ~ A + U,
    A ~ Z + U,
    Z ~ 1,
    exposure = "A", outcome = "Y",
    labels = c(Z = "IV", A = "Treatment", Y = "Outcome", U = "U"),
    coords = list(x = c(Z = 0, A = 0.2, Y = 0.4, U = 0.2), y = c(Z = 0.2, A = 0.1, Y = 0.2, U = 0))
)

plot_dag(dag_instr)

# exchangeability
dag_ex <- dagify(
    Y ~ A,
    A ~ Z,
    Z ~ 1,
    exposure = "A", outcome = "Y",
    labels = c(Z = "Z (measured)", A = "Treatment", Y = "Outcome"),
    coords = list(x = c(Z = 0, A = 0.2, Y = 0.4), y = c(Z = 0.2, A = 0.1, Y = 0.2))
)

plot_dag(dag_ex)

# mediation

dag_med <- dagify(
    Y ~ M,
    M ~ A,
    A ~ 1,
    exposure = "A", outcome = "Y",
    labels = c(A = "Treatment", M = "Mediator", Y = "Outcome"),
    coords = list(x = c(A = 0, M = 0.2, Y = 0.4), y = c(A = 0.1, M = 0.1, Y = 0.1))
)


plot_dag(dag_med)

# measurement error
dag_err <- dagify(
    Y ~ A + U,
    A_measured ~ A,
    A ~ U,
    exposure = "A_measured", outcome = "Y",
    labels = c(A = "True Exposure", A_measured = "Measured Exposure", Y = "Outcome", U = "Unobserved Confounder"),
    coords = list(
        x = c(U = 0, A = 0.2, A_measured = 0.4, Y = 0.6),
        y = c(U = 0.2, A = 0.2, A_measured = 0.1, Y = 0.2)
    )
)



plot_dag(dag_err)

# unmeasured confounding

dag_conf_unf <- dagify(
    Y ~ A + U,
    A ~ U,
    exposure = "A", outcome = "Y",
    labels = c(A = "A", Y = "Y", U = "Unmeasured Confounder"),
    coords = list(x = c(A = 0, Y = 0.3, U = 0.2), y = c(A = 0, Y = 0.1, U = 0.1))
)

plot_dag(dag_conf_unf)





# Step 1: Define DAG
dag_sel <- dagify(
    Y ~ A + L,
    A ~ L,
    S ~ A + L,
    coords = list(
        L = c(0, 1),
        A = c(1, 1),
        Y = c(2, 1),
        S = c(1.5, 0)
    )
)


# Step 2: Extract edges
edges_df <- as.data.frame(dagitty::edges(dag_sel))
colnames(edges_df) <- c("from", "to")
node_names <- unique(c(edges_df$from, edges_df$to))

layout_df <- data.frame(
    name = node_names,
    x = sapply(node_names, function(n) coords[[n]][1]),
    y = sapply(node_names, function(n) coords[[n]][2])
)

# Step 4: Make graph with explicit node list
dag_graph <- graph_from_data_frame(
  d = edges_df,
  vertices = layout_df,
  directed = TRUE
)

# Step 5: Plot it
ggraph(dag_graph, layout = "manual", x = layout_df$x, y = layout_df$y) +
  geom_edge_link(
    aes(filter = !(from == "L" & to == "Y")),
    arrow = arrow(length = unit(0.3, "cm"), type = "closed"),
    end_cap = circle(3, "mm")
  ) +
  geom_edge_arc(
    aes(filter = from == "L" & to == "Y"),
    curvature = -0.6,
    arrow = arrow(length = unit(0.3, "cm"), type = "closed"),
    end_cap = circle(3, "mm")
  ) +
  geom_rect(
    data = subset(layout_df, name == "S"),
    aes(xmin = x - 0.1, xmax = x + 0.1,
        ymin = y - 0.1, ymax = y + 0.1),
    inherit.aes = FALSE,
    color =
node_names <- unique(c(edges_df$from, edges_df$to))
coords <- coordinates(dag_sel)

# Which node names are missing from coordinates?
missing <- setdiff(node_names, names(coords))
print(missing)
dag_sel <- dagify(
    Y ~ A + L,
    A ~ L,
    S ~ A + L,
    coords = list(
        L = c(0, 1),
        A = c(1, 1),
        Y = c(2, 1),
        S = c(1.5, 0)
    )
)

coordinates(dag_sel)


dag_sel <- dagify(
    Y ~ A + L,
    A ~ L,
    S ~ A + L
)

coordinates(dag_sel) <- list(
    L = c(0, 1),
    A = c(1, 1),
    Y = c(2, 1),
    S = c(1.5, 0)
)
coordinates(dag_sel)


# install.packages("DiagrammeR")


gr <- grViz("
digraph SelectionBias {
  # Left-to-right layout
  rankdir = LR;

  # Nodes: default is ellipse; override S to be a box
  node [shape = oval, fontname = Helvetica];
  S [shape = box];

  # Edges
  L -> A;
  A -> Y;
  L -> Y [constraint = false, arrowhead = normal, color = black];
  L -> S;
  A -> S;
}
"
)

svg_text <- export_svg(gr)

# 3. Write out as PNG (or keep as SVG)
rsvg_png(charToRaw(svg_text), "plots/DAG/selection_bias2.png",
         width = 300, height = 150)

# confounder

grViz("
digraph Confounding {

  layout = neato;
  node[shape = oval, fontname = Helvetica];

  U [label = \"U\", pos = \"-0.5,1!\"];
  A [label = \"A\", pos = \"0,0!\"];
  Y [label = \"Y\", pos = \"2,0!\"];

  A -> Y;
  U -> A;
  U -> Y;
}
") -> gr

svg_text <- export_svg(gr)

svg_text <- gsub("background-color:[^;'\"]+;?", "", svg_text)

# 3. Write out as PNG (or keep as SVG)
rsvg_png(charToRaw(svg_text), "plots/DAG/confounding.png",
         width = 600, height = 300)

# simple

grViz("
digraph Confounding {
  rankdir = LR;
  node [shape = oval, fontname = Helvetica];
  Z [label = \"Z\"];
  A [label = \"A\"];
  Y [label = \"Y\"];
  Z -> A;
  A -> Y;
}
") -> gr

svg_text <- export_svg(gr)

svg_text <- gsub("background-color:[^;'\"]+;?", "", svg_text)

# 3. Write out as PNG (or keep as SVG)
rsvg_png(charToRaw(svg_text), "plots/DAG/simple.png",
    width = 600, height = 300
)

# Perfect 

grViz("
digraph Confounding {
  rankdir = LR;
  node[shape = oval, fontname = Helvetica, style = filled, fillcolor = white];
  graph [bgcolor = white, pad = 0.3];

  A [label = \"A\", pos = \"0,0!\"];
  Y [label = \"Y\", pos = \"1,0!\"];
  D_pad [label = \"\", pos = \"2,0!\", width = 0.1, height = 0.1, style = invis];

  A -> Y;
}
") -> gr

svg_text <- export_svg(gr)

svg_text <- gsub("background-color:[^;'\"]+;?", "", svg_text)

# 3. Write out as PNG (or keep as SVG)
rsvg_png(charToRaw(svg_text), "plots/DAG/simple and perfect.png",
  width = 300, height = 150
)



# collider

grViz("
digraph Collider {
  rankdir = LR;
  node [shape = oval, fontname = Helvetica];
  L [label = \"L\"];
  A [label = \"A\"];
  Y [label = \"Y\"];
  A -> L;
  A -> Y;
  Y -> L
}
") -> gr

svg_text <- export_svg(gr)

# 3. Write out as PNG (or keep as SVG)
rsvg_png(charToRaw(svg_text), "plots/DAG/collider.png",
    width = 300, height = 150
)

# confounding and collider

grViz("
digraph Collider {
  #rankdir = LR;
  layout = neato;
  node [shape = oval, fontname = Helvetica];
  L [label = \"L\"];
  A [label = \"A\"];
  Y [label = \"Y\"];

  # L, A, Y in a row
  L [pos = \"2.5,1!\"];
  A [pos = \"0,0!\"];
  Y [pos = \"2,0!\"];


  A -> L;
  A -> Y [splines = curved];
  Y -> L;
}
") -> gr

svg_text <- export_svg(gr)

# 3. Write out as PNG (or keep as SVG)
rsvg_png(charToRaw(svg_text), "plots/DAG/collider.png",
    width = 300, height = 150
)

 

grViz("
digraph SelectionBias {
  layout = neato;
  node [shape = oval, fontname = Helvetica, fixedsize = true, width = 0.6];

  L [label = \"L\", pos = \"0,1!\"];
  A [label = \"A\", pos = \"1,2!\"];
  Y [label = \"Y\", pos = \"2,1!\"];
  S [label = \"S\", shape = box, pos = \"1,0!\"];

  L -> A;
  A -> Y;
  L -> Y;
  A -> S;
  L -> S;
}
")


grViz("
digraph BackdoorClosed {
  layout = neato;
  node [shape = oval, fontname = Helvetica, fixedsize = true, width = 0.6];

  I [label = \"I\",  pos = \"0,2!\"];
  A [label = \"A\", pos = \"1,1!\"];
  Y [label = \"Y\", pos = \"2,1!\"];
  H [label = \"H\",shape = box, pos = \"1,2!\"];

  I -> A;
  A -> Y;
  H -> Y;
  H -> A;
}
") -> gr

# Export as SVG and convert to PNG
svg_text <- export_svg(gr)
rsvg_png(charToRaw(svg_text), "plots/DAG/condition on confounder.png", width = 300, height = 150)





grViz("
digraph Collider {
  layout = neato;
  node [shape = oval, fontname = Helvetica];

  A [label = \"A\", pos = \"0,1!\"];
  S [label = \"S\", pos = \"2,0!\"];
  Y [label = \"Y\", pos = \"3,1!\"];
  I [label = \"I\", pos = \"1,0!\", fontname = Helvetica, style=bold];

  A -> I;
  S -> I;
  S -> Y;
}
") -> gr

# Export as SVG and convert to PNG
svg_text <- export_svg(gr)
rsvg_png(charToRaw(svg_text), "plots/DAG/income_collider.png", width = 300, height = 150)



## Updates after july 

# Presciption
grViz("
digraph Prescription {
  rankdir = LR;
  node [shape = oval, fontname = Helvetica];

  I [label = \"I\"];
  L [label = \" L\"];
  Z [label = \" Z\"];
  Y [label = \" Y\"];

  I -> Y;
  L -> Z;
  L -> Y;
  Z -> Y;
}
") -> gr

# Export as SVG and convert to PNG
svg_text <- export_svg(gr)
rsvg_png(charToRaw(svg_text), "plots/DAG/prescription.png", width = 300, height = 150)

# Dispension

grViz("
digraph Dispensation {
  rankdir = LR;
  node [shape = oval, fontname = Helvetica];

  I [label = \" I\"];
  L [label = \" L\"];
  D [label = \" D\"];
  Y [label = \" Y\"];

  I -> D;
  I -> Y;
  L -> D;
  L -> Y;
  D -> Y;
}
") -> gr

# Export as SVG and convert to PNG
svg_text <- export_svg(gr)

rsvg_png(charToRaw(svg_text), "plots/DAG/dispension.png", width = 300, height = 150)



grViz("
digraph DAG {

  layout = neato;
  node [shape = oval, fontname = Helvetica];

  // Node positions to match hand-drawn layout
  A [label = \"A\", pos = \"2,1!\"];
  Y [label = \"Y\", pos = \"4,1!\"];

  I [label = \"I\", pos = \"0,1!\"];
  L [label = \"L\", pos = \"3,2!\"];
  U [label = \"U\", pos = \"2,0!\"];
  #V [label = \"V\", pos = \"3.5,0!\"];

  // Directed edges
 
  A -> Y;

  I -> A;

  Y -> L;
  A -> L
  U -> A;
  U -> Y;
  #V -> Y
}
") -> gr

# Export as SVG and convert to PNG
svg_text <- export_svg(gr)

rsvg_png(charToRaw(svg_text), "plots/DAG/dispension and prescription.png", width = 1200, height = 600)


## About predictions 

grViz("
digraph DAG {

  layout = neato;
  node [shape = oval, fontname = Helvetica];

  // Node positions to match hand-drawn layout
  Z [label = \"Z\", pos = \"0,1!\"];
  A [label = \"A\", pos = \"2,1!\"];
  Y [label = \"Y\", pos = \"4,1!\"];

  L [label = \"L\", pos = \"4,0!\"];
  U [label = \"U\", pos = \"2,0!\"];

  // Directed edges
  Z -> A;

  A -> Y;


  L -> Y;

  U -> A;
  U -> Y;
}
") -> gr

# Export as SVG and convert to PNG
svg_text <- export_svg(gr)

rsvg_png(charToRaw(svg_text), "plots/DAG/Display selection bias from too strong prediction of treatment.png", width = 1200, height = 600)


## Models overview

DiagrammeR::grViz("               # All instructions are within a large character string
digraph surveillance_diagram {    # 'digraph' means 'directional graph', then the graph name

  graph [layout = neato,overlap = false, splines = true,  # layout algorithm
         rankdir = TB,    
         fontsize = 10]

  node[
    shape = circle, # shape = circle
    # fixedsize = true
    # width = 3
  ]
  
  classic   [label = <<B>Classical<BR/>Approach</B>>, pos = \"0,10!\", bold = true];
  causal [label = <<B>Causal<BR/>Approach</B>>, pos = \"5,10!\"];
  cox  [label = 'Cox\nModel', pos = \"0,7!\"];
  cox_ip  [label = 'MSM\nby\nIP weighted\n marginal Cox', pos = \"0,5!\"];
  snm  [label = 'Outcome\nModel', pos = \"7,5!\"];
  msm  [label = 'MSM\nby\nlogistic reg.', pos = \"3,5!\"];
  ## person time
  pp  [label = 'Person\nTime', pos = \"7,7!\"];
  pps  [label = 'Predict\non\nPerson\nTime\nExpanded', pos = \"7,3!\"];
  sps  [label = 'Predict\non\nStudy\nTime\nExpanded', pos = \"3,3!\"];
  gform  [label = 'Parametric\ng-formula', pos = \"7,1!\"];
  ipw  [label = 'IP weights', pos = \"3,7!\"];
  SC   [label = 'Marginal HR(t) \n(Constant \nif \nCox-MSM)', pos = \"3,1!\",fontcolor = darkgreen,
                                      color = darkgreen];
  
  MCS   [label = 'Marginal \nand \nConditional\nSurvival', pos = \"0,1!\",fontcolor = darkgreen,
                                      color = darkgreen];                                    
  final   [label = 'Conditional HR(t)\nif\nneeded', pos = \"9,1!\",fontcolor = darkgreen,
                                      color = darkgreen];
  CC   [label = 'Conditional HR\n(Constant)', pos = \"-2,7!\",fontcolor = darkgreen,
                                      color = darkgreen];

  # edges
  #######
  classic -> cox[color = black, constraint = true]
  causal -> ipw[color = black, constraint = true]
  causal -> pp[color = black, constraint = true]
  ipw -> pp[color = black, constraint = true]
  pp -> msm[color = black, constraint = true,
   label = 'IP weighted fit', fontcolor = grey]
  msm -> sps[color = black, constraint = true]
  cox -> cox_ip[color = grey, constraint = true, style = dashed]
  pp -> snm[color = black, constraint = true]
  snm -> pps[color = black, constraint = true]
  pps -> gform[color = black, constraint = true]
  ipw -> cox[color = grey, style = dashed,
                          fontcolor = grey,
                          constraint = false]
  cox -> CC[color = darkgreen, style = dashed,
                          fontcolor = darkgreen,
                          constraint = false]

  # grouped edge
   {sps gform cox_ip} -> SC [
                                      fontcolor = darkgreen,
                                      color = darkgreen,
                                      constraint = false,
                                      style = dashed];
                                      
  {cox gform sps} -> MCS [
                                      fontcolor = darkgreen,
                                      color = darkgreen,
                                      constraint = false,
                                      style = dashed];
   { gform} -> final [
                                      fontcolor = darkgreen,
                                      color = darkgreen,
                                      constraint = false,
                                      style = dashed];
}
") -> gr

# Export as SVG and convert to PNG
svg_text <- export_svg(gr)

rsvg_png(charToRaw(svg_text), "plots/DAG/Causal and classic layout.png", width = 10000, height = 5000)


DiagrammeR::grViz("
digraph dependent_censoring {

  graph[
    layout = neato, overlap = false, splines = true, # layout algorithm
    rankdir = LR,
    fontsize = 10
  ]

  node[
    shape = circle, # shape = circle
    # fixedsize = true
    # width = 3
  ]

  age  [label = 'Age\nContinuous',                 pos = '-2,1!']
  nbh  [label = 'Neighbourhood\nA,B,C',       pos = '0,3!']
  A    [label = 'Treatment A\nBinary',           pos = '0,0!']  
  Y    [label = 'Event Y\nSurvival time',             pos = '4,0!']
  I    [label = 'Instrument\nBinary',          pos = '-4,0!']
  C    [label = 'Censoring C\nCensor time',           pos = '3,3!']
  U    [label = 'Health before\nBinary',          pos = '-1,-2!']
  P    [label = 'Gender\nBinary',              pos = '1,1!']

  # Structure for your story
  age -> nbh
  #age -> Y
  U -> Y
  age -> C
  P -> Y
  ## make this line dashed
  P -> C 

  nbh -> C

  # Optional: neighbourhood also affects the event
  nbh -> Y

  # Treatment part (include if relevant)
  age -> A
  # nbh -> A
  A -> Y
  I -> A
  U -> A
}
") -> gr

# Export as SVG and convert to PNG
svg_text <- export_svg(gr)

rsvg_png(charToRaw(svg_text), "plots/DAG/Causal simulation 1.png", width = 10000, height = 5000)


## what is the resulting treatment model, and resulting censor model. 




## adjusted version

DiagrammeR::grViz("
digraph dependent_censoring {

  graph[layout = neato, overlap = false, splines = true, 
    rankdir = LR,
    fontsize = 10
  ];

  node[
    shape = circle, # shape = circle
    # fixedsize = true
    # width = 3
  ];

  age[label = 'Age\nContinuous', shape = box, pos = '-2,1!'];
  nbh[label = 'Neighbourhood\nA,B,C', shape = box, pos = '0,3!'];
  A[label = 'Treatment A\nBinary',           pos = '0,0!'];
  Y[label = 'Event Y\nSurvival time',             pos = '4,0!'];
  I[label = 'Instrument I\nBinary', shape = box, pos = '-4,0!'];
  C[label = 'Censoring C\nCensor time',           pos = '3,3!'];
  U[label = 'Health before\nBinary', shape = box, pos = '-1,-2!'];
  P[label = 'Gender\nBinary', shape = box, pos = '1,1!'];
  
  # Structure for your story
  age -> nbh
  #age -> Y
  U -> Y
  age -> C
  P -> Y
  ## make this line dashed
  P -> C [style = dashed];

  nbh -> C

  # Optional: neighbourhood also affects the event
  nbh -> Y

  # Treatment part (include if relevant)
  age -> A
  # nbh -> A
  A -> Y
  I -> A
  U -> A
}
") -> gr

# Export as SVG and convert to PNG
svg_text <- export_svg(gr)

rsvg_png(charToRaw(svg_text), "plots/DAG/Causal simulation 1_adjusted.png", width = 10000, height = 5000)




## adjusted version

DiagrammeR::grViz("
digraph dependent_censoring {

  graph[layout = neato, overlap = false, splines = true,
    rankdir = LR,
    fontsize = 10
  ];

  node[
    shape = circle, # shape = circle
    # fixedsize = true
    # width = 3
  ];

  age[label = 'Age\nContinuous',  pos = '-2,1!'];
  nbh[label = 'Neighbourhood\nA,B,C',  pos = '0,3!'];
  A[label = 'Treatment A\nBinary',           pos = '0,0!'];
  Y[label = 'Event Y\nSurvival time',             pos = '4,0!'];
  I[label = 'Instrument I\nBinary',  pos = '-4,0!'];
  C[label = 'Censoring C\nCensor time',           pos = '3,3!'];
  U[label = 'Health before\nBinary',  pos = '-1,-2!'];
  P[label = 'Gender\nBinary',  pos = '3.5,-1!'];
  I[label = 'Income\nContinuous',  pos = '2.5,-2!'];

  # Structure for your story
  age -> nbh
  #age -> Y
  U -> Y
  age -> C
  P -> Y
  ## make this line dashed
  P -> I 
  A -> I
  nbh -> C

  # Optional: neighbourhood also affects the event
  nbh -> Y

  # Treatment part (include if relevant)
  age -> A
  # nbh -> A
  A -> Y
  
  U -> A
}
") -> gr

# Export as SVG and convert to PNG
svg_text <- export_svg(gr)

rsvg_png(charToRaw(svg_text), "plots/DAG/Causal simulation 2.png", width = 10000, height = 5000)
