Sys.setenv(LANGUAGE = "en")
# ============================================================
# Publication-ready study flow (2-panel) - WORKING DOT
# Panel A: Two-sample MR (GERD -> psychiatric outcomes)
# Panel B: Post-GWAS interpretation + UKB validation
# Exports: PDF + PNG
# ============================================================

pkgs <- c("DiagrammeR", "DiagrammeRsvg", "rsvg")
to_install <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(to_install)) install.packages(to_install)

library(DiagrammeR)
library(DiagrammeRsvg)
library(rsvg)

# ---- Edit text here (avoid special arrows; use plain text) ----
exposure_label <- "Exposure\\nGastroesophageal reflux disease (GERD)"

outcome_label <- paste(
  "Outcomes",
  "Psychiatric traits",
  "- Depression",
  "- Anxiety disorders",
  "- Sleep disorders",
  "- Mood disorders",
  "- Substance use",
  "- Smoking dependency",
  sep = "\\n"
)

conf_label <- paste(
  "Confounders (observational validation)",
  "Smoking; Alcohol; BMI",
  "Townsend deprivation index; Physical activity",
  sep = "\\n"
)

mr_text <- paste(
  "Two-sample MR (DMRdb)",
  "Primary: IVW",
  "Sensitivity: MR-Egger / weighted median / MR-RAPS",
  "Criteria: >= 3 SNPs; Multiple testing: FDR",
  sep = "\\n"
)

ukb_text <- "UK Biobank validation\\nMultivariable models + FDR"

dot <- sprintf("
digraph Fig {

  graph [
    rankdir=TB,
    bgcolor=\"white\",
    fontname=\"Helvetica\",
    fontsize=11,
    nodesep=0.45,
    ranksep=0.60
  ];

  node [
    fontname=\"Helvetica\",
    fontsize=11,
    shape=box,
    style=\"rounded,filled\",
    penwidth=1.2
  ];

  edge [
    fontname=\"Helvetica\",
    fontsize=10,
    color=\"#333333\",
    penwidth=1.2,
    arrowsize=0.8
  ];

  // =========================
  // PANEL A: MR design
  // =========================
  subgraph cluster_A {
    label=\"A  Two-sample Mendelian randomization (primary analysis)\";
    labelloc=t;
    fontsize=12;
    color=\"#DDDDDD\";
    style=\"rounded\";

    IV   [label=\"Instrumental variables\\n(SNPs)\", fillcolor=\"#F7F7F7\", color=\"#333333\"];
    CONF [label=\"%s\", fillcolor=\"#FFF7E6\", color=\"#8A6D00\"];
    EXP  [label=\"%s\", fillcolor=\"#FFF2F2\", color=\"#B00020\"];
    OUT  [label=\"%s\", fillcolor=\"#F2F7FF\", color=\"#0B57D0\"];
    MR   [label=\"%s\", shape=note, style=\"filled\", fillcolor=\"#FFFFFF\", color=\"#777777\", fontsize=10];

    // Main MR path
    IV  -> EXP [color=\"#B00020\", penwidth=2.2];
    EXP -> OUT [color=\"#B00020\", penwidth=2.2];

    // Confounding (shown only for observational validation context)
    CONF -> EXP [style=dashed, color=\"#8A6D00\", constraint=false];
    CONF -> OUT [style=dashed, color=\"#8A6D00\", constraint=false];

    // MR methods note (no layout forcing)
    EXP -> MR [style=dotted, arrowhead=none, color=\"#777777\", constraint=false];

    // Assumption callouts (notes)
    A1 [label=\"(1) Relevance:\\nSNPs associated with GERD\", shape=note, fillcolor=\"#FFFFFF\", color=\"#B00020\", fontsize=10];
    A2 [label=\"(2) Independence:\\nNo association with confounders\", shape=note, fillcolor=\"#FFFFFF\", color=\"#B00020\", fontsize=10];
    A3 [label=\"(3) Exclusion restriction:\\nNo direct SNP-to-outcome pathway\\n(pleiotropy checks)\", shape=note, fillcolor=\"#FFFFFF\", color=\"#B00020\", fontsize=10];

    // Link callouts without disturbing layout
    IV  -> A1 [style=dashed, arrowhead=none, color=\"#B00020\", constraint=false];
    IV  -> A2 [style=dashed, arrowhead=none, color=\"#B00020\", constraint=false];
    OUT -> A3 [style=dashed, arrowhead=none, color=\"#B00020\", constraint=false];

    // Gentle alignment inside panel A
    { rank=same; IV; CONF; }
    { rank=same; EXP; MR; }
  }

  // =========================
  // PANEL B: Post-GWAS + validation
  // =========================
  subgraph cluster_B {
    label=\"B  Post-GWAS interpretation and validation\";
    labelloc=t;
    fontsize=12;
    color=\"#DDDDDD\";
    style=\"rounded\";

    node [fillcolor=\"#FFFFFF\", color=\"#333333\"];

    LDSC  [label=\"LDSC\\nGenetic correlation\"];
    MTAG  [label=\"MTAG + CPASSOC\\nShared loci\"];
    COLOC [label=\"Colocalization\\n(coloc / HyPrColoc)\"];
    GENE  [label=\"Gene prioritization\\n(SMR / TWAS / MAGMA)\"];
    UKB   [label=\"%s\", fillcolor=\"#FFFFFF\", color=\"#333333\"];

    LDSC -> MTAG -> COLOC -> GENE -> UKB;
  }

  // Force vertical order: Panel A above Panel B (invisible edge)
  OUT -> LDSC [style=invis];

}
", conf_label, exposure_label, outcome_label, mr_text, ukb_text)

# If error again, print DOT to locate exact line:
# cat(dot)

g <- grViz(dot)
g

# Export high-quality
svg <- export_svg(g)
rsvg_pdf(charToRaw(svg), file = "StudyFlow_clean.pdf", width = 12, height = 7)
rsvg_png(charToRaw(svg), file = "StudyFlow_clean.png", width = 2800)

cat("Saved: StudyFlow_clean.pdf and StudyFlow_clean.png\n")
# ---- Export PNG (high resolution) ----
library(DiagrammeRsvg)
library(rsvg)

svg <- export_svg(g)

# 3000–5000 px width is usually publication-quality
rsvg_png(charToRaw(svg), file = "StudyFlow_clean.png", width = 4000)

cat("Saved: StudyFlow_clean.png\n")

##################################################################################################################

# ============================================================
# MR model figure (like your example) - single direction
# Exports high-res PNG
# ============================================================

pkgs <- c("DiagrammeR", "DiagrammeRsvg", "rsvg")
to_install <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(to_install)) install.packages(to_install)

library(DiagrammeR)
library(DiagrammeRsvg)
library(rsvg)

# -------------------------
# Edit labels (match your manuscript)
# -------------------------
exposure_label <- "Exposure\nGERD"
outcome_label  <- "Outcome\nPsychiatric traits\nDepression; Anxiety\nSleep disorders; Mood disorders\nSubstance use; Smoking dependency"
conf_label     <- "Confounders\nSmoking; Alcohol; BMI\nTDI; Physical activity"

mr_methods <- "Estimate association\nIVW (primary) + sensitivity\n(FDR correction)"

# -------------------------
# DOT diagram (fixed layout like the example)
# -------------------------
dot <- sprintf("
digraph MR {
  graph [
    layout=neato,
    overlap=false,
    splines=polyline,
    bgcolor=white,
    fontname=Helvetica
  ];

  node [
    shape=box,
    style=\"rounded\",
    fontname=Helvetica,
    fontsize=14,
    color=black
  ];

  edge [fontname=Helvetica, fontsize=12, color=black, penwidth=1.6, arrowsize=0.9];

  # --- Main boxes (positions are fixed) ---
  GI   [label=\"Genetic\\ninstruments\\n(SNPs)\", pos=\"1.2,2.4!\", width=2.2, height=1.0];
  EXP  [label=\"%s\", pos=\"5.0,2.4!\", width=2.1, height=0.95];
  OUT  [label=\"%s\", pos=\"9.1,2.4!\", width=2.6, height=1.4];
  CONF [label=\"%s\", pos=\"9.1,4.6!\", width=2.6, height=1.0];

  # --- Assumption text boxes ---
  A1 [label=\"Assumption 1: Genetic variants\\nare associated with exposure\", pos=\"3.4,3.05!\", shape=box, style=\"rounded\", fontsize=12];
  A2 [label=\"Assumption 2: Genetic variants are\\nindependent of confounders\", pos=\"4.6,5.25!\", shape=box, style=\"rounded\", fontsize=12];
  A3 [label=\"Assumption 3: Genetic variants affect\\noutcome only through exposure\", pos=\"4.9,0.70!\", shape=box, style=\"rounded\", fontsize=12];

  # --- Method annotation (center, plain text) ---
  METH [label=\"%s\", pos=\"7.0,2.65!\", shape=plaintext, fontsize=12];

  # --- Core causal arrows (solid) ---
  GI  -> EXP [label=\"Instrument selection\", labeldistance=1.6, labelangle=0];
  EXP -> OUT [label=\"\", penwidth=1.8];

  # Confounding arrows (solid, like example)
  CONF -> EXP [penwidth=1.4];
  CONF -> OUT [penwidth=1.4];

  # --- Dashed forbidden paths + X markers (like example) ---
  # X near top dashed
  XTOP [shape=plaintext, label=\"X\", pos=\"7.6,5.15!\", fontsize=34];

  # X near bottom dashed
  XBOT [shape=plaintext, label=\"X\", pos=\"7.2,0.55!\", fontsize=34];

  # Top dashed: GI -> (around) -> CONF (Assumption 2)
  GI -> XTOP [style=dashed, arrowhead=none];
  XTOP -> CONF [style=dashed];

  # Bottom dashed: GI -> (around) -> OUT (Assumption 3)
  GI -> XBOT [style=dashed, arrowhead=none];
  XBOT -> OUT [style=dashed];

  # Connect assumptions to the relevant parts (dotted, no arrows)
  A1 -> EXP  [style=dotted, arrowhead=none];
  A2 -> CONF [style=dotted, arrowhead=none];
  A3 -> OUT  [style=dotted, arrowhead=none];

  # Gentle alignment
  {rank=same; GI; EXP; OUT;}
}
", exposure_label, outcome_label, conf_label, mr_methods)

g <- grViz(dot)
g

# -------------------------
# Export PNG (high resolution)
# -------------------------
svg <- export_svg(g)

# Choose width depending on journal:
# - single-column (~3.3 in @ 600 dpi)  => ~2000 px
# - double-column (~7.0 in @ 600 dpi)  => ~4200 px
rsvg_png(charToRaw(svg), file = "MR_model_GERD_psych.png", width = 4200)

cat("Saved: MR_model_GERD_psych.png\n")


#################################################################################
######################################################################################

# ============================================================
# Publication-ready MR flow (example-style, colored)
#   - Single direction MR: SNPs -> GERD -> Psychiatric outcomes
#   - Orthogonal dashed assumption frames + X markers
#   - Beige cards + header bars
# Exports: PNG
# ============================================================

pkgs <- c("DiagrammeR", "DiagrammeRsvg", "rsvg")
to_install <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(to_install)) install.packages(to_install)

library(DiagrammeR)
library(DiagrammeRsvg)
library(rsvg)

# -------------------------
# EDIT TEXT (match your paper)
# -------------------------
GERD_cases <- "129,080"
GERD_ctrl  <- "473,524"

outcome_list <- paste(
  "Depression",
  "Anxiety disorders",
  "Sleep disorders",
  "Mood disorders",
  "Substance use",
  "Smoking dependency",
  sep = "<BR/>"
)

conf_list <- paste(
  "(i) Smoking<BR/>",
  "(ii) Alcohol consumption<BR/>",
  "(iii) Body mass index<BR/>",
  "(iv) Townsend deprivation index<BR/>",
  "(v) Physical activity",
  sep = ""
)

mr_methods <- paste(
  "<B>Primary MR method</B><BR ALIGN='LEFT'/>",
  "(i) Inverse-variance weighted (IVW)<BR ALIGN='LEFT'/>",
  "<BR ALIGN='LEFT'/>",
  "<B>Sensitivity analyses</B><BR ALIGN='LEFT'/>",
  "(ii) MR-Egger<BR ALIGN='LEFT'/>",
  "(iii) Weighted median<BR ALIGN='LEFT'/>",
  "(iv) MR-RAPS<BR ALIGN='LEFT'/>",
  "(v) MR-PRESSO<BR ALIGN='LEFT'/>",
  "(vi) Maximum likelihood<BR ALIGN='LEFT'/>",
  "<BR ALIGN='LEFT'/>",
  "<B>Multiple testing</B>: FDR",
  sep = ""
)

# -------------------------
# STYLE (close to your example)
# -------------------------
col_red   <- "#B00020"
col_blue  <- "#0B57D0"
col_tan   <- "#B8A48B"
card_fill <- "#F4EFE8"
hdr_fill  <- "#E6D9C8"
border    <- "#D8CBBB"
text_gray <- "#6B6B6B"

dot <- sprintf("
digraph MR {

  graph [
    layout=neato,
    splines=ortho,
    overlap=false,
    bgcolor=white,
    fontname=Helvetica,
    fontsize=12
  ];

  node [fontname=Helvetica];
  edge [fontname=Helvetica, arrowsize=0.9];

  // ==========================================================
  // MAIN BOXES (fixed positions) — tuned for clean spacing
  // ==========================================================
  IV [shape=box, style=\"rounded,filled\", fillcolor=\"%s\", color=\"%s\", penwidth=1.2,
      label=< <TABLE BORDER=\"0\" CELLBORDER=\"0\" CELLPADDING=\"7\">
        <TR><TD ALIGN=\"CENTER\"><B>Instrumental variables</B><BR/>(SNPs)</TD></TR>
      </TABLE> >,
      pos=\"1.2,3.0!\", width=2.55, height=0.95];

  EXP [shape=box, style=\"rounded,filled\", fillcolor=\"%s\", color=\"%s\", penwidth=1.2,
      label=< <TABLE BORDER=\"0\" CELLBORDER=\"0\" CELLPADDING=\"7\">
        <TR><TD BGCOLOR=\"%s\" ALIGN=\"CENTER\">
          <FONT COLOR=\"%s\"><B>Exposure</B></FONT>
        </TD></TR>
        <TR><TD ALIGN=\"CENTER\">
          <B>Gastroesophageal reflux disease (GERD)</B><BR/>
          n case = %s<BR/>n control = %s
        </TD></TR>
      </TABLE> >,
      pos=\"4.3,3.0!\", width=3.65, height=1.15];

  OUT [shape=box, style=\"rounded,filled\", fillcolor=\"%s\", color=\"%s\", penwidth=1.2,
      label=< <TABLE BORDER=\"0\" CELLBORDER=\"0\" CELLPADDING=\"7\">
        <TR><TD BGCOLOR=\"%s\" ALIGN=\"CENTER\">
          <FONT COLOR=\"%s\"><B>Outcomes</B></FONT>
        </TD></TR>
        <TR><TD ALIGN=\"LEFT\">%s</TD></TR>
      </TABLE> >,
      pos=\"8.6,1.35!\", width=3.15, height=1.65];

  CONF [shape=box, style=\"rounded,filled\", fillcolor=\"%s\", color=\"%s\", penwidth=1.2,
      label=< <TABLE BORDER=\"0\" CELLBORDER=\"0\" CELLPADDING=\"7\">
        <TR><TD BGCOLOR=\"%s\" ALIGN=\"CENTER\"><B>Confounders</B></TD></TR>
        <TR><TD ALIGN=\"LEFT\">%s</TD></TR>
      </TABLE> >,
      pos=\"8.6,4.65!\", width=3.15, height=1.35];

  METHODS [shape=plaintext, fontsize=11,
      label=< <TABLE BORDER=\"0\" CELLBORDER=\"0\" CELLPADDING=\"0\">
        <TR><TD ALIGN=\"LEFT\"><FONT COLOR=\"#8A6D00\">%s</FONT></TD></TR>
      </TABLE> >,
      pos=\"6.55,3.05!\" ];

  // ==========================================================
  // MAIN ARROWS (solid, clean)
  // ==========================================================
  IV  -> EXP [color=\"%s\", penwidth=2.6];
  EXP -> OUT [color=\"%s\", penwidth=2.6];

  CONF -> EXP [color=\"%s\", penwidth=2.2];
  CONF -> OUT [color=\"%s\", penwidth=2.2];

  // ==========================================================
  // ASSUMPTION 1 TEXT (center-left)
  // ==========================================================
  A1 [shape=plaintext, fontsize=12,
      label=< <FONT COLOR=\"%s\"><B>Assumption 1</B></FONT><BR/>
             <FONT COLOR=\"%s\">IVs are strongly associated with exposure</FONT> >,
      pos=\"2.75,3.72!\" ];

  // ==========================================================
  // ORTHOGONAL DASHED FRAMES (Assumption 2 and 3)
  // We route using invisible corner points to keep it rectangular.
  // ==========================================================

  // --- Top frame path (IV -> up-left corner -> across top -> to CONF) ---
  tL  [shape=point, label=\"\", width=0.01, pos=\"1.2,5.55!\", style=invis];
  tX  [shape=point, label=\"\", width=0.01, pos=\"5.15,5.55!\", style=invis];
  tR  [shape=point, label=\"\", width=0.01, pos=\"8.6,5.55!\", style=invis];

  XTOP [shape=plaintext, fontsize=40, fontcolor=\"%s\", label=\"✕\", pos=\"5.15,5.55!\" ];

  IV -> tL  [style=dashed, color=\"%s\", penwidth=2.2, arrowhead=none];
  tL -> tX  [style=dashed, color=\"%s\", penwidth=2.2, arrowhead=none];
  tX -> tR  [style=dashed, color=\"%s\", penwidth=2.2, arrowhead=none];
  tR -> CONF [style=dashed, color=\"%s\", penwidth=2.2];

  A2 [shape=plaintext, fontsize=12,
      label=< <FONT COLOR=\"%s\"><B>Assumption 2</B></FONT><BR/>
             <FONT COLOR=\"%s\">IVs are independent of confounders</FONT> >,
      pos=\"3.8,5.05!\" ];

  // --- Bottom frame path (IV -> down-left corner -> across bottom -> to OUT) ---
  bL  [shape=point, label=\"\", width=0.01, pos=\"1.2,0.25!\", style=invis];
  bX  [shape=point, label=\"\", width=0.01, pos=\"5.15,0.25!\", style=invis];
  bR  [shape=point, label=\"\", width=0.01, pos=\"8.6,0.25!\", style=invis];

  XBOT [shape=plaintext, fontsize=40, fontcolor=\"%s\", label=\"✕\", pos=\"5.15,0.25!\" ];

  IV -> bL  [style=dashed, color=\"%s\", penwidth=2.2, arrowhead=none];
  bL -> bX  [style=dashed, color=\"%s\", penwidth=2.2, arrowhead=none];
  bX -> bR  [style=dashed, color=\"%s\", penwidth=2.2, arrowhead=none];
  bR -> OUT [style=dashed, color=\"%s\", penwidth=2.2];

  A3 [shape=plaintext, fontsize=12,
      label=< <FONT COLOR=\"%s\"><B>Assumption 3</B></FONT><BR/>
             <FONT COLOR=\"%s\">IVs are not directly related to outcomes</FONT> >,
      pos=\"3.8,0.85!\" ];

}
",
# IV
card_fill, border,
# EXP
card_fill, border, hdr_fill, col_red, GERD_cases, GERD_ctrl,
# OUT
card_fill, border, hdr_fill, col_blue, outcome_list,
# CONF
card_fill, border, hdr_fill, conf_list,
# METHODS
mr_methods,
# main arrows
col_red, col_red,
col_tan, col_tan,
# A1
col_red, text_gray,
# XTOP + top dashed
col_red, col_red, col_red, col_red, col_red,
# A2
col_red, text_gray,
# XBOT + bottom dashed
col_red, col_red, col_red, col_red, col_red,
# A3
col_red, text_gray
)

g <- grViz(dot)
g

# Export high-res PNG (double-column quality)
svg <- export_svg(g)
rsvg_png(charToRaw(svg), file = "MR_flow_publication.png", width = 5200)

cat("Saved: MR_flow_publication.png\n")
