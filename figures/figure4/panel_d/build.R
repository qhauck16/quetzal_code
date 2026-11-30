# Figure 4, panel d. Sourced by ../compose.R. Must leave `panel_d`.
#
# Rebuild just this panel:   Rscript compose.R d
#
# d. LeafCutter results show upregulation of both alt 3'ss and 5'ss.
#    A single pie of splice-event types over every differential
#    junction, percentages ON the wedges.
#
# Instance: ylpm1 / 20v60 / dpsi0.01_fc2.5 (N = 2460 junctions):
#   alt 3'ss 30.3, alt 5'ss 50.1, canonical 1.1, other 12.8, skipped 5.7
# Same threshold family as figure 3 panel d.

if (!exists("QROOT")) QROOT <- local({ d <- normalizePath(getwd())   # quetzal_code root
  while (!file.exists(file.path(d, ".quetzal_root"))) { if (dirname(d) == d) stop("run from inside quetzal_code/"); d <- dirname(d) }
  d })
D_DIR <- file.path(QROOT, "leafcutter_analyses/diff_splicing/unified_results/ylpm1/20v60/dpsi0.01_fc2.5")

panel_d <- panel_cached("d", local({
  df <- fread(file.path(D_DIR, "df_final.tsv"), data.table = FALSE)
  if (nrow(df) != 2460) message("[panel d] df_final has ", nrow(df), " rows (published: 2460)")

  d_pie <- df %>%
    count(type) %>%
    mutate(prop  = n / sum(n),
           label = sprintf("%.1f%%", prop * 100))

  d_lvl <- sort(unique(d_pie$type))
  d_pal <- setNames(RColorBrewer::brewer.pal(5, "Set2"), d_lvl)

  # Drawn pie radius in inches. coord_equal makes the pie HEIGHT-limited
  # and patchwork settles the drawn height only at layout time, so this
  # is measured from the render rather than computed from the box width.
  # Update it if ROW_H or the inset box below changes.
  D_PIE_R_IN <- 0.580

  # Percentages sit ON the wedges; the two slivers (5.7 / 1.1%) get a
  # boxed label straddling the rim on their own mid-ray. See
  # ../scripts/pie_chart.R.
  pie <- pie_labels_on_wedges(d_pie, "type", d_pal,
                              levels_order = d_lvl,
                              pie_r_in = D_PIE_R_IN,
                              label_pt = SIZE_BASE * 0.85,
                              family = FONT_FAMILY)
  pie_leg <- pie_legend_grob(d_pie, "type", d_pal, levels_order = d_lvl,
                             label_pt = SIZE_BASE * 0.85,
                             family = FONT_FAMILY)

  # Title lives on a void plot behind the pie so the pie itself keeps
  # coord_equal (a title on the pie would be pushed around by it).
  # An EMPTY ggplot has no scale range, so an annotate() on it centres
  # itself instead of honouring its coordinates -- coord_cartesian
  # pins a 0..1 frame to place against. labs(x/y = NULL) kills the
  # stray "x"/"y" axis titles theme_publication would otherwise draw.
  frame <- ggplot() +
    labs(title = paste0("LeafCutter results show upregulation\n",
                        "of both alt 3'ss and 5'ss"),
         x = NULL, y = NULL) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE, clip = "off") +
    theme_publication() +
    theme(plot.title   = element_text(hjust = 0.5),
          axis.line    = element_blank(),
          axis.ticks   = element_blank(),
          axis.text    = element_blank(),
          panel.border = element_blank(),
          plot.margin  = margin(4, 6, 10, 4, "pt"))   # bottom: keeps "N = " clear of the row below

  wrap_elements(full =
    frame +
      # Centred under the pie (whose inset spans x 0.02-0.66) so it is
      # not read as belonging to the neighbouring colourbar.
      # y > 0 and clip = "off": round digits overshoot the baseline, and a
      # baseline ON the panel edge got the bottom of the 0 clipped.
      annotate("text", x = 0.34, y = 0.015, hjust = 0.5, vjust = 0,
               label = paste0("N = ", nrow(df)),
               size = SIZE_BASE * 0.85 / .pt, family = FONT_FAMILY,
               color = "grey25") +
      inset_element(pie, left = 0.02, bottom = 0.06,
                    right = 0.66, top = 1.00, align_to = "panel") +
      inset_element(wrap_elements(full = pie_leg),
                    left = 0.62, bottom = 0.22,
                    right = 1.00, top = 0.86, align_to = "panel"))
}))
