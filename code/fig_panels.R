### Panels that format_figures.Rmd styles itself (the rest come pre-built from RDS files) ###
# Shared with code/checks/test_fig_layouts.R so the dummy-data test uses the same styling.
# Needs code/fig_specs.R (theme_fig, restyle, reformat_x) and gamlssTools (format_x_axis) loaded first.

birth_line <- geom_vline(xintercept = log(280, base = 10), linewidth = 0.3)

# Fig 1A: sGMV centile fan (make_centile_fan() output, with points)
fig1_panels <- function(fan) {
  list(fan = fan +
         theme_fig() +
         theme(legend.position = "bottom", legend.box = "vertical",
               legend.spacing.y = unit(0, "pt"), legend.margin = margin(0, 0, 0, 0)) +
         labs(x = "Age (years)", y = "Subcortical Gray Matter Volume (mm\u00b3)") +
         guides(fill = "none", color = guide_legend(override.aes = list(size = 2.2))) +
         birth_line)
}

# Fig 2A-C: size-corrected sGMV fan (no points) + sex-difference trajectories
fig2_panels <- function(fan, traject) {
  traj_plot <- function(y, ylab) {
    ggplot(traject) +
      geom_hline(yintercept = 0, color = "gray", linetype = "dashed", linewidth = 0.3) +
      geom_line(aes(x = logAge_days, y = .data[[y]]), color = "#216936FF") +
      theme_fig() +
      theme(legend.position = "none") +
      format_x_axis("log_lifespan_fetal", traject$logAge_days) +
      labs(y = ylab, x = "Age (years)")
  }
  list(
    fan = fan +
      theme_fig() +
      theme(legend.position = "bottom", legend.box = "vertical", legend.title = element_blank(),
            legend.spacing.y = unit(0, "pt"), legend.margin = margin(0, 0, 0, 0),
            legend.box.spacing = unit(2, "pt")) +
      labs(x = "Age (years)", y = "sGMV (mm\u00b3)") +
      guides(fill = "none", color = guide_legend(override.aes = list(size = 2.2))) +
      birth_line,
    sexdiff = traj_plot("centile_M_minus_F", "Sex Difference in\nMedian Trajectory") +
      theme(axis.title.x = element_blank()),
    var = traj_plot("logcv_M_div_F", "Sex Difference in\nVariability (ln(CVR))")
  )
}

# Fig 3D-E: k-medoid silhouette elbow + medoid trajectories
fig3_panels <- function(elbow, medoid_df) {
  list(
    elbow = restyle(elbow) +
      labs(y = "Average\nSilhouette Width", x = "Number of Clusters"),
    medoid = ggplot(medoid_df) +
      geom_hline(yintercept = 0, color = "gray20", linetype = "dashed", linewidth = 0.3) +
      geom_line(aes(x = age_days, y = centile_M_minus_F_z, color = as.factor(cluster), group = pheno)) +
      facet_wrap(~cluster_label, nrow = 1) +
      theme_fig(theme_minimal) +
      scale_color_manual(values = c("2" = "#FA9A16", "1" = "#1676FA")) +
      theme(legend.position = "none") +
      reformat_x(medoid_df$age_days, simplified = TRUE) +
      labs(y = "Sex Difference in Median", x = "Age (years)")
  )
}
