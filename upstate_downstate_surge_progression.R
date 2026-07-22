# ========================================
# SIDE-BY-SIDE 5-PANEL SURGE PROGRESSION (UPSTATE vs DOWNSTATE)
# ========================================

# --- Function to build one column of 5 panels ---
build_5panel_column <- function(all_methods_df, region_name, y_col, y_col_original,
                                y_lab, cat_levels_5p, cat_colors_5p, floor_line = 5) {
  
  region_data <- all_methods_df %>% dplyr::filter(region == region_name)
  methods <- levels(region_data$method)
  y_range <- c(min(region_data[[y_col]], na.rm = TRUE) * 0.9,
               max(region_data[[y_col]], na.rm = TRUE) * 1.1)
  method_plots <- list()
  
  for(i in seq_along(methods)) {
    
    plot_data <- region_data %>% dplyr::filter(method == methods[i])
    
    p <- ggplot(plot_data, aes(x = floor_date)) +
      geom_rect(data = plot_data %>% dplyr::filter(post_surge_window) %>%
                  mutate(category = factor("Post-surge", levels = cat_levels_5p)),
                aes(xmin = floor_date - 3.5, xmax = floor_date + 3.5,
                    ymin = -Inf, ymax = Inf, fill = category), alpha = 0.4) +
      geom_rect(data = plot_data %>% dplyr::filter(pre_surge_window1) %>%
                  mutate(category = factor("4-8 weeks\npre-surge", levels = cat_levels_5p)),
                aes(xmin = floor_date - 3.5, xmax = floor_date + 3.5,
                    ymin = -Inf, ymax = Inf, fill = category), alpha = 0.4) +
      geom_rect(data = plot_data %>% dplyr::filter(pre_surge_window2) %>%
                  mutate(category = factor("0-4 weeks\npre-surge", levels = cat_levels_5p)),
                aes(xmin = floor_date - 3.5, xmax = floor_date + 3.5,
                    ymin = -Inf, ymax = Inf, fill = category), alpha = 0.4) +
      geom_rect(data = plot_data %>% dplyr::filter(is_surge) %>%
                  mutate(category = factor("Surge", levels = cat_levels_5p)),
                aes(xmin = floor_date - 3.5, xmax = floor_date + 3.5,
                    ymin = -Inf, ymax = Inf, fill = category), alpha = 0.4) +
      scale_fill_manual(name = "Surge Category", values = cat_colors_5p, drop = FALSE) +
      geom_hline(yintercept = floor_line, linetype = "dashed", color = "blue", alpha = 0.5, size = 0.5) +
      geom_line(aes_string(y = y_col_original), color = "gray70", size = 0.4) +
      geom_line(aes_string(y = y_col), color = "black", size = 1) +
      theme_minimal() +
      labs(x = NULL, y = NULL, subtitle = methods[i]) +
      theme(
        plot.subtitle = element_text(size = 9, hjust = 0),
        axis.text = element_text(size = 8),
        panel.grid.minor = element_blank(),
        plot.margin = margin(3, 5, 3, 5),
        legend.position = "none"
      ) +
      ylim(y_range)
    
    if(i == 1) {
      p <- p + ggtitle(region_name) +
        theme(plot.title = element_text(face = "bold", size = 13, hjust = 0.5))
    }
    
    method_plots[[i]] <- p
  }
  
  method_plots
}

# --- Assemble side-by-side figure ---
build_side_by_side <- function(all_methods_df, y_col, y_col_original, y_lab,
                               floor_line, filename_prefix) {
  
  cat_levels_5p <- c("4-8 weeks\npre-surge", "0-4 weeks\npre-surge",
                     "Surge", "Post-surge", "Uncategorized")
  cat_colors_5p <- c(
    "4-8 weeks\npre-surge" = color_presurge_4_8,
    "0-4 weeks\npre-surge" = color_presurge_0_4,
    "Surge"                = color_surge,
    "Post-surge"           = color_postsurge,
    "Uncategorized"        = color_Uncategorized
  )
  
  # Build left (Upstate) and right (Downstate) columns
  left_plots  <- build_5panel_column(all_methods_df, "Upstate", y_col, y_col_original,
                                     y_lab, cat_levels_5p, cat_colors_5p, floor_line)
  right_plots <- build_5panel_column(all_methods_df, "Downstate", y_col, y_col_original,
                                     y_lab, cat_levels_5p, cat_colors_5p, floor_line)
  
  # Stack each column
  left_col  <- plot_grid(plotlist = left_plots, ncol = 1, align = "v")
  right_col <- plot_grid(plotlist = right_plots, ncol = 1, align = "v")
  
  # Side by side
  two_col <- plot_grid(left_col, right_col, ncol = 2, align = "v")
  
  # Shared y-axis label
  y_label <- ggdraw() + draw_label(y_lab, angle = 90, size = 11, vjust = 1)
  panel_with_yaxis <- plot_grid(y_label, two_col, ncol = 2, rel_widths = c(0.03, 1))
  
  # Shared legend (extract from first panel)
  legend_plot <- left_plots[[1]] +
    theme(legend.position = "bottom",
          legend.key = element_rect(color = "black", linewidth = 0.4)) +
    guides(fill = guide_legend(nrow = 1))
  legend_grob <- cowplot::get_legend(legend_plot)
  
  # Final assembly
  final_figure <- plot_grid(panel_with_yaxis, legend_grob,
                            ncol = 1, rel_heights = c(1, 0.04))
  
  print(final_figure)
  
   ggsave(filename = file.path(output_dir, paste0(filename_prefix, "_upstate_downstate.png")),
          plot = final_figure, width = 14, height = 12, dpi = 300)
}

# --- Run for Cases ---
# (make sure all_methods_cropped from the cases script is loaded and
#  subsetted to Upstate/Downstate)
build_side_by_side(
  all_methods_df   = all_methods_cropped %>% 
    dplyr::filter(region %in% c("Upstate", "Downstate")),
  y_col            = "region.average",
  y_col_original   = "region.average.original",
  y_lab            = "COVID-19 cases per 100,000",
  floor_line       = 1,
  filename_prefix  = "surge_progression_cases"
)

# --- Run for Hospitalizations ---
# (make sure all_methods_cropped from the hos script is loaded)
build_side_by_side(
  all_methods_df   = all_methods_cropped %>% 
    dplyr::filter(region %in% c("Upstate", "Downstate")),
  y_col            = "region.average.smooth",
  y_col_original   = "region.average.original",
  y_lab            = "COVID-19 hospitalizations per 100,000",
  floor_line       = 1,
  filename_prefix  = "surge_progression_hos"
)

