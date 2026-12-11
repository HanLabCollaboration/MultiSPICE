#' @title LRpiechart
#' @description Plot a pie chart for a given column in the data frame.
#' @param dat A data frame containing the data to be plotted.
#' @param colnum A string specifying the column name to be used for the pie chart.
#' @param colors A vector of colors to be used for the pie chart segments.
#' @param main A string specifying the title of the pie chart.
#' @return A ggplot object representing the pie chart.


LRpiechart <- function(dat, colnum = "celltype1", colors = col_vector, main = NULL){
  plot_data <- data.frame(table(dat[[colnum]]), stringsAsFactors = FALSE)
  # Remove zero frequency entries
  plot_data <- plot_data[plot_data$Freq > 0, , drop = FALSE]
  # Label positions for geom_label_repel (base R; no dplyr required)
  csum <- rev(cumsum(rev(plot_data$Freq)))
  lead_csum <- c(csum[-1], NA)
  plot_data$pos <- plot_data$Freq / 2 + lead_csum
  plot_data$pos[is.na(plot_data$pos)] <- plot_data$Freq[is.na(plot_data$pos)] / 2

  ggplot(plot_data, aes(x = "" , y = Freq, fill = Var1)) +
    geom_col(width = 1, color = 1) +
    coord_polar(theta = "y") +
    geom_label_repel(data = plot_data,
                     aes(y = pos, label = Freq),
                     size = 4.5, nudge_x = 1, show.legend = FALSE) +
    guides(fill = guide_legend(title = colnum)) +
    theme_void() + scale_fill_manual(values = colors) + ggtitle(main)
}



