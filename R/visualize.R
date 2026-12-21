
#'
#'@export
plotSegments <- function(model, class, obs = NULL, cutoff = 7, type = "norm", level = 0.95, preExt = F) {

  if (isTRUE(preExt)) {
    ct = model
  }

  count = ct[[class]]$count
  total = ct[[class]]$total


  df = data.frame(count, total)


  p <- ggplot2::ggplot() +
    geom_jitter(data = df, mapping = aes(x = count, y = total), alpha = .35, size = .75) +
    stat_ellipse(type = type, alpha = .75, level = level, linewidth = 0.8) +
    labs(x = "Number of segments",
         y = "Total IBD length (cM)") +
    theme_bw(base_size = 11)

  if (!is.null(obs)) {
    count.obs = obs$count
    total.obs = obs$total

    df.obs = data.frame(count = count.obs, total = total.obs)

    p <- p +
      geom_point(data = df.obs, mapping = aes(x = count, y = total),
                 shape = 4, stroke = 2, size = 2, colour = "darkred")
  }

  p

}

#'
#' @import ggplot2
#' @importFrom forcats fct_reorder
#' @importFrom ggtext element_markdown
#'@export
plotPred <- function(pred, resolution, sample = 1) {

  if (sample > nrow(pred[[resolution]])) {
    stop("Only",nrow(pred[[resolution]]), "samples.")
  }

  p <- pred[[resolution]][sample,]
  df <- as.data.frame(p)
  df$class <- rownames(df)
  df$class <- sapply(df$class, classTranslator, resolution)

  ggplot(df, aes(x = fct_reorder(class, p), y = p)) +
    geom_col(width = 0.5, position = "identity", colour = "grey35", linewidth = 0.2, fill = "#C17C5D") +
    coord_flip() +
    labs(x = "Relationship", y = "Posterior probability") +
    scale_y_continuous(limits = c(0,1 ), breaks = seq(0,1, by = 0.5)) +
    theme_bw(base_size = 12) +
    theme(
      panel.grid = element_line(
        colour = "grey90",
        linewidth = 0.25
      ),
      panel.border = element_rect(
        colour = "grey40",
        linewidth = 0.4
      ),
      panel.spacing = unit(0.6, "lines"),
      strip.background = element_rect(
        fill = "grey95",
        colour = "grey40",
        linewidth = 0.3
      ),
      axis.text = element_text(
        size = rel(0.8),
        colour = "grey20"
      ),
      legend.key.size = unit(0.9, "lines"),
      legend.box.spacing = unit(0.3, "lines"),
      plot.margin = margin(0,0,0,0),
      axis.text.y = ggtext::element_markdown()
    )

}
