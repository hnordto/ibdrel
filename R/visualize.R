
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
#' @importFrom tidyr pivot_longer
#'@export
plotPred <- function(pred, resolution, sample = 1) {

  if (length(sample) > nrow(pred[[resolution]])) {
    stop("Only",nrow(pred[[resolution]]), "samples.")
  }

  cols = c("#4F6980FF", "#849DB1FF", "#A2CEAAFF",
  "#638B66FF", "#BFBB60FF", "#F47942FF", "#FBB04EFF", "#B66353FF", "#D7CE9FFF", "#B9AA97FF", "#7E756DFF")

  p <- pred[[resolution]][sample,]

  if (length(sample) > 1) {
    df <- as.data.frame(t(p))
  } else {
    df <- as.data.frame(p)
  }

  df$class <- rownames(df)

  df <- df |> pivot_longer(-class, names_to = "sample", values_to = "p")
  df$sample <- factor(gsub("V", "", df$sample))

  ggplot(df, aes(x = fct_reorder(class, p), y = p)) +
    geom_col(aes(fill = sample), width = 0.5, position = "identity", colour = "grey35", linewidth = 0.2) +
    geom_text(aes(label = sprintf("%.2f", p)), hjust = -0.2, size = 3, colour = "grey25") +
    facet_wrap(~sample) +
    scale_fill_manual(values = cols) +
    coord_flip(clip = "off") +
    labs(x = NULL, y = "Posterior probability", fill = NULL) +
    scale_y_continuous(limits = c(0,1 ), breaks = seq(0,1, by = 0.25),
                       expand = expansion(mult = c(0, 0.08))) +
    theme_bw(base_size = 12) +
    theme(
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_line(
        colour = "grey90",
        linewidth = 0.25
      ),
      panel.border = element_rect(
        colour = "grey40",
        linewidth = 0.4
      ),
      axis.ticks = element_blank(),
      axis.text = element_text(
        size = rel(0.8),
        colour = "grey20"
      ),
      plot.margin = margin(5, 10, 5, 5)
    ) +
    guides(fill = "none")

}
