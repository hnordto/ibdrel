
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
