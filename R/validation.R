
topPred = function(pred, n = NULL) {
  if (is.null(n)) {
    n = nrow(pred[[1]])
  }

  tp = lapply(pred, function(mat) {
    (apply(mat, 1, function(row) {
      colnames(mat)[order(row, decreasing = TRUE)[1:n]]
    }))
  })

  return (tp)
}



#'
#'@export
sensitivity <- function(pred, true, k=1, distant_rels = NULL) {
  classes <- colnames(pred)
  true <- factor(true, levels = classes)
  true_chr <- as.character(true)

  if (any(is.na(true))) {
    stop()
  }

  if(!is.null(distant_rels)) {
    true_chr[true_chr %in% distant_rels] <- "Distant"

    eval_classes <- unique(ifelse(
      classes %in% distant_rels, "Distant", classes
    ))
  } else {
    eval_classes = classes
  }




  res <- lapply(k, function(kk) {

    topk_idx <- t(vapply(seq_len(nrow(pred)), function(i) {
      order(pred[i,],decreasing=T)[seq_len(kk)]
    }, integer(kk)))

    #topk_idx <- t(apply(pred, 1, function(x) {
    #  order(x, decreasing = TRUE)[1:kk]
    #}))

    topk_class <- matrix(
      classes[topk_idx],
      nrow = nrow(pred),
      ncol = kk
    )

    if (!is.null(distant_rels)) {
      topk_class[topk_class %in% distant_rels] <- "Distant"
    }



    res.k <- lapply(eval_classes, function(c) {
      is_true_c <- (true_chr == c)

      is_pred_in_top_k <- apply(topk_class, 1, function(x) {
        c %in% x
      })

      TP <- sum(is_true_c & is_pred_in_top_k)
      FN <- sum(is_true_c & !is_pred_in_top_k)

      sens <- if ((TP+FN) > 0) TP / (TP+FN) else NA_real_

      data.frame(
        class = c,
        sensitivity = sens,
        k = kk
      )

    })

    do.call(rbind, res.k)

  })

  do.call(rbind, res)

}

ppv <- function(pred, true, distant_rels=NULL) {
  classes <- colnames(pred)
  true <- factor(true, levels = classes)
  true_chr <- as.character(true)

  top_idx <- t(apply(pred, 1, function(x) {
    order(x, decreasing = TRUE)[1]
  }))

  top_class = classes[top_idx]

  if (!is.null(distant_rels)) {
    true_chr[true_chr %in% distant_rels] <- "Distant"
    top_class[top_class %in% distant_rels] <- "Distant"

    eval_classes <- unique(ifelse(
      classes %in% distant_rels, "Distant", classes
    ))
  } else {
    eval_classes = classes
  }


  res <- lapply(eval_classes, function(c) {
    is_true_c <- (true_chr == c)
    is_pred_c <- (top_class == c)

    TP <- sum(is_true_c & is_pred_c)
    FP <- sum(!is_true_c & is_pred_c)

    ppv <- TP / (TP+FP)

    data.frame(
      class = c,
      ppv = ppv
    )

  })

  do.call(rbind, res)


}

reliability.smooth <- function(pred, true) {
  classes <- colnames(pred)
  true <- factor(true, levels = classes)

  res <- lapply(classes, function(c) {
    y_bin <- as.integer(true == c)
    p_hat <- pred[,c]

    data.frame(
      class = c,
      prob = p_hat,
      obs = y_bin
    )

  })

  df <- do.call(rbind, res)

  df
}

reliability <- function(pred, true, nbins = 10) {
  classes <- colnames(pred)
  true <- factor(true, levels = classes)

  res <- lapply(classes, function(c) {
    y_bin <- as.integer(true == c)

    p_hat = pred[,c]

    bins <- cut(
      p_hat,
      breaks = seq(0, 1, length.out = nbins + 1),
      include.lowest = TRUE,
      right = TRUE
    )

    tibble(
      y_bin = y_bin,
      p_hat = p_hat,
      bin = bins
    ) |>
      group_by(bin) |>
      summarise(
        bin_center = mean(p_hat), # Empirisk posisjon: Vil variere mellom klasser,
        mean_pred = mean(p_hat),
        obs_rate = mean(y_bin),
        n = n(),
        .groups = "drop"
      ) |>
      mutate(class = c)

  })

  do.call(rbind, res)
}

model.logloss <- function(segments.test, features, cutoff, collapseDistant = F) {
  metadata = pedsMetadata(ibdrel_unilineal$peds)

  true.eqdetailed <- factor(trueClasses(segments.test, metadata, "sex.eqclass", collapseDistant))
  true.eq <- factor(trueClasses(segments.test, metadata, "rel.eqclass", collapseDistant))
  true.deg <- factor(trueClasses(segments.test, metadata, "deg", collapseDistant))

  res <- data.frame(features = character(),
                    logloss.eqdetailed = numeric(),
                    logloss.eq = numeric(),
                    logloss.deg = numeric())

  for (i in 1:length(features)) {
    feature <- features[[i]]

    model = fitModel(features = feature, cutoff = cutoff)

    pred = predict(model, segments.test, sort = FALSE, collapseDistant = collapseDistant)

    pred.eqdetailed <- pred$sex.eqclass
    pred.eq <- pred$rel.eqclass
    pred.deg <- pred$deg

    true.eqdetailed <- factor(true.eqdetailed, levels = colnames(pred.eqdetailed))
    true.eq <- factor(true.eq, levels = colnames(pred.eq))
    true.deg <- factor(true.deg, levels = colnames(pred.deg))

    w.eqdetailed <- 1 / table(true.eqdetailed)[as.character(true.eqdetailed)]
    w.eq <- 1 / table(true.eq)[as.character(true.eq)]
    w.deg <- 1 / table(true.deg)[as.character(true.deg)]

    logloss.eqdetailed <- SLmetrics::weighted.logloss(actual = true.eqdetailed, response = pred.eqdetailed, w = w.eqdetailed)
    logloss.eq <- SLmetrics::weighted.logloss(actual = true.eq, response = pred.eq, w = w.eq)
    logloss.deg <- SLmetrics::weighted.logloss(actual = true.deg, response = pred.deg, w = w.deg)

    res <- rbind(res, data.frame(features = toString(feature),
                                 logloss.eqdetailed = logloss.eqdetailed,
                                 logloss.eq = logloss.eq,
                                 logloss.deg = logloss.deg))
  }

  return (res)
}

logloss.by.class <- function(actual, response) {
  actual <- factor(actual, levels = colnames(response))

  p <- response[cbind(seq_along(actual), as.integer(actual))]

  loss <- -log(pmax(p, 1e-30))

  actual <- droplevels(actual)
  class.loss <- tapply(loss, actual, mean)
  contribution <- class.loss / length(class.loss)

  data.frame(
    class = names(class.loss),
    n = as.numeric(table(actual)),
    logloss = as.numeric(class.loss),
    contribution = as.numeric(contribution),
    percentage = as.numeric(100 * contribution / sum(contribution))
  )

}

smith.prepareTrain <- function(cutoff, path) {
  metadata = pedsMetadata(ibdrel_unilineal$peds)

  data = aggregateSegments(ibdrel_unilineal$segments, metadata, "deg", T)

  # Should be trained with 'count' + 'total'
  features <- lapply(data, prepareFeatures, featureSel = c("count", "total"), cutoff = cutoff)

  genomeLength <- 3391.354

  counts.train <- lapply(features, "[[", "count")
  total.train <- lapply(features, "[[", "total")

  # Degree 1 contains only PO. Smith Bayes classifier needs variation in training data to construct PDFs
  # Add small random variation
  counts.train[[1]] <- counts.train[[1]] + runif(length(counts.train[[1]]), -0.25,0.25)
  total.train[[1]] <- total.train[[1]] + runif(length(total.train[[1]]), -0.25, 0.25)



  if (length(counts.train) != length(total.train)) {
    stop()
  }

  for (i in 1:length(counts.train)) {
    counts <- counts.train[[i]]
    total <- total.train[[i]]

    df.tmp <- data.frame("ibdprop" = total /genomeLength,
                         "ibdcount" = counts,
                         "degree" = i,
                         "name" = paste0("degree-", i, "-", "pair-", seq(1,length(counts))))

    if (i == 1) {
      df.train <- df.tmp
    } else {
      df.train <- rbind(df.train, df.tmp)
    }
  }

  for (deg in seq(1,7)) {
    write.table(df.train[df.train$degree == deg,],
                file = paste0(path, "train_", cutoff, "/train_",deg,".csv"),
                sep = ",",
                col.names = F, quote = F, row.names = F)
  }

  cat(nrow(df.train[df.train$degree %in% c(1,2,3,4,5,6,7),]))

}

smith.prepareTest <- function(cutoff, path) {
  metadata = pedsMetadata(ibdrel_unilineal_test$peds)

  testdata = ibdrel_unilineal_test[[paste0("segments_",cutoff)]]
  data = aggregateSegments(testdata, metadata, "deg", T)

  features <- lapply(data, prepareFeatures, featureSel = c("count", "total"), cutoff = cutoff)

  genomeLength <- 3391.354

  counts.test <- lapply(features, "[[", "count")
  total.test <- lapply(features, "[[", "total")

  counts.test[[1]] <- counts.test[[1]] + runif(length(counts.test[[1]]), -0.25,0.25)
  total.test[[1]] <- total.test[[1]] + runif(length(total.test[[1]]), -0.25, 0.25)

  if (length(counts.test) != length(total.test)) {
    stop()
  }

  for (i in 1:length(counts.test)) {
    counts <- counts.test[[i]]
    total <- total.test[[i]]

    df.tmp <- data.frame("ibdprop" = total / genomeLength,
                         "ibdcount" = counts,
                         "degree" = i,
                         "name" = paste0("degree-",i,"-","pair-",seq(1,length(counts))))
    if (i == 1) {
      df.test <- df.tmp
    } else {
      df.test <- rbind(df.test, df.tmp)
    }
  }

  for (deg in seq(1,7)) {
    write.table(df.test[df.test$degree==deg,],
                file = paste0(path,"test_",cutoff,"/test_",deg,".csv"),
                sep = ",", col.names = F, quote = F, row.names = F)
  }

  cat(nrow(df.test[df.test$degree %in% c(1,2,3,4,5,6,7),]))

}

smith.readResult <- function(path) {
  input <- readLines(path)

  m <- matrix(NA, nrow = 7, ncol = 7,
              dimnames = list(Prediction = c(seq(1,7)),
                              Reference = c(seq(1,7))))
  for (deg in seq(1,7)) {
    corr = sub(".*\\(([^()]*)\\).*", "\\1", input[2*deg])
    x <- input[2*deg+1]
    matches <- regmatches(x, gregexpr(":\\s*\\d+", x))[[1]]
    numbers <- as.numeric(sub(":\\s*", "", matches))


    numbers <- append(numbers, corr, after = deg - 1)

    m[,deg] = numbers
  }

  m <- matrix(as.numeric(m), nrow = nrow(m), ncol = ncol(m))
  rownames(m) <- colnames(m) <- seq(1,7)
  m <- caret::confusionMatrix(m)

  m
}

ibdkinship.prepareTest <- function(cutoff, path, sims = NULL, seed = 1234) {
  metadata = pedsMetadata(ibdrel_unilineal$peds)
  peds.to.include <- metadata |>
    filter(rel.eqclass %in% c("L1", "hS", "A", "L2", "1C0R",
                          "1C1R", "2C0R", "2C1R", "3C0R")) |>
    select(rel) |> as.vector()
  distant.peds.to.include <- metadata |>
    filter(deg > 7) |>
    select(rel) |> as.vector()
  peds.to.include <- c(unique(peds.to.include$rel), unique(distant.peds.to.include$rel))

  #testdata = ibdrel_unilineal_test[[paste0("segments_",cutoff)]]
  #testdata <- testdata[peds.to.include]
  #data = aggregateSegments(testdata, metadata, "eqclass", T)

  peds <- ibdrel_unilineal$peds[peds.to.include]
  annotation <- sapply(peds, annotatePedigree)

  if (is.null(sims)) {
    sims <- ibdSimulations(peds, N = 100, keep = "nonzero", cutoff = cutoff)
    names(sims) <- annotation
  }




  ibdkinship_names <- c("pach" = "L1",
                        "hsibling" = "hS",
                        "avuncular" = "A",
                        "grand" = "L2",
                        "1cousin" = "1C0R",
                        "1cor" = "1C1R",
                        "2cousin" = "2C0R",
                        "2cor" = "2C1R",
                        "3cousin" = "3C0R",
                        "unrelated" = "distant")

  segments <- lapply(seq_along(sims), function(sidx) {
    s = sims[[sidx]]
    ped = peds[[sidx]]
    ibdsim2::findPattern(s, pattern = list(carriers = specifyIndividuals(ped)),
                         cutoff = cutoff, unit = "cm")
  })
  names(segments) <- names(sims)

  lookup = lookupClass(NULL, "rel.eqclass", "rel", metadata, T)
  group = lookup[names(segments)]
  merged_segments <- lapply(split(seq_along(segments), group), function(i) unlist(segments[i], recursive = F))

  set.seed(seed)

  for (i in 1:length(merged_segments)) {
    sim_rel = merged_segments[[i]]

    to.keep = sample(length(sim_rel),100)
    sim_rel = sim_rel[to.keep]

    rel = names(merged_segments)[i]
    ibdkinship_name = names(ibdkinship_names)[which(ibdkinship_names == rel)]

    for (chr in seq(1,22)) {
      rel_chr <- lapply(seq_along(sim_rel), function(id) {
        x = sim_rel[[id]]
        d <- as.data.frame(x)
        d <- d[d$chr==chr,]

        if (nrow(d) > 0) {
          data.frame(sample = id, ibd = d$endCM-d$startCM)
        } else {
          NULL
        }


      })
      rel_chr <- do.call(rbind, rel_chr)

      filename = paste0("chr",chr,"-",ibdkinship_name,".txt")
      writepath = paste0(path, filename)

      write.table(rel_chr, file = writepath, col.names = F,
                  quote = F, row.names = F)
    }
  }
}

ibdkinship.loadSegments <- function(path) {
  files = list.files(path)

  data <- data.frame(sample = factor(),
                     ibd = numeric(),
                     chr = factor(),
                     rel = character())

  for (i in 1:length(files)) {
    f = files[i]

    name = strsplit(f, "-")[[1]]
    chr = gsub("\\D", "", name[1])
    rel = gsub(".txt", "", name[2])

    filepath <- paste0(path, f)

    if(file.info(filepath)$size == 0) {
      next
    }

    file = read.table(filepath)
    colnames(file) <- c("sample", "ibd")

    file$chr <- chr
    file$rel <- rel

    data <- rbind(data, file)

  }

  data

}

rels.to.ibdrel <- data.frame(original = c("1cor", "1cousin", "2cor", "2cousin", "3cousin", "avuncular", "grand",
                                          "hsibling", "pach", "unrelated"),
                             ibdrel = c("1*C1R", "1*C", "2*C1R", "2*C", "3*C", "A", "GP",
                                        "hS", "P", "3*C1R"))

ibdkinship.loadResults <- function(path) {
  files <- list.files(path, pattern = "_final_inference.txt$")

  result <- data.frame(sampleID = factor(),
                       PredictedPedigree = factor(),
                       TruePedigree = factor())

  for (i in 1:length(files)) {
    f = files[i]

    rel = strsplit(f, "_")[[1]][1]

    filepath = paste0(path, f)

    file = read.table(filepath, header = TRUE)

    file$TruePedigree <- rel

    result <-rbind(result, file)
  }

  result <- left_join(result, rels.to.ibdrel |> rename("true" = "ibdrel"), by = c("TruePedigree" = "original"))
  result <- left_join(result, rels.to.ibdrel |> rename("pred" = "ibdrel"), by = c("PredictedPedigree" = "original"))

  result
}

# If model is reduced, only relationships in IBDKinship is included
ibdrel.with.ibdkinship <- function(path.data, cutoff, features = c("count", "total"), reduceModel = TRUE) {
  metadata <- ibdrel_unilineal$metadata

  rels.to.include <- metadata |>
    filter(rel.eqclass %in% rels.to.ibdrel$ibdrel) |>
    select(sex.eqclass)
  rels.to.include <- unique(rels.to.include$sex.eqclass)
  #distant.rels.to.include <- metadata |>
  #  filter(deg > 7) |>
  #  select(sex.eqclass) |> as.vector()
  #distant.rels.to.include <- unique(distant.rels.to.include$sex.eqclass)

  #rels.to.include <- c(rels.to.include, distant.rels.to.include)

  obsdata <- ibdkinship.loadSegments(path.data) |>
    group_by(sample, rel) |>
    summarise(obs = list(ibd)) |>
    left_join(rels.to.ibdrel, by = c("rel" = "original"))
  custom.model.data <- removePeds(ibdrel_unilineal, rels.to.include, mode = "include")

  if (isTRUE(reduceModel)) {
    model = fitModel(custom.model.data, features = features, cutoff = cutoff)
  } else {
    model = fitModel(features = features, cutoff = cutoff)
  }

  pred = predict(model, obsdata$obs, sort = FALSE, collapseDistant = F)
  true <- obsdata$ibdrel

  #top = colnames(pred$eqclass)[max.col(pred$eqclass)]

  list(pred = pred, true = true)

}

classificationRates <- function(pred, true) {

  if (is.null(dim(pred))) {
    top = pred
    classes = unique(true)
  } else {
    classes = colnames(pred)
    top = classes[max.col(pred)]
  }

  #distant.rels <- metadata |> filter(deg > 7) |> select(rel.eqclass) |> as.vector()
  #distant.rels <- distant.rels$rel

  #top[top %in% distant.rels] = "distant"
  #classes[classes %in% distant.rels] = "distant"

  classes = classes[!duplicated(classes)]
  rates <- expand.grid(classes, classes)
  rates$count <- 0

  for (i in 1:length(top)) {
    t = true[i]
    p = top[i]

    target = which(rates$Var1 == t & rates$Var2 == p)

    rates[target, 3] = rates[target, 3] + 1
  }

  rates$fraction = rates$count / ave(rates$count, rates$Var1, FUN = sum)

  rates

}

classificationRates.maxRes <- function(pred, true, metadata) {
  if (is.null(dim(pred))) {
    top = pred
    classes = unique(true)
  } else {
    classes = colnames(pred)
    top = classes[max.col(pred)]
  }

  distant.rels <- metadata |> filter(deg > 7) |> select(rel) |> as.vector()
  distant.rels <- distant.rels$rel

  top[top %in% distant.rels] = "distant"
  classes[classes %in% distant.rels] = "distant"

  classes <- sub("-.$", "", classes)
  top <- sub("-.$", "", top) # Only look at rel, not sex config

  classes = classes[!duplicated(classes)]
  rates <- expand.grid(classes, classes)
  rates$count <- 0


  for (i in 1:length(top)) {
    t = true[i]
    p = top[i]

    target = which(rates$Var1 == t & rates$Var2 == p)

    rates[target, 3] = rates[target, 3] + 1

  }

  rates$fraction = rates$count / ave(rates$count, rates$Var1, FUN = sum)

  rates

}

sexFraction.dep <- function(pred, segments.test, metadata) {
  true = trueClasses(segments.test, metadata, "sex.eqclass", collapseDistant = FALSE)
  true.eq = trueClasses(segments.test, metadata, "rel.eqclass", collapseDistant = FALSE)
  true.deg = trueClasses(segments.test, metadata, "deg", collapseDistant = FALSE)

  sex.frac <- data.frame(true = true,
                         true.eq = true.eq,
                         true.deg = true.deg,
                         success = rep(NA, length(true)),
                         nvariants = rep(NA, length(true)))
  for (i in 1:nrow(pred$sex.eqclass)) {
    sex.variants <- metadata |>
      filter(rel.eqclass == true.eq[i]) |>
      select(sex.eqclass) |>
      as.vector()
    sex.variants <- unique(sex.variants$sex.eqclass)
    nvariants = length(sex.variants)

    if (identical(sex.variants, character(0))) {
      sex.variants = "Distant"
      nvariants = 1
    }

    t = true[i]

    var.preds <- c()

    for (var in sex.variants) {
      p = pred$sex.eqclass[i, var]
      var.preds = c(var.preds, p)
    }

    names(var.preds) <- sex.variants

    max.pred <- names(which.max(var.preds))

    if (t == max.pred) {
      success = TRUE
    } else {
      success = FALSE
    }

    sex.frac[i,4] = success
    sex.frac[i, 5] = nvariants
  }

  sex.frac
}

sexFraction <- function(segments.test, metadata, cutoff) {

  which.parent <- which(names(segments.test) == "P")
  segments.test[[which.parent]] <- NULL

  true.eq = trueClasses(segments.test, metadata, "rel.eqclass", collapseDistant = FALSE)



  res <- lapply(unique(true.eq), function(r) {

    peds = metadata |> filter(rel.eqclass == r) |> select(sex.eqclass) |> as.vector()
    peds = peds$sex.eqclass

    segments.test.subset <- segments.test[peds]
    true = trueClasses(segments.test.subset, metadata, "sex.eqclass", collapseDistant = FALSE)

    model.dta = removePeds(ibdrel_unilineal, peds, mode = "include")
    model = fitModel(data = model.dta, features = c("count", "length"), cutoff = cutoff)

    pred = predict(model, segments.test.subset, metadata = metadata, sort = FALSE, collapseDistant = FALSE)

    classes <- colnames(pred$sex.eqclass)

    top_idx <- t(apply(pred$sex.eqclass, 1, function(x) {
      order(x, decreasing = TRUE)[1]
    }))

    p <- classes[top_idx]

    acc = mean(p == true)

    data.frame(true.eq = r,
               acc = acc)

  })

  do.call(rbind, res)

}
