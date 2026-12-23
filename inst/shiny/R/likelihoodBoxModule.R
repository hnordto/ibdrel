helpWidget = function(id) {
  tooltip(
    actionBttn(
      inputId = NS(id, "help"),
      label = NULL,
      style = "jelly",
      size = "sm",
      icon = icon("question"),
      color = "royal"
    ),
    title = "See help on this panel"
  )
}

w_resolution = function(id) {
  tooltip(
    radioGroupButtons(
      inputId = NS(id,"resTabs"),
      label = NULL,
      choices = c("Sex" = "sex.eqclass",
                  "Rel" = "rel.eqclass",
                  "Kap" = "kap",
                  "Kin" = "kin",
                  "Deg" = "deg"),
      justified = TRUE,
      individual = TRUE,
      status = "olive"
    ),
    title = "Select resolution"
  )
}

checkLikelihood = function(likelihood) {
  if (all(likelihood == -Inf, na.rm = TRUE)) {
    validate(need(FALSE, "Waiting for input.\nNeed at least one segment with length above cutoff value."))
  }
}

likelihoodBoxUI = function(id) {
  bs4Card(
    id = NS(id, "likelihoodBox"),
    title = div(class = "box-title-flex",
      div(class = "leftcolumn", "Relatedness"),
      div(class = "rightcolumn", helpWidget(id))
    ),
    width = NULL,
    collapsible = FALSE,
    status = "olive",

    div(w_resolution(id)),

    div(class="res-table",
        DT::DTOutput(NS(id, "resTable"),
                 width = "fit-content")),
    footer = div(
      checkboxGroupInput(NS(id, "likelihoodTableSettings"), "",
                         c("Normalize" = "normalize",
                           "Filter" = "filter"),
                         selected = "normalize",
                         inline = TRUE),
      div(class = "control-label",
        tags$label("Distant", class = "control-label"),
        span("Expand"),
        prettySwitch(
          NS(id, "collapseDistant"),
          label = NULL,
          value = TRUE,
          status = "success",
          slim = TRUE,
          inline = FALSE
        ),
        span("Collapse")
      )
    )
  )
}

likelihoodBoxServer = function(id, data) {
  moduleServer(id, function(input, output, session) {

    observe({
      data[["selectedTab"]] <- input$resTabs
    })


    table_data <- reactive({
      req(data[["likelihoods"]])
      res <- input$resTabs
      checkLikelihood(data[["likelihoods"]][[res]])
      computeLikelihoodTable(data, res)
    })

    output$resTable <- DT::renderDataTable({
      tab <- table_data()
      likelihoodTable(tab$df)
    })

    observeEvent(input$resTable_rows_selected, {
      idx <- input$resTable_rows_selected
      if (length(idx) == 1) {
        tab <- table_data()
        class_codes <- tab$class_codes
        selected_class <- class_codes[idx]
        data[["selectedClass"]] <- selected_class
      }
    })

    observe({

      if (data[["selectedTab"]] == "sex.eqclass") {
        data[["normalize"]] = "normalize" %in% input$likelihoodTableSettings
      } else {
        data[["normalize"]] = TRUE
      }

      data[["filter"]] = "filter" %in% input$likelihoodTableSettings
      data[["distant"]] = input$collapseDistant
    })

    # Help
    observeEvent(input$help, {
      shinyalert(
        className = "helpbox",
        html = TRUE,
        text = read_file("help/likelihoodBox.html"),
        showConfirmButton = FALSE,
        closeOnClickOutside = TRUE,
        size = "m"
      )
    })

  })
}

# Table maps

computeLikelihoodTable <- function(data, resolution) {
  likelihoods = data[["likelihoods"]][[resolution]]
  mdists = data[["mdists"]][[resolution]]
  filter = data[["filter"]]
  normalize = data[["normalize"]]
  threshold = data[["mdistthreshold"]][[resolution]]
  metadata = data[["metadata"]]

  #if (normalize) {
  #  likelihoods = ibdrel::normalizeLikelihoods(likelihoods)
  #}


  if (filter) {
    inlier.classes <- names(which(mdists < threshold))
    likelihoods <- likelihoods[inlier.classes]
  }


  likelihoods <- sort(likelihoods, decreasing = TRUE)
  #classlabels <- sapply(names(likelihoods), ibdrel::classTranslator, resolution)

  mdists <- mdists[names(likelihoods)] # Sorted mdists
  threshold <- threshold[names(likelihoods)] # Sorter outlier thresholds
  isoutlier <- mdists < threshold

  metadata.subset <- metadata[metadata$class %in% names(likelihoods),]
  metadata.subset <- metadata.subset[!duplicated(metadata.subset$class),]
  metadata.subset <- metadata.subset[match(names(likelihoods), metadata.subset$class),] # Ensure correct sort

  # Check if class contains multiple pedigrees

  classlabels = sapply(names(likelihoods), function(x) {
    metadata.class <- metadata[metadata$class == x,]$class
    ibdrel::classTranslator(x, resolution)
  })
  classlabels = if (!(resolution == "kap")) { gsub("\\s*\\([^)]*\\)", "", classlabels) } else {classlabels}
  classlabels = if (!(resolution == "kap")) {firstup(classlabels)} else {classlabels} # First letter to uppercase


  classlabels <- setNames(classlabels, names(likelihoods))

  if (resolution == "sex.eqclass") {
    eqclass = as.character(metadata.subset$rel.eqclass)
    eqclass = sapply(eqclass, function(x) {
      classTranslator(x, "rel.eqclass")
    })
  }

  kappa0 = as.character(MASS::fractions(metadata.subset$kappa0))
  kappa1 = as.character(MASS::fractions(metadata.subset$kappa1))
  kappa2 = as.character(MASS::fractions(metadata.subset$kappa2))

  kappa =  as.character(paste0("(",kappa0, ",", kappa1, ",", kappa2, ")"))
  kappa[kappa == "(NA,NA,NA)"] <- ""
  kinship = as.character(MASS::fractions(metadata.subset$kin))
  degree = as.character(metadata.subset$deg)
  sexconfig = as.character(metadata.subset$sexconfig)

  kinship[is.na(kinship)] <- "<1/256"
  degree[is.na(degree)] <- ">7"

  # Base dataframe, independent of resolution
  df <- data.frame(Rank = seq_along(likelihoods),
                   Outlier = isoutlier,
                   Class = names(likelihoods),
                   Posterior = round(likelihoods, 2))

  if (resolution == "sex.eqclass") {
    df <- cbind(df[,1:3, drop = FALSE],
                Sex = sexconfig,
                df[,4,drop=FALSE],
                Kappa = kappa,
                Kinship = kinship,
                Degree = degree)
    colnames(df)[6:7] <- c("\u03BA", "\u03C6")
    class_rename = "Rel"
  }

  if (resolution == "rel.eqclass") {
    df <- cbind(df,
                Kappa = kappa,
                Kinship = kinship,
                Degree = degree)
    colnames(df)[5:6] <- c("\u03BA", "\u03C6")
    class_rename = "Rel"
  }

  if (resolution == "kap") {
    df <- cbind(df,
                Kinship = kinship,
                Degree = degree)
    colnames(df)[5] <- c("\u03C6")
    class_rename = "\u03BA"
  }


  if (resolution == "kin") {
    df <- cbind(df,
                Degree = metadata.subset$deg)
    class_rename = "\u03C6"
  }

  if (resolution == "deg") {
    class_rename = "Degree"
  }

  df$Outlier <- ifelse(
    df$Outlier,
    "&#9989;",
    "&#10060;"
  )

  df$Class <- classlabels[df$Class]
  colnames(df)[1:2] <- c(" ", " ")
  colnames(df)[3] <- class_rename

  if (!normalize) {
    colnames(df)[colnames(df)=="Posterior"] <- "Lik"
  }

  #colnames(df)[colnames(df) == "Rank"] <- ""
  #colnames(df)[colnames(df) == "Outlier"] <- ""
  #colnames(df)[colnames(df) == "Class"] <- class_rename
  #colnames(df)[colnames(df) == "Likelihood"] = "Lik"

  list(
    df = df,
    class_codes = names(likelihoods),
    class_label = class_rename
  )
}

# Format table

likelihoodTable <- function(df) {


  res <- DT::datatable(
    df,
    rownames = FALSE,
    escape = FALSE,
    selection = "single",
    options = list(
      dom = "t",
      autoWidth = TRUE,
      ordering = FALSE,
      scrollX = TRUE,
      scrollY = "500px",
      scrollCollapse = TRUE,
      paging = FALSE,
      columnDefs = list(
        list(className = "bold-col", targets = ifelse(ncol(df) == 8, 4, 3)),
        list(className = "dt-center", targets = "_all")
      )
    ),
    class = "compact stripe hover"
  )

  return (res)
}


firstup <- function(x) {
  substr(x, 1, 1) <- toupper(substr(x, 1, 1))
  x
}
