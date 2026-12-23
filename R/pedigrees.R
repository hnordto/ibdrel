
degree_to_l = function(degree, full = T) {


  l <- data.frame(degree = integer(),
                  l1 = integer(),
                  l2 = integer())

  if (isTRUE(full)) {
    gamma = 1
  } else {
    gamma = 0
  }

  # If l1 or l2 = 0, gamma = 0 (special case for lineal rels)



  for (l1 in 0:degree) {

    if (l1 == 0) {
      l2 = degree - l1
    } else {
      l2 = degree - l1 + gamma
    }


    l <- rbind(l, data.frame(degree = degree,
                             l1 = l1,
                             l2 = l2))

  }

  for (l2 in 0:degree) {

    if (l2 == 0) {
      l1 = degree - l2
    } else {
      l1 = degree - l2 + gamma
    }


    l <- rbind(l, data.frame(degree = degree,
                             l1 = l1,
                             l2 = l2))
  }



  return (l)

}

convertSex <- function(string, from = "parental") {
  if (from == "parental") {
    chartr("pm", "mf", string)
  } else if (from == "sex") {
    chartr("mf", "pm", string)
  } else {
    stop()
  }
}


identify_path_lengths = function(min_path_degree = 0,
                                 max_path_degree) {
  l <- data.frame(degree = integer(),
                  l1 = integer(),
                  l2 = integer())

  for (degree in min_path_degree:max_path_degree) {
    l <- rbind(l, degree_to_l(degree))
  }

  return (l)
}



#'
#' @export
listRelationships = function(l_df,
                             ignoreSex = F,
                             ignoreSymmetries = F,
                             full = T) {
  rels = data.frame(type = character(),
                    degree = integer(),
                    removal = integer(),
                    nGen = integer(),
                    cousDeg = integer(),
                    half = logical(),
                    sexPath = character())

  for (i in 1:nrow(l_df)) {
    l1 = l_df[i, "l1"]
    l2 = l_df[i, "l2"]

    if (l1 == 0 || l2 == 0) {
      type = "lineal"
    } else if (l1 == 1 || l2 == 1) {
      type = "avuncular"
    } else {
      type = "cousin"
    }

    nSteps = c(l1, l2)


    removal = abs(diff(nSteps)) # Removal


    # Number of generations (for lineal and avuncular)
    if (type == "lineal" || type == "avuncular") {
      if (removal > 0) {
        nGen = removal - 1
      } else {
        nGen = 0
      }
    } else {
      nGen = NA
    }

    # Cousin degree
    if (type == "cousin") {
      cousDeg = min(l1, l2) - 1
    } else {
      cousDeg = NA
    }

    if(!(type == "lineal")) {
      for (half in c(FALSE, TRUE)) {
        degree = defineDegree(nSteps, half)

        if (degree > max(l_df$degree)) next # Skip if degree exceeds the max listed (case for half relationships)

        sexPaths = defineSexPath(nSteps, half)

        if(isFALSE(ignoreSex)) {
          for (sexPath in sexPaths) {
            rels_tmp = data.frame(type = type,
                                  degree = degree,
                                  removal = removal,
                                  nGen = nGen,
                                  cousDeg = cousDeg,
                                  half = half,
                                  sexPath = sexPath)
            rels = rbind(rels, rels_tmp)
          }
        } else {
          rels_tmp = data.frame(type = type,
                                degree = degree,
                                removal = removal,
                                nGen = nGen,
                                cousDeg = cousDeg,
                                half = half,
                                sexPath = NA)
          rels = rbind(rels, rels_tmp)
        }

      }
    } else {
      half = NA
      degree = defineDegree(nSteps, half)
      sexPaths = defineSexPath(nSteps, half)

      if(isFALSE(ignoreSex)) {
        for (sexPath in sexPaths) {
          rels_tmp = data.frame(type = type,
                                degree = degree,
                                removal = removal,
                                nGen = nGen,
                                cousDeg = cousDeg,
                                half = NA,
                                sexPath = sexPath)
          rels = rbind(rels, rels_tmp)
        }
      } else {
        rels_tmp = data.frame(type = type,
                              degree = degree,
                              removal = removal,
                              nGen = nGen,
                              cousDeg = cousDeg,
                              half = NA,
                              sexPath = NA)
        rels = rbind(rels, rels_tmp)
      }




    }

  }

  # Remove duplicates

  rels = rels[!duplicated(rels),]


  return (rels)

}

defineDegree = function(nSteps, half) {
  return (sum(nSteps) - as.integer(isFALSE(half)))
}

defineSexPath = function(nSteps, half) {
  degree = defineDegree(nSteps, half)

  if (degree == 0) {
    sexPathLength = 0
  } else {
    sexPathLength = degree - 1
  }

  sexPaths = sexCombinations(sexPathLength, ordered = T)

  if (!(identical(sexPaths, character(0)))) {
    sexPaths = sexPaths
  } else {
    sexPaths = NA
  }

  return (sexPaths)

}

sexCombinations = function(sexPathLength, ordered = T) {
  sexes = c("m", "f")
  combinations = expand.grid(rep(list(sexes), sexPathLength))
  combinations = apply(combinations, 1, paste, collapse = "")
  if (isFALSE(ordered)) {
    combinations.ordered <- sapply(combinations, function(x) paste0(sort(strsplit(x, "")[[1]]), collapse = ""))
    combinations = unique(combinations.ordered)
  }

  return (combinations)
}

strReverse <- function(x)
  sapply(lapply(strsplit(x, NULL), rev), paste, collapse="") # Get the reverse of a stirng, e.g. a sexpat



# ---- CREATING PEDIGREES ----

#' @export
specifyIndividuals = function(ped, type = "simple_unilineal") {
  individuals = pedtools::leaves(ped)

  # "Leaves" are not defined for lineal relationships
  if (length(individuals) < 2) {
    individuals = c(ped$ID[1], individuals)
  }

  return (individuals)
}


# The path depends on whether the relationship is full or half
getPath = function(pedigree, ids = NULL) {

  if (is.null(ids)) {
    ids = specifyIndividuals(pedigree)
  }

  rel = verbalisr::verbalise(pedigree, ids = ids)

  # Only supporting unilineal relationships as of now

  if (!(length(rel) == 1)) {
    stop("Complex relationship.")
  }

  for (i in 1:length(rel)) {
    path = rel[[i]]$path
    sexPath = rel[[i]]$sexPath
    full = rel[[i]]$full

    # Split ID to path (keep ancestor if relationship is half)
    path = gsub("\\[([0-9]+,[0-9]+)\\]", "", path)
    path = gsub("\\[([0-9]+)\\]", "-\\1", path)
    path = as.numeric(unlist(strsplit(path, "-")))
    path = path[!is.na(path)]

    # Check if start and end correspond to "leaves"

    if (path[1] %in% ids) {
      path = path[-1]
    } else {
      stop()
    }

    if (path[length(path)] %in% ids) {
      path = path[-length(path)]
    }
  }

  return (path)

}

sexstr_to_int = function(sexstr) {
  sexes = list("m" = 1, "f" = 2)

  return (sexes[sexstr][[1]])

}

getSwpSexPath = function(ped, sexPath) {
  pathIds = getPath(ped)
  actual_sexPath_int = pedtools::getSex(ped, ids = pathIds)

  assigned_sexPath_split = strsplit(sexPath, "")[[1]]

  swpIds = c()

  for (i in 1:length(pathIds)) {
    assigned_sex = assigned_sexPath_split[[i]]
    actual_sex = actual_sexPath_int[i]
    id = pathIds[i]

    assigned_sex_int = sexstr_to_int(assigned_sex)

    if(!(actual_sex == assigned_sex_int)) {
      swpIds = c(swpIds, id)
    }
  }

  return (swpIds)

}

getSexVerbal <- function(ped) {
  sex = pedtools::getSex(ped, ids = specifyIndividuals(ped))

  return (paste(sexInt2Chr[sex], collapse=""))

}


constructPedigrees = function(pedigrees_df) {

  pedigrees = list()

  for (i in 1:nrow(pedigrees_df)) {

    nGen = as.integer(pedigrees_df[i, "nGen"])
    removal = as.integer(pedigrees_df[i, "removal"])
    cousDeg = as.integer(pedigrees_df[i, "cousDeg"])
    sexPath = as.character(pedigrees_df[i, "sexPath"])
    type = as.character(pedigrees_df[i, "type"])
    half = as.logical(pedigrees_df[i, "half"])

    if (type == "lineal") {
      ped = pedtools::linearPed(removal)


      if(!(is.na(sexPath))) {
        swpIds = getSwpSexPath(ped, sexPath)
        ped = pedtools::swapSex(ped, swpIds, verbose = FALSE)
      }


    } else if (type == "avuncular") {
      ped = pedtools::avuncularPed(rem = removal, half = half)


      if(!(is.na(sexPath))) {
        swpIds = getSwpSexPath(ped, sexPath)
        ped = pedtools::swapSex(ped, swpIds, verbose = FALSE)
      }


    } else {
      ped = pedtools::cousinPed(deg = cousDeg, removal = removal, half = half)

      if (!(is.na(sexPath))) {
        swpIds = getSwpSexPath(ped, sexPath)
        ped = pedtools::swapSex(ped, swpIds, verbose = FALSE)
      }

    }

    # If the pedigree only contain one individual
    if (length(ped$ID) == 1) next

    pedigrees = append(pedigrees, list(ped), after = length(pedigrees))

  }

  return (pedigrees)

}

#' @export
annotatePedigree = function(ped, ids = NULL, ignoreSex = FALSE, includeInds = FALSE) {
  if (is.null(ids)) {
    ids = specifyIndividuals(ped)
  }

  verb <- verbalisr::verbalise(ped, ids = ids)

  # Iterat over unilineal relationships
  for (i in 1:length(verb)) {
    rel <- verb[[i]]
    type = rel$type
    degree = rel$degree
    half = isFALSE(rel$full)
    removal = rel$removal
    ng = if (removal > 1) removal - 1 else 0

    switch(type,
           lineal = {
             annot = paste0(if(degree > 3) paste0("G",degree-2,"-G") else if(degree == 3) "G-G" else if(degree == 2) "G",  "P")
           },
           sibling = {
             annot = if(half) "H-S" else "S"
           },
           avuncular = {
             annot = paste0(if(half) "H-", if(ng > 1) paste0("G",ng, "-") else if (ng == 1) "G-", "A")
           },
           cousin = {
             cousDeg = min(length(rel$v1),length(rel$v2))-1
             annot = paste0(if(half) "H-",cousDeg,"C", if(removal > 0) paste0(removal,"R"))
           }
    )


    if (isFALSE(ignoreSex)) {

      sexpath = convertSex(rel$sexPath)

      sexpath.annot <- condenseSexpath(sexpath)



      if (sexpath == "") {
        annotation = paste0(annot)
      } else {
        annotation = paste0(annot, "-", sexpath.annot)
      }

    } else {
      annotation = annot
    }

    if (isTRUE(includeInds)) {
      annotation = paste0(annotation, "-", getSexVerbal(ped))
    }


  }

  return (annotation)

}

condenseSexpath <- function(sexpath) {
  sexpath.distinct = unique(strsplit(sexpath, "")[[1]])

  if (length(sexpath.distinct) == 1) {
    return (sexpath.distinct[1])
  } else {
    return (sexpath)
  }
}

sexInt2Chr <- c("m", "f")

#' @export
pedsMetadata = function(pedlist, includeInds = FALSE) {

  names(pedlist) = sapply(pedlist, annotatePedigree, includeInds = includeInds)


  metadata = data.frame(rel = names(pedlist))
  metadata$code = sapply(pedlist, pedCode)
  metadata$details = lapply(pedlist, pedDetails)
  metadata$deg = sapply(pedlist, pedDegree)
  metadata$type = sapply(pedlist, pedType)

  metadata$kappa0 = sapply(pedlist, pedKappa, 1)
  metadata$kappa1 = sapply(pedlist, pedKappa, 2)
  metadata$kappa2 = sapply(pedlist, pedKappa, 3)
  metadata$kap = paste0(metadata$kappa0, "-", metadata$kappa1, "-",
                        metadata$kappa2)

  metadata$kin = sapply(pedlist, pedKinship)

  equivalence.classes = groupEquivalence(pedlist, names(pedlist))

  metadata = merge(metadata, equivalence.classes,
                   by = "rel", all.x = TRUE, all.y = FALSE)

  metadata$sexconfig <- sapply(metadata$sex.eqclass, sexConfig)


  metadata$sexInds <- sapply(pedlist, sexOfInd)

  if (includeInds == TRUE) {
    metadata$sex.eqclass <- metadata$rel
    metadata$rel.eqclass <- paste0(metadata$rel.eqclass, "-", metadata$sexInds)
  }


  return(metadata)
}

sexConfig = function(sex.eqclass) {

  nhyphen <- stringr::str_count(sex.eqclass, "-")

  if (nhyphen > 1) {
    strsplit(sex.eqclass, "-")[[1]][3]
  } else {
    strsplit(sex.eqclass, "-")[[1]][2]
  }


}

pedCode = function(ped) {
  verbalisr::verbalise(ped, ids = specifyIndividuals(ped))[[1]]$code
}

pedDetails = function(ped) {
  verbalisr::verbalise(ped, ids = specifyIndividuals(ped))[[1]]$rel
}

pedDegree = function(ped) { # Only supporting unilineal relationships as of now
  verbalisr::verbalise(ped, ids = specifyIndividuals(ped))[[1]]$degree
}

pedKappa = function(ped, which.kappa) { # Only supporting unilineal relationships as of now
  ribd::kappaIBD(ped, ids = specifyIndividuals(ped))[which.kappa]

}

pedKinship= function(ped) { # Only supporting unilineal relationships as of now
  ribd::kinship(ped, ids = specifyIndividuals(ped))
}

pedType = function(ped) {
  v <- verbalisr::verbalise(ped, ids = specifyIndividuals(ped))[[1]]

  type = v$type

  if (isFALSE(v$full)) type = "half-cousin"
  if (type == "lineal") type = "direct"
  if (type == "sibling") type = "cousin"

  type
}

sexOfInd <- function(ped) {
  ids = specifyIndividuals(ped)

  sexInt = pedtools::getSex(ped, ids)

  paste(sexInt2Chr[sexInt], collapse = "")

}


equivalenceRep.dep <- function(degree, half) {

  # Special case: Degree 1 (and 0) have no cousin relationships. These are sibling
  if (degree %in% c(0,0)) {
    return (NA)
  }

  full <- isFALSE(half)

  l <- degree_to_l(degree, full = full)
  l <- l[!duplicated(l),]

  cousDeg <- pmin(l$l1, l$l2)-1
  removal <- abs(l$l1-l$l2)


  cousDeg.rep <- cousDeg[which(removal == min(removal))[1]] # First with lowest removal

  return (list(cousDeg = cousDeg.rep, removal = min(removal)))
}

equivalenceAnnot <- function(degree, half) {
  rep <- equivalenceRep(degree, half)
  ped <- pedtools::cousinPed(degree = rep$cousDeg, removal = rep$removal, half = half)
  annot <- annotatePedigree(ped)
  annot <- strsplit(annot, "-")[[1]][1] # Remove sexpath, to be appended later
  return (annot)
}

# Should do the following things: Give Eqclass sex code, eqclass detailed code, sex-aware representative, sex-averaged representative
#' @export
groupEquivalence = function(pedlist, annotation) {

  for (i in seq_along(pedlist)) {
    ped = pedlist[[i]]
    rel = annotation[i]
    eqclass = equivalenceClass(ped)
    sex.eqclass = equivalenceRep(eqclass)
    rel.eqclass = equivalenceRep(eqclass, ignoreSex = TRUE)

    if (i == 1) {
      grouper = data.frame(rel = rel,
                           eqclass = eqclass,
                           sex.eqclass = sex.eqclass,
                           rel.eqclass = rel.eqclass)
    } else {
      grouper = rbind(grouper, data.frame(
        rel = rel,
        eqclass = eqclass,
        sex.eqclass = sex.eqclass,
        rel.eqclass = rel.eqclass
      ))
    }

  }

  grouper
}

# More efficient approach using verbalisr() and skipping the simulation
# Does not work on sex-specific paths
# Only support unilieal relationships as of now
# Avuncular and cousin are equal in this setting

groupEquivalence.dep = function(pedlist, annotation) {
  i = 1
  for (ped in pedlist) {
    verb = verbalisr::verbalise(ped, ids = specifyIndividuals(ped))
    rel = annotation[i]
    type = verb[[1]]$type
    full = verb[[1]]$full
    code = verb[[1]]$code
    degree = verb[[1]]$degree
    l1 = verb[[1]]$v1
    l2 = verb[[1]]$v2
    l.l1 = length(l1)
    l.l2 = length(l2)
    sexpath = condenseSexpath(verb[[1]]$sexPath)
    nSteps = sum(verb[[1]]$nSteps)

    if (type == "cousin") {

      if(isTRUE(full)) {
        annot = equivalenceAnnot(degree, half = F)

        class.identifier.detailed = paste0(annot,"-",sexpath)
        class.identifier = annot
      } else {
        annot = equivalenceAnnot(degree, half = T)

        class.identifier.detailed = paste0(annot,"-",sexpath)
        class.identifier = annot
      }

    } else if (type == "avuncular")  {

      # Half avuncular grouped with half cousins
      # Full avuncular are separate classes

      if(isTRUE(full)) {
        class.identifier.detailed = rel
        class.identifier = strsplit(rel, "-")[[1]][1]
      } else {
        annot = equivalenceAnnot(degree, half = TRUE)

        class.identifier.detailed = paste0(annot, "-", sexpath)
        class.identifier = annot
      }


    } else {
      class.identifier.detailed = rel
      class.identifier = strsplit(rel, "-")[[1]][1]
    }


    if (i == 1) {
      grouper = data.frame(sex.eqclass = class.identifier.detailed,
                           rel.eqclass = class.identifier,
                           rel = rel)
    } else {
      grouper = rbind(grouper, data.frame(sex.eqclass = class.identifier.detailed,
                                          rel.eqclass = class.identifier,
                                          rel = rel))
    }

    i = i + 1

  }

  return (grouper)

}

numtimes = function(n) {
  if(n < 0) stop2("`n` must be nonnegative")
  if(n == 0) return("")
  if(n == 1) return("once")
  if(n == 2) return("twice")
  paste(n, "times")
}

is_number <- function(x) grepl("^[0-9]+$", x)

#'
#'@export
classTranslator <- function(class, resolution) {


  dictionary <- list("m" = "male",
                     "f" = "female")

  if (is.na(class) || class == "distant") {
    return("Distant")
  }

  if (resolution == "sex.eqclass" || resolution == "rel.eqclass") {
    is_half = grepl("H", class)

    if (isTRUE(is_half)) {
      half.write = "Half "
    } else {
      half.write = ""
    }

    class.rel <- gsub("H-", "", class)

    if (resolution == "sex.eqclass") {

      if (isTRUE(grepl("-", class.rel))) {
        class.sex <- sub(".*-", "", class.rel)
        class.rel <- sub("-[^-]*$", "", class.rel)
        sexpath.split = strsplit(class.sex, "")[[1]]
        sexpath.expanded = dictionary[sexpath.split]
        sexpath.write = paste0("(",paste(sexpath.split, collapse = "-"),")")
      } else {
        sexpath.write = ""
      }

    } else {
      sexpath.write = ""
    }

    if (isTRUE(grepl("-", class.rel))) {
      great <- strsplit(class.rel, "-")[[1]][1]
      rel <- strsplit(class.rel, "-")[[1]][2]

      ngreat <- as.integer(gsub("[^0-9]", "", great))

      if (is.na(ngreat)) {
        great.write <- "Great "
      } else {
        great.write <- paste0("Great (", ngreat, ")-")
      }

      if (rel == "GP") rel.write = "grandparent"
      if (rel == "A") rel.write = "avuncular"

      rel.write = paste0(great.write, rel.write)

    } else {
      cousDeg <- scales::ordinal(as.integer(stringr::str_extract(class.rel, "[0-9]+(?=C)")))

      if (!is.na(cousDeg)) {
        rem <- as.integer(stringr::str_extract(class.rel, "[0-9]+(?=R)"))

        if(is.na(rem)) {
          rel.write = paste0(cousDeg, " cousin")
        } else {
          rel.write = paste0(cousDeg, " cousin ", rem, "R")
        }
      }

      if (class.rel == "P") rel.write = "Parent"
      if (class.rel == "GP") rel.write = "Grandparent"
      if (class.rel == "S") rel.write = "Sibling"
      if (class.rel == "A") rel.write = "Avuncular"

    }

    rel.write = paste0(half.write, rel.write)
    rel.write = paste(rel.write, sexpath.write)
  } else if (resolution == "kap") {

    if (class == "distant") {
      rel.write = "Distant"
    } else {
      kappa.split <- as.numeric(strsplit(class, "-")[[1]])
      kappa0 = as.character(MASS::fractions(kappa.split[1]))
      kappa1 = as.character(MASS::fractions(kappa.split[2]))
      kappa2 = as.character(MASS::fractions(kappa.split[3]))

      rel.write <- paste0("(", kappa0, " , ", kappa1, " , ", kappa2, ")")
    }

  } else if (resolution == "kin") {

    if (class == "distant") {
      rel.write = as.character(paste0("<",MASS::fractions(as.numeric(0.0039062500))))
    } else {
      rel.write <- as.character(MASS::fractions(as.numeric(class)))
    }


  } else if (resolution == "deg") {

    if (class == "distant") {
      rel.write <- ">7"
    } else {
      rel.write <- class
    }

  } else {
    stop("Unknown classification resolution")
  }


  rel.write = trimws(rel.write)

  return (rel.write)
}


#' Translate a relationship class code on standardized ibdrel format to readable relationships
#'
classTranslator.dep <- function(class, resolution) {

  dictionary <- list("m" = "male",
                     "f" = "female")

  if (is.na(class)) {
    class = "distant"
  }

  if (resolution == "sex.eqclass" || resolution == "rel.eqclass") {

    if (class == "distant") {
      rel.write = "Distant"
    } else {
      # Split on sex path

      class.split.rel <- strsplit(class, "-")[[1]][1]
      class.split.sex <- strsplit(class, "-")[[1]][2]

      # Split on half
      rel.half <- strsplit(class.split.rel, "h")[[1]]

      if (length(rel.half) > 1) {
        rel <- rel.half[2]
        half.write = "Half "
      } else {
        rel <- rel.half[1]
        half.write = ""
      }

      rel.split <- strsplit(rel, "")[[1]]

      # Check rel type. If first is numeric (valid), reltype is cousin
      if (is_number(rel.split[1])) {
        #cousDeg <- scales::ordinal(as.numeric(rel.split[1]))
        cousDeg <- scales::ordinal(as.numeric(rel.split[1]))
        rem <- rel.split[3]
        #rem <- numtimes(as.numeric(rel.split[3]))

        if (rem == 0 || is.na(rem)) {
          rel.write <- paste0(half.write, cousDeg, " cousin")

        } else {
          rel.write <- paste0(half.write, cousDeg, " cousin ", rem, "R")
        }


      } else if (rel.split[1] == "G" || rel.split[1] == "A" || rel.split[1] == "P") {

        if (grepl("\\D+", rel)) {
          rem <- as.integer(gsub("\\D+", "", rel))
        } else {
          rem <- NA
        }

        if (!is.na(rem)) {
          if(rem > 1) {

            if(length(rel.split) > 3 & rel.split[4] == "P") {
              rel.write <- paste0("G<sup>", rem, "</sup>-grandparent")
            } else {
              rel.write <- paste0(half.write, "G<sup>", rem, "</sup>-avuncular")
            }

          } else {

            if (length(rel.split) == 3 & rel.split[4] == "P") {
              rel.write <- "G grandparent"
            } else {
              rel.write <- paste0(half.write, "G avuncular")
            }


          }

        } else {

          if (rel.split[1] == "P") {
            rel.write <- "Parent"
          } else if (rel.split[1] == "G" & rel.split[2] == "P") {
            rel.write <- "Grandparent"
          } else if (rel.split[1] == "A") {
            rel.write <- paste(half.write, "Avuncular")
          } else if (rel.split[1] == "G" & rel.split[2] == "G" & rel.split[3] == "P") {
            rel.write <- "G-grandparent"
          } else if (rel.split[1] == "G" & rel.split[2] == "A") {
            rel.write <- paste(half.write, "G-avuncular")
          }
        }

      } else if (rel.split[1] == "S") {

        rel.write <- paste(half.write, "Sibling")

      }

      if (!(is.na(class.split.sex))) {
        sexpath.split = strsplit(class.split.sex, "")[[1]]
        sexpath.expanded = dictionary[sexpath.split]
        sexpath.write = paste0("(",paste(sexpath.split, collapse = "-"),")")
      } else {
        sexpath.write = ""
      }

      rel.write = paste(rel.write, sexpath.write)
    }


  } else if (resolution == "kap") {

    if (class == "distant") {
      rel.write = "Distant"
    } else {
      kappa.split <- as.numeric(strsplit(class, "-")[[1]])
      kappa0 = as.character(MASS::fractions(kappa.split[1]))
      kappa1 = as.character(MASS::fractions(kappa.split[2]))
      kappa2 = as.character(MASS::fractions(kappa.split[3]))

      rel.write <- paste0("(", kappa0, " , ", kappa1, " , ", kappa2, ")")
    }

  } else if (resolution == "kin") {

    if (class == "distant") {
      rel.write = as.character(paste0("<",MASS::fractions(as.numeric(0.0039062500))))
    } else {
      rel.write <- as.character(MASS::fractions(as.numeric(class)))
    }


  } else if (resolution == "deg") {

    if (class == "distant") {
      rel.write <- ">7"
    } else {
      rel.write <- class
    }

  } else {
    stop("Unknown classification resolution")
  }

  rel.write <- trimws(rel.write)
  return(rel.write)
}

#'
#'@export
lookupClass = function(class, to, from, metadata, collapseDistant = FALSE) {

  if (isTRUE(collapseDistant)) {
    metadata[metadata$deg > 7, to] <- "distant"
  }

  lookup = metadata |>
    dplyr::select(from, !!rlang::sym(to)) |>
    tibble::deframe()


  if (!is.null(class)) {
    return (lookup[class])
  } else {
    return (lookup)
  }

}
