# Load libraries
library(dplyr)
library(magrittr)
library(purrr)
library(readxl)
library(ggplot2)
library(rlang)
library(RColorBrewer)

# Define colours for focus multiplicity 
# (up to 16) and for a background uniform distribution
colours_set1_corrected = brewer.pal(9, "Set1")
colours_set1_corrected[6] = "#888888"
colours_set1_corrected[9] = "#FF3F00"
colours_set1_corrected[10] = "#0000FF"
colours_set1_corrected[11] = "#00FF00"
colours_set1_corrected[12] = "#660000"
colours_set1_corrected[13] = "#BB00FF"
colours_set1_corrected[14] = "#444444"
colours_set1_corrected[15] = "#FFFF00"
colours_set1_corrected[16] = "#000099"
colours_set1_corrected3.tmp = colours_set1_corrected[3]
colours_set1_corrected[3] = "#000000"
colours_set1_corrected[6] = colours_set1_corrected[5]
colours_set1_corrected[5] = colours_set1_corrected[4]
colours_set1_corrected[4] = colours_set1_corrected3.tmp
names(colours_set1_corrected) = c(1:16) #, "background")

# Read and parse an Excel file produced by MicroMeasure
parseMicroMeasureExcel = function(xlsx) {
  
  xlsx.name = basename(xlsx)
  
  xlsx.df = suppressMessages(read_excel(xlsx, col_names = F))
  
  set.id = stringr::str_remove_all(as.character(xlsx.df[1, 1]), "Set ID: ")
  
  mag = as.numeric(xlsx.df[4, 2])
  
  image.resolution = as.numeric(xlsx.df[5, 2])
  
  image.resolution.unit = as.character(xlsx.df[5, 3])
  
  marker.positions = which(as.character(xlsx.df[7, ]) == "# of points")
  
  markers = as.character(xlsx.df[6, marker.positions])
  
  position.beyond.last.marker = marker.positions[length(marker.positions)] + 1
  
  if (ncol(xlsx.df) >= position.beyond.last.marker && 
      xlsx.df[6, position.beyond.last.marker] == "Gap") {
    
    cat("Cell table", xlsx.name, "has SC gaps and, therefore, was excluded.\n")
    
    return(data.frame())
    
  }
  
  count.df = data.frame(chr.marking.order = numeric(),
                        chr.rank.order = numeric(),
                        chr.length = numeric(),
                        chr.length.percent = numeric(),
                        marker = character(),
                        number.of.points = numeric())
  
  line.n = 8
  
  while (!is.na(xlsx.df[line.n, 1])) {
    
    if (any(xlsx.df[line.n, ] == "N/A")) {
      cat("Cell table", xlsx.name, "has SCs with N/A measurements and, therefore, was excluded.\n")
      return(data.frame())
    }
    
    chr.df = dplyr::bind_rows(lapply(1:(length(markers)),
                                     function(i) {
                                       return(data.frame(chr.marking.order = as.numeric(xlsx.df[line.n, 1]),
                                                         chr.rank.order = as.numeric(xlsx.df[line.n, 2]),
                                                         chr.length = as.numeric(xlsx.df[line.n, 3]),
                                                         chr.length.percent = as.numeric(xlsx.df[line.n, 4])))
                                     }))
    
    marker.df = data.frame(marker = markers,
                           number.of.points = as.numeric(xlsx.df[line.n, marker.positions]))
    
    count.df = count.df %>%
      dplyr::bind_rows(chr.df %>%
                         dplyr::bind_cols(marker.df))
    
    line.n = line.n + 1
  }
  
  count.df = count.df %>%
    dplyr::slice(rep(1:n(), count.df$number.of.points)) %>%
    dplyr::group_by(chr.rank.order,
                    marker) %>%
    dplyr::mutate(focus.id = 1:n()) %>%
    dplyr::ungroup()
  
  chr.n = count.df %>%
    dplyr::select(chr.rank.order) %>%
    dplyr::distinct() %>%
    nrow()
  
  dist.df = data.frame(marker = character(),
                       chr.rank.order = numeric(),
                       focus.id = numeric(),
                       arm = character(),
                       dist.from.cen = numeric(),
                       rel.dist = numeric())
  
  while (is.na(xlsx.df[line.n, 1]) || 
         (xlsx.df[line.n, 1] != "Points (chromosomes listed by rank order)")) {
    
    line.n = line.n + 1
  }
  
  current.line.n = line.n + 1
  
  for (mk.i in 1:length(markers)) {
    marker = as.character(xlsx.df[current.line.n, 1])
    
    current.line.n = current.line.n + 1
    
    for (chr.i in 1:(chr.n)) {
      chr.rank.order = as.numeric(unlist(stringr::str_split(as.character(xlsx.df[current.line.n, 2]), " "))[3])
      
      current.line.n = current.line.n + 2
      
      focus.id = 1
      
      while (!is.na(xlsx.df[current.line.n, 2])) {
        dist.df = dist.df %>%
          dplyr::bind_rows(data.frame(marker = marker,
                                      chr.rank.order = chr.rank.order,
                                      focus.id = focus.id,
                                      arm = as.character(xlsx.df[current.line.n, 2]),
                                      dist.from.cen = as.numeric(xlsx.df[current.line.n, 3]),
                                      rel.dist = as.numeric(xlsx.df[current.line.n, 4])))
        
        current.line.n = current.line.n + 1
        
        focus.id = focus.id + 1
      }
      
      current.line.n = current.line.n + 1
    }
    
    if (nrow(xlsx.df) < current.line.n) {
      break
    }
    
    while (is.na(xlsx.df[current.line.n, 1]) || 
           xlsx.df[current.line.n, 1] == "Points (chromosomes listed by rank order)") {
      current.line.n = current.line.n + 1
    }
  }
  
  cell.df = count.df %>%
    dplyr::left_join(dist.df,
                     by = c("chr.rank.order",
                            "marker",
                            "focus.id")) %>%
    dplyr::select(-focus.id) %>%
    dplyr::mutate(xlsx.name = xlsx.name,
                  set.id = set.id,
                  mag = mag,
                  image.resolution = image.resolution,
                  image.resolution.unit = image.resolution.unit) %>%
    dplyr::select(xlsx.name,
                  set.id,
                  mag,
                  image.resolution,
                  image.resolution.unit,
                  chr.marking.order,
                  chr.rank.order,
                  chr.length,
                  chr.length.percent,
                  marker,
                  number.of.points,
                  arm,
                  dist.from.cen,
                  rel.dist)
  
  return(cell.df)
}

# Read and combine individual per-cell Excel files produced by MicroMeasure
readMicroMeasure = function(dirname) {
  
  xlsxfiles = list.files(file.path(dirname))
  
  df = dplyr::bind_rows(lapply(xlsxfiles,
                               function(f) {
                                 cat(f, "\n")
                                 return(parseMicroMeasureExcel(file.path(dirname, f)))
                               }))
  
  return(df)
}

calcNFociPerCell = function(df) {
  
  foci.per.cell.df = df %>%
    dplyr::select(xlsx.name,
                  chr.rank.order,
                  number.of.points) %>%
    dplyr::distinct() %>%
    dplyr::group_by(xlsx.name) %>%
    dplyr::mutate(n.foci.per.cell = sum(number.of.points)) %>%
    dplyr::ungroup() %>%
    dplyr::select(xlsx.name,
                  n.foci.per.cell) %>%
    dplyr::distinct()
  
  mean.n.foci.per.cell = foci.per.cell.df %>%
    dplyr::mutate(mean.n.foci.per.cell = sum(n.foci.per.cell) / length(xlsx.name)) %>%
    dplyr::pull(mean.n.foci.per.cell) %>%
    unique()
  
  sd.n.foci.per.cell = foci.per.cell.df %>%
    dplyr::mutate(sd.n.foci.per.cell = sd(n.foci.per.cell)) %>%
    dplyr::pull(sd.n.foci.per.cell) %>%
    unique()
  
  return(list("mean.n.foci" = mean.n.foci.per.cell,
              "sd.n.foci" = sd.n.foci.per.cell))
  
}

calcNFociPerSC = function(df) {
  
  foci.per.sc.df = df %>%
    dplyr::select(xlsx.name,
                  chr.rank.order,
                  number.of.points) %>%
    dplyr::distinct() %>%
    dplyr::group_by(chr.rank.order) %>%
    dplyr::mutate(n.foci.per.sc = sum(number.of.points)) %>%
    dplyr::mutate(mean.n.foci.per.sc = n.foci.per.sc / length(unique(df$xlsx.name))) %>%
    dplyr::mutate(sd.n.foci.per.sc = sd(number.of.points)) %>%
    dplyr::ungroup() %>%
    dplyr::select(chr.rank.order,
                  mean.n.foci.per.sc,
                  sd.n.foci.per.sc) %>%
    dplyr::distinct()
  
  return(foci.per.sc.df)
  
}

plotExpectedNumbersOfFoci = function(min.rank,
                                     max.rank,
                                     min.dist.between.foci,
                                     df) {
  
  n.scs = max.rank - min.rank + 1
  
  n.foci.df = df %>%
    dplyr::filter(chr.rank.order %in% seq(min.rank, max.rank)) %>%
    dplyr::mutate(min.dist.between.foci = min.dist.between.foci) %>%
    dplyr::group_by(chr.rank.order) %>%
    dplyr::mutate(min.dist.from.cen = min(dist.from.cen)) %>%
    dplyr::mutate(min.dist.from.tel = min(chr.length - dist.from.cen)) %>%
    dplyr::mutate(n.foci = floor((chr.length - min.dist.from.cen - min.dist.from.tel) / min.dist.between.foci) + 1) %>%
    dplyr::ungroup() %>%
    dplyr::select(xlsx.name,
                  chr.rank.order,
                  min.dist.between.foci,
                  min.dist.from.cen,
                  min.dist.from.tel,
                  n.foci) %>%
    dplyr::distinct()
  
  expected.n.foci.plot = n.foci.df %>%
    dplyr::mutate(chr.rank.order = as.character(chr.rank.order)) %>%
    dplyr::mutate(chr.rank.order = factor(chr.rank.order, levels = as.character(min.rank:max.rank))) %>%
    dplyr::mutate(n.foci = as.character(n.foci)) %>%
    dplyr::mutate(n.foci = factor(n.foci, levels = rev(as.character(min(n.foci.df$n.foci):max(n.foci.df$n.foci))))) %>%
    ggplot(aes(x = chr.rank.order,
               group = n.foci)) + 
    geom_bar(aes(y = after_stat(count) / sum(after_stat(count)) * n.scs,
                 fill = n.foci)) +
    scale_y_continuous(label = percent) + 
    labs(x = "SC rank",
         y = "Percent of SCs",
         fill = "Expected number of foci") +
    theme_classic() 
  
  return(list("plot" = expected.n.foci.plot,
              "df" = n.foci.df))
  
}

# Make an SC length data.frame for plotting
makeSCLengthDf = function(total.df,
                          length.type,
                          plot.medians) {
  
  if (!length.type %in% c("relative", "absolute")) {
    stop("Error: length.type should be either 'relative' or 'absolute'. Exit.")
  }
  
  length.df = total.df %>%
    dplyr::select(xlsx.name,
                  chr.rank.order,
                  chr.length,
                  chr.length.percent) %>%
    distinct()
  
  if (length.type == "relative") {
    length.df = length.df %>%
      dplyr::select(-chr.length) %>%
      dplyr::rename("chr.length" = "chr.length.percent") %>%
      dplyr::mutate(chr.length = chr.length * 100)
  } else {
    length.df = length.df %>%
      dplyr::select(-chr.length.percent)
  }
  
  if (plot.medians) {
    length.df = length.df %>%
      group_by(chr.rank.order) %>%
      mutate(med.chr.length = median(chr.length)) %>%
      ungroup()
  }
  
  length.df = length.df %>%
    mutate(chr.rank.order = factor(chr.rank.order, levels = sort(unique(chr.rank.order))))
  
  return(length.df)
}

plotSCLengths = function(total.df,
                         length.type = "relative",
                         plot.medians = T,
                         scs.to.mark = NULL,
                         scs.to.hide = NULL,
                         point.size = 0.2,
                         median.point.size = 1,
                         plot.name = "default",
                         legend.title = "Outlier",
                         plot.dir = "plots",
                         plot.suffix = "") {
  
  if (plot.name == "default") {
    
    plot.name.base = paste0(length.type, "_sc_lengths_distrib")
    
    if (!is.null(dim(scs.to.mark))) {
      plot.name.base = paste0(plot.name.base, "_marked")
    }
    
    plot.name = paste0(plot.name.base, plot.suffix, ".pdf")
    
  }
  
  y.label = ifelse(length.type == "relative", 
                   "Length (%)", 
                   paste0("Length (", "\U00B5", "m)"))
  
  length.df = makeSCLengthDf(total.df,
                             length.type,
                             plot.medians)
  
  if (!is.null(dim(scs.to.mark))) {
    length.df = length.df %>%
      dplyr::left_join(scs.to.mark %>%
                         mutate(chr.rank.order = factor(chr.rank.order, 
                                                        levels = levels(length.df$chr.rank.order))) %>%
                         dplyr::mutate(to.mark = T),
                       by = c("xlsx.name" = "xlsx.name",
                              "chr.rank.order" = "chr.rank.order")) %>%
      dplyr::mutate(to.mark = ifelse(is.na(to.mark), F, to.mark)) %>%
      dplyr::mutate(to.mark = factor(to.mark, levels = c(T, F)))
  }
  
  chr.n = length(unique(length.df$chr.rank.order))
  
  p = length.df %>%
    ggplot(aes(x = chr.rank.order,
               y = chr.length,
               group = chr.rank.order)) +
    geom_violin() + 
    geom_hline(yintercept = 0)
  
  if (!is.null(dim(scs.to.mark))) {
    p = p + 
      geom_jitter(aes(colour = to.mark),
                  width = 0.35,
                  size = point.size) + 
      scale_colour_manual(values = c("blue", "grey")) + 
      guides(colour = guide_legend(title = legend.title)) 
  } else {
    p = p + 
      geom_jitter(colour = "grey",
                  width = 0.35,
                  size = point.size)
  }
  
  if (plot.medians) {
    p = p + 
      geom_point(aes(x = chr.rank.order,
                     y = med.chr.length),
                     colour = "red",
                     size = median.point.size)
  }
  
  annotation.label = paste0("Number of cells: ",
                            length(unique(length.df$xlsx.name)), "\n",
                            "Number of SCs: ",
                            nrow(length.df), "\n")
  
  if (!is.null(dim(scs.to.mark))) {
    annotation.label = paste0(annotation.label,
                              "Number of marked SCs: ",
                              nrow(length.df[as.logical(length.df$to.mark), ]), "\n",
                              "Number of cells with marked SCs: ",
                              length(unique(length.df[as.logical(length.df$to.mark), ]$xlsx.name)))
  }
  
  p = p + 
    annotate("text",
             x = chr.n * 0.6,
             y = max(length.df$chr.length) * 0.9,
             label = annotation.label) +
    labs(x = "SC rank",
         y = y.label) +
    theme_classic()
  
  if (!dir.exists(plot.dir)) {
    dir.create(plot.dir)
  }
  
  ggsave(file.path(plot.dir, plot.name),
         p,
         height = 5,
         width = chr.n / 2)
  
  return(p)
}

findOutlierSCs = function(total.df,
                          k = 1.5,
                          p = NA) {
  
  length.df = total.df %>%
    dplyr::select(xlsx.name,
                  chr.rank.order,
                  chr.length.percent) %>%
    dplyr::distinct()
  
  if (is.na(p)) {
    if (is.na(k)) {
      stop("Error: if the proportion p of outlier SCs is not defined, then the coefficient k for the IQW must be defined. Exit.")
    }
    
    length.df = length.df %>%
      dplyr::group_by(chr.rank.order) %>%
      dplyr::mutate(q1 = quantile(chr.length.percent, 0.25),
                    q3 = quantile(chr.length.percent, 0.75),
                    iqw = q3 - q1,
                    min.outlier.cutoff = q1 - k * iqw,
                    max.outlier.cutoff = q3 + k * iqw) %>%
      dplyr::ungroup() %>%
      dplyr::mutate(outlier.sc = (chr.length.percent < min.outlier.cutoff | 
                                    chr.length.percent > max.outlier.cutoff))
  } else if (p > 0 & p < 1) {
    outlier.sc.n = floor(p * nrow(length.df))
    
    length.df = length.df %>%
      dplyr::group_by(chr.rank.order) %>%
      dplyr::mutate(chr.med = median(chr.length.percent)) %>%
      dplyr::ungroup() %>%
      dplyr::mutate(chr.abs.res = abs(chr.med - chr.length.percent)) %>%
      dplyr::arrange(-chr.abs.res) %>%
      dplyr::mutate(row.number = 1:n()) %>%
      dplyr::mutate(outlier.sc = (row.number <= outlier.sc.n))
  } else {
    stop("Error: Either the proportion p of outlier SCs or the coefficient for the IQW must be set. Additionally, p must be > 0 but < 1. Exit.")
  }
  
  outlier.sc.df = length.df %>%
    dplyr::filter(outlier.sc) %>%
    dplyr::select(-outlier.sc)
  
  outlier.sc.cells = outlier.sc.df %>%
    dplyr::pull(xlsx.name) %>%
    unique()
  
  return(list("outlier.df" = outlier.sc.df,
              "outlier.cells" = outlier.sc.cells))
}

checkRelativeLengthMeans = function(total.df) {
  
  # number of cells
  cells.n = total.df %>%
    pull(xlsx.name) %>%
    unique() %>%
    length()
  
  mean.df = total.df %>%
    dplyr::select(xlsx.name,
                  chr.rank.order,
                  chr.length.percent) %>%
    dplyr::distinct() %>%
    dplyr::group_by(chr.rank.order) %>%
    dplyr::mutate(avg.chr.length.pc = sum(chr.length.percent) / cells.n) %>%
    dplyr::ungroup() %>%
    dplyr::select(-xlsx.name,
                  -chr.length.percent) %>%
    dplyr::distinct()
  
  return(list("min.mean" = min(mean.df$avg.chr.length.pc),
              "max.mean" = max(mean.df$avg.chr.length.pc),
              "sum.mean" = sum(mean.df$avg.chr.length.pc)))
}

# Check and autofill the marker argument if possible
calcRelativeDistInPairs = function(total.df,
                                   marker) {
  
  double.focus.dist.df = total.df %>%
    dplyr::filter(number.of.points == 2) %>%
    dplyr::select(xlsx.name,
                  chr.rank.order,
                  rel.dist) %>%
    dplyr::group_by(xlsx.name,
                    chr.rank.order) %>%
    dplyr::mutate(min.rel.dist = min(rel.dist)) %>%
    dplyr::mutate(max.rel.dist = max(rel.dist)) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(delta = max.rel.dist - min.rel.dist) %>%
    dplyr::arrange(delta) %>%
    dplyr::select(-rel.dist,
                  -min.rel.dist,
                  -max.rel.dist) %>%
    distinct()
  
  return(double.focus.dist.df)
}

calcSCPropPerFocusN = function(total.df) {
  
  clean.df = total.df %>%
    dplyr::select(xlsx.name,
                  chr.rank.order,
                  number.of.points) %>%
    dplyr::distinct() %>% 
    dplyr::group_by(chr.rank.order) %>% 
    dplyr::count(number.of.points) %>% 
    dplyr::rename("number.of.scs" = "n") %>%
    dplyr::mutate(prop.of.scs = number.of.scs / sum(number.of.scs)) %>%
    dplyr::ungroup()
  
  return(clean.df)
}

plotSCPropPerFocusN = function(total.df,
                               plot.name = "proportions_of_scs_per_rank_per_focus_number",
                               plot.dir = "plots",
                               plot.suffix = "") {
  
  rank.n = total.df %>%
    dplyr::select(chr.rank.order) %>%
    dplyr::distinct() %>%
    nrow()
  
  title.stats = paste0("Number of cells: ",
                       length(unique(total.df$xlsx.name)), "\n",
                       "Number of SCs: ",
                       nrow(unique(total.df[, c("xlsx.name", "chr.rank.order")])))
  
  foci.prop.df = total.df %>%
    dplyr::select(xlsx.name,
                  chr.rank.order,
                  number.of.points) %>%
    distinct() %>%
    group_by(chr.rank.order) %>%
    do(mutate(., total.number.of.scs = nrow(.))) %>%
    ungroup() %>%
    group_by(chr.rank.order,
             number.of.points) %>%
    mutate(number.of.scs = n()) %>%
    mutate(prop.of.scs = number.of.scs / total.number.of.scs) %>%
    ungroup() %>%
    dplyr::mutate(number.of.points = factor(number.of.points,
                                            levels = sort(unique(number.of.points)))) %>%
    dplyr::select(chr.rank.order,
                  number.of.points,
                  number.of.scs,
                  total.number.of.scs,
                  prop.of.scs) %>%
    distinct() %>%
    arrange(chr.rank.order,
            number.of.points)
  
  p = ggplot(foci.prop.df,
             aes(x = chr.rank.order,
                 y = prop.of.scs * 100,
                 group = chr.rank.order)) + 
    geom_col(aes(fill = number.of.points)) + 
    scale_fill_manual(values = colours_set1_corrected) + 
    ggtitle(title.stats) +
    labs(x = "SC rank",
         y = "% of SCs",
         fill = "Number of foci") +
    theme_classic() + 
    theme(plot.title = element_text(size = 10))
  
  if (!dir.exists(plot.dir)) {
    dir.create(plot.dir)
  }
  
  plot.name = paste0(plot.name, plot.suffix, ".pdf")
  
  ggsave(file.path(plot.dir, plot.name),
         p,
         height = 3,
         width = rank.n / 4)
  
  return(list("plot" = p, 
              "df" = foci.prop.df))
}

makeStrFromVector = function(int.vector) {
  
  range.vector = c()
  current.min = 0
  x.prev = 0
  
  for (x in int.vector) {
    if (current.min == 0) {
      current.min = x
      x.prev = x
      next
    }
    
    if (x != x.prev + 1) {
      if (current.min == x.prev) {
        range.vector = c(range.vector, current.min)
      } else {
        range.vector = c(range.vector, paste0(current.min, "-", x.prev))
      }
      
      current.min = x
    }
    
    x.prev = x
  }
  
  if (current.min == x.prev) {
    range.vector = c(range.vector, current.min)
  } else {
    range.vector = c(range.vector, paste0(current.min, "-", x.prev))
  }
  
  range.str = paste(range.vector, collapse = ", ")
  
  return(range.str)
}

isCorrectMarker = function(total.df,
                           m) {
  
  # check that m is a string of characters, if defined
  if ((length(m) > 1) || 
      !is.na(m) && (class(m) != "character")) {
    return(list("result" = F,
                "error_message" = "Marker should be one string of characters, if defined. Exit."))
  }
  
  # check that the table contains only one marker if m is not defined
  if (is.na(m) && 
      length(unique(total.df$marker)) > 1) {
    return(list("result" = F,
                "error_message" = paste0("The table contains more than one marker (", 
                                         paste(unique(total.df$marker), collapse = ", "), ").\n", 
                                         "Please, either select a marker with the marker option, ", 
                                         "or use a table with only one marker. Exit.")))
  }
  
  # check that m is present in the table
  if (!is.na(m) && 
      (!m %in% unique(total.df$marker))) {
    return(list("result" = F,
                "error_message" = paste0("Marker ", m, " is not among markers present in the table (",
                                         paste(unique(total.df$marker), collapse = ", "), "). Exit.")))
  }
  
  return(list("result" = T,
              "error_message" = ""))
}

isNaturalVector = function(v, max.v) {
  
  # check that if v is a single value, and not NA, then it is a number
  if ((length(v) == 1) && 
      !is.na(v) && 
      (!class(v) %in% c("integer", "numberic"))) {
    return(list("result" = F,
                "error_message" = paste0("The value (set to ", v, ") should be NA, ", 
                                         "or an integer >= 1, or a vector of integers >= 1. Exit.")))
  }
  
  # check that if v is a vector, then it contains only numbers
  if ((length(v) > 1) && 
      ((!class(v) %in% c("integer", "numberic")) || 
       any(is.na(v) | 
           is.nan(v) | 
           is.infinite(v)))) {
    return(list("result" = F,
                "error_message" = "The vector (set to ", v, ") should contain only integers >= 1. Exit."))
  }
  
  # check that if v is a number or a vector of numbers, then ...
  if ((length(v) == 1) && !is.na(v) || 
      (length(v) > 1)) {
    # ... all these numbers are correct different natural numbers
    if (any(v %% 1 != 0) || 
        min(v) < 1 || 
        max(v) > max.v || 
        any(duplicated(v))) {
      return(list("result" = F,
                  "error_message" = paste0("The value (set to ", v, ") should be an integer x ", 
                                           "or a vector of integers x >= 1 and <= the maximum value ", 
                                           "present in the table (", max.v, "). Exit.")))
    }
  }
  
  return(list("result" = T,
              "error_message" = ""))
}

isCorrectGroupSCs = function(g,
                             max.v) {
  
  # check that g is a list, "all" or "each"
  if ((class(g) != "list") && 
      (!g %in% c("all", "each"))) {
    return(list("result" = F,
                "error_message" = paste0("group.scs (set to ", g, 
                                         ") should be a list of SC rank ranges ", 
                                         "or 'all', or 'each'. Exit.")))
  }
  
  # check that if g is a list then it is a list of natural vectors
  if ((class(g) == "list") && 
      (any(sapply(g,
                  function(r) {
                    return(!isNaturalVector(r, max.v)[["result"]])
                  })))) {
    return(list("result" = F,
                "error_message" = paste0("Groups of SCs (set to ", g, ") should be defined ", 
                                         "as a list of correct SC rank vectors. Exit.")))
  }
  
  # check that SCs are not repeated in different groups
  if (any(duplicated(unlist(g)))) {
    return("result" = F,
           "error_message" = paste0("SC ranks should not be repeated in different SC groups, but ",
                                    "the provided list of SC groups contains repeated ranks: ", 
                                    g, ". Exit."))
  }
  
  return(list("result" = T,
              "error_message" = ""))
}

checkFocusDistArgs = function(total.df,
                              marker,
                              focus.n,
                              group.scs,
                              dist.step) {
  
  isCorrectMarker.marker = isCorrectMarker(m = marker,
                                           total.df = total.df)
  
  if (!isCorrectMarker.marker[["result"]]) {
    stop(paste0("Checking the marker:\n",
                isCorrectMarker.marker[["error_message"]]))
  }
  
  isNaturalVector.focus.n = isNaturalVector(v = focus.n, 
                                            max.v = max(total.df$number.of.points))
  
  if (!isNaturalVector.focus.n[["result"]]) {
    stop(paste0("Checking the focus multiplicity focus.n:\n", 
                isNaturalVector.focus.n[["error_message"]]))
  }
  
  isCorrectGroupSCs.group.scs = isCorrectGroupSCs(gscs = group.scs,
                                                  max.v = max(total.df$chr.rank.order))
  
  if (!isCorrectGroupSCs.group.scs[["result"]]) {
    stop(paste0("Checking SC rank groups (group.scs):\n",
                isCorrectGroupSCs.group.scs[["error_message"]]))
  }
  
  # check the histogram bin size (dist.step)
  if (length(dist.step) > 1 || 
      !class(dist.step) %in% c("numeric") || 
      dist.step <= 0 || 
      dist.step >= 1) {
    stop(paste0("Relative distance bin size dist.step (set to ", dist.step, ") ", 
                "should be a single number greater than 0 and smaller than 1. Exit."))
  }
  
  return(T)
}

cleanFocusDistDf = function(total.df,
                            marker.to.plot,
                            focus.n,
                            group.scs,
                            split.param) {
  
  split.param.str = split.param
  
  split.param = ensym(split.param)
  
  clean.df = total.df %>%
    dplyr::mutate(sc.group = NA) %>%
    dplyr::select(xlsx.name,
                  chr.rank.order,
                  marker,
                  number.of.points,
                  rel.dist,
                  dist.from.cen, # check!
                  {{split.param}}) 
  
  if (!is.na(marker.to.plot)) {
    clean.df %<>%
      dplyr::filter(marker == marker.to.plot)
  }
  
  if (length(focus.n) > 1 || !is.na(focus.n)) {
    clean.df %<>%
      dplyr::filter(number.of.points %in% focus.n)
  }
  
  if ((length(group.scs) == 1) && (group.scs == "each")) {
    clean.df %<>%
      dplyr::mutate(sc.group = chr.rank.order) %>%
      dplyr::mutate(sc.group = factor(sc.group, unique(sort(as.numeric(chr.rank.order)))))
  } else if ((length(group.scs) == 1) && (group.scs == "all")) {
    clean.df %<>%
      dplyr::mutate(sc.group = makeStrFromVector(sort(unique(clean.df$chr.rank.order)))) %>%
      dplyr::mutate(sc.group = factor(sc.group, levels = unique(sc.group)))
  } else { # SC groups are non-overlapping vectors of SC ranks
    real.group.scs = lapply(group.scs,
                            function(g) {
                              real.g = unique(sort(clean.df[(clean.df$chr.rank.order %in% g) &
                                                            (clean.df$number.of.points %in% focus.n), ]$chr.rank.order))
                             
                              return(real.g)
                            })
      
    clean.df %<>%
      dplyr::rowwise() %>%
      dplyr::mutate(sc.group = makeStrFromVector(sort(unlist(real.group.scs[sapply(real.group.scs, 
                                                                                   function(r) 
                                                                                     return(chr.rank.order %in% r))])))) %>%
      dplyr::mutate(sc.group.rank = which(sapply(real.group.scs, 
                                                 function(r) 
                                                   return(chr.rank.order %in% r)))) %>%
      dplyr::ungroup() %>%
      dplyr::filter(sc.group != 0)
    
    sc.group.df = clean.df %>%
      dplyr::select(sc.group,
                    sc.group.rank) %>%
      dplyr::distinct()
    
    sc.group.levels = sc.group.df$sc.group[order(sc.group.df$sc.group.rank)]
    
    clean.df %<>%
      dplyr::mutate(sc.group = factor(sc.group, levels = sc.group.levels))
  }
  
  return(clean.df)
}

addMissingBins = function(df, 
                          dist.step,
                          split.param) {
  
  split.param.str = split.param

  split.param = ensym(split.param)
  
  sc.group = df$sc.group[1]
  
  max.bin.number = 1 / dist.step - 1
  
  all.bins = seq(0, max.bin.number)
  
  split.param.values = df %>%
    dplyr::pull({{split.param}}) %>%
    unique()
  
  for (sp in split.param.values) {
    
    present.bins = df %>%
      dplyr::filter({{split.param}} == sp) %>%
      dplyr::pull(bin.number) %>%
      sort() %>%
      unique()
    
    missing.bins = all.bins[!all.bins %in% present.bins]
    
    if (length(missing.bins) > 0) {
      
      split.param.na = rep(NA, length(missing.bins))
      
      df %<>%
        dplyr::bind_rows(data.frame(xlsx.name = split.param.na,
                                    chr.rank.order = split.param.na,
                                    marker = split.param.na, 
                                    number.of.points = split.param.na, 
                                    rel.dist = split.param.na,
                                    dist.from.cen = split.param.na,
                                    sc.group = sc.group,
                                    bin.number = missing.bins) %>% 
                           dplyr::mutate({{split.param}} := sp))
      
    }

  }
  
  return(df)
}

testObservedDistrib = function(observed.df,
                               split.param,
                               split.param.value.count) {

  split.param.str = split.param

  split.param = ensym(split.param)
  
  if (split.param.value.count > 1) {
    
    dummy.split.param.value = observed.df %>%
      dplyr::pull({{split.param}}) %>%
      sort() %>%
      head(1)
    
    observed.df %<>%
      dplyr::group_by(bin.number) %>%
      dplyr::mutate(bin.count = sum(bin.count),
                    bin.percent = sum(bin.percent),
                    bin.value = sum(bin.value)) %>%
      dplyr::ungroup() %>%
      # dummy value for the split.param,
      # because we do not need it in this data.frame
      # but it must be present for the df to be used for plotting
      # significant values
      dplyr::mutate({{split.param}} := dummy.split.param.value) %>%
      dplyr::distinct()
    
  }
  
  n.bins = nrow(observed.df)

  p = 1 / n.bins

  n = sum(observed.df$bin.count)

  all.pr = dbinom(0:n, n, p)

  test.df = observed.df %>%
    dplyr::rowwise() %>%
    dplyr::mutate(obs.pr = dbinom(bin.count, n, p)) %>%
    dplyr::mutate(obs.pval = sum(all.pr[all.pr <= obs.pr])) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(padj = p.adjust(obs.pval, method = "BH"))

  return(test.df)
  
}

initInputParamsHist = function(total.df,
                               split.param,
                               custom.palette,
                               marker,
                               focus.n,
                               group.scs,
                               test.diff.bin,
                               test.diff.bin.target) {

  clean.df = cleanFocusDistDf(total.df,
                              marker,
                              focus.n,
                              group.scs,
                              split.param)

  if (nrow(clean.df) == 0) {
    
    stop(paste0("plotFocusDistHistogram: An empty input table is provided. ",
                "Please check the table or filtering parameters. Exit."))
    
  }
  
  if (test.diff.bin) {
    if (length(test.diff.bin.target) == 1 && is.na(test.diff.bin.target)) {
      test.diff.bin.target = unique(sort(as.character(clean.df[, split.param])))[1]
    }
  }
  
  marker = sort(unique(clean.df$marker))

  if (length(custom.palette) == 1 && 
      is.na(custom.palette) && 
      split.param == "number.of.points") {
    
    custom.palette = colours_set1_corrected
    
  }

  return(list("clean.df" = clean.df,
              "marker" = marker,
              "test.diff.bin.target" = test.diff.bin.target,
              "custom.palette" = custom.palette))
}

generateHistPlotBinLabels = function(dist.step) {

  max.bin.number = 1 / dist.step - 1 # counting bins from 0

  a = ceiling(0.05 / dist.step)

  label.numbers.to.retain = sapply(seq(max.bin.number + 1),
                                   # for simplicity, generate many more numbers
                                   # of the sequence than is actually needed
                                   function(k) a * (k - 1) + 1)

  all.bin.labels = sapply(seq(0, max.bin.number),
                          function(bin.number) {
                            bin.label = paste0("[", bin.number * dist.step, "; ",
                                               (bin.number + 1) * dist.step,
                                               ifelse(bin.number == max.bin.number, "]", ")"))
                            return(bin.label)
                          })

  plot.bin.labels = sapply(seq(max.bin.number + 1),
                           function(label.number) {
                             bin.label = ifelse(label.number %in% label.numbers.to.retain,
                                                all.bin.labels[label.number],
                                                "")
                             return(bin.label)
                           })

  return(plot.bin.labels)
}

selectBinsToPlot = function(clean.df,
                            split.param,
                            select.ranges,
                            flip.ranges,
                            dist.step) {
  
  split.param.str = split.param

  split.param = ensym(split.param)
  
  bin.numbers = list()
  
  select.ranges.mins = unlist(lapply(select.ranges,
                                     function(r) {
                                       
                                       bin.numbers.r = ifelse(r != 100,
                                                              floor(r / (dist.step * 100)),
                                                              floor(r / (dist.step * 100)) - 1)
                                      
                                       bin.numbers <<- append(bin.numbers, list(bin.numbers.r))
                                       
                                       return(min(bin.numbers.r))
                                      
                                     }))
  
  select.ranges.overall.min = min(select.ranges.mins)
  
  select.ranges.deltas = select.ranges.mins - select.ranges.overall.min
  
  select.df = bind_rows(lapply(1:(length(select.ranges)),
                               function(i) {

                                 i.df = clean.df %>%
                                   dplyr::filter(bin.number %in% bin.numbers[[i]]) %>%
                                   dplyr::filter({{split.param}} == names(select.ranges)[i])
                                 
                                 if (flip.ranges[i]) {
                                   
                                   # Let X = (x1, x2, ..., xn), then
                                   # rev(x1) = xn, rev(x2) = x(n-1), ..., rev(xn) = x1.
                                   # If X = (x1, x2, ..., xn) and x is in X, then
                                   # rev(x) = x + sign(m - x) * (2 * dist(m, x)), where 
                                   # m = (max{X} + min{X}) / 2 and dist(m, x) = |m - x|.
                                   # However, sign(m - x) = (m - x) / |m - x|.
                                   # Therefore, rev(x) = x + (m - x) / |m - x| * 2|m - x| = 
                                   # x + 2m - 2x = 2m - x = max{X} + min{X} - x.
                                   # Below, bin.number.min.max is m, and bin.number is x.
                                   
                                   bin.number.min.max = min(i.df$bin.number) + max(i.df$bin.number)
                                   
                                   i.df %<>%
                                     dplyr::mutate(bin.number = bin.number.min.max - bin.number) %>%
                                     dplyr::mutate(inverted = ", inv")
                                   
                                 } else {
                                   
                                   i.df %<>%
                                     dplyr::mutate(inverted = "")
                                   
                                 }
                                 
                                 i.df %<>%
                                   dplyr::mutate(bin.number = bin.number - 
                                                   select.ranges.deltas[i])
                                 
                                 return(i.df)
                               }))
  
  return(select.df)
}

preprocessPlotDf = function(clean.df,
                            g,
                            dist.step,
                            stat.type,
                            split.param,
                            distrib.position,
                            select.ranges,
                            flip.ranges,
                            same.distrib,
                            test.uniform,
                            test.diff.ks,
                            test.diff.bin,
                            test.diff.bin.target,
                            fdr) {

  split.param.str = split.param
  
  split.param = ensym(split.param)
  
  clean.df.g = clean.df %>%
    dplyr::filter(sc.group == g)
  
  ks.pvalue = NA
  
  test.df = NA
  
  expected.bin.value = NA
  
  if (test.diff.ks) {
    ks.pvalue = testDistribDiff(clean.df.g,
                                split.param.str)
  }
  
  total.number.of.points.whole = clean.df.g %>% 
    dplyr::filter(!is.na(xlsx.name)) %>%
    nrow()
  
  if (same.distrib) {
    
    total.number.per.split.df.whole = clean.df.g %>% 
      dplyr::filter(!is.na(xlsx.name)) %>%
      dplyr::mutate(total.number.param.whole = total.number.of.points.whole) %>%
      dplyr::group_by({{split.param}}) %>%
      dplyr::mutate(total.number.param = n()) %>%
      dplyr::ungroup() %>%
      dplyr::select({{split.param}},
                    total.number.param.whole,
                    total.number.param) %>%
      dplyr::distinct() %>%
      dplyr::filter(!is.na({{split.param}}))
    
  } else {
    
    total.number.per.split.df.whole = clean.df.g %>% 
      dplyr::filter(!is.na(xlsx.name)) %>%
      dplyr::group_by({{split.param}}) %>%
      dplyr::mutate(total.number.param.whole = n(),
                    total.number.param = n()) %>%
      dplyr::ungroup() %>%
      dplyr::select({{split.param}},
                    total.number.param.whole,
                    total.number.param) %>%
      dplyr::distinct() %>%
      dplyr::filter(!is.na({{split.param}})) %>%
      dplyr::arrange({{split.param}})
  }
  
  clean.df.g %<>%
    dplyr::mutate(bin.number = ifelse(rel.dist < 1,
                                      floor(rel.dist / dist.step),
                                      floor(rel.dist / dist.step) - 1)) %>%
    addMissingBins(dist.step, split.param.str) %>%
    dplyr::arrange(bin.number) %>%
    dplyr::mutate(inverted = "") 
  
  total.df.g = clean.df.g
  
  clean.df.g %<>%
    dplyr::group_by(bin.number, {{split.param}}) %>%
    dplyr::mutate(bin.count = ifelse(is.na(rel.dist), 0, n())) %>%
    dplyr::ungroup() %>%
    dplyr::left_join(total.number.per.split.df.whole,
                     by = join_by({{split.param}} == {{split.param}})) %>%
    dplyr::mutate(distrib.position.col = distrib.position) %>%
    dplyr::mutate(bin.percent = ifelse(distrib.position.col == "stack",
                                       bin.count / total.number.of.points.whole * 100,
                                       bin.count / total.number.param.whole * 100))
  
  if (split.param.str %in% c("xlsx.name",
                             "chr.rank.order",
                             "marker",
                             "number.of.points",
                             "sc.group")) {
    
    clean.df.g %<>%
      dplyr::select(xlsx.name,
                    chr.rank.order,
                    marker,
                    number.of.points,
                    inverted,
                    sc.group,
                    bin.number,
                    bin.count,
                    bin.percent)
    
  } else {
    
    clean.df.g %<>%
      dplyr::select(xlsx.name,
                    chr.rank.order,
                    marker,
                    number.of.points,
                    {{split.param}},
                    inverted,
                    sc.group,
                    bin.number,
                    bin.count,
                    bin.percent)
    
  }
  
  clean.df.g %<>%
    dplyr::distinct()
  
  number.of.foci.part =  paste0("Number of foci: ",
                                total.number.of.points.whole)
  
  split.param.value.count = nrow(total.number.per.split.df.whole)
  
  if (split.param.value.count > 1) {
    
    number.of.foci.sum = paste(sapply(1:split.param.value.count,
                                      function(i) {
                                        
                                        split.param.value = as.character(total.number.per.split.df.whole[i, split.param.str]) 
                                        
                                        inverted.mark = clean.df.g %>%
                                          filter({{split.param}} == split.param.value) %>%
                                          pull(inverted) %>%
                                          unique()
                                        
                                        return(paste0(total.number.per.split.df.whole[i, "total.number.param"], 
                                                      " [", 
                                                      split.param.value,
                                                      inverted.mark,
                                                      "]"))
                                      }),
                               collapse = " + ")
    
    number.of.foci.part = paste0(number.of.foci.part,
                                 " = ", 
                                 number.of.foci.sum)
    
  }
  
  number.of.foci.part = paste0(number.of.foci.part, "\n")
  
  title.stats = paste0("Markers: ", paste(unique(clean.df.g$marker[!is.na(clean.df.g$marker)]), sep = ", "), "\n",
                       "SC ranks: ", g, "\n",
                       "Number of cells: ",
                       length(unique(clean.df.g$xlsx.name[!is.na(clean.df.g$xlsx.name)])), "\n",
                       "Number of SCs: ",
                       nrow(unique(clean.df.g[, c("xlsx.name", "chr.rank.order")]
                                   [!is.na(clean.df.g$xlsx.name) &
                                       !is.na(clean.df.g$chr.rank.order), ])), "\n",
                       number.of.foci.part,
                       "Distance step: ", dist.step)
  
  if (test.uniform || test.diff.bin) {
    title.stats = paste0(title.stats, "\n",
                         "FDR for per-bin tests: ", fdr)
  }
  
  if (test.diff.ks) {
    title.stats = paste0(title.stats, "\n",
                         "Two-sided Kolmogorov-Smirnov test: p = ", 
                         round.to.nonzero(ks.pvalue, 2))
  }
  
  if (split.param.str != "xlsx.name") {
    clean.df.g %<>%
      dplyr::select(-xlsx.name)
  }
  
  if (split.param.str != "chr.rank.order") {
    clean.df.g %<>%
      dplyr::select(-chr.rank.order)
  }
  
  bin.number.levels = clean.df.g %>%
    pull(bin.number) %>% 
    sort() %>% 
    unique() %>%
    as.character()
  
  clean.df.g %<>%
    dplyr::select(bin.number, 
                  {{split.param}},
                  bin.count,
                  bin.percent) %>%
    dplyr::distinct() %>%
    dplyr::arrange({{split.param}}) %>%
    dplyr::mutate(across({{split.param}}, ~as.factor(as.character(.)))) %>%
    dplyr::mutate(bin.number.int = bin.number) %>%
    dplyr::mutate(bin.number = as.character(bin.number)) %>%
    dplyr::mutate(bin.number = factor(bin.number, levels = bin.number.levels)) %>%
    rowwise() %>%
    dplyr::mutate(bin.value = ifelse(stat.type == "count",
                                     bin.count, 
                                     bin.percent)) %>%
    ungroup()
  
  if (test.uniform) {
    
    test.df = testObservedDistrib(observed.df = clean.df.g,
                                  split.param = split.param,
                                  split.param.value.count = split.param.value.count)
    
    n.bins = nrow(test.df)
    
    bin.value.sum = sum(test.df$bin.value)
    
    expected.bin.value = bin.value.sum / n.bins
    
  } else if (test.diff.bin) {
    
    test.df = testPerBinDiff(clean.df.g,
                             split.param.str,
                             test.diff.bin.target)
    
  }

  return(list("clean.df.g" = clean.df.g,
              "total.df.g" = total.df.g,
              "ks.pvalue" = ks.pvalue,
              "test.df" = test.df,
              "expected.bin.value" = expected.bin.value,
              "title.stats" = title.stats))
}

testDistribDiff = function(total.df.g,
                           split.param) { 
  
  # split.param needs to be evaluated (like below) before
  # it can be used in ensym(); I still cannot explain this;
  # the name of the split.param.str variable does not matter
  split.param.str = split.param 

  split.param = ensym(split.param)

  split.values = total.df.g %>%
    pull({{split.param}}) %>%
    unique()

  dist.set1 = total.df.g %>%
    dplyr::filter({{split.param}} == split.values[1]) %>%
    pull(rel.dist)

  dist.set2 = total.df.g %>%
    dplyr::filter({{split.param}} == split.values[2]) %>%
    pull(rel.dist)

  ks.res = ks.test(dist.set1,
                   dist.set2,
                   alternative = "two.sided")

  ks.pval = ks.res$p.value

  return(ks.pval)
}

testPerBinDiff = function(observed.df,
                          split.param,
                          test.diff.bin.target) {
  
  split.param.str = split.param 
  
  split.param = ensym(split.param)

  pct.background = observed.df %>%
    dplyr::filter({{split.param}} != test.diff.bin.target) %>%
    dplyr::arrange(bin.number.int) %>%
    dplyr::pull(bin.percent)

  p.background = pct.background / 100
  
  target.bin.counts = observed.df %>%
    dplyr::filter({{split.param}} == test.diff.bin.target) %>%
    dplyr::arrange(bin.number.int) %>%
    dplyr::pull(bin.count)
  
  n = observed.df %>%
    dplyr::filter({{split.param}} == test.diff.bin.target) %>%
    dplyr::pull(bin.count) %>%
    sum()
  
  all.pr = lapply(seq(p.background),
                  function(i) {
                    return(dbinom(0:n, n, p.background[i]))
                  })
  
  test.df = observed.df %>%
    dplyr::group_by(bin.number.int) %>%
    dplyr::mutate(obs.pr = dbinom(target.bin.counts[bin.number.int + 1], n, 
                                  p.background[bin.number.int + 1])) %>%
    dplyr::rowwise() %>%
    dplyr::mutate(obs.pval = sum(all.pr[[bin.number.int + 1]][all.pr[[bin.number.int + 1]] <= obs.pr])) %>%
    dplyr::ungroup() %>%
    dplyr::ungroup()
  
  obs.pvalues = test.df %>%
    dplyr::filter({{split.param}} == test.diff.bin.target) %>%
    dplyr::arrange(bin.number.int) %>%
    dplyr::pull(obs.pval)
  
  obs.padj = p.adjust(obs.pvalues, method = "BH")
  
  test.df %<>%
    dplyr::group_by(bin.number.int) %>%
    dplyr::mutate(padj = obs.padj[bin.number.int + 1]) %>%
    dplyr::ungroup()
  
  return(test.df)
  
}

round.to.nonzero = function(n, k = 1) {
  
  if (n <= 0 || n > 1) {
    return(n)
  }
  
  dec.exp = abs(floor(log10(n)) + 1)
  
  n.interim = round(n * 10^dec.exp, k)
  
  return(n.interim * 10^(-dec.exp))
  
}

plotCleanDfGroup = function(clean.df.g,
                            total.df.g,
                            title.stats,
                            plot.bin.labels.g,
                            split.param,
                            stat.type,
                            distrib.position,
                            custom.palette = colours_set1_corrected,
                            test.df,
                            test.uniform,
                            test.diff.ks,
                            test.diff.bin,
                            test.diff.bin.target,
                            ks.pvalue,
                            expected.bin.value,
                            fdr) {

  split.param.str = split.param
  
  split.param = ensym(split.param)

  p = clean.df.g %>%
    ggplot(aes(x = bin.number,
               y = bin.value,
               fill = {{split.param}}))

  if (distrib.position == "stack") {
    p = p + geom_col(position = "stack",
                     alpha = 1)
  } else { 
    p = p + geom_col(position = "identity",
                     alpha = 0.5 + 0.5 / length(unique(clean.df.g %>%
                                                         pull({{split.param}}))))
  }

  p = p + scale_x_discrete(labels = plot.bin.labels.g) +
    labs(x = "Relative distance from the centromere") +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, colour = "black"),
          axis.text.y = element_text(colour = "black"))

  if (length(custom.palette) != 1) {
    p = p + scale_fill_manual(values = custom.palette)
  }

  if (stat.type == "count") {
    p = p + labs(y = "Number of foci")
  } else {
    p = p + labs(y = "% of foci")
  }
  
  if (test.uniform) {
    p = p + geom_point(data = test.df %>%
                         dplyr::filter(padj < fdr),
                       aes(x = bin.number,
                           y = bin.value),
                       size = 2) +
      geom_hline(yintercept = expected.bin.value,
                 colour = "grey")
  }
  
  if (test.diff.bin) {
    p = p + geom_point(data = test.df %>%
                         dplyr::filter({{split.param}} == test.diff.bin.target) %>%
                         dplyr::filter(padj < fdr),
                       aes(x = bin.number,
                           y = bin.value),
                       size = 2)
  }

  p = p + ggtitle(title.stats)
  
  test.df.return = NA
  
  if (test.uniform) {
    test.df.return = test.df
  }

  return(list("g.plot" = p,
              "test.df" = test.df.return, 
              "ks.pval" = ks.pvalue)) 
}

generateHistPlotName = function(clean.df.g,
                                g,
                                marker,
                                select.ranges,
                                dist.step,
                                focus.n,
                                stat.type,
                                test.uniform,
                                test.diff.ks,
                                test.diff.bin,
                                fdr,
                                plot.suffix) {

  if ((length(focus.n) == 1) && is.na(focus.n)) {
    focus.n.vec = sort(unique(clean.df.g$number.of.points))
    focus.n.str = makeStrFromVector(focus.n.vec)
  } else {
    focus.n.str = paste(as.character(focus.n), collapse = "_")
  }

  g.str = paste(unique(sort(g)), sep = "_")

  marker.str = paste(unique(sort(marker)), sep = "_")

  plot.name = paste0("relative_focus_distances_histogram_ranks_",
                     gsub(", ", "_", g.str, fixed = T),
                     "_marker_", marker.str,
                     "_focus_mult_", focus.n.str,
                     "_step_", dist.step * 100,
                     "_stat_", stat.type)

  if (test.uniform) {

    plot.name = paste0(plot.name,
                       "_test-uniform",
                       "_fdr_", fdr)

  } else if (test.diff.ks || test.diff.bin) {

    if (test.diff.ks) {
      plot.name = paste0(plot.name,
                         "_test-diff-ks")
    }
    
    if (test.diff.bin) {
      plot.name = paste0(plot.name,
                         "_test-diff-per-bin",
                         "_fdr_", fdr)
    }
    
  }
  
  plot.name = paste0(plot.name, plot.suffix, ".pdf")

  return(plot.name)
}

replaceCharacter0WithNA = function(rel.dist,
                                   select.ranges.names,
                                   select.ranges.mins,
                                   select.ranges.maxs) {
  
  split.param.value = select.ranges.names[rel.dist * 100 >= select.ranges.mins & 
                                          rel.dist * 100 <= select.ranges.maxs]
  
  return(ifelse(identical(split.param.value,
                          character(0)),
                NA_character_,
                split.param.value))
}

plotFocusDistHistogram = function(total.df,
                                  split.param = "number.of.points",
                                  custom.palette = NA,
                                  marker = NA,
                                  focus.n = NA,
                                  group.scs = "all",
                                  dist.step = 0.05,
                                  stat.type = "percent",
                                  distrib.position = "stack",
                                  select.ranges = NA,
                                  flip.ranges = F,
                                  same.distrib = T,
                                  test.uniform = F,
                                  test.diff.ks = F,
                                  test.diff.bin = F,
                                  test.diff.bin.target = NA,
                                  fdr = 0.1,
                                  plot.dir = "plots",
                                  plot.suffix = "") {

  split.param.str = split.param
  
  split.param = ensym(split.param)
  
  if (same.distrib && !is.na(select.ranges[1])) { 
    
    select.ranges.mins = unlist(lapply(select.ranges,
                                       function(r) {
                                         return(min(r))
                                       }))
    
    select.ranges.maxs = unlist(lapply(select.ranges,
                                       function(r) {
                                         return(max(r))
                                       }))
    
    select.ranges.names = names(select.ranges)
    
    total.df %<>%
      dplyr::rowwise() %>%
      dplyr::mutate({{split.param}} := replaceCharacter0WithNA(rel.dist,
                                                               select.ranges.names,
                                                               select.ranges.mins,
                                                               select.ranges.maxs)) %>%
      dplyr::ungroup()
    
  } 
  
  init.res = initInputParamsHist(total.df,
                                 split.param.str,
                                 custom.palette,
                                 marker,
                                 focus.n,
                                 group.scs,
                                 test.diff.bin,
                                 test.diff.bin.target)

  clean.df = init.res$clean.df

  marker = init.res$marker
  
  test.diff.bin.target = init.res$test.diff.bin.target

  custom.palette = init.res$custom.palette

  plot.bin.labels = generateHistPlotBinLabels(dist.step)

  sc.groups = sort(unique(clean.df$sc.group))

  plots = list()

  tables = list()
  
  pvals = list()

  g.list = lapply(sc.groups,
                  function(g) {
                    res.prep = preprocessPlotDf(clean.df,
                                                g,
                                                dist.step,
                                                stat.type,
                                                split.param.str,
                                                distrib.position,
                                                select.ranges,
                                                flip.ranges,
                                                same.distrib,
                                                test.uniform,
                                                test.diff.ks,
                                                test.diff.bin,
                                                test.diff.bin.target,
                                                fdr)

                    clean.df.g = res.prep$clean.df.g

                    total.df.g = res.prep$total.df.g

                    title.stats = res.prep$title.stats
                    
                    ks.pvalue = res.prep$ks.pvalue
                    
                    test.df = res.prep$test.df
                    
                    expected.bin.value = res.prep$expected.bin.value
                    
                    plot.bin.labels.g = plot.bin.labels[sort(unique(clean.df.g$bin.number.int + 1))]

                    g.plot.res = plotCleanDfGroup(clean.df.g,
                                                  total.df.g,
                                                  title.stats,
                                                  plot.bin.labels.g,
                                                  split.param,
                                                  stat.type,
                                                  distrib.position,
                                                  custom.palette,
                                                  test.df,
                                                  test.uniform,
                                                  test.diff.ks,
                                                  test.diff.bin,
                                                  test.diff.bin.target,
                                                  ks.pvalue,
                                                  expected.bin.value,
                                                  fdr)

                    g.plot = g.plot.res$g.plot

                    g.plot.name = generateHistPlotName(clean.df.g,
                                                       g,
                                                       marker,
                                                       select.ranges,
                                                       dist.step,
                                                       focus.n,
                                                       stat.type,
                                                       test.uniform,
                                                       test.diff.ks,
                                                       test.diff.bin,
                                                       fdr,
                                                       plot.suffix)

                    if (!dir.exists(plot.dir)) {
                      dir.create(plot.dir)
                    }
                    
                    ggsave(file.path(plot.dir, 
                                     g.plot.name),
                           g.plot,
                           height = 5,
                           width = 6.0)

                    plots <<- append(plots, list(g.plot))

                    if (test.uniform || test.diff.bin) {
                      tables <<- append(tables,
                                        list(test.df %>%
                                               dplyr::select(-bin.value)))
                    } else {
                      tables <<- append(tables,
                                        list(clean.df.g %>%
                                               dplyr::select(-bin.value)))
                    }
                    
                    pvals <<- append(pvals, ks.pvalue)

                    return(g)
                  })

  names(plots) = sc.groups
  names(tables) = sc.groups
  names(pvals) = sc.groups

  return(list("plots" = plots,
              "tables" = tables,
              "pvals" = pvals))
}

calculateSCGroupLevels = function(sc.groups) {
  
  first.rank.list = unlist(lapply(strsplit(sc.groups, "-"), 
                                  function(e) {
                                    return(e[1])
                                  }))

  sc.groups.sorted = sc.groups[order(as.numeric(first.rank.list))]
  
  return(sc.groups.sorted)
}

plotDoubleFocusPositionHeatmap = function(total.df,
                                          dist.step.hm = 0.05) {
  
  hm.df = total.df %>% 
    dplyr::filter(number.of.points == 2) 
  
  if (nrow(hm.df) == 0) {
    return(NA)
  }
  
  hm.df %<>%
    dplyr::select(xlsx.name,
                  chr.rank.order,
                  rel.dist,
                  sc.group) %>%
    dplyr::arrange() %>%
    dplyr::mutate(pos = rep(c("pos1", "pos2"), 
                            length(xlsx.name) / 2)) %>%
    tidyr::pivot_wider(id_cols = c("xlsx.name",
                                   "chr.rank.order",
                                   "sc.group"),
                       names_from = pos,
                       values_from = rel.dist) %>%
    dplyr::mutate(bin1 = (pos1 %/% dist.step.hm) * dist.step.hm + dist.step.hm / 2) %>%
    dplyr::mutate(bin2 = (pos2 %/% dist.step.hm) * dist.step.hm + dist.step.hm / 2) %>%
    dplyr::select(bin1, bin2, sc.group) %>%
    dplyr::group_by(bin1, bin2, sc.group) %>%
    dplyr::summarise(n = n()) %>%
    dplyr::ungroup()
  
  double.focus.tile = hm.df %>%
    ggplot(aes(x = bin1, 
               y = bin2,
               fill = n)) + 
    geom_tile() +
    scale_x_continuous(limits = c(0, 1),
                       expand = c(0, 0),
                       breaks = seq(0, 1, 0.1),
                       labels = seq(0, 1, 0.1)) + 
    scale_y_continuous(limits = c(0, 1),
                       expand = c(0, 0),
                       breaks = seq(0, 1, 0.1),
                       labels = seq(0, 1, 0.1)) + 
    scale_fill_gradient(low = brewer.pal(n = 8, name = "Reds")[1],
                        high = brewer.pal(n = 8, name = "Reds")[8]) +
    labs(x = "Relative distance along SC",
         y = "Relative distance along SC") +
    theme_classic() + 
    facet_wrap(vars(sc.group))
  
  return(list("df" = hm.df,
              "plot" = double.focus.tile))
  
}

plotDoubleFocusLadder = function(total.df,
                                 marker = NA,
                                 group.scs = "all",
                                 plot.dir = "plots",
                                 plot.suffix = "") {

  focus.n = 2

  clean.df = cleanFocusDistDf(total.df,
                              marker,
                              focus.n,
                              group.scs,
                              "number.of.points")

  if (length(group.scs) == 1 && group.scs == "all") {
    clean.df %<>%
      mutate(sc.group = factor(sc.group, levels = unique(sc.group)))
  } else if (length(group.scs) == 1 && group.scs == "each") {
    clean.df %<>%
      mutate(sc.group = factor(sc.group, levels = unique(sort(sc.group))))
  } else {
    sc.groups = unique(clean.df$sc.group)
    
    clean.df %<>%
      mutate(sc.group = factor(sc.group, 
                               levels = calculateSCGroupLevels(sc.groups)))
  }

  if (nrow(clean.df) == 0) {
    stop(paste0("plotDoubleFocusLadder: An empty input table is provided. ",
                "Please check the table or filtering parameters. Exit."))
  }

  if (is.na(marker)) {
    marker = sort(unique(total.df$marker))
  }

  clean.df %<>%
    dplyr::select(-dist.from.cen) %>%
    dplyr::rename("sc.dist" = "rel.dist") %>%
    dplyr::mutate(sc.dist = sc.dist * 100)

  title.stats = paste0("Marker: ", unique(clean.df$marker), "\n",
                       "Number of cells: ",
                       length(unique(clean.df$xlsx.name)), "\n",
                       "Number of SCs: ",
                       nrow(unique(clean.df[, c("xlsx.name", "chr.rank.order")])), "\n",
                       "Number of double foci: ",
                       nrow(clean.df) / focus.n)

  clean.df %<>%
    mutate(sc.id = paste(xlsx.name, chr.rank.order, sep = "_")) %>%
    group_by(sc.id) %>%
    mutate(min.sc.dist = min(sc.dist)) %>%
    ungroup() %>%
    arrange(min.sc.dist) %>%
    mutate(sc.id = factor(sc.id, levels = unique(sc.id))) %>%
    mutate(y = match(sc.id, unique(sc.id)))

  p1 = clean.df %>%
        ggplot(aes(x = sc.dist,
                   y = y,
                   group = sc.id)) +
        geom_point(aes(colour = sc.group)) +
        geom_line(aes(colour = sc.group)) +
        scale_x_continuous(expand = c(0, 0),
                           limits = c(0, 100)) +
        ggtitle(title.stats) +
        labs(x = "Relative distance from the centromere (%)",
             y = "Double focus number",
             colour = "SC group") +
        theme_classic()

  if (!dir.exists(plot.dir)) {
    dir.create(plot.dir)
  }
  
  ggsave(file.path(plot.dir,
                   paste0("relative_double_focus_distances_ladder_",
                          "marker_", marker, "_from_centromere_by_incr_min_dist",
                          plot.suffix, ".pdf")),
         p1,
         height = 4,
         width = 5)

  clean.df %<>%
    group_by(sc.id) %>%
    mutate(max.sc.dist = max(sc.dist)) %>%
    ungroup() %>%
    arrange(-max.sc.dist) %>%
    mutate(sc.id = factor(sc.id, levels = unique(sc.id))) %>%
    mutate(y = match(sc.id, unique(sc.id)))

  p2 = clean.df %>%
         ggplot(aes(x = sc.dist,
                    y = y,
                    group = sc.id)) +
         geom_point(aes(colour = sc.group)) +
         geom_line(aes(colour = sc.group)) +
         scale_x_continuous(expand = c(0, 0),
                            limits = c(0, 100)) +
         ggtitle(title.stats) +
         labs(x = "Relative distance from the centromere (%)",
              y = "Double focus number",
              colour = "SC group") +
         theme_classic()

  ggsave(file.path(plot.dir,
                   paste0("relative_double_focus_distances_ladder_",
                          "marker_", marker, "_from_centromere_by_decr_max_dist",
                          plot.suffix, ".pdf")),
               p2,
               height = 4,
               width = 5)

  return(list("by_min" = p1,
              "by_max" = p2))
}

calcInnerAbsDists = function(d) {
  
  d = sort(d)
  
  return(sapply(2:length(d), 
                function(i) { 
                  return(d[i] - d[i - 1]) 
                }))
  
}

makeDistDf = function(df) {
  
  return(data.frame(xlsx.name = df$xlsx.name[1],
                    chr.rank.order = df$chr.rank.order[1],
                    number.of.points = df$number.of.points[1],
                    inner.abs.dist = calcInnerAbsDists(df$dist.from.cen)))
  
}

plotDistBetweenFoci = function(df,
                               min.number.of.points = 2,
                               abs.dist.bin.width = 0.5, # microns
                               abs.dist.breaks.step = 2) {
  
  dist.df = df %>%
    dplyr::filter(number.of.points >= min.number.of.points) %>%
    dplyr::select(xlsx.name,
                  chr.rank.order,
                  number.of.points,
                  dist.from.cen) %>%
    dplyr::group_by(xlsx.name,
                    chr.rank.order,
                    number.of.points) %>%
    do(makeDistDf(.)) %>%
    dplyr::ungroup()
  
  max.abs.dist.step.lim = ceiling(max(dist.df$inner.abs.dist) + 1)
  
  p = dist.df %>%
    mutate(number.of.points = as.character(number.of.points)) %>%
    ggplot(aes(x = inner.abs.dist,
               group = number.of.points)) + 
    geom_histogram(aes(fill = number.of.points),
                   colour = "black",
                   binwidth = abs.dist.bin.width) + 
    labs(x = paste0("Distance between foci (", "\U00B5", "m)"),
         y = "Count") + 
    scale_x_continuous(breaks = seq(0, 
                                    max.abs.dist.step.lim, 
                                    abs.dist.breaks.step)) + 
    scale_fill_manual(values = colours_set1_corrected) + 
    theme_classic()
  
  return(list("p" = p,
              "dist.df" = dist.df))
  
}

generate_coda_input = function(sc.df, sc.ranks) {
  
  coda.df = sc.df %>%
    filter(chr.rank.order %in% sc.ranks) %>%
    dplyr::select(xlsx.name,
                  chr.rank.order,
                  rel.dist) %>%
    group_by(xlsx.name,
             chr.rank.order) %>%
    mutate(focus.mult = n()) %>%
    mutate(focus.number = row_number()) %>%
    ungroup() %>%
    mutate(focus.col.name = paste0("focus", focus.number)) %>%
    dplyr::select(-focus.number) %>%
    tidyr::pivot_wider(id_cols = c(xlsx.name,
                                   chr.rank.order,
                                   focus.mult),
                       names_from = focus.col.name,
                       values_from = rel.dist) %>%
    mutate(row.number = row_number()) %>%
    mutate(padding.n = ceiling(log10(nrow(sc.df))) - ceiling(log10(row.number + 0.1))) %>%
    rowwise() %>%
    mutate(padding.col = paste(rep("0", padding.n),
                               collapse = "")) %>%
    ungroup() %>%
    mutate(sc.id = paste0("SC",
                          padding.col,
                          as.character(row.number))) %>%
    dplyr::select(sc.id,
                  starts_with("focus"))
  
  return(coda.df)
  
}
