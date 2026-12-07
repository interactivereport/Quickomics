###########################################################################################################
## Proteomics Visualization R Shiny App
##
##This software belongs to Biogen Inc. All right reserved.
##
##@file: barplot.R
##@Developer : Benbo Gao (benbo.gao@Biogen.com)
##@Date : 5/16/2018
##@version 1.0
###########################################################################################################

# ---- Data Table (wide): keep only id/UniqueID/Gene.Name/Protein.ID, spread expr by sampleid ----
data_long_to_wide <- function(df) {
  id_cols <- intersect(c("id", "UniqueID", "Gene.Name", "Protein.ID"), colnames(df))
  df %>%
    dplyr::select(dplyr::all_of(c(id_cols, "sampleid", "expr"))) %>%
    tidyr::pivot_wider(id_cols = dplyr::all_of(id_cols),
                       names_from = sampleid,
                       values_from = expr)
}

# ---- Result Table (wide): spread logFC/P.Value/Adj.P.Value by test, ----
# ---- name columns test.logFC / test.P.Value / test.Adj.P.Value,     ----
# ---- and order columns in blocks per test (logFC, P.Value, Adj.P.Value) ----
result_long_to_wide <- function(df) {
  value_cols <- intersect(c("logFC", "P.Value", "Adj.P.Value"), colnames(df))
  candidate_cols <- setdiff(colnames(df), c("test", value_cols))
  
  id_cols <- c()
  for (col in candidate_cols) {
    if (col == "UniqueID") { id_cols <- c(id_cols, col); next }
    n_unique <- df %>%
      dplyr::group_by(UniqueID) %>%
      dplyr::summarise(n = dplyr::n_distinct(.data[[col]]), .groups = "drop") %>%
      dplyr::pull(n)
    if (all(n_unique == 1)) id_cols <- c(id_cols, col)
  }
  
  df_wide <- df %>%
    dplyr::select(dplyr::all_of(c(id_cols, "test", value_cols))) %>%
    tidyr::pivot_wider(id_cols = dplyr::all_of(id_cols),
                       names_from = test,
                       values_from = dplyr::all_of(value_cols),
                       names_glue = "{test}_{.value}")   # <- was "{test}.{.value}"
  
  tests <- unique(df$test)
  ordered_cols <- as.vector(t(outer(tests, value_cols, paste, sep = "_")))  # <- was sep = "."
  ordered_cols <- intersect(ordered_cols, colnames(df_wide))
  
  df_wide %>% dplyr::select(dplyr::all_of(id_cols), dplyr::all_of(ordered_cols))
}

# Applies the user's manual Y Axis Range only if it actually overlaps the
# data being plotted. ylim()/scale_y_continuous(limits=...) clips any point
# outside the range to NA at the scale level (not just visually) -- if the
# chosen range misses the data entirely (e.g. a Linear-scale-transformed
# range like 1-5 when the transformed values are nowhere near that), every
# point in one or more groups gets clipped to NA, and ggplot2's stat/
# grouping internals fail on the resulting empty group with an opaque
# seq_len()/max() error rather than a clear message. Falls back to Auto and
# tells the user, instead of crashing the plot.
apply_manual_yrange <- function(p, expr_values, ymin, ymax) {
  ymin <- suppressWarnings(as.numeric(ymin))
  ymax <- suppressWarnings(as.numeric(ymax))
  data_min <- suppressWarnings(min(expr_values, na.rm = TRUE))
  data_max <- suppressWarnings(max(expr_values, na.rm = TRUE))
  range_ok <- !is.na(ymin) && !is.na(ymax) && ymin < ymax &&
    is.finite(data_min) && is.finite(data_max) &&
    ymax >= data_min && ymin <= data_max
  if (range_ok) {
    p + ylim(ymin, ymax)
  } else {
    log_warn("Expression Plot: manual Y range ", ymin, " to ", ymax, " does not fit data range ",
             signif(data_min, 3), " to ", signif(data_max, 3), " -- falling back to Auto.")
    showNotification(
      paste0("The manual Y Axis Range (", ymin, " to ", ymax,
             ") does not fit the data (data range: ", signif(data_min, 3), " to ", signif(data_max, 3),
             "), so it was switched to Auto."),
      type = "warning", duration = 8
    )
    p
  }
}

# ---- Significance brackets (P value stars from the comparison results) ----
# Stars use the same cut-offs as xOmicsShiny.
p_to_stars <- function(p) {
  dplyr::case_when(p <= 0.001 ~ "***", p <= 0.01 ~ "**", p <= 0.05 ~ "*",
                   p <= 0.1 ~ ".", TRUE ~ "")
}

# Side-by-side spacing shared by the box, violin, bar, mean and point layers,
# so bracket ends land on the boxes.
sig_dodge_width <- 0.8

# Red-diamond group mean on box and violin plots. Colour, size and show/hide
# come from the Expression Plot side panel; NULL adds nothing to the plot.
mean_point_layer <- function(input, mapping = NULL) {
  if (identical(input$exp_show_mean, "NO")) return(NULL)
  col <- if (is.null(input$exp_mean_col)) "red" else input$exp_mean_col
  size <- if (is.null(input$exp_mean_size)) 3 else input$exp_mean_size
  stat_summary(mapping, fun = mean, geom = "point", shape = 18, size = size,
               color = col, position = position_dodge(width = sig_dodge_width))
}

# Test and control samples of each comparison, from sel_comp (sample_list,
# Group_name, Group_test, Group_ctrl). Returns one row per comparison and
# side: test, side ("test"/"ctrl"), sampleid.
comparison_samples <- function(tests, sel_comp, MetaData) {
  if (is.null(sel_comp) || is.null(MetaData) ||
      !all(c("Comparison", "Group_test", "Group_ctrl", "sample_list") %in% colnames(sel_comp))) return(NULL)
  sc <- sel_comp[as.character(sel_comp$Comparison) %in% tests, , drop = FALSE]
  if (nrow(sc) == 0) return(NULL)
  gname <- if ("Group_name" %in% colnames(sc)) as.character(sc$Group_name) else rep("", nrow(sc))
  gname[is.na(gname) | gname == ""] <- "group"
  out <- lapply(seq_len(nrow(sc)), function(k) {
    if (!gname[k] %in% colnames(MetaData)) return(NULL)
    ids <- trimws(strsplit(as.character(sc$sample_list[k]), ",", fixed = TRUE)[[1]])
    md <- MetaData[as.character(MetaData$sampleid) %in% ids, , drop = FALSE]
    gv <- as.character(md[[gname[k]]])
    t_ids <- as.character(md$sampleid[gv %in% as.character(sc$Group_test[k])])
    c_ids <- as.character(md$sampleid[gv %in% as.character(sc$Group_ctrl[k])])
    if (length(t_ids) == 0 || length(c_ids) == 0) return(NULL)
    data.frame(test = as.character(sc$Comparison[k]),
               side = c(rep("test", length(t_ids)), rep("ctrl", length(c_ids))),
               sampleid = c(t_ids, c_ids), stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, out)
  if (is.null(out) || nrow(out) == 0) NULL else out
}

# Fallback for projects without sample lists: split the comparison name at
# "vs"; both halves must be values of the X Axis column.
comparison_groups_by_name <- function(tests, x_levels) {
  out <- data.frame(test = as.character(tests), start = NA_character_,
                    end = NA_character_, stringsAsFactors = FALSE)
  for (k in seq_len(nrow(out))) {
    for (sep in c("_vs_", ".vs.", " vs ", "-vs-", "vs")) {
      parts <- strsplit(out$test[k], sep, fixed = TRUE)[[1]]
      if (length(parts) != 2) next
      parts <- gsub("^[[:space:]_.-]+|[[:space:]_.-]+$", "", parts)
      if (all(parts %in% x_levels)) { out$start[k] <- parts[1]; out$end[k] <- parts[2]; break }
    }
  }
  out[!is.na(out$start) & out$start != out$end, ]
}

# One row per bracket: gene label, the two box positions (numeric, as drawn
# in that panel), star label and height.
# A comparison gets a bracket only when all its test samples sit in one box
# and all its control samples in another. When Color By differs from X Axis
# (several boxes per X position), only brackets within one X position are kept.
# position "top": stacked above the highest point of the gene.
# position "inside": just above the two boxes compared (and those between).
sig_bracket_df <- function(data_long_tmp, results_long_tmp, sel_comp, MetaData, x_col, color_col,
                           p_col = "P.Value", p_cut = 0.05, position = "top", dodge = TRUE, violin = FALSE) {
  if (is.null(results_long_tmp) || nrow(results_long_tmp) == 0 ||
      !all(c("UniqueID", "test", p_col) %in% colnames(results_long_tmp)) ||
      !all(c(x_col, color_col, "sampleid") %in% colnames(data_long_tmp))) return(NULL)
  one_box_per_x <- identical(x_col, color_col)
  lv <- function(v) if (is.factor(v)) levels(v) else as.character(sort(unique(v)))
  x_all <- lv(data_long_tmp[[x_col]]); c_all <- lv(data_long_tmp[[color_col]])

  genes <- data_long_tmp %>%
    dplyr::distinct(UniqueID, labelgeneid) %>%
    dplyr::mutate(UniqueID = as.character(UniqueID))
  # A label shared by several UniqueIDs pools their data in one panel, so
  # no single comparison result fits it: leave those panels without brackets.
  genes <- genes %>% dplyr::group_by(labelgeneid) %>% dplyr::filter(dplyr::n() == 1) %>% dplyr::ungroup()
  res <- results_long_tmp %>%
    dplyr::mutate(UniqueID = as.character(UniqueID), test = as.character(test),
                  .p = .data[[p_col]]) %>%
    dplyr::filter(!is.na(.p) & .p < p_cut) %>%
    dplyr::inner_join(genes, by = "UniqueID") %>%
    dplyr::select(labelgeneid, test, .p)
  if (nrow(res) == 0) return(NULL)

  # Boxes as drawn: per gene, X values present (panel order) and Color By
  # values present at each X (dodge order).
  d <- data_long_tmp %>%
    dplyr::filter(as.character(labelgeneid) %in% as.character(res$labelgeneid)) %>%
    dplyr::mutate(.x = as.character(.data[[x_col]]), .c = as.character(.data[[color_col]]),
                  sampleid = as.character(sampleid), labelgeneid = as.character(labelgeneid))
  boxes <- d %>%
    dplyr::group_by(labelgeneid, .x, .c) %>%
    dplyr::summarise(top = max(c(expr, mean(expr, na.rm = TRUE) +
                                   ifelse(dplyr::n() > 1, sd(expr, na.rm = TRUE) / sqrt(dplyr::n()), 0)), na.rm = TRUE),
                     bottom = min(expr, na.rm = TRUE),
                     # geom_violin(trim = FALSE) draws the outline 3 bandwidths past the data
                     vpad = if (violin && sum(!is.na(expr)) > 1) 3 * stats::bw.nrd0(stats::na.omit(expr)) else 0,
                     .groups = "drop") %>%
    dplyr::mutate(top = top + vpad, bottom = bottom - vpad) %>%
    dplyr::group_by(labelgeneid) %>%
    dplyr::mutate(xi = match(.x, x_all[x_all %in% .x])) %>%
    dplyr::group_by(labelgeneid, .x) %>%
    dplyr::mutate(n_c = dplyr::n(), ci = rank(match(.c, c_all)),
                  pos = if (dodge) xi - sig_dodge_width / 2 + (ci - 0.5) * sig_dodge_width / n_c else xi) %>%
    dplyr::ungroup()

  # Which box each side of each comparison falls in.
  cs <- comparison_samples(unique(res$test), sel_comp, MetaData)
  pairs <- NULL
  if (!is.null(cs)) {
    pairs <- cs %>%
      dplyr::inner_join(d %>% dplyr::distinct(labelgeneid, sampleid, .x, .c), by = "sampleid",
                        relationship = "many-to-many") %>%
      dplyr::group_by(test, labelgeneid, side) %>%
      dplyr::summarise(nbox = dplyr::n_distinct(.x, .c), .x = dplyr::first(.x), .c = dplyr::first(.c), .groups = "drop") %>%
      dplyr::filter(nbox == 1)
    pairs <- if (all(c("test", "ctrl") %in% pairs$side)) {
      pairs %>%
        tidyr::pivot_wider(id_cols = c(test, labelgeneid), names_from = side, values_from = c(.x, .c)) %>%
        dplyr::filter(!is.na(.x_test) & !is.na(.x_ctrl)) %>%
        dplyr::select(test, labelgeneid, .x_test, .x_ctrl, .c_test, .c_ctrl)
    } else NULL
  }
  # Comparisons without sample lists: match by name when each X position has one box.
  named <- setdiff(unique(res$test), if (is.null(cs)) character(0) else unique(cs$test))
  if (length(named) > 0 && one_box_per_x) {
    cg <- comparison_groups_by_name(named, x_all)
    if (nrow(cg) > 0) {
      byname <- res %>% dplyr::filter(test %in% cg$test) %>% dplyr::distinct(test, labelgeneid) %>%
        dplyr::mutate(labelgeneid = as.character(labelgeneid)) %>%
        dplyr::inner_join(cg, by = "test") %>%
        dplyr::transmute(test, labelgeneid, .x_test = start, .x_ctrl = end, .c_test = start, .c_ctrl = end)
      pairs <- dplyr::bind_rows(pairs, byname)
    }
  }
  if (is.null(pairs) || nrow(pairs) == 0) return(NULL)
  if (!one_box_per_x) pairs <- pairs %>% dplyr::filter(.x_test == .x_ctrl)
  if (nrow(pairs) == 0) return(NULL)

  bx <- boxes %>% dplyr::select(labelgeneid, .x, .c, pos)
  res <- res %>%
    dplyr::mutate(labelgeneid = as.character(labelgeneid)) %>%
    dplyr::inner_join(pairs, by = c("test", "labelgeneid")) %>%
    dplyr::inner_join(bx %>% dplyr::rename(.x_test = .x, .c_test = .c, start = pos), by = c("labelgeneid", ".x_test", ".c_test")) %>%
    dplyr::inner_join(bx %>% dplyr::rename(.x_ctrl = .x, .c_ctrl = .c, end = pos), by = c("labelgeneid", ".x_ctrl", ".c_ctrl")) %>%
    dplyr::filter(start != end)
  if (nrow(res) == 0) return(NULL)

  out <- lapply(split(res, res$labelgeneid), function(g) {
    tg <- boxes[boxes$labelgeneid == g$labelgeneid[1], ]
    rng <- max(tg$top) - min(tg$bottom)
    if (!is.finite(rng) || rng <= 0) rng <- max(abs(tg$top), 1)
    step <- 0.1 * rng
    g$lo <- pmin(g$start, g$end); g$hi <- pmax(g$start, g$end)
    g <- g[order(g$hi - g$lo, g$lo), ]
    g$y <- NA_real_
    for (r in seq_len(nrow(g))) {
      if (position == "inside") {
        y <- max(tg$top[tg$pos >= g$lo[r] - 1e-9 & tg$pos <= g$hi[r] + 1e-9]) + 0.05 * rng
        prev <- seq_len(r - 1)
        prev <- prev[g$lo[prev] <= g$hi[r] & g$hi[prev] >= g$lo[r]]
        if (length(prev) > 0) y <- max(y, max(g$y[prev]) + step)
      } else {
        y <- max(tg$top) + 0.05 * rng + (r - 1) * step
      }
      g$y[r] <- y
    }
    g$ytext <- g$y + step   # room for the stars above the top bracket
    g
  })
  out <- do.call(rbind, out)
  out$label <- p_to_stars(out$.p)
  out$.id <- seq_len(nrow(out))
  out$labelgeneid <- factor(out$labelgeneid, levels = levels(factor(data_long_tmp$labelgeneid)))
  rownames(out) <- NULL
  out
}

# Brackets for the Expression Plot (Separate mode).
expression_sig_brackets <- function(data_long_tmp, results_long_tmp, x_col, color_col, MetaData) {
  if (is.null(input$exp_show_pvalue) || input$exp_show_pvalue != "YES") return(NULL)
  if (input$plotformat == "line" && !identical(x_col, color_col)) {
    showNotification("P-values on line plots are shown only when Color By is None or the same as X Axis.",
                     type = "warning", duration = 6)
    return(NULL)
  }
  sig_bracket_df(data_long_tmp, results_long_tmp, DataReactive()$sel_comp, MetaData, x_col, color_col,
                 p_col = input$exp_pvalue_type, p_cut = as.numeric(input$exp_pvalue_cut),
                 position = input$exp_pvalue_pos, dodge = input$plotformat != "line",
                 violin = input$plotformat == "violin")
}

add_sig_brackets <- function(p, ann) {
  if (is.null(ann) || nrow(ann) == 0) return(p)
  # ggsignif always warns "Ignoring unknown aesthetics" in manual mode; it is harmless.
  p + suppressWarnings(ggsignif::geom_signif(data = ann,
                            aes(xmin = start, xmax = end, annotations = label,
                                y_position = y, group = .id),
                            manual = TRUE, inherit.aes = FALSE, tip_length = 0.01,
                            textsize = 6, vjust = 0.5, color = "black")) +
    geom_blank(data = ann, aes(y = ytext), inherit.aes = FALSE)
}

# Manual Y Max is raised when needed so the brackets are not cut off.
sig_ymax <- function(ymax, ann) {
  if (is.null(ann) || nrow(ann) == 0) return(ymax)
  ymax <- suppressWarnings(as.numeric(ymax))
  if (is.na(ymax)) return(ymax)
  max(ymax, ann$ytext)
}

output$selectGroupSampleExpression <- renderUI(shared_header_content())

# Exposed as a named reactive (rather than a local var inside the observe()
# below) so the Save Session restore logic in app.R -- which runs in this
# same sourced-with-local=TRUE environment -- can re-register the exact
# same server=TRUE selectize choices when restoring sel_gene. Without
# re-supplying the full choices, a later updateSelectizeInput(selected=...)
# call registers an empty dataset and the restored gene can never be found.
DataIngenesReactive <- reactive({
  req(DataQCReactive())
  DataIn = DataQCReactive()
  ProteinGeneName = DataIn$ProteinGeneName
  if (input$exp_label=="UniqueID") {
    ProteinGeneName %>% dplyr::select(UniqueID) %>% collect %>% .[["UniqueID"]] %>%	as.character()
  } else {
    ProteinGeneName %>% dplyr::select(Gene.Name) %>% collect %>% .[["Gene.Name"]] %>%	as.character()
  }
})

observe({
  req(DataQCReactive())
  DataIn = DataQCReactive()      #  DataReactive()
  MetaData=DataIn$MetaData
  DataIngenes <- DataIngenesReactive()
  updateSelectizeInput(session,'sel_gene', choices= DataIngenes, selected= isolate(input$sel_gene), server=TRUE)
  attributes=sort(setdiff(colnames(MetaData), c("sampleid", "Order", "ComparePairs") ))
  
  # Preserve the user's current colorby/plotx selection across group/sample
  # changes (which re-trigger this observer via DataQCReactive()) instead of
  # always resetting to "group" -- only fall back if the previous selection
  # is no longer a valid choice (e.g. that attribute column no longer exists).
  prev_colorby <- isolate(input$colorby)
  sel_colorby <- if (!is.null(prev_colorby) && prev_colorby %in% c("None", attributes)) prev_colorby else "group"
  updateSelectInput(session, "colorby", choices=c("None", attributes), selected=sel_colorby)
  
  prev_plotx <- isolate(input$plotx)
  sel_plotx <- if (!is.null(prev_plotx) && prev_plotx %in% attributes) prev_plotx else "group"
  updateSelectInput(session, "plotx", choices=attributes, selected=sel_plotx)
  
})

observe({
  req(DataQCReactive())
  DataIn = DataQCReactive()
  tests = test_order()    #   all_tests()
  ProteinGeneName_Header = ProteinGeneNameHeader()
  
  # Preserve the user's current gene-label-type and comparison/test selection
  # across group/sample changes (same pattern as colorby/plotx above) --
  # only fall back to the default if the previous selection is no longer valid.
  geneid_choices <- c(ProteinGeneName_Header[-1], "Gene.Name_UniqueID")
  prev_geneid <- isolate(input$sel_geneid)
  sel_geneid <- if (!is.null(prev_geneid) && prev_geneid %in% geneid_choices) prev_geneid else "Gene.Name"
  updateRadioButtons(session,'sel_geneid', inline = TRUE, choices=geneid_choices, selected=sel_geneid)
  
  prev_test <- isolate(input$expression_test)
  sel_test <- if (!is.null(prev_test) && prev_test %in% tests) prev_test else tests[1]
  updateSelectizeInput(session,'expression_test',choices=tests, selected=sel_test)
})

#linear value parameters
observe( {
  if (input$exp_plot_Y_scale=='Linear') {
    expU = exp_unit()
    N_log = as.numeric(str_replace(str_extract(expU,"log\\d+"),"log",""))
    small_value=as.numeric(str_replace(str_split_fixed(expU, "\\+", 2)[2], "\\)", ""))
    unit=str_replace_all(str_extract(expU, "\\(.+\\+"), "(\\(|\\+)", "")
    if (!is.na(N_log) & !is.na(small_value)) {
      updateTextInput(session, "linear_base", value=N_log)
      updateTextInput(session, "linear_small_value", value=small_value)
      updateTextInput(session, "Ylab", value=unit)
    }
  } else if (input$exp_plot_Y_scale=='Log') {updateTextInput(session, "Ylab", value=exp_unit())}
})

observe({
  DataIn = DataQCReactive()         # DataReactive()
  results_long = DataIn$tmp_results_long
  if (!is.null(results_long)){
    expression_test =input$expression_test
    expression_fccut = log2(as.numeric(input$expression_fccut))
    expression_pvalcut =  as.numeric(input$expression_pvalcut)
    numperpage = as.numeric(input$numperpage)
    
    if (input$expression_psel == "Padj") {
      filteredgene = results_long %>%
        dplyr::filter(abs(logFC) > expression_fccut & Adj.P.Value < expression_pvalcut) %>%
        dplyr::filter(test == expression_test)
    } else {
      filteredgene = results_long %>%
        dplyr::filter(abs(logFC) > expression_fccut & P.Value < expression_pvalcut) %>%
        dplyr::filter(test == expression_test)
    }
    output$expfilteredgene <- renderText({paste("Selected Genes:",nrow(filteredgene),sep="")})
    
    # Explicitly preserve the current page across group/sample changes --
    # updateSelectInput() without an explicit `selected=` does NOT reliably
    # keep the previous value once its underlying <select> options are
    # replaced client-side; it silently falls back to the first option.
    page_choices <- seq_len(ceiling(nrow(filteredgene)/numperpage))
    prev_page <- isolate(input$sel_page)
    sel_page_val <- if (!is.null(prev_page) && prev_page %in% as.character(page_choices)) prev_page else "1"
    updateSelectInput(session,'sel_page', choices= page_choices, selected = sel_page_val)
  }
})


DataExpReactive <- reactive({
  DataIn = DataQCReactive()
  if (length(DataIn$tmp_group$group) == 0) log_warn("Expression Plot: no group(s) selected.")
  validate(need(length(DataIn$tmp_group$group)>0,"Please select group(s)."))
  
  data_long = DataIn$tmp_data_long
  results_long = DataIn$tmp_results_long
  ProteinGeneName = DataIn$ProteinGeneName
  sel_gene=input$sel_gene
  genelabel=input$sel_geneid
  if ('group' %in% names(DataIn$tmp_group)) {
    sel_group <- DataIn$tmp_group$group
  } else {
    sel_group <- all_group_list()$group
  }
  
  
  if (input$exp_subset == "Select") {
    if (length(input$sel_gene) == 0) log_warn("Expression Plot: no gene selected.")
    validate(need(length(input$sel_gene)>0,"Please select a gene."))
    if (input$exp_label=="UniqueID") {
      tmpids = ProteinGeneName[unique(na.omit(c(apply(ProteinGeneName,2,function(k) match(sel_gene,k))))),]
      tmpids=tmpids$UniqueID
      # Reorder tmpids to match the order of sel_gene input
      tmpids <- tmpids[order(match(tmpids, sel_gene))]
      tmpids_order <- tmpids
    } else { #Gene.Name can be duplicate
      tmpids <- ProteinGeneName %>% dplyr::filter (Gene.Name %in% sel_gene) %>%
        dplyr::select(UniqueID, Gene.Name) %>% collect %>% as.data.frame()
      # Reorder by the order of sel_gene
      tmpids <- tmpids %>% 
        dplyr::mutate(order = match(Gene.Name, sel_gene)) %>% 
        dplyr::arrange(order) %>% 
        dplyr::select(UniqueID)
      tmpids_order <- tmpids$UniqueID
      tmpids <- tmpids_order
    }
  }
  if (input$exp_subset == "Upload Genes") {
    exp_list <- input$exp_list
    if(grepl("\n",exp_list)) {
      exp_list <-  stringr::str_split(exp_list, "\n")[[1]]
    } else if(grepl(",",exp_list)) {
      exp_list <-  stringr::str_split(exp_list, ",")[[1]]
    }
    exp_list <- gsub(" ", "", exp_list, fixed = TRUE)
    exp_list <- unique(exp_list[exp_list != ""])
    if (length(exp_list) == 0) log_warn("Expression Plot: uploaded gene list is empty.")
    validate(need(length(exp_list)>0, message = "Please input at least 1 valid genes."))
    tmpids_df <- dplyr::filter(ProteinGeneName, (UniqueID %in% exp_list) | (Protein.ID %in% exp_list) | (toupper(Gene.Name) %in% toupper(exp_list)))  %>%
      dplyr::select(UniqueID, Gene.Name, Protein.ID) %>% collect %>% as.data.frame()
    if (nrow(tmpids_df) == 0) log_warn("Expression Plot: none of the uploaded genes matched ProteinGeneName.")
    validate(need(nrow(tmpids_df)>0, message = "Please input at least 1 valid genes."))
    # Match against all possible input identifiers to find the order
    # For each gene, find which identifier (UniqueID, Protein.ID, or Gene.Name) matches and get its position in exp_list
    tmpids_df <- tmpids_df %>%
      dplyr::rowwise() %>%
      dplyr::mutate(order = min(
        match(UniqueID, exp_list, nomatch = NA_integer_),
        match(Protein.ID, exp_list, nomatch = NA_integer_),
        match(Gene.Name, exp_list, nomatch = NA_integer_),
        na.rm = TRUE
      )) %>%
      dplyr::ungroup() %>%
      dplyr::arrange(order) %>%
      dplyr::select(UniqueID)
    tmpids_order <- tmpids_df$UniqueID
    tmpids <- tmpids_order
  }
  if (input$exp_subset == "Geneset") {
    req(input$geneset_list_exp)
    exp_list <- input$geneset_list_exp
    if(grepl("\n",exp_list)) {
      exp_list <-  stringr::str_split(exp_list, "\n")[[1]]
    } else if(grepl(",",exp_list)) {
      exp_list <-  stringr::str_split(exp_list, ",")[[1]]
    }
    exp_list <- gsub(" ", "", exp_list, fixed = TRUE)
    exp_list <- unique(exp_list[exp_list != ""])
    tmpids_df <- dplyr::filter(ProteinGeneName, (UniqueID %in% exp_list) | (Protein.ID %in% exp_list) | (toupper(Gene.Name) %in% toupper(exp_list)))  %>%
      dplyr::select(UniqueID, Gene.Name, Protein.ID) %>% collect %>% as.data.frame()
    if (nrow(tmpids_df) == 0) log_warn("Expression Plot: none of the geneset genes matched ProteinGeneName.")
    validate(need(nrow(tmpids_df)>0, message = "Please input at least 1 valid genes."))
    # Match against all possible input identifiers to find the order
    # For each gene, find which identifier (UniqueID, Protein.ID, or Gene.Name) matches and get its position in exp_list
    tmpids_df <- tmpids_df %>%
      dplyr::rowwise() %>%
      dplyr::mutate(order = min(
        match(UniqueID, exp_list, nomatch = NA_integer_),
        match(Protein.ID, exp_list, nomatch = NA_integer_),
        match(toupper(Gene.Name), toupper(exp_list), nomatch = NA_integer_),
        na.rm = TRUE
      )) %>%
      dplyr::ungroup() %>%
      dplyr::arrange(order) %>%
      dplyr::select(UniqueID)
    tmpids_order <- tmpids_df$UniqueID
    tmpids <- tmpids_order
  }
  if (length(tmpids)>100) {log_info("Expression Plot: ", length(tmpids), " genes selected, showing only the first 100."); tmpids=tmpids[1:100]}
  
  data_long_tmp <- filter(data_long, UniqueID %in% tmpids) %>% 
    filter(!is.na(expr)) %>% as.data.frame()
  data_long_tmp <- data_long_tmp %>% mutate(Gene.Name_UniqueID=str_c(Gene.Name, "_", UniqueID))
  data_long_tmp$labelgeneid = data_long_tmp[,match(genelabel,colnames(data_long_tmp))]
  data_long_tmp$group = factor(data_long_tmp$group,levels = sel_group)
  # Reorder data_long_tmp to match tmpids order
  data_long_tmp$UniqueID <- factor(data_long_tmp$UniqueID, levels = tmpids)
  if (input$exp_plot_Y_scale=='Linear') {
    data_long_tmp <- data_long_tmp %>% mutate(expr=input$linear_base^expr-input$linear_small_value)
  }
  result_long_tmp=NULL
  if (!is.null(results_long)) {
    result_long_tmp = filter(results_long, UniqueID %in% tmpids) %>%  as.data.frame()
    gene_multi_uid <- result_long_tmp %>% distinct(Gene.Name, UniqueID) %>% group_by(Gene.Name) %>% dplyr::count() %>% dplyr::filter(n>1)
  }
  Ng=length(unique(data_long_tmp$Gene.Name)); Nuid=length(unique(data_long_tmp$UniqueID))
  search_gene_info<-str_c("Displaying ", Ng, " Gene.Names from ", Nuid, " UniqueIDs.")
  if (exists('gene_multi_uid') & nrow(gene_multi_uid)>0) {
    search_gene_info<-str_c(search_gene_info, "\nPlease note some gene names map to mulitiple UniqueIDs, we recommend using Gene.Name_UniqueID as Gene Label to separate the UniqueIDs in the plot.")
  }
  
  #browser()
  output$geneSearchInfo<-renderText({search_gene_info})
  return(list("data_long_tmp"=data_long_tmp,"result_long_tmp"= result_long_tmp, "tmpids"=tmpids))
})

output$dat_dotplot <- DT::renderDT(server=FALSE, {
  data_long_tmp <- DataExpReactive()$data_long_tmp
  data_long_tmp <- data_long_tmp %>% dplyr::select(-labelgeneid, -Gene.Name_UniqueID)
  data_long_tmp[,sapply(data_long_tmp,is.numeric)] <- signif(data_long_tmp[,sapply(data_long_tmp,is.numeric)],3)
  
  data_out <- if (input$exp_table_format == "wide") {
    data_long_to_wide(data_long_tmp)
  } else {
    data_long_tmp
  }
  
  DT::datatable(data_out, extensions = 'Buttons', options = list(
    dom = 'lBfrtip', pageLength = 15,
    buttons = list(
      list(extend = "csv", text = "Download Page", filename = "Page_results",
           exportOptions = list(modifier = list(page = "current"))),
      list(extend = "csv", text = "Download All", filename = "All_Results",
           exportOptions = list(modifier = list(page = "all")))
    )
  ))
})


observe({
  if (public_dataset) {
    showTab(inputId = "expression_tabset", target = "expression_plot_data")
  } else {
    hideTab(inputId = "expression_tabset", target = "expression_plot_data")
  }
})


output$res_dotplot <- DT::renderDT(server=FALSE,{
  result_long_tmp <- DataExpReactive()$result_long_tmp
  result_long_tmp[,sapply(result_long_tmp,is.numeric)] <- signif(result_long_tmp[,sapply(result_long_tmp,is.numeric)],3)
  
  data_out <- if (input$exp_table_format == "wide") {
    result_long_to_wide(result_long_tmp)
  } else {
    result_long_tmp
  }
  
  DT::datatable(data_out, extensions = 'Buttons', options = list(
    dom = 'lBfrtip', pageLength = 15,
    buttons = list(
      list(extend = "csv", text = "Download Page", filename = "Page_results",
           exportOptions = list(modifier = list(page = "current"))),
      list(extend = "csv", text = "Download All", filename = "All_Results",
           exportOptions = list(modifier = list(page = "all")))
    )
  ))
})


boxplot_out <- eventReactive(input$plot_exp,  {
  log_info("Expression Plot: Plot/Refresh clicked.")
  barcol = input$barcol
  DataIn = DataQCReactive()   #DataReactive()
  colorby=sym(input$colorby)
  Val_colorby=input$colorby
  MetaData=DataIn$MetaData
  plotx=sym(input$plotx)
  ncol=input$exp_plot_ncol
  data_long_tmp <- DataExpReactive()$data_long_tmp

  # Drop unused factor levels (e.g. a Genotype/Age/etc. column carrying its
  # full global level set from MetaData, even though this particular
  # gene/sample subset has zero rows for some of those levels) before any
  # plotting happens. Left in place, such a "phantom" empty level/group can
  # make ggplot2's internal grouping machinery fail with an opaque
  # seq_len()/max() error when multiple genes with different level coverage
  # are faceted together -- this affects geom_boxplot's own stat and
  # stat_summary identically, since the failure is in shared grouping code,
  # not in either stat's specific math.
  data_long_tmp <- droplevels(data_long_tmp)

  # Ensure labelgeneid factor respects the UniqueID factor order
  # Extract the UniqueID factor levels (which are in input order)
  uid_levels <- levels(data_long_tmp$UniqueID)
  # Create a mapping from UniqueID to labelgeneid, preserving order
  uid_to_label <- data_long_tmp %>% 
    dplyr::filter(!duplicated(UniqueID)) %>% 
    dplyr::select(UniqueID, labelgeneid) %>%
    dplyr::arrange(match(UniqueID, uid_levels))
  # Get unique labels in the correct order (may have duplicates if one label maps to multiple UniqueIDs)
  label_order <- unique(uid_to_label$labelgeneid)
  # Reorder labelgeneid factor by this mapping
  data_long_tmp$labelgeneid <- factor(data_long_tmp$labelgeneid, levels = label_order)
  # "None" is not a metadata column; map fill/color to one constant level so barcol is used
  if (Val_colorby == "None") {
    data_long_tmp$.colorby_none <- "All"
    colorby <- sym(".colorby_none")
  }
  sig_ann <- NULL

  if (input$SeparateOnePlot == "Separate") {
    p <- ggplot(data_long_tmp,aes(x=!!plotx,y=expr,fill=!!colorby)) +
      facet_wrap(~ labelgeneid, scales = "free", ncol = ncol)
    if (input$plotformat == "boxplot") {
      p <- p + geom_boxplot(position = position_dodge(width = sig_dodge_width)) +
        mean_point_layer(input, aes(group=!!colorby))
    }
    if (input$plotformat == "violin") {
      p <- p + geom_violin(trim = FALSE, position = position_dodge(width = sig_dodge_width)) +
        mean_point_layer(input)
    }
    if (input$plotformat == "barplot") {
      p <- p + stat_summary(fun.data=mean_se, position=position_dodge(0.8), geom="errorbar",aes(width=0.5)) +
        stat_summary(fun=mean, position=position_dodge(0.8), geom="bar")
    }
    if (input$plotformat == "line") {
      p <- p + stat_summary(aes(color=!!colorby), fun=mean, geom="point",shape=18, size=3) +
        stat_summary(aes(y = expr, group=!!colorby, color=!!colorby), fun=mean, geom="line")+
        stat_summary(fun.data=mean_se, geom="errorbar",aes(width=0.3, color=!!colorby))
    }
    
    if (input$IndividualPoint == "YES")
      #browser()
      p <- p +   geom_jitter(aes(fill=!!colorby), shape=21, size=2, color="black", position = position_jitterdodge(jitter.width=0.25, dodge.width = sig_dodge_width))
    #geom_dotplot(binaxis='y', stackdir='center', dotsize = 0.5,  position = position_dodge(width=0.8))
    sig_ann <- expression_sig_brackets(data_long_tmp, DataExpReactive()$result_long_tmp, input$plotx,
                                       if (Val_colorby == "None") input$plotx else Val_colorby, MetaData)
    p <- add_sig_brackets(p, sig_ann)
    if (Val_colorby!="None" ) {
      #browser()
      N_color<-data_long_tmp%>%dplyr::select(!!colorby)%>%unlist%>%unname%>%as.character%>%unique%>%length
      use_color=get_palette(input$colpalette, N_color)
      if (input$plotformat == "line") {
        p <- p +scale_color_manual(values=use_color)+ scale_fill_manual(values =use_color)
      } else {p <- p + scale_fill_manual(values =use_color)}
      
    } else {
      p <- p + scale_fill_manual(values=barcol) + scale_color_manual(values=barcol)
    }

    p <- p + theme_bw(base_size = 14) + ylab(input$Ylab) + xlab(input$Xlab) +guides(fill = guide_legend(override.aes = list(shape = NA) ) )+
      theme (plot.margin = unit(c(1,1,1,1), "cm"),
             text = element_text(size=input$expression_axisfontsize),
             axis.text.x = element_text(angle = input$Xangle, hjust=0.5, vjust=0.5),
             strip.text.x = element_text(size=input$expression_titlefontsize))
    if (Val_colorby=="None" ) {p <- p +	 theme (legend.position="none") }
  }
  # browser()
  if (input$SeparateOnePlot == "OnePlot") {
    data_long_tmp1 <- ddply(data_long_tmp, c("UniqueID", input$plotx), summarise,
                            N    = sum(!is.na(expr)),
                            mean = mean(expr, na.rm=TRUE),
                            sd   = sd(expr, na.rm=TRUE),
                            se   = sd / sqrt(N)
    )
    
    data_long_tmp1 <- data_long_tmp1 %>%left_join(data_long_tmp%>%filter(!duplicated(UniqueID))%>%transmute(UniqueID, Gene.Name=labelgeneid)   )
    
    # Ensure Gene.Name factor respects the UniqueID factor order
    uid_levels <- levels(data_long_tmp$UniqueID)
    uid_to_label <- data_long_tmp %>% 
      dplyr::filter(!duplicated(UniqueID)) %>% 
      dplyr::select(UniqueID, labelgeneid) %>%
      dplyr::arrange(match(UniqueID, uid_levels))
    # Get unique labels in the correct order
    label_order <- unique(uid_to_label$labelgeneid)
    data_long_tmp1$Gene.Name <- factor(data_long_tmp1$Gene.Name, levels = label_order)
    
    pd <- position_dodge(0.1) # move them .05 to the left and right
    p <-	ggplot(data_long_tmp1, aes(x=!!plotx, y=mean, group=Gene.Name))
    
    if (input$plotformat == "line") {
      p <- p + geom_errorbar(aes(ymin=mean-se, ymax=mean+se, color = Gene.Name),size=1, width=.2, position=pd) +
        geom_line(position=pd, size = 1, aes(color = Gene.Name)) +
        geom_point(position=pd, size=3, shape=21, fill="white")
    } else {
      p <- p + geom_bar(aes(fill= Gene.Name), position=position_dodge(), stat="identity", colour="black", size=.3) +
        geom_errorbar(aes(ymin=mean-se, ymax=mean+se), size=.3, width=.2, position=position_dodge(.9))
    }
    
    use_color <- get_palette(input$colpalette, nlevels(data_long_tmp1$Gene.Name))
    p <- p + theme_bw(base_size = 14) + ylab(input$Ylab) + xlab(input$Xlab) +
      scale_fill_manual(name=input$sel_geneid, values=use_color) + scale_color_manual(name=input$sel_geneid, values=use_color) +
      theme (plot.margin = unit(c(1,1,1,1), "cm"),
             text = element_text(size=input$expression_axisfontsize),
             axis.text.x = element_text(angle = input$Xangle, hjust=0.5, vjust=0.5),
             strip.text.x = element_text(size=input$expression_titlefontsize))
  }
  if (input$exp_plot_Y_range=="Manual") {
    p <- apply_manual_yrange(p, data_long_tmp$expr, input$exp_plot_Ymin, sig_ymax(input$exp_plot_Ymax, sig_ann))
  }
  p
})

graph_height_boxplot=eventReactive(input$plot_exp,  {
  D_exp<-DataExpReactive()
  graph_height=800
  if (input$SeparateOnePlot=="Separate") {
    graph_height=max(800, ceiling(length(D_exp$tmpids)/3)*300 )
  }
  return(graph_height)
})


output$plot.exp=renderUI({
  graph_height=graph_height_boxplot()
  if (is.null(graph_height)){graph_height=800}
  plotOutput("boxplot", height =graph_height)
})

output$boxplot <- renderPlot({
  withProgress(message = 'Making Expression Plot of selected genes...', value = 0, {
    p_boxplot=boxplot_out()
    print(p_boxplot)
  })
})




observeEvent(input$boxplot, {
  log_info("Expression Plot saved to output.")
  saved.num <- length(saved_plots$boxplot) + 1
  saved_plots$boxplot[[saved.num]] <- boxplot_out()
})

observeEvent(input$plot_browsing, {
  plot_exp_control(plot_exp_control()+1)
})

browsing_out <- eventReactive(plot_exp_control(),{
  req(DataQCReactive())
  DataIn = DataQCReactive()        # DataReactive()
  # req(input$sel_page)
  MetaData=DataIn$MetaData
  if (length(MetaData$group) == 0) log_warn("Expression Plot (Browsing): no group(s) selected.")
  validate(need(length(MetaData$group)>0,"Please select group(s)."))
  log_info("Expression Plot (Browsing): rendering page ", input$sel_page, " for test ", input$expression_test)
  barcol = input$barcol
  data_long = DataIn$tmp_data_long
  results_long = DataIn$tmp_results_long
  ProteinGeneName = DataIn$ProteinGeneName
  colorby=sym(input$colorby)
  Val_colorby=input$colorby
  plotx=sym(input$plotx)
  genelabel=input$sel_geneid
  if ('group' %in% names(DataIn$tmp_group)) {
    sel_group <- DataIn$tmp_group$group
  } else {
    sel_group <- all_group_list()$group
  }
  sel_samples=sample_order()
  expression_test = input$expression_test
  expression_fccut =log2(as.numeric(input$expression_fccut))
  expression_pvalcut = as.numeric(input$expression_pvalcut)
  numperpage = as.numeric(input$numperpage)
  ncol=input$exp_plot_ncol
  nrow=ceiling(numperpage/ncol)
  
  sel_page = as.numeric(input$sel_page)-1
  startslice = sel_page * 6 + 1
  endslice = startslice + numperpage -1
  if (input$browsing_gene_order=="P value") {results_long<-results_long%>%arrange(P.Value)
  } else {results_long<-results_long%>%arrange(dplyr::desc(abs(logFC)))}
  if (input$expression_psel == "Padj") {
    sel_gene = results_long %>% filter(test %in% expression_test & abs(logFC) > expression_fccut & Adj.P.Value < expression_pvalcut) %>%
      dplyr::slice(startslice:endslice) %>%
      dplyr::select(UniqueID) %>%
      collect %>% .[["UniqueID"]] %>% as.character()
  } else {
    sel_gene = results_long %>% filter(test %in% expression_test & abs(logFC) > expression_fccut & P.Value < expression_pvalcut) %>%
      dplyr::slice(startslice:endslice) %>%
      dplyr::select(UniqueID) %>%
      collect %>% .[["UniqueID"]] %>% as.character()
  }
  
  tmpids = ProteinGeneName[unique(na.omit(c(apply(ProteinGeneName,2,function(k) match(sel_gene,k))))),]
  
  data_long_tmp = filter(data_long, UniqueID %in% tmpids$UniqueID ) %>%  
    filter(!is.na(expr)) %>% as.data.frame()
  # browser() #debug
  data_long_tmp<-data_long_tmp%>%mutate(Gene.Name_UniqueID=str_c(Gene.Name, "_", UniqueID))
  data_long_tmp$labelgeneid = data_long_tmp[,match(genelabel,colnames(data_long_tmp))]
  data_long_tmp$group = factor(data_long_tmp$group,levels = sel_group)
  if (nrow(data_long_tmp) == 0) log_warn("Expression Plot (Browsing): no valid genes to plot on this page.")
  validate(need(nrow(data_long_tmp)>0, message = "Please select at least one valid gene to plot."))
  #browser() #debug
  data_long_tmp$labelgeneid=factor(data_long_tmp$labelgeneid, levels=unique(data_long_tmp$labelgeneid))
  if (input$exp_plot_Y_scale=='Linear') {
    data_long_tmp<-data_long_tmp%>%mutate(expr=input$linear_base^expr-input$linear_small_value)
  }
  # See the matching comment in boxplot_out() above: drop unused factor
  # levels (e.g. Genotype/Age carrying MetaData's full global level set)
  # before plotting, so a level with zero rows for this gene/sample subset
  # can't make ggplot2's grouping internals fail with an opaque
  # seq_len()/max() error across multiple faceted genes.
  data_long_tmp <- droplevels(data_long_tmp)
  # "None" is not a metadata column; map fill/color to one constant level so barcol is used
  if (Val_colorby == "None") {
    data_long_tmp$.colorby_none <- "All"
    colorby <- sym(".colorby_none")
  }

  p <- ggplot(data_long_tmp,aes(x=!!plotx,y=expr,fill=!!colorby)) +
    facet_wrap(~ labelgeneid, scales = "free",nrow = nrow, ncol = ncol)
  
  if (input$plotformat == "boxplot") {
    p <- p + geom_boxplot(position = position_dodge(width = sig_dodge_width)) +
      mean_point_layer(input, aes(group=!!colorby))
  }
  if (input$plotformat == "violin") {
    p <- p + geom_violin(trim = FALSE, position = position_dodge(width = sig_dodge_width)) +
      mean_point_layer(input)
  }
  if (input$plotformat == "barplot") {
    p <- p + stat_summary(fun.data=mean_se, position=position_dodge(0.8), geom="errorbar",aes(width=0.5)) +
      stat_summary(fun=mean, position=position_dodge(0.8), geom="bar")
  }
  if (input$plotformat == "line") {
    p <- p + stat_summary(aes(color=!!colorby), fun=mean, geom="point",shape=18, size=3) +
      stat_summary(aes(y = expr, group=!!colorby, color=!!colorby), fun=mean, geom="line")+
      stat_summary(fun.data=mean_se, geom="errorbar",aes(width=0.3, color=!!colorby))
  }
  
  if (input$IndividualPoint == "YES")
    p <- p +   geom_jitter(aes(fill=!!colorby), shape=21, size=2, color="black", position = position_jitterdodge(jitter.width=0.25, dodge.width = sig_dodge_width))
  #geom_dotplot(binaxis='y', stackdir='center', dotsize = 0.5,  position = position_dodge(width=0.8))
  sig_ann <- expression_sig_brackets(data_long_tmp, filter(results_long, UniqueID %in% tmpids$UniqueID) %>% as.data.frame(),
                                     input$plotx, if (Val_colorby == "None") input$plotx else Val_colorby, MetaData)
  p <- add_sig_brackets(p, sig_ann)
  if (Val_colorby!="None" ) {
    #browser()
    N_color<-data_long_tmp%>%dplyr::select(!!colorby)%>%unlist%>%unname%>%as.character%>%unique%>%length
    use_color=get_palette(input$colpalette, N_color)
    if (input$plotformat == "line") {
      p <- p +scale_color_manual(values=use_color)+ scale_fill_manual(values =use_color)
    } else {p <- p + scale_fill_manual(values =use_color)}
    
  } else {
    p <- p + scale_fill_manual(values=barcol) + scale_color_manual(values=barcol)
  }
  p <- p +	theme_bw(base_size = 14) + ylab(input$Ylab) + xlab(input$Xlab) +guides(fill = guide_legend(override.aes = list(shape = NA) ) )+
    theme (plot.margin = unit(c(1,1,1,1), "cm"),
           text = element_text(size=input$expression_axisfontsize),
           axis.text.x = element_text(angle = input$Xangle, hjust=0.5, vjust=0.5),
           strip.text.x = element_text(size=input$expression_titlefontsize))
  if (Val_colorby=="None" ) {
    p <- p +	 theme (legend.position="none")
  }
  
  if (input$exp_plot_Y_range=="Manual") {
    p <- apply_manual_yrange(p, data_long_tmp$expr, input$exp_plot_Ymin, sig_ymax(input$exp_plot_Ymax, sig_ann))
  }
  p
  
})

output$browsing <- renderPlot({
  ptm <- proc.time()
  withProgress(message = 'Drawing Expression Plot...\nIt may take a while', value = 0, {
    print(browsing_out()) })
  log_debug("Expression Plot (Browsing): plotted in ", (proc.time() - ptm)[["elapsed"]], "s.")
})

observeEvent(input$browsing, {
  log_info("Expression Plot (Browsing) saved to output.")
  saved.num <- length(saved_plots$browsing) +1
  saved_plots$browsing[[saved.num]] <- browsing_out()
})