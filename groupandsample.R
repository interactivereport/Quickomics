####################################################
working_project=reactiveVal()
observe({
  req(ProjectInfo)
  working_project(ProjectInfo$ProjectID)
})

## =========================
## CORE STATE + LOCK
## =========================
active_group_list <- reactiveVal(list())
all_group_list <- reactiveVal(list())
updating_from_model <- reactiveVal(FALSE)
# Attribute values the user has dragged to "Remove", per attribute. Meta edits
# subset the current samples, and these stay excluded until the user drags
# them back (or presses Reset All / loads another project).
meta_user_removed <- reactiveVal(list())
reset_all <- reactiveVal(FALSE)

state <- reactiveValues(
  meta    = list(),       # named list attr -> ordered groups
  samples = character(),  # ordered sample ids
  tests   = character(),   # ordered comparison ids
  initial_meta = list(),
  initial_samples = character(),
  initial_tests = character()
)

## =========================
## SESSION RESTORE
## =========================
# Bookmarked group/sample/comparison selections, captured once at restore and
# applied by the reconciler below. Deliberately decoupled from the
# MetaData_long() populate observer above: empirically, onRestored() can fire
# either before or after that observer's first run depending on how long
# project data takes to load, so a snapshot captured here must be reconciled
# independently of that ordering rather than consumed inline there.
restored_gs_snapshot <- reactiveVal(NULL)

session$onRestored(function(bm_state) {
  restored <- bm_state$input
  keep_keys <- grep("^keep_", names(restored), value = TRUE)
  meta_snapshot <- setNames(lapply(keep_keys, function(k) restored[[k]]), sub("^keep_", "", keep_keys))
  snap <- list(
    samples = restored$source_s,
    tests   = restored$source_test,
    meta    = meta_snapshot
  )
  if (!is.null(snap$samples) || !is.null(snap$tests) || length(snap$meta) > 0) {
    log_debug("Groups and Samples: captured restore snapshot -- ", length(snap$samples), " samples, ",
              length(snap$tests), " tests, ", length(snap$meta), " meta attribute(s).")
    restored_gs_snapshot(snap)
  } else {
    log_debug("Groups and Samples: onRestored fired but found nothing to restore (source_s/source_test/keep_* all empty).")
  }
})

# Reconcile the restored snapshot into the canonical state once real project
# data is available (state$meta populated), validating every restored value
# against what's actually valid for the current project so a stale/mismatched
# bookmark can't leave the app in a broken state. Sets the same
# updating_from_model lock the UI -> MODEL reconciliation observer already
# uses for its own model-driven updates, so a UI read that hasn't caught up
# to this change yet is correctly ignored instead of clobbering it back.
observe({
  req(length(state$meta) > 0)
  snap <- restored_gs_snapshot()
  req(!is.null(snap))

  new_samples <- intersect(snap$samples, state$initial_samples)
  if (length(new_samples) == 0) new_samples <- state$initial_samples

  new_tests <- intersect(snap$tests, state$initial_tests)

  new_meta <- lapply(names(state$initial_meta), function(attr) {
    restored_attr <- snap$meta[[attr]]
    valid <- intersect(restored_attr, state$initial_meta[[attr]])
    if (length(valid) == 0) state$initial_meta[[attr]] else valid
  })
  names(new_meta) <- names(state$initial_meta)

  log_debug("Groups and Samples: reconciling restored snapshot into canonical state -- ",
            length(new_samples), " samples, ", length(new_tests), " tests.")
  updating_from_model(TRUE)
  state$meta    <- new_meta
  state$samples <- new_samples
  state$tests   <- new_tests
  # A restored session should open on the data it was saved with, so the
  # restored selection is applied right away instead of waiting for a click.
  apply_group_sample_changes(new_meta, new_samples, new_tests)
  restored_gs_snapshot(NULL)
})

## =========================
## CACHED KEYED DATA.TABLE VIEWS (Performance optimization)
## =========================
# Two indexed views for fast lookups on different access patterns
md_dt_by_sample <- reactive({
  req(MetaData_long())
  dt <- data.table::as.data.table(MetaData_long())
  data.table::setkey(dt, sampleid)
  dt
})

md_dt_by_meta <- reactive({
  req(MetaData_long())
  dt <- data.table::as.data.table(MetaData_long())
  data.table::setkeyv(dt, c("type", "group"))
  dt
})

# 2. Initialize the lists when metadata changes
observeEvent(MetaData_long(), {
  md <- md_dt_by_meta()  # Use cached keyed view
  n_samples_total <- data.table::uniqueN(md$sampleid)
  
  # Hide logic: 
  # - Only 1 group
  # - Groups are as many as samples (unique for every sample)
  # - All groups are numeric (e.g., age, weight)
  meta_summary <- md[, .(
    groups = list(as.character(unique(group))),
    is_numeric = type %in% numerical_attributes() # is_numeric = all(!is.na(suppressWarnings(as.numeric(unique(group)))))
  ), by = type]
  
  meta_summary[, hide := (
    is_numeric | 
      lengths(groups) == 1 | 
      lengths(groups) == n_samples_total
  )]
  
  init_meta <- setNames(meta_summary$groups, meta_summary$type)
  hide_vec  <- setNames(meta_summary$hide, meta_summary$type)
  
  state$hide_types    <- hide_vec
  state$visible_types <- names(hide_vec)[!hide_vec]
  
  state$meta    <- init_meta
  state$samples <- unique(md$sampleid)
  state$tests   <- if (!is.null(all_tests())) all_tests() else character()
  
  state$initial_meta    <- init_meta
  meta_user_removed(list())
  state$initial_samples <- state$samples
  state$initial_tests   <- state$tests
  
  # Also update the reactiveVals that the UI depends on
  all_group_list(init_meta)
  active_group_list(init_meta)
  all_samples(state$samples)
  sample_order(state$samples)
  all_tests(state$tests)
  test_order(state$tests)
  log_info("Groups and Samples: initialized with ", length(state$samples), " samples, ",
           length(state$tests), " tests, ", length(init_meta), " attribute(s).")
})

## =========================
## HELPERS
## =========================
read_ui_meta <- function(expected_attrs) {
  ui_meta <- lapply(expected_attrs, function(a) input[[paste0("keep_", a)]])
  names(ui_meta) <- expected_attrs
  ui_meta
}

detect_change_source <- function(visible, old_meta, old_samples, old_tests,
                                 ui_meta, ui_samples, ui_tests) {
  # visible <- state$visible_types
  meta_changed <- !identical(lapply(old_meta[visible], as.character),lapply(ui_meta[visible],  as.character))
  # meta_changed    <- !identical(lapply(old_meta, as.character),lapply(ui_meta,  as.character))
  samples_changed <- !identical(as.character(old_samples),as.character(ui_samples))
  tests_changed   <- !identical(as.character(old_tests),as.character(ui_tests))
  # last user action wins: tests > samples > meta
  if (tests_changed)   return("tests")
  if (samples_changed) return("samples")
  if (meta_changed)    return("meta")
  "none"
}


## =========================
## RECONCILIATION FUNCTIONS
## =========================
# A) META → SAMPLES → TESTS
# Sequential subsetting: a meta edit starts from the CURRENT samples, not the
# original ones. Removing values drops their samples from the current set;
# putting a value back re-adds its samples, except those carrying a value the
# user removed from another attribute.
reconcile_from_meta <- function(old_meta, ui_meta, ui_tests, ui_samples, 
                                md_by_meta, md_by_sample, all_samples_vec, all_tests_vec,
                                user_removed = list()) {
  attrs <- names(ui_meta)
  
  # 1) Detect changed attributes
  changed_attrs <- attrs[!mapply(identical, lapply(ui_meta, as.character), lapply(old_meta, as.character))]
  
  if (length(changed_attrs) == 0) {
    return(list(meta = ui_meta, samples = ui_samples, tests = ui_tests, user_removed = user_removed))
  }
  
  samples_with <- function(attr, vals) {
    vals <- as.character(vals)
    if (length(vals) == 0) return(character())
    as.character(md_by_meta[.(rep(attr, length(vals)), vals), sampleid, nomatch = 0L])
  }
  
  # 2) Update the current sample set from what was removed/added per attribute
  new_set <- as.character(ui_samples)
  for (attr in changed_attrs) {
    old_vals <- as.character(old_meta[[attr]])
    new_vals <- as.character(ui_meta[[attr]])
    removed  <- setdiff(old_vals, new_vals)
    added    <- setdiff(new_vals, old_vals)
    user_removed[[attr]] <- setdiff(union(user_removed[[attr]], removed), added)
    
    if (length(removed) > 0) new_set <- setdiff(new_set, samples_with(attr, removed))
    if (length(added) > 0) {
      back <- samples_with(attr, added)
      for (other in setdiff(names(user_removed), attr)) {
        back <- setdiff(back, samples_with(other, user_removed[[other]]))
      }
      new_set <- union(new_set, back)
    }
  }
  
  # Order samples by the UI order of the (last) changed attribute's values,
  # keeping the current sample order within each value
  base_order <- unique(c(as.character(ui_samples), as.character(all_samples_vec)))
  base_order <- base_order[base_order %in% new_set]
  ord_attr <- changed_attrs[length(changed_attrs)]
  blocks <- lapply(ui_meta[[ord_attr]], function(val) {
    base_order[base_order %in% samples_with(ord_attr, val)]
  })
  new_samples <- unique(c(unlist(blocks, use.names = FALSE), base_order))
  
  # 3) Recompute meta for ALL attributes using reordered md slices
  # Filter md_by_meta to only keep rows matching new_samples
  md_filtered <- md_by_sample[.(new_samples), nomatch = 0L]
  
  new_meta <- lapply(attrs, function(attr) {
    md_filtered[type == attr, unique(as.character(group))]
  })
  names(new_meta) <- attrs
  
  # 4) Recompute tests from samples (using hash-based lookup for performance)
  samples_set <- new.env(hash = TRUE, parent = emptyenv())
  for (s in new_samples) samples_set[[s]] <- TRUE
  
  logical_tests <- all_tests_vec[vapply(all_tests_vec, function(t) {
    required_samples <- test_id_lookup()[[t]]
    if (!is.null(required_samples)) {
      all(required_samples %in% names(samples_set))
    } else {
      TRUE  # no sample mapping for this test: keep it rather than drop it
    }
  }, FUN.VALUE = logical(1))]
  
  # preserve UI order
  kept_tests  <- ui_tests[ui_tests %in% logical_tests]
  added_tests <- setdiff(logical_tests, kept_tests)
  new_tests   <- c(kept_tests, added_tests)
  
  list(meta = new_meta, samples = new_samples, tests = new_tests, user_removed = user_removed)
}

# B) SAMPLES → META → TESTS
reconcile_from_samples <- function(old_samples, ui_samples, ui_meta, ui_tests,
                                   md_by_sample, all_tests_vec) {
  # 1) Detect if samples actually changed
  samples_changed <- !identical(as.character(old_samples),
                                as.character(ui_samples))
  if (!samples_changed) {
    return(list(meta = ui_meta, samples = ui_samples, tests = ui_tests))
  }
  
  # 2) Use keyed lookup to get metadata for selected samples
  active_md <- md_by_sample[.(ui_samples), nomatch = 0L]
  
  # 3) Recompute meta from samples
  attrs <- names(ui_meta)
  new_meta <- lapply(attrs, function(attr) {
    logical_groups <- unique(as.character(active_md[type == attr, group]))
    current_ui_attr <- ui_meta[[attr]]
    kept <- current_ui_attr[current_ui_attr %in% logical_groups]
    added <- setdiff(logical_groups, kept)
    return(c(kept, added))
  })
  names(new_meta) <- attrs  
  
  # 4) Recompute tests from samples (using hash-based lookup)
  samples_set <- new.env(hash = TRUE, parent = emptyenv())
  for (s in ui_samples) samples_set[[s]] <- TRUE
  
  logical_tests <- all_tests_vec[vapply(all_tests_vec, function(t) {
    required_samples <- test_id_lookup()[[t]]
    if (!is.null(required_samples)) {
      all(required_samples %in% names(samples_set))
    } else {
      TRUE  # no sample mapping for this test: keep it rather than drop it
    }
  }, FUN.VALUE = logical(1))]
  
  # preserve UI order
  kept_tests  <- ui_tests[ui_tests %in% logical_tests]
  added_tests <- setdiff(logical_tests, kept_tests)
  new_tests   <- c(kept_tests, added_tests)
  list(meta = new_meta, samples = ui_samples, tests = new_tests)
}


# C) TESTS → SAMPLES → META
reconcile_from_tests <- function(old_tests, ui_tests, ui_meta, ui_samples,
                                 md_by_meta, md_by_sample, all_tests_vec, all_samples_vec) {
  # 1) Detect if tests actually changed
  tests_changed <- !identical(as.character(old_tests),
                              as.character(ui_tests))
  if (!tests_changed) {
    return(list(meta = ui_meta, samples = ui_samples, tests = ui_tests))
  }
  # Reordering comparisons only (same set) changes nothing else, so removed
  # samples and meta values are not put back.
  if (setequal(as.character(old_tests), as.character(ui_tests))) {
    return(list(meta = ui_meta, samples = ui_samples, tests = ui_tests))
  }
  
  kept_tests <- ui_tests
  
  # Samples of a comparison: its test_id_lookup entry when there is one,
  # otherwise the groups named on either side of "vs"
  get_samples_from_test <- function(test_name) {
    ids <- test_id_lookup()[[as.character(test_name)]]
    if (!is.null(ids)) return(as.character(ids))
    groups <- trimws(strsplit(as.character(test_name), "vs")[[1]])
    as.character(md_by_meta[group %in% groups, unique(sampleid)])
  }
  samples_of <- function(tests) unique(unlist(lapply(tests, get_samples_from_test), use.names = FALSE))
  
  # Sequential, like the meta edits: start from the CURRENT samples.
  # 2) Removing comparisons drops only their samples that no remaining
  #    comparison uses
  removed_now <- setdiff(as.character(old_tests), as.character(ui_tests))
  drop <- setdiff(samples_of(removed_now), samples_of(kept_tests))
  # 3) Adding comparisons back re-adds their samples
  added_now <- setdiff(as.character(ui_tests), as.character(old_tests))
  add <- samples_of(added_now)
  
  # 4) Keep current order, append re-added samples in project order
  final_samples <- setdiff(as.character(ui_samples), drop)
  final_samples <- c(final_samples, setdiff(as.character(all_samples_vec)[as.character(all_samples_vec) %in% add], final_samples))
  
  # 5) Recompute meta from final samples using keyed lookup
  attrs <- names(ui_meta)
  md_filtered <- md_by_sample[.(final_samples), nomatch = 0L]
  
  new_meta <- lapply(attrs, function(attr) {
    logical_groups <- md_filtered[type == attr, unique(as.character(group))]
    
    kept  <- ui_meta[[attr]][ui_meta[[attr]] %in% logical_groups]
    added <- setdiff(logical_groups, kept)
    c(kept, added)
  })
  names(new_meta) <- attrs
  
  list(meta = new_meta, samples = final_samples, tests = kept_tests)
}


# MASTER RECONCILER
reconcile_state <- function(visible, old_meta, old_samples, old_tests,
                            ui_meta, ui_samples, ui_tests,
                            md_by_meta, md_by_sample, all_samples_vec, all_tests_vec,
                            user_removed = list()) {
  # 1) Detect which source changed
  source <- detect_change_source(visible, old_meta, old_samples, old_tests, ui_meta, ui_samples, ui_tests)
  log_debug("Groups and Samples: reconcile_state driver=", source)

  # 2) No change → return old state
  if (source == "none") {
    return(list(meta = old_meta, samples = old_samples, tests = old_tests))
  }
  
  # 3) META is the driver
  if (source == "meta") {
    out <- reconcile_from_meta(old_meta[visible], ui_meta[visible], ui_tests, ui_samples, 
                               md_by_meta, md_by_sample, all_samples_vec, all_tests_vec,
                               user_removed)
    
    # Use keyed lookup to get metadata for output samples
    md_filt <- md_by_sample[.(out$samples), nomatch = 0L]
    
    attrs <- names(old_meta)
    hidden_attrs <- setdiff(attrs, visible)
    
    if (length(hidden_attrs) > 0) {
      # Keep every hidden attribute, even with no values left (0 samples),
      # so its row and widgets stay on the page
      calc_meta <- lapply(hidden_attrs, function(a) md_filt[type == a, unique(as.character(group))])
      names(calc_meta) <- hidden_attrs
      out$meta <- c(out$meta, calc_meta)
    }
    return(out)  
  }
  
  # 4) SAMPLES is the driver
  if (source == "samples") {
    return(reconcile_from_samples(old_samples, ui_samples, ui_meta, ui_tests, 
                                  md_by_sample, all_tests_vec))
  }
  
  # 5) TESTS is the driver
  if (source == "tests") {
    return(reconcile_from_tests(old_tests, ui_tests, ui_meta, ui_samples, 
                                md_by_meta, md_by_sample, all_tests_vec, all_samples_vec))
  }
  
  # 6) Fallback (should never hit)
  list(meta = old_meta, samples = old_samples, tests = old_tests)
}


## =========================
## MODEL → UI RENDERING
## =========================

# Step 1: Push the edited selection to the reactiveVals the rest of the app
# reads (active_group_list/sample_order/test_order, and through them
# DataQCReactive()). This no longer happens on every edit: edits on this page
# only change `state` (sample meta, sample list, comparison list), and the
# downstream data is updated only when the user clicks "Apply Changes to
# Project Data" (plus project load, session restore and Save Session).
apply_group_sample_changes <- function(meta = isolate(state$meta),
                                       samples = isolate(state$samples),
                                       tests = isolate(state$tests)) {
  log_info("Groups and Samples: applying selection to project data -- ", length(samples),
           " samples, ", length(tests), " tests.")
  active_group_list(meta)
  sample_order(samples)
  test_order(tests)
}

# TRUE when the selection on this page differs from what is applied.
gs_has_pending <- reactive({
  req(length(state$meta) > 0)
  !identical(lapply(state$meta, as.character), lapply(active_group_list(), as.character)) ||
    !identical(as.character(state$samples), as.character(sample_order())) ||
    !identical(as.character(state$tests), as.character(test_order()))
})

observeEvent(input$apply_gs_changes, {
  req(length(state$meta) > 0)
  if (!isTRUE(gs_has_pending())) {
    showNotification("No pending changes to apply.", type = "message", duration = 3)
    return()
  }
  if (length(state$samples) == 0) {
    showNotification("There is no sample left, so there is nothing to apply. Put some values or samples back first.",
                     type = "warning", duration = 6)
    return()
  }
  withProgress(message = "Applying changes to project data ...", {
    apply_group_sample_changes()
  })
})

output$gs_pending_note <- renderUI({
  req(length(state$meta) > 0)
  if (length(state$samples) == 0) {
    tags$span(style = "color:#d9534f; font-weight:bold; margin-left:10px;",
              "There is no sample left. Drag some values or samples back to Keep.")
  } else if (isTRUE(gs_has_pending())) {
    tags$span(style = "color:#d9534f; font-weight:bold; margin-left:10px;",
              "Changes not applied yet. Other tabs still use the previous selection.")
  } else {
    tags$span(style = "color:#5cb85c; margin-left:10px;", "All changes applied.")
  }
})
outputOptions(output, "gs_pending_note", suspendWhenHidden = FALSE)

# Step 2: Each renderUI lives at the top level so it fires exactly once
# per state change, with no dependency on other reactiveVals updated above.

# META UI: depends only on state$meta, state$hide_types, all_group_list
output$ui_all_types <- renderUI({
  req(length(state$meta) > 0)
  all_meta <- isolate(state$meta)   # already captured by active_group_list above
  hide     <- isolate(state$hide_types)
  all_grps <- all_group_list()      # drives invalidation when groups change
  
  tagList(
    lapply(names(all_meta), function(attr) {
      kept_items    <- all_meta[[attr]]
      removed_items <- setdiff(all_grps[[attr]], kept_items)
      row_style     <- if (isTRUE(hide[[attr]])) "display:none;" else ""
      tags$div(style = row_style,
               fluidRow(
                 column(1, tags$b(attr)),
                 column(7, shinyjqui::orderInput(
                   inputId    = paste0("keep_", attr),
                   label      = "Keep (Drag to Order):",
                   items      = kept_items,
                   width      = "100%",
                   item_class = "primary",
                   connect    = paste0("remove_", attr)
                 )),
                 column(2, shinyjqui::orderInput(
                   inputId     = paste0("remove_", attr),
                   label       = "Remove:",
                   items       = removed_items,
                   width       = "100%",
                   placeholder = "Drag here to remove",
                   item_class  = "info",
                   connect     = paste0("keep_", attr)
                 ))
               )
      )
    })
  )
})

# SAMPLES UI
output$ui_source_s <- renderUI({
  # No req() on state$samples: the box must still render when 0 samples are
  # left, otherwise input$source_s keeps its last (stale) value
  req(length(state$meta) > 0)
  shinyjqui::orderInput(
    'source_s', 'Available Samples:',
    items = state$samples, width = '100%',
    item_class = 'success', connect = 'dest_s'
  )
})

output$ui_dest_s <- renderUI({
  req(length(all_samples()) > 0)
  samples_remove <- setdiff(all_samples(), state$samples)
  shinyjqui::orderInput(
    'dest_s', 'Drag to Remove Samples:',
    items = samples_remove, width = '100%',
    placeholder = 'Drag items here...',
    item_class = 'success', connect = 'source_s'
  )
})

# TESTS UI
output$ui_source_test <- renderUI({
  shinyjqui::orderInput(
    'source_test', 'Available Comparisons',
    items = state$tests, width = '100%',
    item_class = 'success', connect = 'dest_test'
  )
})

output$ui_dest_test <- renderUI({
  comps_remove <- setdiff(all_tests(), state$tests)
  shinyjqui::orderInput(
    'dest_test', 'Drag to Remove Comparisons:',
    items = comps_remove, width = '100%',
    placeholder = 'Drag items here...',
    item_class = 'success', connect = 'source_test'
  )
})

# By default Shiny suspends (never executes) a renderUI whenever its tab
# isn't the currently-active one. These five create the group/sample/test
# orderInput widgets that input$source_s / input$keep_<attr> / input$source_test
# etc. depend on -- if the user never visits "Groups and Samples" in a given
# session, those inputs stay NULL server-side (the widgets were never
# rendered to report a value), so a Save Session bookmark taken from any
# OTHER tab silently captures an empty group/sample/test selection instead
# of the real one. Confirmed directly: restoring a session with a reduced
# sample set, then navigating only through other tabs before saving again,
# produced a bookmark with an empty keep_group/source_s. Keeping these five
# outputs always live (regardless of which tab is active) fixes it, since
# Groups and Samples selection is global state every other tab depends on --
# it must not depend on that specific tab having been visited.
outputOptions(output, "ui_all_types",   suspendWhenHidden = FALSE)
outputOptions(output, "ui_source_s",    suspendWhenHidden = FALSE)
outputOptions(output, "ui_dest_s",      suspendWhenHidden = FALSE)
outputOptions(output, "ui_source_test", suspendWhenHidden = FALSE)
outputOptions(output, "ui_dest_test",   suspendWhenHidden = FALSE)


## =========================
## UI → MODEL RECONCILIATION
## =========================

observe({
  withProgress(message = "Updating the sample meta, sample list and comparison list ...", {
    req(length(all_group_list()) > 0)
    
    expected_attrs <- names(all_group_list())
    req(length(expected_attrs) > 0)
    
    # Use cached keyed views for performance
    md_by_meta_val <- md_dt_by_meta()
    md_by_sample_val <- md_dt_by_sample()
    all_samples_vec <- all_samples()
    all_tests_vec <- all_tests()
    
    # 1) read UI
    ui_meta    <- read_ui_meta(expected_attrs)
    ui_samples <- input$source_s
    ui_tests   <- input$source_test
    
    # An orderInput with no items reports NULL, the same as one that has not
    # rendered yet. A Keep box is really empty when its Remove box holds every
    # value of the attribute; the same goes for the sample boxes.
    all_grps <- all_group_list()
    for (a in expected_attrs) {
      if (is.null(ui_meta[[a]])) {
        rm_vals <- input[[paste0("remove_", a)]]
        if (!is.null(rm_vals) && all(as.character(all_grps[[a]]) %in% as.character(rm_vals))) {
          ui_meta[a] <- list(character(0))
        }
      }
    }
    if (is.null(ui_samples)) {
      rm_s <- input$dest_s
      if (!is.null(rm_s) && all(as.character(all_samples_vec) %in% as.character(rm_s))) {
        ui_samples <- character(0)
      }
    }

    if (any(sapply(ui_meta, is.null))) return()
    # if (is.null(ui_samples) || is.null(ui_tests)) return()
    if (is.null(ui_samples)) return()
    
    # 2) check if UI has caught up with model
    visible_types <- names(state$hide_types)[!state$hide_types]
    
    ui_matches_model <- (
      identical(
        lapply(ui_meta[visible_types], as.character),
        lapply(state$meta[visible_types], as.character)
      ) &&
        identical(as.character(ui_samples), as.character(state$samples)) &&
        identical(as.character(ui_tests),   as.character(state$tests))
    )
    incProgress(0.3)

    # 3) If we are updating the model, WAIT until UI matches
    if (updating_from_model() && !ui_matches_model) {
      return()   # freeze reconciliation until UI catches up
    }

    # 4) If UI now matches model, release the lock
    if (updating_from_model() && ui_matches_model) {
      updating_from_model(FALSE)
      return()
    }

    if (reset_all() && !ui_matches_model) {
      return()
    }
    reset_all(FALSE)
    
    incProgress(0.8)
    
    # 5) If not updating_from_model, proceed with reconciliation
    new_state <- reconcile_state(
      visible       = state$visible_types,
      old_meta      = state$meta,
      old_samples   = state$samples,
      old_tests     = state$tests,
      ui_meta       = ui_meta,
      ui_samples    = ui_samples,
      ui_tests      = ui_tests,
      md_by_meta    = md_by_meta_val,
      md_by_sample  = md_by_sample_val,
      all_samples_vec = all_samples_vec,
      all_tests_vec = all_tests_vec,
      user_removed  = isolate(meta_user_removed())
    )
    # Remember removed values; a value that is back in the selection (e.g. a
    # sample dragged back in) is no longer counted as removed.
    ur <- if (!is.null(new_state$user_removed)) new_state$user_removed else isolate(meta_user_removed())
    for (a in names(ur)) ur[[a]] <- setdiff(ur[[a]], as.character(new_state$meta[[a]]))
    meta_user_removed(ur[lengths(ur) > 0])
    
    # 6) identity gate vs current model
    same_meta <- identical(
      lapply(new_state$meta, as.character),
      lapply(state$meta,     as.character)
    )
    same_samples <- identical(
      as.character(new_state$samples),
      as.character(state$samples)
    )
    same_tests <- identical(
      as.character(new_state$tests),
      as.character(state$tests)
    )
    
    if (same_meta && same_samples && same_tests) return()

    # 7) commit model update
    log_debug("Groups and Samples: committing reconciled state -- ", length(new_state$samples),
              " samples, ", length(new_state$tests), " tests.")
    updating_from_model(TRUE)

    if (length(new_state$samples) == 0 && length(state$samples) > 0) {
      showNotification("There is no sample left. Drag some values or samples back to Keep, or press Reset All.",
                       type = "warning", duration = 8)
    }

    state$meta    <- new_state$meta
    state$samples <- new_state$samples
    state$tests   <- new_state$tests
  })
})

observeEvent(input$reset_all_types, {
  log_info("Groups and Samples: Reset clicked -- restoring initial selection.")
  reset_all(TRUE)
  meta_user_removed(list())
  state$meta    <- state$initial_meta
  state$samples <- state$initial_samples
  state$tests   <- state$initial_tests
})

shared_header_content <- reactive({
  req(state$meta, state$samples)
  total_samples <- length(state$initial_samples)
  kept_samples  <- length(sample_order())
  total_tests   <- length(state$initial_tests)
  kept_tests    <- length(test_order())
  summary_text <- paste0(
    "Selected ", kept_samples, " / ", total_samples, " Samples; ",
    kept_tests,   " / ", total_tests,   " Comparisons. ",
    "(Update Selection at: Top Menu → Groups and Samples.)"
  )
  tagList(
    tags$p(summary_text,
           if (isTRUE(gs_has_pending()))
             tags$span(style = "color:#d9534f; font-weight:bold;",
                       " Groups and Samples has changes that are not applied yet.")),
    tags$hr()
  )
})

output$selectGroupSample <- renderText({
  total_samples <- length(state$initial_samples)
  kept_samples  <- length(state$samples)
  total_tests   <- length(state$initial_tests)
  kept_tests    <- length(state$tests)
  paste0(
    "Selected ", kept_samples, " / ", total_samples, " Samples; ",
    kept_tests,   " / ", total_tests,   " Comparisons."
  )
})


# output$summaryDetail <- renderPrint({
#   #### Meta detail ####
#   meta_detail <- vapply(names(state$meta), function(attr) {
#     initial <- state$initial_meta[[attr]]
#     current <- state$meta[[attr]]
#     removed <- setdiff(initial, current)
#     added   <- setdiff(current, initial)
#     
#     paste0(
#       attr, ": ",
#       length(current), "/", length(initial),
#       if (length(removed) > 0)
#         paste0(" | removed: ", paste(removed, collapse=", ")),
#       if (length(added) > 0)
#         paste0(" | added: ", paste(added, collapse=", "))
#     )
#   }, character(1))
#   
#   #### Comparison detail ####
#   removed_tests <- setdiff(state$initial_tests, state$tests)
#   added_tests   <- setdiff(state$tests, state$initial_tests)
#   
#   test_detail <- paste0(
#     "Comparisons: ",
#     length(state$tests), "/", length(state$initial_tests),
#     if (length(removed_tests) > 0)
#       paste0(" | removed: ", paste(removed_tests, collapse=", ")),
#     if (length(added_tests) > 0)
#       paste0(" | added: ", paste(added_tests, collapse=", "))
#   )
#   
#   # Use cat to print cleanly to the verbatim box
#   cat("--- Meta Detail ---\n")
#   cat(meta_detail, sep = "\n")
#   cat("\n--- Comparison Detail ---\n")
#   cat(test_detail)
# })

filter_data_long <- function(data_long, active_group_list, sample_order) {
  if (!data.table::is.data.table(data_long)) {
    data.table::setDT(data_long)
  }
  
  data.table::setkey(data_long, sampleid)
  filtered <- data_long[.(sample_order), nomatch = NULL]
  setDT(filtered)
  cols_to_fix <- names(filtered)[vapply(filtered, function(x) is.character(x) || is.factor(x), logical(1))]
  for (col in cols_to_fix) {
    # Extract the column values once to avoid repeated indexing
    vals <- as.character(filtered[[col]])
    data.table::set(filtered, j = col, value = factor(vals, levels = unique(vals)))
  }  
  return(as.data.frame(filtered))
}

DataQCReactive <- reactive({
  DataIn = DataReactive()
  if (is.null(DataIn$groups)) {
    results_long = DataIn$results_long
    ProteinGeneName = DataIn$ProteinGeneName
    return(list('tmp_data_wide'=NULL,
                'tmp_data_long'=NULL,  
                'tmp_results_long' = results_long, 
                'tmp_group' = NULL, 
                'tmp_sampleid'=NULL, 
                "MetaData"=NULL, 
                'ProteinGeneName' = ProteinGeneName)
    )
  } else {
    req(length(active_group_list()) > 0 )
    results_long = DataIn$results_long
    ProteinGeneName = DataIn$ProteinGeneName
    MetaData = DataIn$MetaData
    data_long = DataIn$data_long
    data_wide = DataIn$data_wide
    selected_groups <- active_group_list()
    all_groups <- all_group_list()
    
    input_samples = sample_order() # input$QC_samples
    
    system.time({
      tmp_data_long = filter_data_long(data_long, selected_groups, input_samples)
    })
    
    # 1. Ensure MetaData is a data.table
    md_dt <- data.table::as.data.table(MetaData)
    
    # 2. Filter and Arrange in one step using keyed subsetting
    # This filters for the samples and forces the order of input_samples
    data.table::setkey(md_dt, sampleid)
    md_dt <- md_dt[.(input_samples), nomatch = NULL]
    
    # 3. Optimize the column-wise factor conversion    # Identify character or factor columns once
    cols_to_fix <- names(md_dt)[vapply(md_dt, function(x) is.character(x) || is.factor(x), logical(1))]
    
    # Update columns in-place using the 'set' function (zero-copy)
    for (col in cols_to_fix) {
      # Convert to character first, then to factor with unique levels
      data.table::set(md_dt, j = col, value = factor(as.character(md_dt[[col]]), 
                                                     levels = unique(as.character(md_dt[[col]]))))
    }
    
    tmp_sampleid = md_dt$sampleid
    tmp_data_wide = data_wide[, as.character(tmp_sampleid), drop = FALSE] %>% as.matrix()
    
    input_tests <- test_order()
    # Vectorized data.table alternative to dplyr pipe
    tmp_results_dt <- data.table::as.data.table(results_long)
    tmp_results_dt <- tmp_results_dt[test %in% input_tests]
    tmp_results_dt[, test := factor(test, levels = input_tests)]
    data.table::setorder(tmp_results_dt, test)
    tmp_results_long <- as.data.frame(tmp_results_dt)
    ProteinGeneName_filtered <- ProteinGeneName[ProteinGeneName$UniqueID %in% rownames(data_wide),]
    
    return(list('tmp_data_wide'=tmp_data_wide,
                'tmp_data_long'=tmp_data_long,  
                'tmp_results_long' = tmp_results_long, 
                'tmp_group' = selected_groups, 
                'tmp_sampleid'=tmp_sampleid, 
                "MetaData"= as.data.frame(md_dt), 
                'ProteinGeneName' = ProteinGeneName_filtered)
    )
  }
})