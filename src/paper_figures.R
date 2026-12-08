# *******************************
# plots for the gene embedding
# benchmarking paper - revision
# *******************************

suppressPackageStartupMessages({
  library('ggplot2')
  library('data.table')
  library('RColorBrewer')
  library('ggnewscale')
  library('viridis')
  library('patchwork')
})

options(datatable.print.nrows = 20)
setDTthreads(8)
set.seed(1)

# Resolve paths from this script, so the file can be run from any directory.
script_arg <- grep('^--file=', commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(script_arg) == 0) {
  stop('Run this file with Rscript so its location can be resolved.')
}
script_dir <- dirname(normalizePath(sub('^--file=', '', script_arg[1])))
revision_dir <- normalizePath(
  Sys.getenv(
    'REVISION_DIR',
    file.path(script_dir, '..', 'results', 'tsvs')
  ),
  mustWork = TRUE
)
figure_variant <- Sys.getenv('FIGURE_VARIANT', 'with_concat')
if (!figure_variant %in% c('with_concat', 'without_concat')) {
  stop('FIGURE_VARIANT must be with_concat or without_concat.')
}
out_dir <- Sys.getenv('PLOT_DIR', file.path(script_dir, '..', 'results', 'plots', figure_variant))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

message('Revision result directory: ', revision_dir)
message('Figure variant: ', figure_variant)
message('Plot output directory: ', out_dir)

single_task_labels <- c(
  go = 'GO main',
  omim = 'DOID',
  go_temporal = 'GO temporal (2024 to 2026)'
)
pair_task_labels <- c(
  sl = 'Synthetic lethal',
  ng = 'Negative genetic interaction',
  tf = 'Transcription factor',
  pombe_ng = 'S. pombe NG'
)
model_labels <- c(
  svm = 'SVM',
  random_forest = 'Random forest',
  multilabel_mlp = 'Multilabel MLP',
  mlp = 'MLP'
)
scope_labels <- c(all_genes = 'All genes', intersect = 'Intersected genes')
operation_labels <- c(concat = 'Concat', product = 'Product', sum = 'Sum')

safe_fread <- function(path) {
  if (!file.exists(path)) {
    warning('Missing input: ', path, call. = FALSE)
    return(data.table())
  }
  separator <- ifelse(tolower(tools::file_ext(path)) == 'csv', ',', '\t')
  tryCatch(
    fread(path, sep = separator, header = TRUE, na.strings = c('', 'NA', 'NaN')),
    error = function(error) {
      warning('Could not read ', path, ': ', conditionMessage(error), call. = FALSE)
      data.table()
    }
  )
}

metrics_path <- file.path(revision_dir, 'metrics_long.tsv')
metrics_long <- if (file.exists(metrics_path)) safe_fread(metrics_path) else NULL
generated_metric <- function(benchmark_name, metric_name) {
  if (is.null(metrics_long) || !all(c('benchmark', 'metric') %in% names(metrics_long))) {
    return(NULL)
  }
  metrics_long[benchmark == benchmark_name & metric == metric_name]
}

save_plot <- function(plot, filename, width, height) {
  path <- file.path(out_dir, filename)
  ggsave(path, plot = plot, width = width, height = height, device = cairo_pdf)
  message('Saved: ', path)
}

finite_rows <- function(frame, column) {
  if (nrow(frame) == 0 || !column %in% names(frame)) {
    return(frame[0])
  }
  if ('embedding' %in% names(frame) && exists('active_embeddings', inherits = TRUE)) {
    frame <- frame[embedding %in% active_embeddings]
  }
  frame[is.finite(get(column))]
}

pretty_token <- function(value) {
  value <- gsub('_', ' ', value, fixed = TRUE)
  tools::toTitleCase(value)
}

# ------------------
# Embedding metadata
# ------------------

meta <- safe_fread(file.path(revision_dir, 'embed_meta.csv'))
if (nrow(meta) == 0) {
  stop('Embedding metadata is required.')
}
setnames(meta, names(meta)[1:4], c('embedding', 'algorithm', 'input', 'dims'))
meta[, algorithm := tolower(algorithm)]
meta[, algorithm := fifelse(algorithm == 'skip-gram/cbow', 'skip-gram', algorithm)]
meta[, algorithm := fifelse(algorithm == 'matrix factorization', 'matrix_fact', algorithm)]
meta[, input := fifelse(input == 'gene expression (single cell)', 'exp_sc', input)]
meta[, input := fifelse(input == 'gene expression (bulk)', 'exp_bulk', input)]
meta[, input := fifelse(input == 'biomedical literature', 'literature', input)]
meta[, input := fifelse(input == 'amino acid sequence', 'amino_acid', input)]
meta[, input := fifelse(input == 'nucleotide sequence', 'nucleotide', input)]
meta[
  input %in% c(
    'mutation profile, biomedical literature, PPI',
    'Multimodal',
    'Multimodal (non-text)'
  ),
  input := 'multi'
]
meta[grepl('+', embedding, fixed = TRUE), input := 'concat_emb']
if (figure_variant == 'without_concat') {
  meta <- meta[!grepl('+', embedding, fixed = TRUE)]
}
active_embeddings <- unique(meta$embedding)
message('Active embeddings: ', length(active_embeddings))

category_colors <- c(
  amino_acid = '#f6d374',
  exp_bulk = '#6d1615',
  exp_sc = '#d2526b',
  literature = '#4287af',
  multi = '#1a3a4b',
  PPI = '#61d2a3',
  nucleotide = '#e67e22',
  concat_emb = '#8b8b8b',
  unknown = '#777777'
)
category_labels <- c(
  amino_acid = 'Amino acid',
  exp_bulk = 'Bulk expression',
  exp_sc = 'Single-cell expression',
  literature = 'Literature',
  multi = 'Multi',
  PPI = 'PPI',
  nucleotide = 'DNA sequence',
  concat_emb = 'Fusion',
  unknown = 'Unknown'
)

attach_meta <- function(frame) {
  if (nrow(frame) == 0) {
    return(frame)
  }
  output <- merge(frame, meta, by = 'embedding', all = FALSE)
  output[is.na(input), input := 'unknown']
  output[, input_label := factor(
    unname(category_labels[input]),
    levels = unname(category_labels)
  )]
  output
}

category_scale <- function() {
  scale_color_manual(
    values = setNames(category_colors, unname(category_labels[names(category_colors)])),
    drop = TRUE,
    name = 'Input'
  )
}

paper_theme <- function() {
  theme_classic(base_size = 9) +
    theme(
      strip.background = element_blank(),
      strip.text = element_text(face = 'bold'),
      axis.text.x = element_text(angle = 35, hjust = 1),
      legend.position = 'top'
    )
}

plot_modality_distribution <- function(
  frame,
  value_column,
  title,
  y_label,
  filename,
  facets = NULL,
  shape_column = NULL,
  y_limits = NULL,
  width = 9.5,
  height = 3.6
) {
  frame <- finite_rows(copy(frame), value_column)
  frame <- attach_meta(frame)
  if (nrow(frame) == 0) {
    warning('No finite data for ', filename, call. = FALSE)
    return(invisible(NULL))
  }
  frame[, plot_value := get(value_column)]
  frame[, input_label := reorder(input_label, -plot_value, FUN = mean)]

  mapping <- aes(x = input_label, y = plot_value, color = input_label)
  if (!is.null(shape_column)) {
    mapping$shape <- as.name(shape_column)
  }
  plot <- ggplot(frame, mapping) +
    geom_jitter(width = 0.20, height = 0, size = 1.15, alpha = 0.65) +
    stat_summary(
      aes(group = input_label),
      fun = mean,
      geom = 'crossbar',
      color = 'black',
      width = 0.5,
      linewidth = 0.4
    ) +
    category_scale() +
    paper_theme() +
    labs(x = '', y = y_label, title = title)
  if (!is.null(shape_column)) {
    plot <- plot + scale_shape_manual(
      values = c(concat = 16, product = 17, sum = 15),
      labels = operation_labels,
      name = 'Operation'
    )
  }
  if (!is.null(facets)) {
    plot <- plot + facet_wrap(as.formula(paste('~', facets)), scales = 'free_x')
  }
  if (!is.null(y_limits)) {
    plot <- plot + coord_cartesian(ylim = y_limits)
  }
  save_plot(plot, filename, width, height)
}

plot_value_heatmap <- function(
  frame,
  value_column,
  title,
  legend_title,
  filename,
  width = 9,
  height = 7,
  limits = NULL
) {
  frame <- finite_rows(copy(frame), value_column)
  if (nrow(frame) == 0) {
    warning('No finite data for ', filename, call. = FALSE)
    return(invisible(NULL))
  }
  frame[, plot_value := get(value_column)]
  frame[, embedding := factor(
    embedding,
    levels = frame[, .(score = mean(plot_value, na.rm = TRUE)), by = embedding][
      order(score), embedding
    ]
  )]
  frame[, unit := factor(
    unit,
    levels = frame[, .(score = mean(plot_value, na.rm = TRUE)), by = unit][
      order(-score), unit
    ]
  )]
  plot <- ggplot(frame, aes(x = unit, y = embedding, fill = plot_value)) +
    geom_tile(color = 'white', linewidth = 0.1) +
    scale_fill_viridis_c(
      name = legend_title,
      option = 'viridis',
      direction = 1,
      limits = limits,
      oob = scales::squish
    ) +
    theme_minimal(base_size = 8) +
    labs(x = '', y = '', title = title) +
    theme(
      axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 5.5),
      axis.text.y = element_text(size = 5.5),
      panel.grid = element_blank(),
      plot.title = element_text(face = 'bold')
    )
  save_plot(plot, filename, width, height)
}

plot_summary_heatmap <- function(
  frame,
  value_column,
  task_column,
  title,
  legend_title,
  filename,
  limits = NULL,
  operation_by_embedding = NULL
) {
  frame <- finite_rows(copy(frame), value_column)
  if (nrow(frame) == 0) {
    warning('No finite data for ', filename, call. = FALSE)
    return(invisible(NULL))
  }
  summary <- frame[, .(value = mean(get(value_column), na.rm = TRUE)),
                   by = c('embedding', task_column)]
  setnames(summary, task_column, 'metric')
  ranking <- summary[, .(overall = mean(value, na.rm = TRUE)), by = embedding][order(-overall)]
  ranking[, rank := seq_len(.N)]
  ranking <- merge(ranking, meta[, .(embedding, input)], by = 'embedding', all.x = TRUE)
  ranking[is.na(input), input := 'unknown']
  ranking[, color := unname(category_colors[input])]
  setorder(ranking, rank)
  ranking[, embedding := factor(embedding, levels = rev(as.character(embedding)))]
  summary[, embedding := factor(embedding, levels = levels(ranking$embedding))]

  rank_tiles <- ranking[, .(embedding, metric = 'rank', rank, color)]
  plot <- ggplot() +
    geom_tile(data = rank_tiles, aes(x = metric, y = embedding, fill = color)) +
    scale_fill_identity() +
    geom_text(
      data = rank_tiles,
      aes(x = metric, y = embedding, label = rank),
      color = 'white',
      size = 2
    )

  if (!is.null(operation_by_embedding) && nrow(operation_by_embedding) > 0) {
    operations <- merge(
      ranking[, .(embedding)],
      operation_by_embedding,
      by = 'embedding',
      all.x = TRUE
    )
    operations[, metric := 'operation']
    operations[, operation := factor(operation, levels = names(operation_labels))]
    plot <- plot +
      ggnewscale::new_scale_fill() +
      geom_tile(data = operations, aes(x = metric, y = embedding, fill = operation)) +
      scale_fill_brewer(
        palette = 'Dark2',
        labels = operation_labels,
        name = 'Operation',
        na.value = 'grey85'
      ) +
      geom_text(
        data = operations,
        aes(
          x = metric,
          y = embedding,
          label = fifelse(
            operation == 'concat', '&',
            fifelse(operation == 'sum', '+', fifelse(operation == 'product', '*', ''))
          )
        ),
        color = 'white',
        size = 2.5
      )
  }

  plot <- plot +
    ggnewscale::new_scale_fill() +
    geom_tile(data = summary, aes(x = metric, y = embedding, fill = value)) +
    scale_fill_viridis_c(
      name = legend_title,
      option = 'magma',
      begin = 0.2,
      end = 1,
      limits = limits,
      oob = scales::squish
    ) +
    theme_classic(base_size = 8) +
    scale_x_discrete(position = 'top') +
    labs(x = '', y = '', title = title) +
    theme(
      axis.text.x = element_text(angle = 90, hjust = 0),
      panel.grid = element_blank(),
      axis.ticks = element_blank(),
      axis.line = element_blank(),
      plot.title = element_text(face = 'bold')
    )
  save_plot(plot, filename, 6.5, max(5.5, 0.14 * nrow(ranking) + 1.5))
}

# ---------------------------------
# Figure 2: single-gene performance
# ---------------------------------

read_single_auroc <- function() {
  frame <- generated_metric('single_gene', 'AUROC')
  if (!is.null(frame)) {
    return(frame[, .(embedding, task, scope, model = classifier, term = unit, AUC = score)])
  }
  models <- c(svm = '', random_forest = '_random_forest', multilabel_mlp = '_multilabel_mlp')
  rows <- list()
  index <- 1
  for (task in names(single_task_labels)) {
    for (scope in names(scope_labels)) {
      scope_suffix <- ifelse(scope == 'all_genes', '_full', '')
      for (model in names(models)) {
        filename <- sprintf(
          'single_gene_%s%s_AUROC%s.tsv', task, models[[model]], scope_suffix
        )
        path <- file.path(revision_dir, 'single_gene', task, 'auroc', 'details', filename)
        frame <- safe_fread(path)
        if (nrow(frame) == 0 || !'embedding' %in% names(frame)) {
          next
        }
        frame <- melt(
          frame,
          id.vars = 'embedding',
          variable.name = 'term',
          value.name = 'AUC',
          variable.factor = FALSE
        )
        frame[, `:=`(task = task, scope = scope, model = model)]
        frame[, AUC := as.numeric(AUC)]
        rows[[index]] <- frame
        index <- index + 1
      }
    }
  }
  rbindlist(rows, fill = TRUE)
}

read_single_long_metric <- function(metric_dir, filename) {
  frame <- generated_metric('single_gene', 'adjusted_AUPRC')
  if (!is.null(frame) && metric_dir == 'adjusted_auprc_log2') {
    return(frame[, .(
      embedding, task, scope, model = classifier, task_term = unit,
      AUPRC_adjusted_log2 = score
    )])
  }
  rows <- list()
  for (task in names(single_task_labels)) {
    frame <- safe_fread(file.path(
      revision_dir, 'single_gene', task, metric_dir, 'details', filename
    ))
    if (nrow(frame) > 0) {
      rows[[task]] <- frame
    }
  }
  rbindlist(rows, fill = TRUE, use.names = TRUE)
}

single_auc <- read_single_auroc()
single_adjusted <- read_single_long_metric(
  'adjusted_auprc_log2', 'adjusted_auprc_by_term.tsv'
)
if (nrow(single_adjusted) > 0) {
  setnames(single_adjusted, 'task_term', 'term', skip_absent = TRUE)
}

for (scope in names(scope_labels)) {
  scope_value <- scope
  for (task in names(single_task_labels)) {
    task_value <- task
    auc_panel <- single_auc[scope == scope_value & task == task_value]
    if (nrow(auc_panel) > 0) {
      auc_panel[, model_label := factor(
        unname(model_labels[model]),
        levels = unname(model_labels[c('svm', 'random_forest', 'multilabel_mlp')])
      )]
      plot_modality_distribution(
        auc_panel,
        'AUC',
        paste(single_task_labels[[task]], '|', scope_labels[[scope]]),
        'AUROC',
        sprintf('single_%s_auroc_%s.pdf', task, scope),
        facets = 'model_label',
        y_limits = c(0, 1)
      )
    }

    adjusted_panel <- single_adjusted[scope == scope_value & task == task_value]
    if (nrow(adjusted_panel) > 0) {
      adjusted_panel[, model_label := factor(
        unname(model_labels[model]),
        levels = unname(model_labels[c('svm', 'random_forest', 'multilabel_mlp')])
      )]
      plot_modality_distribution(
        adjusted_panel,
        'AUPRC_adjusted_log2',
        paste(single_task_labels[[task]], '|', scope_labels[[scope]]),
        expression(log[2](AUPRC / prior)),
        sprintf('single_%s_adjusted_auprc_%s.pdf', task, scope),
        facets = 'model_label'
      )
    }
  }
}

# Original-style per-term heatmaps, extended to every model and scope.
for (scope in names(scope_labels)) {
  scope_value <- scope
  for (task in names(single_task_labels)) {
    task_value <- task
    for (model in c('svm', 'random_forest', 'multilabel_mlp')) {
      model_value <- model
      panel <- single_auc[
        scope == scope_value & task == task_value & model == model_value
      ]
      if (nrow(panel) == 0) {
        next
      }
      panel[, unit := term]
      plot_value_heatmap(
        panel,
        'AUC',
        paste(single_task_labels[[task]], '|', model_labels[[model]], '|', scope_labels[[scope]]),
        'AUROC',
        sprintf('single_%s_%s_auroc_heatmap_%s.pdf', task, model, scope),
        limits = c(0.5, 1)
      )
    }
  }
}

# Summary heatmaps retain the rank strip used by the original paper.
single_auc[, task_label := factor(
  unname(single_task_labels[task]), levels = unname(single_task_labels)
)]
single_adjusted[, task_label := factor(
  unname(single_task_labels[task]), levels = unname(single_task_labels)
)]
for (scope in names(scope_labels)) {
  scope_value <- scope
  for (model in c('svm', 'random_forest', 'multilabel_mlp')) {
    model_value <- model
    plot_summary_heatmap(
      single_auc[scope == scope_value & model == model_value],
      'AUC',
      'task_label',
      paste('Single-gene AUROC |', model_labels[[model]], '|', scope_labels[[scope]]),
      'AUROC',
      sprintf('single_summary_auroc_%s_%s.pdf', model, scope),
      limits = c(0.5, 1)
    )
    plot_summary_heatmap(
      single_adjusted[scope == scope_value & model == model_value],
      'AUPRC_adjusted_log2',
      'task_label',
      paste('Single-gene adjusted AUPRC |', model_labels[[model]], '|', scope_labels[[scope]]),
      expression(log[2](AUPRC / prior)),
      sprintf('single_summary_adjusted_auprc_%s_%s.pdf', model, scope)
    )
  }
}

# Study-stratified evaluation for GO and DOID.
single_study_rows <- list()
for (task in c('go', 'omim')) {
  frame <- safe_fread(file.path(
    revision_dir, 'single_gene', task, 'study_stratification', 'details',
    'study_stratification_details.tsv'
  ))
  if (nrow(frame) > 0) {
    frame[, task := task]
    single_study_rows[[task]] <- frame
  }
}
single_study <- rbindlist(single_study_rows, fill = TRUE)
if (nrow(single_study) > 0) {
  single_study <- single_study[status == 'ok']
  single_study[, stratum := factor(
    study_stratum,
    levels = c('relative_understudied', 'relative_middle', 'relative_well_studied'),
    labels = c('Understudied', 'Middle', 'Well-studied')
  )]
  single_study[, task_label := factor(unname(single_task_labels[task]))]
  single_study[, model_label := factor(unname(model_labels[model]))]
  single_study[, adjusted_log2 := log2(AUPRC / AUPRC_baseline)]
  for (scope in names(scope_labels)) {
    scope_value <- scope
    panel <- single_study[scope == scope_value]
    for (metric in c('AUC', 'adjusted_log2')) {
      metric_panel <- finite_rows(panel, metric)
      if (nrow(metric_panel) == 0) {
        next
      }
      metric_panel[, plot_value := get(metric)]
      plot <- ggplot(metric_panel, aes(x = stratum, y = plot_value, color = stratum)) +
        geom_jitter(width = 0.18, height = 0, size = 0.9, alpha = 0.35) +
        stat_summary(fun = mean, geom = 'crossbar', color = 'black', width = 0.5) +
        facet_grid(task_label ~ model_label) +
        scale_color_brewer(palette = 'Dark2', name = 'Study stratum') +
        paper_theme() +
        labs(
          x = '',
          y = if (metric == 'AUC') 'AUROC' else expression(log[2](AUPRC / prior)),
          title = paste('Single-gene study stratification |', scope_labels[[scope]])
        )
      if (metric == 'AUC') {
        plot <- plot + coord_cartesian(ylim = c(0, 1))
      }
      save_plot(plot, sprintf('single_study_%s_%s.pdf', metric, scope), 10.5, 6)
    }
  }
}

# --------------------------------
# Figure 3: gene-pair performance
# --------------------------------

read_pair_auroc <- function() {
  frame <- generated_metric('gene_pair', 'AUROC')
  if (!is.null(frame)) {
    return(frame[, .(
      embedding, task, scope, operation, model = classifier, fold = unit, AUC = score
    )])
  }
  models <- c(svm = '', random_forest = '_random_forest', mlp = '_mlp')
  rows <- list()
  index <- 1
  for (task in names(pair_task_labels)) {
    for (scope in names(scope_labels)) {
      scope_suffix <- ifelse(scope == 'all_genes', '_full', '')
      for (operation in names(operation_labels)) {
        for (model in names(models)) {
          filename <- sprintf(
            'paired_gene_%s_%s%s_outerloop_AUC%s.tsv',
            task, operation, models[[model]], scope_suffix
          )
          path <- file.path(revision_dir, 'gene_pair', task, 'auroc', 'summary', filename)
          frame <- safe_fread(path)
          if (nrow(frame) == 0 || !'embedding' %in% names(frame)) {
            next
          }
          value_columns <- setdiff(names(frame), c('embedding', 'outer_AUC_average'))
          frame <- melt(
            frame,
            id.vars = 'embedding',
            measure.vars = value_columns,
            variable.name = 'fold',
            value.name = 'AUC',
            variable.factor = FALSE
          )
          frame[, `:=`(
            task = task,
            scope = scope,
            operation = operation,
            model = model,
            AUC = as.numeric(AUC)
          )]
          rows[[index]] <- frame
          index <- index + 1
        }
      }
    }
  }
  rbindlist(rows, fill = TRUE)
}

read_pair_long_metric <- function(metric_dir, filename) {
  frame <- generated_metric('gene_pair', 'adjusted_AUPRC')
  if (!is.null(frame) && metric_dir == 'adjusted_auprc_log2') {
    return(frame[, .(
      embedding, task, scope, operation, model = classifier,
      outer_AUPRC_adjusted_log2 = score
    )])
  }
  rows <- list()
  for (task in names(pair_task_labels)) {
    frame <- safe_fread(file.path(
      revision_dir, 'gene_pair', task, metric_dir, 'details', filename
    ))
    if (nrow(frame) > 0) {
      rows[[task]] <- frame
    }
  }
  rbindlist(rows, fill = TRUE, use.names = TRUE)
}

pair_auc <- read_pair_auroc()
pair_adjusted <- read_pair_long_metric(
  'adjusted_auprc_log2', 'adjusted_auprc_by_outer_fold.tsv'
)

pair_auc_avg <- pair_auc[, .(AUC = mean(AUC, na.rm = TRUE)),
                         by = .(embedding, task, scope, model, operation)]
pair_adjusted_avg <- pair_adjusted[, .(
  AUPRC_adjusted_log2 = mean(outer_AUPRC_adjusted_log2, na.rm = TRUE)
), by = .(embedding, task, scope, model, operation)]

for (scope in names(scope_labels)) {
  scope_value <- scope
  for (task in names(pair_task_labels)) {
    task_value <- task
    for (metric_name in c('AUC', 'AUPRC_adjusted_log2')) {
      panel <- if (metric_name == 'AUC') {
        pair_auc_avg[scope == scope_value & task == task_value]
      } else {
        pair_adjusted_avg[scope == scope_value & task == task_value]
      }
      if (nrow(panel) == 0) {
        next
      }
      panel[, model_label := factor(
        unname(model_labels[model]),
        levels = unname(model_labels[c('svm', 'random_forest', 'mlp')])
      )]
      plot_modality_distribution(
        panel,
        metric_name,
        paste(pair_task_labels[[task]], '|', scope_labels[[scope]]),
        if (metric_name == 'AUC') 'AUROC' else expression(log[2](AUPRC / prior)),
        sprintf('pair_%s_%s_%s.pdf', task, tolower(metric_name), scope),
        facets = 'model_label',
        shape_column = 'operation',
        y_limits = if (metric_name == 'AUC') c(0, 1) else NULL,
        width = 10,
        height = 3.8
      )
    }
  }
}

# Select one operation per embedding, as in the original summary heatmap.
pair_best_operation <- function(frame, value_column, scope_value, model_value) {
  candidates <- finite_rows(
    frame[scope == scope_value & model == model_value],
    value_column
  )
  if (nrow(candidates) == 0) {
    return(list(scores = data.table(), operations = data.table()))
  }
  operation_rank <- candidates[, .(
    operation_score = mean(get(value_column), na.rm = TRUE)
  ), by = .(embedding, operation)][order(embedding, -operation_score)]
  chosen <- operation_rank[, .SD[1], by = embedding][, .(embedding, operation)]
  scores <- merge(candidates, chosen, by = c('embedding', 'operation'))
  list(scores = scores, operations = chosen)
}

pair_auc_avg[, task_label := factor(
  unname(pair_task_labels[task]), levels = unname(pair_task_labels)
)]
pair_adjusted_avg[, task_label := factor(
  unname(pair_task_labels[task]), levels = unname(pair_task_labels)
)]
for (scope in names(scope_labels)) {
  for (model in c('svm', 'random_forest', 'mlp')) {
    selected <- pair_best_operation(pair_auc_avg, 'AUC', scope, model)
    plot_summary_heatmap(
      selected$scores,
      'AUC',
      'task_label',
      paste('Gene-pair AUROC |', model_labels[[model]], '|', scope_labels[[scope]]),
      'AUROC',
      sprintf('pair_summary_auroc_%s_%s.pdf', model, scope),
      limits = c(0.5, 1),
      operation_by_embedding = selected$operations
    )

    selected <- pair_best_operation(
      pair_adjusted_avg, 'AUPRC_adjusted_log2', scope, model
    )
    plot_summary_heatmap(
      selected$scores,
      'AUPRC_adjusted_log2',
      'task_label',
      paste('Gene-pair adjusted AUPRC |', model_labels[[model]], '|', scope_labels[[scope]]),
      expression(log[2](AUPRC / prior)),
      sprintf('pair_summary_adjusted_auprc_%s_%s.pdf', model, scope),
      operation_by_embedding = selected$operations
    )
  }
}

# Algorithm and operation comparison, retaining the old supplementary layout.
pair_algorithm <- attach_meta(pair_auc_avg)
if (nrow(pair_algorithm) > 0) {
  pair_algorithm[, model_label := unname(model_labels[model])]
  plot <- ggplot(
    pair_algorithm,
    aes(x = algorithm, y = AUC, fill = operation)
  ) +
    geom_boxplot(outlier.size = 0.5) +
    facet_grid(scope ~ model_label) +
    scale_fill_brewer(palette = 'Dark2', labels = operation_labels, name = 'Operation') +
    paper_theme() +
    coord_cartesian(ylim = c(0, 1)) +
    labs(x = '', y = 'AUROC', title = 'Gene-pair algorithm and operation')
  save_plot(plot, 'pair_algorithm_operation.pdf', 11, 6)
}

# Study strata for human pair tasks.
pair_study_rows <- list()
for (task in c('sl', 'ng', 'tf')) {
  frame <- safe_fread(file.path(
    revision_dir, 'gene_pair', task, 'study_stratification', 'details',
    'study_stratification_details.tsv'
  ))
  if (nrow(frame) > 0) {
    frame[, task := task]
    pair_study_rows[[task]] <- frame
  }
}
pair_study <- rbindlist(pair_study_rows, fill = TRUE)
if (nrow(pair_study) > 0) {
  pair_study <- pair_study[status == 'ok']
  pair_study[, stratum := factor(
    subset,
    levels = c('relative_understudied', 'relative_middle', 'relative_well_studied'),
    labels = c('Understudied', 'Middle', 'Well-studied')
  )]
  pair_study[, task_label := factor(
    unname(pair_task_labels[task]),
    levels = unname(pair_task_labels[c('sl', 'ng', 'tf')])
  )]
  pair_study[, model_label := factor(unname(model_labels[model]))]
  pair_study[, adjusted_log2 := log2(AUPRC / AUPRC_baseline)]
  for (scope in names(scope_labels)) {
    scope_value <- scope
    panel <- pair_study[scope == scope_value]
    for (metric in c('AUC', 'adjusted_log2')) {
      metric_panel <- finite_rows(panel, metric)
      if (nrow(metric_panel) == 0) {
        next
      }
      metric_panel[, plot_value := get(metric)]
      plot <- ggplot(
        metric_panel,
        aes(x = stratum, y = plot_value, color = operation, shape = operation)
      ) +
        geom_jitter(width = 0.18, height = 0, size = 0.85, alpha = 0.35) +
        stat_summary(
          aes(group = stratum),
          fun = mean,
          geom = 'crossbar',
          color = 'black',
          width = 0.45
        ) +
        facet_grid(task_label ~ model_label) +
        scale_color_brewer(palette = 'Dark2', labels = operation_labels, name = 'Operation') +
        scale_shape_manual(values = c(concat = 16, product = 17, sum = 15), name = 'Operation') +
        paper_theme() +
        labs(
          x = '',
          y = if (metric == 'AUC') 'AUROC' else expression(log[2](AUPRC / prior)),
          title = paste('Gene-pair study stratification |', scope_labels[[scope]])
        )
      if (metric == 'AUC') {
        plot <- plot + coord_cartesian(ylim = c(0, 1))
      }
      save_plot(plot, sprintf('pair_study_%s_%s.pdf', metric, scope), 11, 8)
    }
  }
}

# Pombe homology strata: ortholog identity and identity to outer training genes.
pombe_homology <- safe_fread(file.path(
  revision_dir, 'gene_pair', 'pombe_ng', 'homology_stratification', 'details',
  'homology_stratification_details.tsv'
))
if (nrow(pombe_homology) > 0) {
  pombe_homology <- pombe_homology[status == 'ok']
  pombe_homology[, homology_level := factor(
    subset,
    levels = c('low_homology', 'medium_homology', 'high_homology'),
    labels = c('Low', 'Medium', 'High')
  )]
  pombe_homology[, homology_definition := factor(
    stratification,
    levels = c('ortholog_homology', 'training_homology'),
    labels = c('Pombe-human ortholog identity', 'Maximum identity to outer training genes')
  )]
  pombe_homology[, model_label := unname(model_labels[model])]
  pombe_homology[, adjusted_log2 := log2(AUPRC / AUPRC_baseline)]
  for (scope in names(scope_labels)) {
    scope_value <- scope
    for (metric in c('AUC', 'adjusted_log2')) {
      panel <- finite_rows(pombe_homology[scope == scope_value], metric)
      if (nrow(panel) == 0) {
        next
      }
      panel[, plot_value := get(metric)]
      plot <- ggplot(
        panel,
        aes(x = homology_level, y = plot_value, color = operation, shape = operation)
      ) +
        geom_jitter(width = 0.18, height = 0, size = 0.9, alpha = 0.4) +
        stat_summary(
          aes(group = homology_level),
          fun = mean,
          geom = 'crossbar',
          color = 'black',
          width = 0.5
        ) +
        facet_grid(homology_definition ~ model_label) +
        scale_color_brewer(palette = 'Dark2', labels = operation_labels, name = 'Operation') +
        scale_shape_manual(values = c(concat = 16, product = 17, sum = 15), name = 'Operation') +
        paper_theme() +
        labs(
          x = '',
          y = if (metric == 'AUC') 'AUROC' else expression(log[2](AUPRC / prior)),
          title = paste('S. pombe homology stratification |', scope_labels[[scope]])
        )
      if (metric == 'AUC') {
        plot <- plot + coord_cartesian(ylim = c(0, 1))
      }
      save_plot(plot, sprintf('pombe_homology_%s_%s.pdf', metric, scope), 11, 6.5)
    }
  }
}

# ------------------------------------
# Figure 4: gene-set matching results
# ------------------------------------

read_gene_set_details <- function(metric_dir, filename) {
  metric_name <- ifelse(metric_dir == 'normalized_rank', 'normalized_rank_score', 'AUROC')
  frame <- generated_metric('gene_set', metric_name)
  if (!is.null(frame)) {
    frame <- copy(frame)
    frame[, `:=`(dataset = task, embedding_scope = scope)]
    setnames(frame, 'score', metric_name)
    return(frame)
  }
  rows <- list()
  for (task in c('kegg_go', 'bto_doid', 'go_temporal')) {
    frame <- safe_fread(file.path(
      revision_dir, 'gene_set', task, metric_dir, 'details', filename
    ))
    if (nrow(frame) > 0) {
      frame[, dataset := task]
      rows[[task]] <- frame
    }
  }
  rbindlist(rows, fill = TRUE, use.names = TRUE)
}

gene_set_rank <- read_gene_set_details('normalized_rank', 'matched_pair_ranks.tsv')
gene_set_auroc <- read_gene_set_details('auroc', 'term_auroc.tsv')
gene_set_rank[status == 'below_distinct_min_size', normalized_rank_score := 0]
gene_set_rank <- gene_set_rank[
  status %in% c('ok', 'below_distinct_min_size') & is.finite(normalized_rank_score)
]
gene_set_auroc <- gene_set_auroc[status == 'ok' & is.finite(AUROC)]

gene_set_task_labels <- c(
  kegg_go = 'KEGG-GO',
  bto_doid = 'BTO-DOID',
  go_temporal = 'GO temporal'
)

for (scope in names(scope_labels)) {
  for (task in names(gene_set_task_labels)) {
    rank_panel <- gene_set_rank[
      embedding_scope == scope & dataset == task
    ]
    if (nrow(rank_panel) > 0) {
      rank_panel[, panel := factor(
        paste(method, pretty_token(mode), sep = ' | '),
        levels = c(
          'ANDES | No Overlap', 'ANDES | Overlap',
          'cos_sim | No Overlap', 'cos_sim | Overlap'
        )
      )]
      plot_modality_distribution(
        rank_panel,
        'normalized_rank_score',
        paste(gene_set_task_labels[[task]], '|', scope_labels[[scope]]),
        'Normalized rank score',
        sprintf('gene_set_%s_normalized_rank_%s.pdf', task, scope),
        facets = 'panel',
        y_limits = c(0, 1),
        width = 11,
        height = 4
      )
    }

    auroc_panel <- gene_set_auroc[
      embedding_scope == scope & dataset == task
    ]
    if (nrow(auroc_panel) > 0) {
      auroc_panel[, panel := factor(
        paste(method, pretty_token(mode), sep = ' | '),
        levels = c(
          'ANDES | No Overlap', 'ANDES | Overlap',
          'cos_sim | No Overlap', 'cos_sim | Overlap'
        )
      )]
      plot_modality_distribution(
        auroc_panel,
        'AUROC',
        paste(gene_set_task_labels[[task]], '|', scope_labels[[scope]]),
        'Term AUROC',
        sprintf('gene_set_%s_auroc_%s.pdf', task, scope),
        facets = 'panel',
        y_limits = c(0, 1),
        width = 11,
        height = 4
      )
    }
  }
}

# Temporal matching heatmaps mirror the old generalization heatmap.
for (scope in names(scope_labels)) {
  for (method_value in c('ANDES', 'cos_sim')) {
    for (mode_value in c('no_overlap', 'overlap')) {
      panel <- gene_set_rank[
        dataset == 'go_temporal' &
          embedding_scope == scope &
          method == method_value &
          mode == mode_value
      ]
      if (nrow(panel) == 0) {
        next
      }
      panel[, unit := term1]
      plot_value_heatmap(
        panel,
        'normalized_rank_score',
        paste(
          'GO temporal |', method_value, '|', pretty_token(mode_value), '|',
          scope_labels[[scope]]
        ),
        'Normalized rank',
        sprintf(
          'gene_set_go_temporal_heatmap_%s_%s_%s.pdf',
          tolower(method_value), mode_value, scope
        ),
        width = 9,
        height = 7,
        limits = c(0, 1)
      )
    }
  }
}

# Summary heatmaps for each matching method, mode, and embedding scope.
gene_set_rank[, task_label := factor(
  unname(gene_set_task_labels[dataset]), levels = unname(gene_set_task_labels)
)]
gene_set_auroc[, task_label := factor(
  unname(gene_set_task_labels[dataset]), levels = unname(gene_set_task_labels)
)]
for (scope in names(scope_labels)) {
  for (method_value in c('ANDES', 'cos_sim')) {
    for (mode_value in c('no_overlap', 'overlap')) {
      suffix <- sprintf('%s_%s_%s', tolower(method_value), mode_value, scope)
      title_suffix <- paste(
        method_value, '|', pretty_token(mode_value), '|', scope_labels[[scope]]
      )
      plot_summary_heatmap(
        gene_set_rank[
          embedding_scope == scope & method == method_value & mode == mode_value
        ],
        'normalized_rank_score',
        'task_label',
        paste('Gene-set normalized rank |', title_suffix),
        'Normalized rank',
        paste0('gene_set_summary_normalized_rank_', suffix, '.pdf'),
        limits = c(0, 1)
      )
      plot_summary_heatmap(
        gene_set_auroc[
          embedding_scope == scope & method == method_value & mode == mode_value
        ],
        'AUROC',
        'task_label',
        paste('Gene-set term AUROC |', title_suffix),
        'AUROC',
        paste0('gene_set_summary_auroc_', suffix, '.pdf'),
        limits = c(0.5, 1)
      )
    }
  }
}

# ------------------------------
# Figure 5: CCA and gene overlap
# ------------------------------

cca <- safe_fread(file.path(revision_dir, 'cca_pca10.tsv'))
if (nrow(cca) > 1) {
  method_column <- names(cca)[1]
  matrix_values <- as.matrix(cca[, -1, with = FALSE])
  row.names(matrix_values) <- cca[[method_column]]
  active <- intersect(active_embeddings, intersect(rownames(matrix_values), colnames(matrix_values)))
  matrix_values <- matrix_values[active, active, drop = FALSE]
  row_order <- hclust(dist(matrix_values))$order
  column_order <- hclust(dist(t(matrix_values)))$order
  matrix_ordered <- matrix_values[row_order, column_order, drop = FALSE]
  cca_long <- as.data.table(as.table(matrix_ordered))
  setnames(cca_long, c('method1', 'method2', 'cca'))
  cca_long[, method1 := factor(method1, levels = rownames(matrix_ordered))]
  cca_long[, method2 := factor(method2, levels = colnames(matrix_ordered))]

  base_heat <- ggplot(cca_long, aes(x = method2, y = method1, fill = cca)) +
    geom_tile(color = 'white') +
    scale_fill_gradient2(
      low = 'blue', high = 'red', mid = 'white', midpoint = 0,
      limits = c(-1, 1), space = 'Lab', name = 'CCA'
    ) +
    theme_minimal(base_size = 7) +
    coord_equal() +
    labs(x = '', y = '') +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))

  annotation <- unique(meta[, .(embedding, input, algorithm)])
  annotation <- annotation[embedding %in% colnames(matrix_ordered)]
  annotation[, embedding := factor(embedding, levels = colnames(matrix_ordered))]
  annotation[, color := unname(category_colors[input])]
  input_strip <- ggplot(annotation, aes(x = embedding, y = 1, fill = color)) +
    geom_tile() + scale_fill_identity() + theme_void()
  algorithm_strip <- ggplot(annotation, aes(x = embedding, y = 1, fill = algorithm)) +
    geom_tile() + scale_fill_brewer(palette = 'Dark2') + theme_void()
  combined <- (input_strip / algorithm_strip) / base_heat +
    plot_layout(heights = c(0.15, 0.15, 4))
  save_plot(combined, 'cca_heatmap.pdf', 10, 10)
}

jaccard <- safe_fread(file.path(revision_dir, 'jaccard_genes.tsv'))
if (nrow(jaccard) > 1) {
  method_column <- names(jaccard)[1]
  matrix_values <- as.matrix(jaccard[, -1, with = FALSE])
  row.names(matrix_values) <- jaccard[[method_column]]
  active <- intersect(active_embeddings, intersect(rownames(matrix_values), colnames(matrix_values)))
  matrix_values <- matrix_values[active, active, drop = FALSE]
  row_order <- hclust(dist(matrix_values))$order
  column_order <- hclust(dist(t(matrix_values)))$order
  matrix_ordered <- matrix_values[row_order, column_order, drop = FALSE]
  jaccard_long <- as.data.table(as.table(matrix_ordered))
  setnames(jaccard_long, c('method1', 'method2', 'jaccard'))
  jaccard_long[, method1 := factor(method1, levels = rownames(matrix_ordered))]
  jaccard_long[, method2 := factor(method2, levels = colnames(matrix_ordered))]

  base_heat <- ggplot(jaccard_long, aes(x = method2, y = method1, fill = jaccard)) +
    geom_tile(color = 'white') +
    scale_fill_viridis(option = 'C', direction = -1, limits = c(0, 1), name = 'Jaccard') +
    theme_minimal(base_size = 7) +
    coord_equal() +
    labs(x = '', y = '') +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))

  sizes <- meta[, .(embedding, dims)]
  sizes[, n_genes := as.integer(sub('^\\((\\d+),.*', '\\1', dims))]
  sizes <- sizes[embedding %in% colnames(matrix_ordered)]
  sizes[, embedding := factor(embedding, levels = colnames(matrix_ordered))]
  count_strip <- ggplot(sizes, aes(x = embedding, y = 1, fill = n_genes)) +
    geom_tile(color = 'white') +
    scale_fill_viridis(option = 'G', direction = -1, name = 'N genes') +
    theme_void()
  combined <- count_strip / base_heat + plot_layout(heights = c(0.2, 4))
  save_plot(combined, 'jaccard_heatmap.pdf', 10, 10)
}

# -------------------------
# Runtime supporting plots
# -------------------------

single_time <- safe_fread(file.path(revision_dir, 'timing', 'single_gene_timing.tsv'))
pair_time <- safe_fread(file.path(revision_dir, 'timing', 'gene_pair_timing.tsv'))
gene_set_time <- safe_fread(file.path(revision_dir, 'timing', 'gene_set_timing.tsv'))
time_rows <- list()
if (nrow(single_time) > 0) {
  single_time[, seconds := training_time_seconds]
  time_rows[['Single gene']] <- single_time[, .(
    seconds = sum(seconds, na.rm = TRUE)
  ), by = .(embedding, scope, model)][, benchmark := 'Single gene']
}
if (nrow(pair_time) > 0) {
  pair_time[, seconds := inner_time]
  time_rows[['Gene pair']] <- pair_time[, .(
    seconds = sum(seconds, na.rm = TRUE)
  ), by = .(embedding, scope, model)][, benchmark := 'Gene pair']
}
if (nrow(gene_set_time) > 0) {
  time_rows[['Gene set']] <- gene_set_time[, .(
    seconds = sum(runtime_seconds, na.rm = TRUE)
  ), by = .(embedding, scope = embedding_scope, model = method)][, benchmark := 'Gene set']
}
timing <- rbindlist(time_rows, fill = TRUE)
timing <- attach_meta(timing)
if (nrow(timing) > 0) {
  timing <- timing[is.finite(seconds) & seconds > 0]
  plot <- ggplot(
    timing,
    aes(x = reorder(input_label, -seconds, FUN = mean), y = seconds, color = input_label)
  ) +
    geom_jitter(width = 0.2, height = 0, size = 1.2, alpha = 0.65) +
    stat_summary(
      aes(group = input_label),
      fun = mean,
      geom = 'crossbar',
      color = 'black',
      width = 0.5
    ) +
    scale_y_log10() +
    category_scale() +
    facet_grid(benchmark ~ scope, scales = 'free_x') +
    paper_theme() +
    labs(x = '', y = 'Training or gene-set scoring time (seconds, log scale)', title = 'Benchmark runtime')
  save_plot(plot, 'benchmark_runtime.pdf', 9.5, 7)
}

# ---------------------------------------------------
# Performance-correlation summary, analogous to Fig. 5
# ---------------------------------------------------

embedding_correlations <- function(frame, value_column, unit_columns, analysis) {
  frame <- finite_rows(copy(frame), value_column)
  if (nrow(frame) == 0) {
    return(data.table())
  }
  frame[, unit_id := do.call(paste, c(.SD, sep = '|')), .SDcols = unit_columns]
  wide <- dcast(
    frame,
    unit_id ~ embedding,
    value.var = value_column,
    fun.aggregate = mean,
    na.rm = TRUE,
    fill = NA_real_
  )
  if (nrow(wide) < 3 || ncol(wide) < 3) {
    return(data.table())
  }
  matrix_values <- as.matrix(wide[, -1, with = FALSE])
  correlation <- suppressWarnings(cor(
    matrix_values,
    method = 'spearman',
    use = 'pairwise.complete.obs'
  ))
  output <- as.data.table(as.table(correlation))
  setnames(output, c('embedding1', 'embedding2', 'correlation'))
  output[, analysis := analysis]
  output
}

correlations <- rbindlist(list(
  embedding_correlations(
    single_auc,
    'AUC',
    c('task', 'scope', 'model', 'term'),
    'Single gene'
  ),
  embedding_correlations(
    pair_auc,
    'AUC',
    c('task', 'scope', 'model', 'operation', 'fold'),
    'Gene pair'
  ),
  embedding_correlations(
    gene_set_rank,
    'normalized_rank_score',
    c('dataset', 'method', 'mode', 'embedding_scope', 'term1', 'term2'),
    'Gene set'
  )
), fill = TRUE)

if (nrow(cca) > 1) {
  method_column <- names(cca)[1]
  cca_matrix <- as.matrix(cca[, -1, with = FALSE])
  row.names(cca_matrix) <- cca[[method_column]]
  active <- intersect(active_embeddings, intersect(rownames(cca_matrix), colnames(cca_matrix)))
  cca_matrix <- cca_matrix[active, active, drop = FALSE]
  cca_pairs <- as.data.table(as.table(cca_matrix))
  setnames(cca_pairs, c('embedding1', 'embedding2', 'correlation'))
  cca_pairs[, analysis := 'CCA']
  correlations <- rbind(correlations, cca_pairs, fill = TRUE)
}

if (nrow(correlations) > 0) {
  correlations <- correlations[
    as.character(embedding1) < as.character(embedding2) & is.finite(correlation)
  ]
  meta_input <- meta[, .(embedding, input)]
  correlations <- merge(
    correlations,
    meta_input,
    by.x = 'embedding1',
    by.y = 'embedding',
    all.x = TRUE
  )
  setnames(correlations, 'input', 'input1')
  correlations <- merge(
    correlations,
    meta_input,
    by.x = 'embedding2',
    by.y = 'embedding',
    all.x = TRUE
  )
  setnames(correlations, 'input', 'input2')
  correlations[, pair_class := fifelse(input1 == input2, 'Same modality', 'Cross modality')]
  correlations[, modality_pair := paste(pmin(input1, input2), pmax(input1, input2), sep = ' - ')]
  broad <- correlations[, .(
    median_correlation = median(correlation, na.rm = TRUE)
  ), by = .(analysis, pair_type = pair_class)]
  detailed <- correlations[, .(
    median_correlation = median(correlation, na.rm = TRUE)
  ), by = .(analysis, pair_type = modality_pair)]
  correlation_summary <- rbind(broad, detailed)
  plot <- ggplot(
    correlation_summary,
    aes(x = pair_type, y = analysis, fill = median_correlation)
  ) +
    geom_tile(color = 'white') +
    scale_fill_gradient2(
      low = 'blue', high = 'red', mid = 'white', midpoint = 0,
      limits = c(-1, 1), name = 'Median correlation'
    ) +
    theme_classic(base_size = 8) +
    labs(x = '', y = '', title = 'Embedding similarity and performance correlation') +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
  save_plot(plot, 'performance_correlation_summary.pdf', 8, 5.5)
}

message('All available revision plots completed.')
