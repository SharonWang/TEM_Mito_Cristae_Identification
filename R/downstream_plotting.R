# Downstream TEM analysis and plotting. Source this file without attaching packages.
# Study palettes are kept here so the R workflow is distributed as one source file.

#' Default TEM group palette
#' @return Named vector of hex colors in the supplied group order.
tem_group_palette <- function() {
    c(WT_DN = "#AFC8DF", WT_DP = "#507CA8",
      Trem2KO_DN = "#E6B4B9", Trem2KO_DP = "#B95C73")
}

#' PCA loading direction palette
#' @return Named vector of positive and negative loading colors.
tem_loading_palette <- function() c(Positive = "#D87A91", Negative = "#69A9A4")

#' Default mitochondrial identifier columns
#' @return Character vector in identifier selection order.
tem_mito_id_columns <- function() c("mito_id", "Mito_ID", "instance_id", "Mito_Label", "label")

#' Require data columns
#' @param x Data frame to validate.
#' @param columns Character vector of required columns.
#' @param label Input name for diagnostic messages.
#' @return Invisibly returns x or stops on missing columns.
.require_columns <- function(x, columns, label = "Data") {
    missing <- setdiff(columns, names(x))
    if (length(missing)) stop(label, " is missing: ", paste(missing, collapse = ", "), call. = FALSE)
    invisible(x)
}

#' Common theme for TEM plots
#' @param base_size Base text size in points.
#' @param show_legend Whether to show the legend on the right.
#' @return ggplot2 theme.
theme_cell <- function(base_size = 12, show_legend = FALSE) {
    ggplot2::theme_classic(base_size = base_size) +
        ggplot2::theme(
            plot.title = ggplot2::element_text(face = "bold", size = base_size + 2),
            plot.subtitle = ggplot2::element_text(size = base_size),
            axis.title = ggplot2::element_text(color = "#333333"),
            axis.text = ggplot2::element_text(color = "#333333"),
            strip.background = ggplot2::element_blank(),
            strip.text = ggplot2::element_text(face = "bold"),
            legend.position = if (show_legend) "right" else "none"
        )
}

#' Theme for PCA and embedding plots
#' @param base_size Base text size in points.
#' @return ggplot2 theme with a right-hand legend.
theme_pca <- function(base_size = 12) theme_cell(base_size, show_legend = TRUE)

#' Manual fill scale for sample groups
#' @param ... Additional arguments to ggplot2::scale_fill_manual.
#' @param colors Named group colors.
#' @param group_levels Display order, defaulting to the palette order.
#' @return ggplot2 fill scale that retains unused factor levels.
scale_group_fill <- function(..., colors = tem_group_palette(), group_levels = names(colors)) {
    ggplot2::scale_fill_manual(values = colors, breaks = group_levels, drop = FALSE, ...)
}

#' Manual color scale for sample groups
#' @param ... Additional arguments to ggplot2::scale_color_manual.
#' @param colors Named group colors.
#' @param group_levels Display order, defaulting to the palette order.
#' @return ggplot2 color scale that retains unused factor levels.
scale_group_color <- function(..., colors = tem_group_palette(), group_levels = names(colors)) {
    ggplot2::scale_color_manual(values = colors, breaks = group_levels, drop = FALSE, ...)
}

#' Save a plot with a white background
#' @param p Plot object to save.
#' @param filename Filename including extension, relative to outdir unless outdir is NULL.
#' @param outdir Output folder, or NULL when filename is a complete path.
#' @param width,height Figure dimensions in inches.
#' @param dpi Raster resolution in dots per inch.
#' @return Invisibly returns the output path. Creates parent directories.
save_plot <- function(p, filename, outdir = NULL, width = 5, height = 4, dpi = 300) {
    path <- if (is.null(outdir)) filename else file.path(outdir, filename)
    dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
    ggplot2::ggsave(path, p, width = width, height = height, units = "in", dpi = dpi, bg = "white")
    invisible(path)
}

#' Get extension-free image keys
#' @param x Character-like filenames or Windows/POSIX paths.
#' @return Image basenames without known TIFF, PNG, or JPEG extensions.
normalize_image <- function(x) {
    sub("\\.(tif|tiff|png|jpg|jpeg)$", "", basename(chartr("\\", "/", as.character(x))),
        ignore.case = TRUE)
}

#' Coerce a measurement vector to numeric
#' @param x Numeric, character, or factor values.
#' @return Numeric vector with failed conversions as NA and no coercion warnings.
as_num <- function(x) {
    if (is.numeric(x)) return(as.numeric(x))
    suppressWarnings(as.numeric(as.character(x)))
}

#' Validate complete and unique join keys
#' @param x Data frame.
#' @param keys Required key columns.
#' @param label Dataset name in errors.
#' @return Invisibly returns x or stops if keys are missing, blank, or duplicated.
check_unique <- function(x, keys, label = "Data") {
    .require_columns(x, keys, label)
    if (anyNA(x[keys]) || any(vapply(x[keys], function(v) any(!nzchar(trimws(as.character(v)))), logical(1)))) {
        stop(label, ": missing join keys.", call. = FALSE)
    }
    if (anyDuplicated(x[keys])) stop(label, ": duplicate keys (", paste(keys, collapse = ", "), ").", call. = FALSE)
    invisible(x)
}

#' Normalize biological sample identifiers
#' @param x Character-like mouse IDs.
#' @return Trimmed character vector with sentinel IDs converted to NA.
normalize_mouse_id <- function(x) {
    x <- trimws(as.character(x))
    x[tolower(x) %in% c("", "na", "nan", "null", "none", "unknown")] <- NA_character_
    x
}

#' Normalize mouse IDs using the shared rules
#' @inheritParams normalize_mouse_id
#' @return Trimmed character vector with placeholder values set to NA.
clean_mouse_id <- function(x) normalize_mouse_id(x)

#' Extract a nominal magnification token
#' @param x Character image keys.
#' @param magnifications Numeric magnifications to recognize.
#' @return Magnifications with a multiplication sign, or NA.
get_magnification <- function(x, magnifications = c(4300, 5300)) {
    pattern <- paste0("(?<![0-9])(", paste(magnifications, collapse = "|"), ")(?![0-9])")
    token <- stringr::str_extract(as.character(x), pattern)
    ifelse(is.na(token), NA_character_, paste0(token, "\u00d7"))
}

#' Find a file in ordered study directories
#' @param filename Basename to look up.
#' @param directories Character vector of directories in search order.
#' @return Absolute path to the first match or NA_character_.
find_input_file <- function(filename, directories = ".") {
    candidates <- file.path(directories, filename)
    found <- candidates[file.exists(candidates) & !dir.exists(candidates)]
    if (length(found)) normalizePath(found[[1L]]) else NA_character_
}

#' Read group-level mitochondrial measurements
#' @param group Study group label.
#' @param mito_files Named vector or list of CSV paths, keyed by group.
#' @param id_candidates Accepted mitochondrial ID column names in priority order.
#' @param magnifications Numeric magnifications to retain, or NULL for all.
#' @return Tibble with source columns and normalized Group, image_key and mito_id_key.
read_mito_data <- function(group, mito_files, id_candidates = tem_mito_id_columns(),
                           magnifications = 13500) {
    if (!group %in% names(mito_files)) stop("No measurement CSV for ", group, call. = FALSE)
    file <- mito_files[[group]]
    if (is.null(file) || !file.exists(file)) stop("No measurement CSV for ", group, call. = FALSE)
    # Read keys as strings to preserve IDs such as "0001".
    fields <- names(readr::read_csv(file, n_max = 0, show_col_types = FALSE))
    id <- intersect(id_candidates, fields)
    if (!"image" %in% fields || !length(id)) stop("Missing image or mito ID column: ", group, call. = FALSE)
    type_list <- setNames(rep(list(readr::col_character()), 2L), c("image", id[[1L]]))
    x <- readr::read_csv(file, col_types = do.call(readr::cols, type_list), show_col_types = FALSE)
    x$Group <- rep(group, nrow(x))
    x$image_key <- normalize_image(x$image)
    x$mito_id_key <- trimws(x[[id[[1L]]]])
    if (!is.null(magnifications)) x <- x[!is.na(get_magnification(x$image_key, magnifications)), ]
    check_unique(x, c("Group", "image_key", "mito_id_key"), group)
    x
}

#' Read low-magnification mitochondrial areas
#' @inheritParams read_mito_data
#' @param area_candidates Accepted pixel-area column names in priority order.
#' @return Tibble with normalized IDs, Magnification, mito_area_px, and optional mito_pixel_nm.
read_mito_9 <- function(group, mito_files, id_candidates = tem_mito_id_columns(),
                        magnifications = c(4300, 5300),
                        area_candidates = c("Mito_Area", "mito_area_px", "area_px")) {
    x <- read_mito_data(group, mito_files, id_candidates, magnifications)
    area <- intersect(area_candidates, names(x))
    if (!length(area)) stop("Missing mitochondrial pixel area for ", group, call. = FALSE)
    x$Magnification <- get_magnification(x$image_key, magnifications)
    x$mito_area_px <- as_num(x[[area[[1L]]]])
    x$mito_pixel_nm <- get_num(x, "pixel_size_nm")
    x
}

#' Read one group's optional pixel calibration map
#' @param group Study group label.
#' @param data_dir Directory containing group pixel-size CSVs.
#' @param file Calibration CSV path with image and pixel_size_nm columns.
#' @return Tibble with Group, image_key, and map_pixel_size_nm. A missing file gives zero rows.
read_pixel_map <- function(group, data_dir = ".", file = file.path(data_dir, paste0(group, "_pixel_sizes.csv"))) {
    if (is.na(file) || !file.exists(file)) return(tibble::tibble(
        Group = character(), image_key = character(), map_pixel_size_nm = numeric()))
    x <- readr::read_csv(file, show_col_types = FALSE)
    .require_columns(x, c("image", "pixel_size_nm"), file)
    result <- tibble::tibble(Group = rep(group, nrow(x)), image_key = normalize_image(x$image),
                             map_pixel_size_nm = as_num(x$pixel_size_nm))
    check_unique(result, c("Group", "image_key"), file)
    if (any(invalid_range(result$map_pixel_size_nm, lower = .Machine$double.xmin))) {
        stop("Pixel sizes must be positive and finite: ", file, call. = FALSE)
    }
    result
}

#' Find and read a calibration map for low magnification
#' @param group Study group label.
#' @param directories Calibration search folders in priority order.
#' @return Tibble with Group, image_key, and map_pixel_nm.
read_pixel_map_9 <- function(group, directories = ".") {
    x <- read_pixel_map(group, file = find_input_file(paste0(group, "_pixel_sizes.csv"), directories))
    names(x)[names(x) == "map_pixel_size_nm"] <- "map_pixel_nm"
    x
}

#' Look up an optional numeric column
#' @param df Data frame.
#' @param col Column name.
#' @return Numeric values or a row-aligned vector of NA.
get_num <- function(df, col) {
    if (col %in% names(df)) as_num(df[[col]]) else rep(NA_real_, nrow(df))
}

#' Fill missing physical measurements from pixel measurements
#' @param df Data frame of measures.
#' @param target Destination column.
#' @param source Pixel-unit column.
#' @param factor Scalar or row-aligned conversion factor.
#' @return Data frame with original present target values taking precedence.
fill_physical <- function(df, target, source, factor) {
    df[[target]] <- get_num(df, target)
    if (source %in% names(df)) df[[target]] <- dplyr::coalesce(df[[target]], get_num(df, source) * factor)
    df
}

#' Flag invalid observed numeric values
#' @param x Numeric vector.
#' @param lower,upper Inclusive bounds.
#' @return Logical vector. Missing values are not flagged.
invalid_range <- function(x, lower = -Inf, upper = Inf) {
    !is.na(x) & (!is.finite(x) | x < lower | x > upper)
}

#' Flag disagreement between positive measured calibrations
#' @param a,b Numeric scales in nm per pixel.
#' @param tolerance Maximum relative difference using a as the reference, default 1 percent.
#' @return Logical vector. Missing, nonfinite, or nonpositive pairs are not compared.
check_calibration_pair <- function(a, b, tolerance = 0.01) {
    is.finite(a) & is.finite(b) & a > 0 & b > 0 & abs(a - b) / a > tolerance
}

#' Estimate feature skewness for exploratory plotting
#' @param x Numeric values.
#' @return Mean cubed standardized deviation or zero for fewer than ten observations or constant values.
calculate_skewness <- function(x) {
    x <- x[is.finite(x)]
    if (length(x) < 10 || stats::sd(x) == 0) return(0)
    mean(((x - mean(x)) / stats::sd(x))^3)
}

#' Compute pairwise Spearman correlations
#' @param dat Data frame of measurement rows.
#' @param features Character feature columns.
#' @param min_pair_n Minimum pairwise complete observations.
#' @return List with correlation and n_pair matrices. Insufficient or constant pairs are NA.
calculate_spearman <- function(dat, features, min_pair_n = 15) {
    .require_columns(dat, features)
    if (!length(features)) stop("Supply at least one feature.", call. = FALSE)
    x <- as.matrix(data.frame(lapply(dat[, features, drop = FALSE], as_num), check.names = FALSE))
    x[!is.finite(x)] <- NA_real_
    n_pair <- crossprod(1L * !is.na(x))
    correlation <- suppressWarnings(stats::cor(x, method = "spearman", use = "pairwise.complete.obs"))
    correlation[n_pair < min_pair_n] <- NA_real_
    list(correlation = correlation, n_pair = n_pair)
}

#' Save a correlation matrix as CSV
#' @param mat Matrix with feature row names.
#' @param filename Output filename or path.
#' @param outdir Optional output directory.
#' @return Invisibly returns the output path.
save_cor_matrix <- function(mat, filename, outdir = NULL) {
    path <- if (is.null(outdir)) filename else file.path(outdir, filename)
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    readr::write_csv(tibble::rownames_to_column(as.data.frame(mat), var = "feature"), path)
    invisible(path)
}

#' Draw an absolute Spearman heatmap
#' @param cor_mat Square, named correlation matrix with matching axes.
#' @param title Plot title.
#' @param filename Optional PDF filename or path.
#' @param cluster Whether to use average linkage on 1 - abs(rho) for axis order.
#' @param outdir Optional output directory.
#' @param cor_col_fun Optional ComplexHeatmap color mapping function.
#' @return Invisibly returns the ComplexHeatmap object. When filename is supplied, writes one PDF.
plot_correlation_heatmap <- function(cor_mat, title, filename = NULL, cluster = TRUE,
                                     outdir = NULL, cor_col_fun = NULL) {
    if (!requireNamespace("ComplexHeatmap", quietly = TRUE)) stop("Install ComplexHeatmap to draw this heatmap.")
    if (!is.matrix(cor_mat) || !nrow(cor_mat) || nrow(cor_mat) != ncol(cor_mat) ||
        is.null(rownames(cor_mat)) || !identical(rownames(cor_mat), colnames(cor_mat))) {
        stop("cor_mat must have matching feature names on both axes.")
    }
    m <- abs(cor_mat)
    if (cluster && ncol(m) > 2) {
        d <- 1 - m
        d[!is.finite(d)] <- 1
        diag(d) <- 0
        order <- stats::hclust(stats::as.dist(d), method = "average")$order
        m <- m[order, order, drop = FALSE]
    }
    if (is.null(cor_col_fun)) cor_col_fun <- circlize::colorRamp2(c(0, 0.5, 1), c("white", "#AFC8DF", "#507CA8"))
    ht <- ComplexHeatmap::Heatmap(
        m, name = "|Spearman rho|", col = cor_col_fun, na_col = "#E5E5E5",
        cluster_rows = FALSE, cluster_columns = FALSE, column_names_rot = 60,
        row_names_gp = grid::gpar(fontsize = 11), column_names_gp = grid::gpar(fontsize = 11),
        rect_gp = grid::gpar(col = "white", lwd = 0.3), column_title = title,
        heatmap_legend_param = list(at = seq(0, 1, 0.2))
    )
    if (!is.null(filename)) {
        path <- if (is.null(outdir)) filename else file.path(outdir, filename)
        dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
        grDevices::pdf(path, width = max(8, 4 + ncol(m) * 0.3), height = max(7, 3 + nrow(m) * 0.3))
        on.exit(grDevices::dev.off(), add = TRUE)
    }
    ComplexHeatmap::draw(ht)
    invisible(ht)
}

#' Label a measurement feature
#' @param feature Feature name.
#' @param labels Optional named character vector of display labels.
#' @return Label or the feature name with underscores replaced by spaces.
feature_label <- function(feature, labels = NULL) {
    if (feature %in% names(labels)) unname(labels[[feature]]) else gsub("_", " ", feature, fixed = TRUE)
}

#' Plot leading PCA loadings
#' @param loadings Data frame with feature names and numeric PC columns.
#' @param pc Name of the PC column.
#' @param top_n Maximum number of loadings, ranked by magnitude.
#' @return ggplot of signed loadings.
plot_pca_loadings <- function(loadings, pc = "PC1", top_n = 15) {
    .require_columns(loadings, c("feature", pc))
    df <- data.frame(feature = loadings$feature, loading = as_num(loadings[[pc]]))
    df <- df[is.finite(df$loading), , drop = FALSE]
    df <- utils::head(df[order(abs(df$loading), decreasing = TRUE), ], top_n)
    df$direction <- ifelse(df$loading >= 0, "Positive", "Negative")
    ggplot2::ggplot(df, ggplot2::aes(stats::reorder(feature, loading), loading, fill = direction)) +
        ggplot2::geom_col(width = .75) + ggplot2::coord_flip() +
        ggplot2::scale_fill_manual(values = tem_loading_palette()) +
        ggplot2::labs(title = paste(pc, "feature loadings"), x = NULL, y = "PCA loading") +
        theme_cell(base_size = 11) + ggplot2::theme(plot.title = ggplot2::element_text(hjust = .5))
}

#' Map one feature onto a supplied PCA or UMAP embedding
#' @param dat Data frame with the feature and PC1/PC2 or UMAP1/UMAP2.
#' @param feature Measurement column.
#' @param embedding Coordinate type.
#' @param split_group Whether to facet by Group and use equal axes.
#' @param point_size,alpha Point size and opacity.
#' @param clip_quantiles Lower and upper display quantiles for color clipping.
#' @param variance_explained Optional percentage vector for the PCA axes.
#' @param colors Gradient colors in low-to-high order.
#' @param labels Optional named display labels.
#' @param subtitle Optional plot subtitle.
#' @return ggplot; the supplied coordinates and measurement values are not modified.
plot_embedding_feature <- function(dat, feature, embedding = c("PCA", "UMAP"),
                                   split_group = FALSE, point_size = 1.5, alpha = .75,
                                   clip_quantiles = c(.01, .99), variance_explained = NULL,
                                   colors = grDevices::hcl.colors(9L, "Viridis"),
                                   labels = NULL, subtitle = NULL) {
    embedding <- match.arg(embedding)
    axes <- if (embedding == "PCA") c("PC1", "PC2") else c("UMAP1", "UMAP2")
    .require_columns(dat, c(feature, axes, if (split_group) "Group"))
    if (length(clip_quantiles) != 2L || anyNA(clip_quantiles) ||
        any(clip_quantiles < 0 | clip_quantiles > 1) || is.unsorted(clip_quantiles)) {
        stop("clip_quantiles must be two ordered probabilities.")
    }
    dat$plot_value <- as_num(dat[[feature]])
    dat$plot_value[!is.finite(dat$plot_value)] <- NA_real_
    valid <- dat$plot_value[!is.na(dat$plot_value)]
    if (!length(valid)) stop("No finite values for: ", feature)
    limits <- as.numeric(stats::quantile(valid, clip_quantiles))
    if (diff(limits) <= 1e-12) limits <- range(valid)
    if (diff(limits) <= 1e-12) limits <- limits + c(-.5, .5)
    dat <- dat[order(!is.na(dat$plot_value), dat$plot_value, na.last = FALSE), ]
    axis_labels <- axes
    if (embedding == "PCA" && length(variance_explained) >= 2L) {
        axis_labels <- sprintf("%s (%.1f%%)", axes, variance_explained[1:2])
    }
    title <- feature_label(feature, labels)
    p <- ggplot2::ggplot(dat, ggplot2::aes(.data[[axes[1L]]], .data[[axes[2L]]], color = plot_value)) +
        ggplot2::geom_point(size = point_size, alpha = alpha) +
        ggplot2::scale_color_gradientn(colors = colors, limits = limits, oob = scales::squish,
                                       na.value = "#D5D8DB", name = title) +
        ggplot2::labs(title = title, subtitle = subtitle, x = axis_labels[1L], y = axis_labels[2L]) +
        theme_pca(11) + ggplot2::theme(plot.title = ggplot2::element_text(hjust = .5))
    if (split_group) p <- p + ggplot2::facet_wrap(~Group, nrow = 1) + ggplot2::coord_equal()
    p
}

#' Prepare finite measurements for violin plots and summaries
#' @param feature Numeric measurement column to plot.
#' @param mito_data QC-filtered mitochondrial measurements with Group and image_key.
#' @param cristae_data QC-filtered cristae measurements, used for cristae_ features.
#' @param group_levels Optional group order; defaults to the observed order.
#' @return Tibble with Group, image_key, mouse_id, and numeric value. Missing mouse IDs are retained.
prepare_metric_data <- function(feature, mito_data, cristae_data = mito_data, group_levels = NULL) {
    source <- if (startsWith(feature, "cristae_")) cristae_data else mito_data
    .require_columns(source, c("Group", "image_key", feature))
    groups <- as.character(source$Group)
    if (is.null(group_levels)) group_levels <- unique(groups[!is.na(groups)])
    value <- as_num(source[[feature]])
    image <- trimws(as.character(source$image_key))
    mouse <- if ("mouse_id" %in% names(source)) normalize_mouse_id(source$mouse_id) else rep(NA_character_, nrow(source))
    out <- tibble::tibble(Group = factor(groups, levels = group_levels), image_key = image,
                          mouse_id = mouse, value = value)
    out[!is.na(out$Group) & !is.na(out$image_key) & nzchar(out$image_key) & is.finite(out$value), ]
}

#' Summarize measurements per image and per mouse
#' @param df Prepared data from prepare_metric_data.
#' @return List with image and mouse tibbles. Mouse means weight each image equally.
calculate_metric_summaries <- function(df) {
    .require_columns(df, c("Group", "image_key", "mouse_id", "value"))
    image <- df |>
        dplyr::group_by(Group, image_key, mouse_id) |>
        dplyr::summarise(value = mean(value), median_value = stats::median(value),
                         n_mito = dplyr::n(), .groups = "drop")
    mouse <- image |>
        dplyr::filter(!is.na(mouse_id)) |>
        dplyr::group_by(Group, mouse_id) |>
        dplyr::summarise(value = mean(value), n_images = dplyr::n_distinct(image_key),
                         n_mito = sum(n_mito), .groups = "drop")
    list(image = image, mouse = mouse)
}

#' Compare group means per image for one feature
#' @param feature Numeric measurement column.
#' @param group1,group2 Two group labels.
#' @param mito_data,cristae_data QC-filtered input tables for prepare_metric_data.
#' @param min_images_per_group Minimum count of images per group to run the exploratory test.
#' @return One-row tibble with group means, counts, raw p value and test label. The caller controls FDR families.
calculate_metric_stats <- function(feature, group1, group2, mito_data,
                                   cristae_data = mito_data, min_images_per_group = 2L) {
    image <- prepare_metric_data(feature, mito_data, cristae_data) |>
        dplyr::group_by(Group, image_key) |>
        dplyr::summarise(value = mean(value), .groups = "drop")
    x <- image$value[image$Group == group1]
    y <- image$value[image$Group == group2]
    p <- NA_real_
    if (length(x) >= min_images_per_group && length(y) >= min_images_per_group) {
        p <- tryCatch(stats::wilcox.test(x, y, exact = FALSE)$p.value, error = function(e) NA_real_)
    }
    tibble::tibble(feature = feature, category = if (startsWith(feature, "cristae_")) "Cristae" else "Mitochondrial",
                   group1 = group1, group2 = group2, n_images_group1 = length(x), n_images_group2 = length(y),
                   mean_group1 = if (length(x)) mean(x) else NA_real_,
                   mean_group2 = if (length(y)) mean(y) else NA_real_, p_value = p,
                   test_method = if (is.finite(p)) "Exploratory image-level Wilcoxon" else "Not tested")
}

#' Calculate one descriptive mitochondrial-profile Spearman correlation
#' @param df Data frame with paired measurements.
#' @param x_feature,y_feature Feature column names.
#' @param min_n Minimum number of complete pairs.
#' @return One-row tibble with n_mito and rho. Rho is NA if too few pairs or fewer than three distinct values.
calculate_pair_correlation <- function(df, x_feature, y_feature, min_n = 20) {
    .require_columns(df, c(x_feature, y_feature))
    x <- as_num(df[[x_feature]])
    y <- as_num(df[[y_feature]])
    valid <- is.finite(x) & is.finite(y)
    x <- x[valid]
    y <- y[valid]
    n <- length(x)
    rho <- if (n >= min_n && length(unique(x)) >= 3L && length(unique(y)) >= 3L) {
        stats::cor(x, y, method = "spearman")
    } else NA_real_
    tibble::tibble(n_mito = n, rho = rho)
}

#' Assemble one group's mitochondrial-by-cristae correlation matrix
#' @param correlations Table with Group, mito_feature, cristae_feature and rho.
#' @param group Group to select.
#' @param mito_features,cristae_features Feature names in desired axis order.
#' @return Numeric matrix of signed correlations, with missing pairs as NA.
make_cross_correlation_matrix <- function(correlations, group,
                                          mito_features = unique(correlations$mito_feature),
                                          cristae_features = unique(correlations$cristae_feature)) {
    .require_columns(correlations, c("Group", "mito_feature", "cristae_feature", "rho"))
    df <- correlations[!is.na(correlations$Group) & correlations$Group == group, ]
    check_unique(df, c("mito_feature", "cristae_feature"), "Correlations")
    mat <- matrix(NA_real_, length(mito_features), length(cristae_features), dimnames = list(mito_features, cristae_features))
    i <- match(df$mito_feature, mito_features)
    j <- match(df$cristae_feature, cristae_features)
    keep <- !is.na(i) & !is.na(j)
    mat[cbind(i[keep], j[keep])] <- as_num(df$rho[keep])
    mat
}

#' Compare per-mouse correlation coefficients for a feature pair
#' @param mito_feature,cristae_feature Feature names.
#' @param group1,group2 Two group labels.
#' @param mouse_correlations Table with feature pair, Group, mouse_id and rho_mouse.
#' @param paired_design Whether to match mice by ID across the two groups.
#' @param complete_mouse_metadata Whether the study metadata supports mouse-level inference.
#' @param min_mice_per_group Minimum mice per test arm or minimum matched pairs.
#' @return One-row tibble with sample counts, group medians, median difference and raw p value.
compare_mouse_correlations <- function(mito_feature, cristae_feature, group1, group2,
                                       mouse_correlations, paired_design = FALSE,
                                       complete_mouse_metadata = TRUE, min_mice_per_group = 2L) {
    .require_columns(mouse_correlations, c("mito_feature", "cristae_feature", "Group", "mouse_id", "rho_mouse"))
    df <- mouse_correlations |>
        dplyr::filter(.data$mito_feature == .env$mito_feature,
                      .data$cristae_feature == .env$cristae_feature, Group %in% c(group1, group2)) |>
        dplyr::mutate(mouse_id = normalize_mouse_id(mouse_id), rho_mouse = as_num(rho_mouse))
    complete_mouse_metadata <- complete_mouse_metadata && !anyNA(df$mouse_id)
    df <- df[!is.na(df$mouse_id) & is.finite(df$rho_mouse), ]
    check_unique(df, c("Group", "mouse_id"), "Mouse correlations")
    x <- df[df$Group == group1, ]
    y <- df[df$Group == group2, ]
    p <- NA_real_
    method <- "Not tested"
    shared <- intersect(x$mouse_id, y$mouse_id)
    if (complete_mouse_metadata && paired_design && length(shared) >= min_mice_per_group) {
        p <- stats::wilcox.test(x$rho_mouse[match(shared, x$mouse_id)],
                               y$rho_mouse[match(shared, y$mouse_id)], paired = TRUE, exact = FALSE)$p.value
        method <- "Paired mouse-level Wilcoxon"
    } else if (complete_mouse_metadata && !paired_design && !length(shared) &&
               min(nrow(x), nrow(y)) >= min_mice_per_group) {
        p <- stats::wilcox.test(x$rho_mouse, y$rho_mouse, exact = FALSE)$p.value
        method <- "Unpaired mouse-level Wilcoxon"
    }
    tibble::tibble(mito_feature = mito_feature, cristae_feature = cristae_feature, group1 = group1, group2 = group2,
                   n_mice_group1 = nrow(x), n_mice_group2 = nrow(y),
                   median_rho_group1 = if (nrow(x)) stats::median(x$rho_mouse) else NA_real_,
                   median_rho_group2 = if (nrow(y)) stats::median(y$rho_mouse) else NA_real_,
                   delta_rho = median_rho_group1 - median_rho_group2,
                   p_value = p, test_method = if (is.finite(p)) method else "Not tested")
}

#' Plot a mitochondrial-cristae feature relationship by group
#' @param mito_feature,cristae_feature Measurement column names.
#' @param data QC-filtered paired measurement table with Group.
#' @param group_correlations Optional table of feature pairs, Group, rho and n_mito for panel annotations.
#' @param point_size,point_alpha Scatter point appearance.
#' @param show_trend Whether to add a descriptive linear trend without an interval.
#' @param colors Named group colors.
#' @param group_levels Group display order.
#' @param labels Optional feature display labels.
#' @param subtitle Optional study subtitle.
#' @return Faceted ggplot, or NULL if no finite observations remain.
plot_mito_cristae_relationship <- function(mito_feature, cristae_feature, data,
                                           group_correlations = NULL, point_size = .8,
                                           point_alpha = .20, show_trend = TRUE,
                                           colors = tem_group_palette(), group_levels = names(colors),
                                           labels = NULL, subtitle = NULL) {
    .require_columns(data, c("Group", mito_feature, cristae_feature))
    df <- data |>
        dplyr::transmute(Group = factor(Group, levels = group_levels),
                         x_value = as_num(.data[[mito_feature]]),
                         y_value = as_num(.data[[cristae_feature]])) |>
        dplyr::filter(!is.na(Group), is.finite(x_value), is.finite(y_value))
    if (!nrow(df)) return(NULL)
    x <- feature_label(mito_feature, labels)
    y <- feature_label(cristae_feature, labels)
    p <- ggplot2::ggplot(df, ggplot2::aes(x_value, y_value, color = Group)) +
        ggplot2::geom_point(size = point_size, alpha = point_alpha) +
        scale_group_color(colors = colors, group_levels = group_levels) +
        ggplot2::facet_wrap(~Group, nrow = 1) +
        ggplot2::labs(title = paste(x, "vs", y), subtitle = subtitle, x = x, y = y) + theme_cell(11)
    if (show_trend) p <- p + ggplot2::geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = .8)
    if (!is.null(group_correlations)) {
        .require_columns(group_correlations, c("mito_feature", "cristae_feature", "Group", "rho", "n_mito"))
        annotation <- group_correlations |>
            dplyr::filter(.data$mito_feature == .env$mito_feature,
                          .data$cristae_feature == .env$cristae_feature, Group %in% group_levels) |>
            dplyr::mutate(Group = factor(Group, levels = group_levels),
                          label = ifelse(is.finite(rho), sprintf("Spearman rho = %+.2f\nn = %d", rho, n_mito),
                                         sprintf("rho unavailable\nn = %d", n_mito)))
        p <- p + ggplot2::geom_text(data = annotation, ggplot2::aes(x = -Inf, y = Inf, label = label),
                                    inherit.aes = FALSE, hjust = -.05, vjust = 1.1, size = 3.2)
    }
    p
}

#' Draw FlowJo-style density contours over PCA scores
#' @param pca_scores Data frame containing the selected PC columns and group_col.
#' @param variance_explained Percent variance vector indexed by PC number.
#' @param pc_x,pc_y Positive 1-based PC indices.
#' @param group_col,group_order Group column and display order.
#' @param colors Named group colors.
#' @param layout Faceted densities or overlaid group contours.
#' @param contour_probs Fractions of KDE probability mass enclosed by the contours.
#' @param contour_linetype,contour_linewidth,contour_alpha,contour_color_facet Contour appearance.
#' @param grid_n KDE grid resolution per axis, at least 50.
#' @param show_points,point_size,point_alpha Whether to show scores and point appearance.
#' @param density_alpha Maximum raster opacity in facet mode.
#' @param show_n Whether to label facets with mitochondrial counts.
#' @param title,subtitle Plot title and optional subtitle.
#' @param legend_position Legend position for overlay layout.
#' @param width,height Saved figure dimensions in inches. NULL width selects a layout default.
#' @param save Optional output filename with extension.
#' @return ggplot; writes a figure when save is supplied.
plot_mito_pca_flowjo <- function(
    pca_scores,
    variance_explained,
    pc_x = 1,
    pc_y = 2,
    group_col = "Group",
    group_order = names(colors),
    colors = tem_group_palette(),
    layout = c("facet", "overlay"),
    contour_probs = c(0.10, 0.25, 0.50, 0.75),
    contour_linetype = "44",
    contour_linewidth = 0.65,
    contour_alpha = 1,
    contour_color_facet = "#303030",
    grid_n = 250,
    show_points = TRUE,
    point_size = 1,
    point_alpha = 0.30,
    density_alpha = 0.85,
    show_n = TRUE,
    title = "Mitochondrial morphology + cristae",
    subtitle = NULL,
    legend_position = "right",
    width = NULL,
    height = 5,
    save = NULL
) {

    if (!requireNamespace("ggplot2", quietly = TRUE)) {
        stop("Package 'ggplot2' is required.")
    }

    if (!requireNamespace("MASS", quietly = TRUE)) {
        stop("Package 'MASS' is required.")
    }

    layout <- match.arg(layout)

    # 1. Validate inputs
    x_col <- paste0("PC", pc_x)
    y_col <- paste0("PC", pc_y)

    required <- c(
        x_col,
        y_col,
        group_col
    )

    missing_cols <- setdiff(
        required,
        colnames(pca_scores)
    )

    if (length(missing_cols)) {
        stop(
            "Missing columns: ",
            paste(missing_cols, collapse = ", ")
        )
    }

    if (
        pc_x == pc_y ||
        min(pc_x, pc_y) < 1 ||
        max(pc_x, pc_y) > length(variance_explained)
    ) {
        stop("Invalid PC selection.")
    }

    if (
        !is.numeric(contour_probs) ||
        !length(contour_probs) ||
        anyNA(contour_probs) ||
        any(!is.finite(contour_probs)) ||
        any(contour_probs <= 0 | contour_probs >= 1)
    ) {
        stop("contour_probs must be between 0 and 1.")
    }

    contour_probs <- sort(unique(contour_probs))

    if (
        length(grid_n) != 1 ||
        !is.finite(grid_n) ||
        grid_n < 50 ||
        grid_n != round(grid_n)
    ) {
        stop("grid_n must be an integer >= 50.")
    }

    alpha_values <- c(
        point_alpha,
        density_alpha,
        contour_alpha
    )

    if (
        any(!is.finite(alpha_values)) ||
        any(alpha_values < 0 | alpha_values > 1)
    ) {
        stop("Alpha values must be between 0 and 1.")
    }

    if (
        !is.numeric(contour_linewidth) ||
        length(contour_linewidth) != 1 ||
        !is.finite(contour_linewidth) ||
        contour_linewidth <= 0
    ) {
        stop("contour_linewidth must be positive.")
    }

    if (
        !length(group_order) ||
        anyNA(group_order) ||
        anyDuplicated(group_order)
    ) {
        stop("group_order must contain unique groups.")
    }

    if (is.null(names(colors))) {

        if (length(colors) < length(group_order)) {
            stop("Not enough group colors provided.")
        }

        names(colors) <- group_order
    }

    if (!all(group_order %in% names(colors))) {
        stop("Missing colors for one or more groups.")
    }

    colors <- colors[group_order]

    # 2. Prepare PCA dataframe
    df <- data.frame(
        PC1 = suppressWarnings(
            as.numeric(pca_scores[[x_col]])
        ),
        PC2 = suppressWarnings(
            as.numeric(pca_scores[[y_col]])
        ),
        Group = as.character(
            pca_scores[[group_col]]
        )
    )

    df <- df[
        is.finite(df$PC1) &
        is.finite(df$PC2) &
        !is.na(df$Group) &
        df$Group %in% group_order,
        ,
        drop = FALSE
    ]

    if (!nrow(df)) {
        stop("No valid PCA observations.")
    }

    df$Group <- factor(
        df$Group,
        levels = group_order
    )

    # 3. Define common axis limits
    x_range <- range(df$PC1)
    y_range <- range(df$PC2)

    x_pad <- max(
        diff(x_range) * 0.12,
        1e-6
    )

    y_pad <- max(
        diff(y_range) * 0.12,
        1e-6
    )

    kde_limits <- c(
        x_range[1] - x_pad,
        x_range[2] + x_pad,
        y_range[1] - y_pad,
        y_range[2] + y_pad
    )

    # 4. Calculate 2D KDE density for each group
    grid_list <- list()
    contour_list <- list()
    outlier_list <- list()

    for (g in group_order) {

        d <- df[
            as.character(df$Group) == g,
            ,
            drop = FALSE
        ]

        if (
            nrow(d) < 10 ||
            !is.finite(sd(d$PC1)) ||
            !is.finite(sd(d$PC2)) ||
            sd(d$PC1) <= 0 ||
            sd(d$PC2) <= 0
        ) {

            warning(
                "Skipping KDE for ", g,
                ": insufficient observations or zero variance."
            )

            next
        }

        # ----------------------------------------------------
        # 4.1. Kernel density estimation
        # ----------------------------------------------------

        kde <- MASS::kde2d(
            x = d$PC1,
            y = d$PC2,
            n = grid_n,
            lims = kde_limits
        )

        # ----------------------------------------------------
        # 4.2. Density thresholds corresponding to
        #      enclosed probability mass
        # ----------------------------------------------------

        z_sorted <- sort(
            as.vector(kde$z),
            decreasing = TRUE
        )

        cumulative_mass <- cumsum(z_sorted) /
            sum(z_sorted)

        thresholds <- vapply(
            contour_probs,
            function(prob) {

                idx <- which(
                    cumulative_mass >= prob
                )[1]

                z_sorted[idx]
            },
            numeric(1)
        )

        # Threshold for largest enclosed region
        outer_threshold <- thresholds[
            which.max(contour_probs)
        ]

        # ----------------------------------------------------
        # 4.3. Density raster
        # ----------------------------------------------------

        grid_df <- expand.grid(
            PC1 = kde$x,
            PC2 = kde$y
        )

        density_values <- as.vector(kde$z)

        grid_df$Group <- g

        grid_df$relative_density <-
            density_values / max(density_values)

        # Outside the outermost contour, no density fill
        grid_df$relative_density[
            density_values < outer_threshold
        ] <- 0

        grid_list[[g]] <- grid_df

        # ----------------------------------------------------
        # 4.4. Extract contour coordinates
        # ----------------------------------------------------

        for (k in seq_along(contour_probs)) {

            lines <- grDevices::contourLines(
                x = kde$x,
                y = kde$y,
                z = kde$z,
                levels = thresholds[k]
            )

            if (!length(lines)) {
                next
            }

            for (j in seq_along(lines)) {

                line <- lines[[j]]

                contour_list[[
                    length(contour_list) + 1
                ]] <- data.frame(
                    PC1 = line$x,
                    PC2 = line$y,

                    Group = g,

                    Coverage = paste0(
                        round(contour_probs[k] * 100),
                        "%"
                    ),

                    contour_id = paste(
                        g,
                        k,
                        j,
                        sep = "_"
                    )
                )
            }
        }

        # ----------------------------------------------------
        # 4.5. Identify profiles outside the outermost
        #      estimated density contour
        # ----------------------------------------------------

        ix <- findInterval(
            d$PC1,
            kde$x
        )

        iy <- findInterval(
            d$PC2,
            kde$y
        )

        ix <- pmax(
            1,
            pmin(length(kde$x), ix)
        )

        iy <- pmax(
            1,
            pmin(length(kde$y), iy)
        )

        local_density <- kde$z[
            cbind(ix, iy)
        ]

        outlier_list[[g]] <- d[
            local_density < outer_threshold,
            ,
            drop = FALSE
        ]
    }

    if (!length(contour_list)) {
        stop(
            "No valid density contours generated. ",
            "Check group sizes and PCA coordinates."
        )
    }

    # 5. Combine estimated densities
    density_df <- do.call(
        rbind,
        grid_list
    )

    contour_df <- do.call(
        rbind,
        contour_list
    )

    outlier_df <- do.call(
        rbind,
        outlier_list
    )

    density_df$Group <- factor(
        density_df$Group,
        levels = group_order
    )

    contour_df$Group <- factor(
        contour_df$Group,
        levels = group_order
    )

    outlier_df$Group <- factor(
        outlier_df$Group,
        levels = group_order
    )

    # 6. Initialize plot
    p <- ggplot2::ggplot()

    # 7. Facet: FlowJo-style filled density
    if (layout == "facet") {

        # ----------------------------------------------------
        # Filled, smoothed density
        # ----------------------------------------------------

        p <- p +
            ggplot2::geom_raster(
                data = density_df,
                mapping = ggplot2::aes(
                    x = PC1,
                    y = PC2,
                    fill = Group,
                    alpha = relative_density
                ),
                interpolate = TRUE,
                show.legend = FALSE
            ) +

            ggplot2::scale_alpha_continuous(
                range = c(0, density_alpha),
                limits = c(0, 1),
                guide = "none"
            )

        # ----------------------------------------------------
        # Dots outside the density contour
        # ----------------------------------------------------

        if (
            show_points &&
            nrow(outlier_df) > 0
        ) {

            p <- p +
                ggplot2::geom_point(
                    data = outlier_df,
                    mapping = ggplot2::aes(
                        x = PC1,
                        y = PC2,
                        color = Group
                    ),
                    size = point_size,
                    alpha = point_alpha,
                    show.legend = FALSE
                )
        }

        # ----------------------------------------------------
        # DASHED contour lines
        # ----------------------------------------------------

        p <- p +
            ggplot2::geom_path(
                data = contour_df,
                mapping = ggplot2::aes(
                    x = PC1,
                    y = PC2,
                    group = contour_id
                ),

                color = contour_color_facet,

                linetype = contour_linetype,
                linewidth = contour_linewidth,
                alpha = contour_alpha,

                # IMPORTANT: butt ends preserve dash gaps
                lineend = "butt",
                linejoin = "round",

                show.legend = FALSE
            ) +

            ggplot2::facet_wrap(
                ~Group,
                nrow = 1
            )

    # 8. Overlay: group-colored dashed contours
    } else {

        # ----------------------------------------------------
        # Individual mitochondrial profiles
        # ----------------------------------------------------

        if (show_points) {

            p <- p +
                ggplot2::geom_point(
                    data = df,
                    mapping = ggplot2::aes(
                        x = PC1,
                        y = PC2,
                        color = Group
                    ),

                    size = point_size,
                    alpha = point_alpha,
                    stroke = 0,

                    show.legend = TRUE
                )
        }

        # ----------------------------------------------------
        # DASHED contour lines
        # ----------------------------------------------------

        p <- p +
            ggplot2::geom_path(
                data = contour_df,
                mapping = ggplot2::aes(
                    x = PC1,
                    y = PC2,
                    color = Group,
                    group = contour_id
                ),

                linetype = contour_linetype,
                linewidth = contour_linewidth,
                alpha = contour_alpha,

                # IMPORTANT: do not use "round"
                lineend = "butt",
                linejoin = "round",

                show.legend = TRUE
            )
    }

    # 9. Mitochondrial counts on facet panels
    if (show_n && layout == "facet") {

        count_df <- as.data.frame(
            table(df$Group)
        )

        colnames(count_df) <- c(
            "Group",
            "n"
        )

        count_df <- count_df[
            count_df$n > 0,
            ,
            drop = FALSE
        ]

        count_df$label <- paste0(
            "n = ",
            count_df$n,
            " mitochondria"
        )

        p <- p +
            ggplot2::geom_text(
                data = count_df,

                mapping = ggplot2::aes(
                    x = -Inf,
                    y = Inf,
                    label = label
                ),

                inherit.aes = FALSE,

                hjust = -0.05,
                vjust = 1.4,

                size = 3,
                color = "#333333"
            )
    }

    if (layout == "facet") {
        p <- p + scale_group_fill(colors = colors, group_levels = group_order)
    }
    if (layout == "overlay" || (show_points && nrow(outlier_df) > 0)) {
        p <- p + scale_group_color(colors = colors, group_levels = group_order,
                                   name = "Population")
    }

    # 11. Axis labels
    p <- p +
        ggplot2::labs(
            x = sprintf(
                "PC%d (%.1f%%)",
                pc_x,
                variance_explained[pc_x]
            ),

            y = sprintf(
                "PC%d (%.1f%%)",
                pc_y,
                variance_explained[pc_y]
            ),

            title = title,
            subtitle = subtitle
        ) +

        ggplot2::coord_cartesian(
            xlim = kde_limits[1:2],
            ylim = kde_limits[3:4],
            expand = FALSE
        )

    # 12. Publication-style theme
    p <- p +
        ggplot2::theme_classic(
            base_size = 11
        ) +

        ggplot2::theme(
            panel.grid = ggplot2::element_blank(),

            axis.line = ggplot2::element_line(
                linewidth = 0.55,
                color = "black"
            ),

            axis.ticks = ggplot2::element_line(
                linewidth = 0.45,
                color = "black"
            ),

            axis.ticks.length = grid::unit(
                2,
                "mm"
            ),

            axis.text = ggplot2::element_text(
                color = "black",
                size = 10
            ),

            axis.title = ggplot2::element_text(
                color = "black",
                size = 11
            ),

            strip.background =
                ggplot2::element_blank(),

            strip.text = ggplot2::element_text(
                face = "bold",
                size = 12
            ),

            panel.spacing = grid::unit(
                7,
                "mm"
            ),

            plot.title = ggplot2::element_text(
                hjust = 0.5,
                face = "bold",
                size = 12,
                color = "black"
            ),

            plot.subtitle = ggplot2::element_text(
                hjust = 0.5,
                size = 10,
                color = "#555555"
            ),

            legend.position = if (
                layout == "facet"
            ) {
                "none"
            } else {
                legend_position
            },

            legend.title = ggplot2::element_text(
                size = 10
            ),

            legend.text = ggplot2::element_text(
                size = 9
            ),

            legend.key = ggplot2::element_blank(),

            legend.background =
                ggplot2::element_blank(),

            plot.margin = ggplot2::margin(
                5.5, 5.5, 5.5, 5.5
            )
        )

    # 13. Save plot
    if (is.null(width)) {
        width <- if (
            layout == "facet"
        ) 9.5 else 5.8
    }

    if (!is.null(save)) {

        dir.create(
            dirname(save),
            recursive = TRUE,
            showWarnings = FALSE
        )

        ggplot2::ggsave(
            filename = save,
            plot = p,
            width = width,
            height = height,
            units = "in",
            dpi = 300,
            bg = "white"
        )
    }

    return(p)
}

#' Plot PCA scores and group-colored loading vectors
#' @param pca prcomp-like object with rotation and sdev.
#' @param pca_scores Data frame with selected PC coordinates and group_col.
#' @param pc_x,pc_y Positive 1-based PC indices.
#' @param group_col,group_order Group column and display order.
#' @param colors Named group colors.
#' @param top_n Maximum number of loading vectors by two-axis magnitude.
#' @param arrow_expand,label_expand Display scale factors for arrows and labels.
#' @param point_size,point_alpha PCA score point size and opacity.
#' @param arrow_linewidth,arrow_label_size Arrow line width and label size.
#' @param title,subtitle Figure title and optional subtitle.
#' @param width,height Optional saved figure dimensions in inches.
#' @param save Optional output filename with extension.
#' @return ggplot. Loading colors use group-centroid alignment as a display aid.
plot_mito_pca_biplot_group_colored <- function(
    pca,
    pca_scores,
    pc_x = 1,
    pc_y = 2,
    group_col = "Group",
    group_order = names(colors),
    colors = tem_group_palette(),
    top_n = 15,
    arrow_expand = 2.0,
    label_expand = 2.3,
    point_size = 1.5,
    point_alpha = 0.45,
    arrow_linewidth = 0.8,
    arrow_label_size = 5,
    title = "PCA biplot",
    subtitle = NULL,
    width = 9,
    height = 7,
    save = NULL
) {

    axes <- paste0("PC", c(pc_x, pc_y))
    .require_columns(pca_scores, c(axes, group_col))
    if (pc_x == pc_y || min(pc_x, pc_y) < 1L || max(pc_x, pc_y) > ncol(pca$rotation) ||
        top_n < 1L) stop("Invalid PCA axes or top_n.")
    keep <- is.finite(pca_scores[[axes[1L]]]) & is.finite(pca_scores[[axes[2L]]]) &
        pca_scores[[group_col]] %in% group_order
    pca_scores <- pca_scores[keep, , drop = FALSE]
    if (!nrow(pca_scores)) stop("No finite PCA scores in the selected groups.")

    # variance explained
    variance_explained <- 100 * pca$sdev^2 / sum(pca$sdev^2)

    # loadings
    loadings_df <- as.data.frame(pca$rotation[, c(pc_x, pc_y), drop = FALSE])
    colnames(loadings_df) <- c("x", "y")
    loadings_df$feature <- rownames(loadings_df)

    # choose top features by vector length in selected PCs
    loadings_df <- loadings_df |>
        dplyr::mutate(loading_norm = sqrt(x^2 + y^2)) |>
        dplyr::arrange(dplyr::desc(loading_norm)) |>
        dplyr::slice_head(n = top_n)

    # For four groups, match loading-vector direction to the
    # closest group-centroid direction (visual aid, not inference).
    group_centers <- pca_scores |>
        dplyr::mutate(Group = as.character(.data[[group_col]])) |>
        dplyr::group_by(Group) |>
        dplyr::summarise(
            cx = mean(.data[[paste0("PC", pc_x)]], na.rm = TRUE),
            cy = mean(.data[[paste0("PC", pc_y)]], na.rm = TRUE),
            .groups = "drop"
        ) |>
        dplyr::filter(Group %in% group_order)

    directional_scores <- tcrossprod(
        as.matrix(loadings_df[, c("x", "y")]),
        as.matrix(group_centers[, c("cx", "cy")])
    )
    loadings_df$loading_group <- group_centers$Group[
        max.col(directional_scores, ties.method = "first")
    ]

    # score ranges for display scaling
    x_range <- range(pca_scores[[paste0("PC", pc_x)]], na.rm = TRUE)
    y_range <- range(pca_scores[[paste0("PC", pc_y)]], na.rm = TRUE)

    score_span_x <- diff(x_range)
    score_span_y <- diff(y_range)

    # scale loadings into score space
    max_loading <- max(sqrt(loadings_df$x^2 + loadings_df$y^2))
    if (!is.finite(max_loading) || max_loading <= 0) stop("No usable PCA loadings.")
    spans <- c(score_span_x, score_span_y)
    if (!any(spans > 0)) stop("PCA scores have zero span.")
    base_scale <- 0.22 * min(spans[spans > 0]) / max_loading

    loadings_df <- loadings_df |>
        dplyr::mutate(
            xend = x * base_scale * arrow_expand,
            yend = y * base_scale * arrow_expand,
            xlab = x * base_scale * label_expand,
            ylab = y * base_scale * label_expand
        )

    p <- ggplot2::ggplot(
        pca_scores,
        ggplot2::aes(
            x = .data[[paste0("PC", pc_x)]],
            y = .data[[paste0("PC", pc_y)]],
            color = .data[[group_col]]
        )
    ) +
        ggplot2::geom_hline(yintercept = 0, color = "#D9D9D9", linewidth = 0.5) +
        ggplot2::geom_vline(xintercept = 0, color = "#D9D9D9", linewidth = 0.5) +
        ggplot2::geom_point(
            size = point_size,
            alpha = point_alpha
        ) +
        ggplot2::geom_segment(
            data = loadings_df,
            ggplot2::aes(
                x = 0, y = 0,
                xend = xend, yend = yend,
                color = loading_group
            ),
            inherit.aes = FALSE,
            arrow = grid::arrow(length = grid::unit(0.18, "cm")),
            linewidth = arrow_linewidth,
            alpha = 0.9
        ) +
        ggrepel::geom_text_repel(
            data = loadings_df,
            ggplot2::aes(
                x = xlab,
                y = ylab,
                label = feature,
                color = loading_group
            ),
            inherit.aes = FALSE,
            size = arrow_label_size,
            fontface = "plain",
            force = 8,
            force_pull = 0.2,
            box.padding = 0.7,
            point.padding = 0.3,
            min.segment.length = 0,
            segment.color = scales::alpha("grey40", 0.6),
            segment.size = 0.35,
            max.overlaps = Inf,
            max.iter = 20000,
            seed = 2026
        ) +
        ggplot2::scale_color_manual(values = colors, breaks = group_order) +
        ggplot2::labs(
            title = title,
            subtitle = subtitle,
            x = sprintf("PC%d (%.1f%%)", pc_x, variance_explained[pc_x]),
            y = sprintf("PC%d (%.1f%%)", pc_y, variance_explained[pc_y]),
            color = "Population"
        ) +
        ggplot2::coord_cartesian(clip = "off") +
        ggplot2::theme_bw(base_size = 13) +
        ggplot2::theme(
            panel.grid = ggplot2::element_blank(),
            plot.title = ggplot2::element_text(hjust = 0.5, face = "bold", size = 16),
            plot.subtitle = ggplot2::element_text(hjust = 0.5, size = 12),
            axis.title = ggplot2::element_text(size = 14),
            axis.text = ggplot2::element_text(size = 12),
            legend.title = ggplot2::element_text(size = 12),
            legend.text = ggplot2::element_text(size = 11),
            plot.margin = ggplot2::margin(12, 40, 12, 12)
        )

    if (!is.null(save)) {
        save_plot(p, save, width = width, height = height)
    }

    return(p)
}

#' Theme for mitochondrial measurement violins
#' @param base_size Base text size in points.
#' @return ggplot2 theme.
theme_metric_violin <- function(base_size = 11) {

    ggplot2::theme_classic(base_size = base_size) +
        ggplot2::theme(
            plot.title = ggplot2::element_text(
                face = "bold",
                size = base_size + 1,
                hjust = 0.5,
                margin = ggplot2::margin(b = 6)
            ),

            axis.title = ggplot2::element_text(
                color = "#333333"
            ),

            axis.text = ggplot2::element_text(
                color = "#333333"
            ),

            axis.text.x = ggplot2::element_text(
                face = "bold",
                size = 11
            ),

            axis.line = ggplot2::element_line(
                linewidth = 0.5
            ),

            legend.position = "none"
        )
}


#' Plot profile measurements and image means with optional comparison brackets
#' @param feature Measurement column.
#' @param mito_data,cristae_data QC-filtered mitochondrial and cristae tables.
#' @param metric_stats Optional table with feature, group1, group2 and p_value or FDR for the annotation mode.
#' @param colors,group_levels Named group palette and display order.
#' @param labels Optional named feature labels.
#' @param point_size,point_alpha Individual profile point size and opacity.
#' @param show_image_means Whether to add per-image means as white points.
#' @param show_stats Whether to display supplied comparison annotations.
#' @param stat_type Use adjusted FDR, raw p, or stars based on FDR.
#' @param stat_gap,stat_text_gap,stat_headroom Vertical annotation offsets as fractions of the data span.
#' @param stat_bracket_width,stat_text_size Bracket line width and text size.
#' @param show_untested Whether to label the plot when no comparison is available.
#' @param start_at_zero Whether nonnegative measurements start the axis at zero.
#' @param title_wrap Maximum title width in characters.
#' @param base_size Theme base size in points.
#' @return ggplot, or NULL if no finite data remain.
plot_metric_violin <- function(
    feature,
    mito_data,
    cristae_data = mito_data,
    metric_stats = NULL,
    colors = tem_group_palette(),
    group_levels = names(colors),
    labels = NULL,
    point_size = 0.8,
    point_alpha = 0.25,
    show_image_means = TRUE,
    show_stats = TRUE,
    stat_type = c("FDR", "p", "stars"),
    stat_gap = 0.07,
    stat_text_gap = 0.035,
    stat_headroom = 0.08,
    stat_bracket_width = 0.5,
    stat_text_size = 3.5,
    show_untested = FALSE,
    start_at_zero = TRUE,
    title_wrap = 30,
    base_size = 11
) {

    stat_type <- match.arg(stat_type)

    # 1. Prepare data
    df <- prepare_metric_data(feature, mito_data, cristae_data, group_levels)

    if (!nrow(df)) {
        return(NULL)
    }

    # Calculate image-level means
    image_df <- df |>
        dplyr::group_by(Group, image_key) |>
        dplyr::summarise(
            value = mean(value),
            n_mito = dplyr::n(),
            .groups = "drop"
        )

    stat_row <- tibble::tibble(group1 = character(), group2 = character(),
                                p_value = numeric(), FDR = numeric())
    if (show_stats && !is.null(metric_stats)) {
        prob_col <- if (stat_type == "p") "p_value" else "FDR"
        .require_columns(metric_stats, c("feature", "group1", "group2", prob_col))
        stat_row <- metric_stats |> dplyr::filter(.data$feature == .env$feature)
    }
    feature_title <- feature_label(feature, labels)

    # 3. Statistical annotations (four planned comparisons)
    # ========================================================

    stat_rows <- stat_row |>
        dplyr::mutate(
            x1 = match(group1, group_levels),
            x2 = match(group2, group_levels),
            stat_value = if (stat_type == "p") p_value else FDR,
            stat_label = if (stat_type == "stars") {
                dplyr::case_when(
                    stat_value < 0.0001 ~ "****",
                    stat_value < 0.001 ~ "***",
                    stat_value < 0.01 ~ "**",
                    stat_value < 0.05 ~ "*",
                    is.finite(stat_value) ~ "ns",
                    TRUE ~ NA_character_
                )
            } else {
                dplyr::if_else(
                    is.finite(stat_value),
                    paste0(if (stat_type == "p") "P" else "FDR", " = ",
                           format.pval(stat_value, digits = 2, eps = 0.001)),
                    NA_character_
                )
            }
        ) |>
        dplyr::filter(is.finite(stat_value), !is.na(x1), !is.na(x2)) |>
        dplyr::arrange(pmax(x1, x2) - pmin(x1, x2), x1, x2)

    has_stat <- show_stats && nrow(stat_rows) > 0

    # 4. Automatically calculate annotation spacing
    all_values <- df$value

    if (show_image_means && nrow(image_df)) {
        all_values <- c(
            all_values,
            image_df$value
        )
    }

    y_max <- max(all_values, na.rm = TRUE)
    y_min_data <- min(all_values, na.rm = TRUE)

    use_zero <- start_at_zero && y_min_data >= 0

    y_min <- if (use_zero) {
        0
    } else {
        y_min_data
    }

    y_span <- y_max - y_min

    if (!is.finite(y_span) || y_span <= 0) {
        y_span <- max(abs(y_max), 1)
    }

    # Keep a 7% data-to-bracket gap and stagger four brackets.
    bracket_tip <- 0.018 * y_span
    if (has_stat) {
        stat_rows <- stat_rows |>
            dplyr::mutate(
                bracket_y = y_max + (stat_gap + (dplyr::row_number() - 1) * 0.14) * y_span,
                label_y = bracket_y + stat_text_gap * y_span
            )
        y_upper <- max(stat_rows$label_y) + stat_headroom * y_span
    } else {
        y_upper <- y_max + 0.06 * y_span
    }

    y_lower <- if (use_zero) {
        0
    } else {
        y_min - 0.05 * y_span
    }

    # 5. Violin plot
    p <- ggplot2::ggplot(
        df,
        ggplot2::aes(
            x = Group,
            y = value,
            fill = Group
        )
    ) +

        ggplot2::geom_violin(
            trim = TRUE,
            width = 0.72,
            alpha = 0.70,
            color = "#505050",
            linewidth = 0.35
        ) +

        ggplot2::geom_boxplot(
            width = 0.15,
            outlier.shape = NA,
            fill = "white",
            color = "#404040",
            linewidth = 0.4
        ) +

        ggplot2::geom_jitter(
            width = 0.10,
            height = 0,
            size = point_size,
            alpha = point_alpha,
            color = "#333333"
        ) +

        ggplot2::scale_fill_manual(
            values = colors,
            breaks = group_levels,
            drop = FALSE
        ) +

        ggplot2::scale_x_discrete(
            limits = group_levels
        ) +

        ggplot2::scale_y_continuous(
            expand = ggplot2::expansion(
                mult = c(0, 0.01)
            )
        ) +

        ggplot2::coord_cartesian(
            ylim = c(y_lower, y_upper),
            clip = "off"
        ) +

        ggplot2::labs(
            title = stringr::str_wrap(
                feature_title,
                width = title_wrap
            ),
            x = NULL,
            y = feature_title
        ) +

        theme_metric_violin(base_size)

    # 6. Image-level means (white circles)
    if (
        show_image_means &&
        nrow(image_df) > 0
    ) {

        p <- p +
            ggplot2::geom_point(
                data = image_df,

                mapping = ggplot2::aes(
                    x = Group,
                    y = value
                ),

                inherit.aes = FALSE,

                position = ggplot2::position_jitter(
                    width = 0.065,
                    height = 0,
                    seed = 2026
                ),

                shape = 21,
                size = 2.8,
                stroke = 0.85,

                fill = "white",
                color = "#202020"
            )
    }

    # Statistical brackets: all planned comparisons, staggered
    if (has_stat) {
        # x1/x2 map the named ASC groups to their axis positions.
        p <- p +
            ggplot2::geom_segment(
                data = stat_rows,
                ggplot2::aes(x = x1, xend = x2, y = bracket_y, yend = bracket_y),
                inherit.aes = FALSE,
                color = "#333333", linewidth = stat_bracket_width
            ) +
            ggplot2::geom_segment(
                data = stat_rows,
                ggplot2::aes(x = x1, xend = x1, y = bracket_y - bracket_tip, yend = bracket_y),
                inherit.aes = FALSE,
                color = "#333333", linewidth = stat_bracket_width
            ) +
            ggplot2::geom_segment(
                data = stat_rows,
                ggplot2::aes(x = x2, xend = x2, y = bracket_y - bracket_tip, yend = bracket_y),
                inherit.aes = FALSE,
                color = "#333333", linewidth = stat_bracket_width
            ) +
            ggplot2::geom_text(
                data = stat_rows,
                ggplot2::aes(x = (x1+x2)/2, y = label_y, label = stat_label),
                inherit.aes = FALSE,
                size = stat_text_size, vjust = 0, fontface = "bold", color = "#333333"
            )
    } else if (show_stats && show_untested) {
        p <- p + ggplot2::annotate("text", x = mean(seq_along(group_levels)), y = y_max + 0.05*y_span,
                          label = "Not tested", size = 3, color = "#888888")
    }

    p <- p + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30, hjust = 1))
    return(p)
}

#' Normalize magnification labels for per-cell plotting
#' @param x Character magnification labels.
#' @param combine_low Whether to pool 4300x and 5300x under one display label.
#' @return Normalized labels with the multiplication sign.
normalize_mag_9 <- function(x, combine_low = TRUE) {
    x <- gsub("[xX]", "\u00d7", as.character(x))
    x <- gsub("\\s+", "", x)

    if (combine_low) x[x %in% c(
        "4300\u00d7", "5300\u00d7", "4300\u00d7/5300\u00d7"
    )] <- "4300\u00d7/5300\u00d7"

    x
}


#' Theme for per-eosinophil violins
#' @param base_size Base text size in points.
#' @return ggplot2 theme.
theme_per_eos <- function(base_size = 11) {

    ggplot2::theme_classic(base_size = base_size) +
        ggplot2::theme(
            plot.title = ggplot2::element_text(
                face = "bold",
                size = base_size + 1,
                hjust = 0.5,
                margin = ggplot2::margin(b = 6)
            ),
            plot.subtitle = ggplot2::element_text(
                size = 9,
                hjust = 0.5
            ),
            axis.title = ggplot2::element_text(
                color = "#333333"
            ),
            axis.text = ggplot2::element_text(
                color = "#333333"
            ),
            axis.text.x = ggplot2::element_text(
                face = "bold",
                size = 11
            ),
            axis.line = ggplot2::element_line(
                linewidth = 0.5
            ),
            legend.position = "none"
        )
}


#' Plot per-eosinophil measurements and optional mouse comparisons
#' @param feature Metric to display.
#' @param magnification Magnification label(s) to include.
#' @param per_eos Long per-cell data with Group, Magnification, metric and value.
#' @param per_mouse Optional per-mouse equivalent with mouse_id and optional n_eosinophils weights.
#' @param colors,group_levels Named group palette and display order.
#' @param labels Optional named measurement labels.
#' @param comparisons Table of group1 and group2 contrasts. Defaults to the four supplied Trem2 contrasts.
#' @param pair_dn_dp Whether to match mice within the default DN/DP group pairs.
#' @param allow_cell_level_test Opt in to exploratory cell-level Wilcoxon tests if mouse IDs are unavailable.
#' @param combine_low Whether to combine 4300x and 5300x labels.
#' @param point_size,point_alpha Individual point size and opacity.
#' @param show_mouse_means Whether to display available mouse means.
#' @param show_stats Whether to annotate tested pairs.
#' @param stat_type Use BH-adjusted FDR, raw p, or stars based on FDR.
#' @param stat_gap,stat_text_gap,stat_headroom Vertical annotation offsets as fractions of the data span.
#' @param show_untested Whether to label the plot when no test is available.
#' @param title_wrap Maximum title width in characters.
#' @param base_size Theme base size in points.
#' @param verbose Whether to print per-magnification group counts.
#' @return ggplot, or NULL when the metric and magnification have no finite rows.
plot_per_eos_violin_9 <- function(
    feature,
    magnification,
    per_eos,
    per_mouse = NULL,
    colors = tem_group_palette(),
    group_levels = names(colors),
    labels = NULL,
    comparisons = tibble::tibble(
        group1 = c("WT_DN", "Trem2KO_DN", "WT_DN", "WT_DP"),
        group2 = c("WT_DP", "Trem2KO_DP", "Trem2KO_DN", "Trem2KO_DP")
    ),
    pair_dn_dp = FALSE,
    allow_cell_level_test = FALSE,
    combine_low = TRUE,
    point_size = 1.0,
    point_alpha = 0.4,
    show_mouse_means = TRUE,
    show_stats = TRUE,
    stat_type = c("FDR", "p", "stars"),
    stat_gap = 0.07,
    stat_text_gap = 0.035,
    stat_headroom = 0.10,
    show_untested = TRUE,
    title_wrap = 28,
    base_size = 11,
    verbose = FALSE
) {

    stat_type <- match.arg(stat_type)
    .require_columns(per_eos, c("Group", "Magnification", "metric", "value"))
    if (is.null(per_mouse)) per_mouse <- per_eos[FALSE, ]
    .require_columns(per_mouse, c("Group", "Magnification", "metric", "value"))
    .require_columns(comparisons, c("group1", "group2"))
    title <- feature_label(feature, labels)

    # 1. Prepare data: support multiple magnifications
    selected_mags <- unique(
        normalize_mag_9(
            unlist(magnification, use.names = FALSE), combine_low
        )
    )

    df <- per_eos |>
        dplyr::mutate(
            MagKey = normalize_mag_9(Magnification, combine_low),
            value = as_num(value),
            Group = factor(
                as.character(Group),
                levels = group_levels
            )
        ) |>
        dplyr::filter(
            .data$metric == .env$feature,
            .data$MagKey %in% .env$selected_mags,
            !is.na(Group),
            is.finite(.data$value)
        )

    if (!nrow(df)) {
        warning("No observations for: ", feature)
        return(NULL)
    }

    if (verbose) {
        cat("\nFeature:", feature, "\n")
        print(
            df |>
                dplyr::count(
                    Magnification,
                    Group,
                    name = "n_cells"
                ),
            n = Inf
        )
    }

    # 2. Mouse-level data
    mouse_df <- per_mouse |>
        dplyr::mutate(
            MagKey = normalize_mag_9(Magnification, combine_low),
            value = as_num(value),
            Group = factor(
                as.character(Group),
                levels = group_levels
            )
        ) |>
        dplyr::filter(
            .data$metric == .env$feature,
            .data$MagKey %in% .env$selected_mags,
            !is.na(Group),
            is.finite(.data$value)
        )

    if ("mouse_id" %in% names(mouse_df)) mouse_df$mouse_id <- normalize_mouse_id(mouse_df$mouse_id)
    has_mouse_ids <- (
        nrow(mouse_df) > 0 &&
        "mouse_id" %in% names(mouse_df) &&
        all(
            !is.na(mouse_df$mouse_id) &
            nzchar(as.character(mouse_df$mouse_id))
        )
    )

    # If the same mouse appears at several magnifications,
    # aggregate to one measurement per mouse per group.
    if (has_mouse_ids) {

        if ("n_eosinophils" %in% names(mouse_df)) {
            mouse_df$weight <- as.numeric(
                mouse_df$n_eosinophils
            )
        } else {
            mouse_df$weight <- 1
        }

        mouse_df <- mouse_df |>
            dplyr::mutate(
                weight = dplyr::if_else(
                    is.finite(weight) & weight > 0,
                    weight, 1
                )
            ) |>
            dplyr::group_by(Group, mouse_id) |>
            dplyr::summarise(
                value = stats::weighted.mean(
                    value, weight, na.rm = TRUE
                ),
                .groups = "drop"
            )
    }

    # Use mouse means for inference when biological
    # replicate identifiers are available.
    # Otherwise use exploratory cell-level observations.
    stat_df <- if (has_mouse_ids) mouse_df else if (allow_cell_level_test) df else df[FALSE, ]

    # ========================================================
    # 3. Recalculate statistics for selected magnifications
    # Four planned comparisons
    # ========================================================

    stat_rows <- if (!nrow(comparisons)) {
        tibble::tibble(group1 = character(), group2 = character(), p_value = numeric(), FDR = numeric())
    } else lapply(seq_len(nrow(comparisons)), function(i) {

        g1 <- comparisons$group1[i]
        g2 <- comparisons$group2[i]

        a <- stat_df |>
            dplyr::filter(as.character(Group) == g1)

        b <- stat_df |>
            dplyr::filter(as.character(Group) == g2)

        # Optional paired DN/DP tests for matched mice.
        paired <- has_mouse_ids &&
            isTRUE(pair_dn_dp) &&
            (
                (g1 == "WT_DN" && g2 == "WT_DP") ||
                (g1 == "Trem2KO_DN" &&
                 g2 == "Trem2KO_DP")
            )

        if (paired) {

            matched <- dplyr::inner_join(
                a |> dplyr::select(mouse_id, x = value),
                b |> dplyr::select(mouse_id, y = value),
                by = "mouse_id"
            )

            x <- matched$x
            y <- matched$y

        } else {

            x <- a$value
            y <- b$value
        }

        p_value <- NA_real_

        overlap <- has_mouse_ids && length(intersect(a$mouse_id, b$mouse_id)) > 0
        if (show_stats && length(x) >= 2 && length(y) >= 2 && (paired || !overlap)) {

            p_value <- tryCatch(
                stats::wilcox.test(
                    x, y,
                    alternative = "two.sided",
                    paired = paired,
                    exact = FALSE
                )$p.value,
                error = function(e) NA_real_
            )
        }

        tibble::tibble(
            group1 = g1,
            group2 = g2,
            p_value = p_value
        )

    }) |>
        dplyr::bind_rows() |>
        dplyr::mutate(
            FDR = stats::p.adjust(p_value, method = "BH")
        )

    # 4. Statistical labels
    stat_rows <- stat_rows |>
        dplyr::mutate(
            x1 = match(group1, group_levels),
            x2 = match(group2, group_levels),

            stat_value = if (stat_type == "p") {
                p_value
            } else {
                FDR
            },

            stat_label = if (stat_type == "stars") {
                dplyr::case_when(
                    stat_value < 0.0001 ~ "****",
                    stat_value < 0.001 ~ "***",
                    stat_value < 0.01 ~ "**",
                    stat_value < 0.05 ~ "*",
                    is.finite(stat_value) ~ "ns",
                    TRUE ~ NA_character_
                )
            } else {
                dplyr::if_else(
                    is.finite(stat_value),
                    paste0(
                        if (stat_type == "p") "P" else "FDR",
                        " = ",
                        format.pval(
                            stat_value,
                            digits = 2,
                            eps = 0.001
                        )
                    ),
                    NA_character_
                )
            }
        ) |>
        dplyr::filter(
            is.finite(stat_value),
            !is.na(x1),
            !is.na(x2)
        ) |>
        dplyr::arrange(
            pmax(x1, x2) - pmin(x1, x2),
            x1, x2
        )

    has_stat <- show_stats && nrow(stat_rows) > 0

    # 5. Calculate annotation position
    y_max <- max(
        df$value,
        if (show_mouse_means && has_mouse_ids) mouse_df$value else -Inf,
        na.rm = TRUE
    )

    y_min <- min(0, df$value, na.rm = TRUE)

    y_span <- y_max - y_min

    if (!is.finite(y_span) || y_span <= 0) {
        y_span <- max(abs(y_max), 1)
    }

    bracket_tip <- 0.018 * y_span

    if (has_stat) {

        stat_rows <- stat_rows |>
            dplyr::mutate(
                bracket_y = y_max +
                    (stat_gap +
                     (dplyr::row_number() - 1) * 0.14) * y_span,

                label_y = bracket_y +
                    stat_text_gap * y_span
            )

        y_upper <- max(stat_rows$label_y) +
            stat_headroom * y_span

    } else {

        y_upper <- y_max + 0.06 * y_span
    }

    # 6. Base violin plot
    p <- ggplot2::ggplot(
        df,
        ggplot2::aes(
            x = Group,
            y = value,
            fill = Group
        )
    ) +

        ggplot2::geom_violin(
            trim = TRUE,
            width = 0.72,
            alpha = 0.70,
            color = "#505050",
            linewidth = 0.35
        ) +

        ggplot2::geom_boxplot(
            width = 0.15,
            outlier.shape = NA,
            fill = "white",
            color = "#404040",
            linewidth = 0.4
        ) +

        ggplot2::geom_jitter(
            width = 0.10,
            height = 0,
            size = point_size,
            alpha = point_alpha,
            color = "#333333"
        ) +

        ggplot2::scale_fill_manual(
            values = colors,
            breaks = group_levels,
            drop = FALSE
        ) +

        ggplot2::scale_x_discrete(
            limits = group_levels
        ) +

        ggplot2::scale_y_continuous(
            expand = ggplot2::expansion(mult = c(0, 0.01))
        ) +

        ggplot2::coord_cartesian(
            ylim = c(y_min, y_upper),
            clip = "off"
        ) +

        ggplot2::labs(
            title = stringr::str_wrap(
                title,
                width = title_wrap
            ),
            x = NULL,
            y = title
        ) +

        theme_per_eos(base_size)

    # 7. Mouse-level means
    if (
        show_mouse_means && has_mouse_ids
    ) {

        p <- p +
            ggplot2::geom_point(
                data = mouse_df,
                mapping = ggplot2::aes(
                    x = Group,
                    y = value
                ),
                inherit.aes = FALSE,
                position = ggplot2::position_jitter(
                    width = 0.065,
                    height = 0,
                    seed = 2026
                ),
                shape = 21,
                size = 2.8,
                stroke = 0.85,
                fill = "white",
                color = "#202020"
            )
    }

    # 8. Statistical brackets
    if (has_stat) {

        p <- p +

            ggplot2::geom_segment(
                data = stat_rows,
                ggplot2::aes(
                    x = x1, xend = x2,
                    y = bracket_y, yend = bracket_y
                ),
                inherit.aes = FALSE,
                color = "#333333",
                linewidth = 0.45
            ) +

            ggplot2::geom_segment(
                data = stat_rows,
                ggplot2::aes(
                    x = x1, xend = x1,
                    y = bracket_y - bracket_tip,
                    yend = bracket_y
                ),
                inherit.aes = FALSE,
                color = "#333333",
                linewidth = 0.45
            ) +

            ggplot2::geom_segment(
                data = stat_rows,
                ggplot2::aes(
                    x = x2, xend = x2,
                    y = bracket_y - bracket_tip,
                    yend = bracket_y
                ),
                inherit.aes = FALSE,
                color = "#333333",
                linewidth = 0.45
            ) +

            ggplot2::geom_text(
                data = stat_rows,
                ggplot2::aes(
                    x = (x1 + x2) / 2,
                    y = label_y,
                    label = stat_label
                ),
                inherit.aes = FALSE,
                size = 3.2,
                vjust = 0,
                fontface = "bold",
                color = "#333333"
            )

    } else if (show_stats && show_untested) {

        p <- p +
            ggplot2::annotate(
                "text",
                x = mean(seq_along(group_levels)),
                y = y_max + 0.05 * y_span,
                label = "Not tested",
                size = 3,
                color = "#888888"
            )
    }

    p <- p +
        ggplot2::theme(
            axis.text.x = ggplot2::element_text(
                angle = 30,
                hjust = 1
            )
        )

    return(p)
}
