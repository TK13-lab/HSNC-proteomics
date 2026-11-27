# Figure 1

# Panel A is a PowerPoint schematic.

# Panel B
# Pass the prepared figure-source inputs shown in the function signature.
plot_1B <- function(scrna) {
    fig1_font_family <- function() "Arial"
    fig1_plain_gp <- function(size = 9.5, color = "#26343D") {
        grid::gpar(fontfamily = fig1_font_family(), fontsize = size, fontface = "plain", col = color)
    }
    fig1_matrix_from_long <- function(data, row_field, column_field, value_field, row_order, column_order) {
        output <- matrix(NA, nrow = length(row_order), ncol = length(column_order), dimnames = list(row_order,
            column_order))
        row_index <- match(data[[row_field]], row_order)
        column_index <- match(data[[column_field]], column_order)
        keep <- !is.na(row_index) & !is.na(column_index)
        output[cbind(row_index[keep], column_index[keep])] <- as.numeric(data[[value_field]][keep])
        output
    }
    compartments <- c("cancer_cell", "fibroblast", "macrophage", "dendritic", "endothelial", "t_cell",
        "b_cell", "mast", "myocyte", "unclassified")
    display_compartments <- c("Cancer\ncell", "Fibroblast", "Macrophage", "Dendritic", "Endothelial",
        "T cell", "B cell", "Mast", "Myocyte", "Unclassified")
    delta <- fig1_matrix_from_long(scrna, "program", "author_cell_compartment", "mean_delta_vs_other_cells",
        sprintf("PP%02d", 1:8), compartments)
    fdr <- fig1_matrix_from_long(scrna, "program", "author_cell_compartment", "mannwhitney_fdr",
        sprintf("PP%02d", 1:8), compartments)
    colnames(delta) <- display_compartments
    colnames(fdr) <- display_compartments
    maximum <- ceiling(max(abs(delta), na.rm = TRUE))
    color_fun <- circlize::colorRamp2(c(-maximum, 0, maximum), c("#2C7FB8", "#F7F7F7", "#D95F0E"))
    status <- ifelse(sprintf("PP%02d", 1:8) %in% c("PP01", "PP04", "PP08"), "Candidate", "Other")
    names(status) <- sprintf("PP%02d", 1:8)
    row_annotation <- ComplexHeatmap::rowAnnotation(Priority = status, col = list(Priority = c(Candidate = "#172A3A",
        Other = "#D9E0E4")), show_annotation_name = FALSE, show_legend = FALSE, simple_anno_size = grid::unit(2.5,
        "mm"))
    heatmap <- ComplexHeatmap::Heatmap(delta, name = "Δ score", col = color_fun, cluster_rows = FALSE,
        cluster_columns = FALSE, row_names_gp = fig1_plain_gp(9.5), column_names_gp = fig1_plain_gp(8),
        column_names_rot = 55, rect_gp = grid::gpar(col = "white", lwd = 0.7), heatmap_legend_param = list(title_gp = fig1_plain_gp(7.6),
            labels_gp = fig1_plain_gp(7.2), direction = "horizontal", title_position = "topleft", legend_width = grid::unit(25,
                "mm"), at = c(-maximum, -maximum/2, 0, maximum/2, maximum)), cell_fun = function(j, i,
            x, y, width, height, fill) {
            if (!is.na(fdr[i, j]) && fdr[i, j] < 0.05) {
                grid::grid.points(x = x, y = y, pch = 8, size = grid::unit(1.25, "mm"), gp = grid::gpar(col = "#111111",
                  lwd = 1))
            }
        })
    output <- row_annotation + heatmap
    attr(output, "star_legend") <- "* BH-FDR < 0.05"
    attr(output, "star_glyph") <- "*"
    attr(output, "star_renderer") <- "grid.points(pch=8)"
    attr(output, "star_size_mm") <- 1.25
    attr(output, "star_centered_on_cell") <- TRUE
    attr(output, "star_count") <- sum(fdr < 0.05, na.rm = TRUE)
    attr(output, "column_names_rot") <- 55
    attr(output, "column_names_font_pt") <- 8
    attr(output, "heatmap_body_min_mm") <- 38
    attr(output, "legend_font_pt") <- 7.2
    attr(output, "extra_legends") <- list(ComplexHeatmap::Legend(labels = "BH-FDR < 0.05", type = "points",
        pch = 8, labels_gp = fig1_plain_gp(7.2), grid_width = grid::unit(2.4, "mm"), grid_height = grid::unit(2.4,
            "mm")))
    output
}

# Panel C
# Supply the corresponding complete revision tables: external_cox.tsv (adj),
# external_fixed_effect.tsv (pooled), external_support.tsv (support),
# fig1_reviewer_survival.tsv (screen), as required by the function signature.
plot_1C <- function(adj, screen) {
    adj <- subset(adj, model_type == "covariate_adjusted")
    screen <- subset(screen, cohort == "TCGA-HNSC")
    rect <- function(x, y, w, h, fill, col = NA) grid::grid.rect(x, y, w, h, gp = grid::gpar(fill = fill, col = col))
    label <- function(x, y, s, size = 7, align = "left", col = "#263947", bold = FALSE, rot = 0) grid::grid.text(s,
        x, y, just = align, rot = rot, gp = grid::gpar(fontfamily = "Arial", fontsize = size, col = col, fontface = if (bold)
            "bold"
        else "plain"))
    letter <- function(s) label(0.005, 0.966, s, 12, bold = TRUE)
    letter("C")
    ps <- sprintf("PP%02d", 1:8)
    pal <- colorRampPalette(c("#276292", "#F7F7F7", "#C74E34"))(201)
    settings <- c("TCGA clinical", "TCGA context", "gse65858", "gse41613", "gse4676")
    for (i in seq_along(ps)) {
        y <- 0.85 - (i - 1) * 0.057
        label(0.15, y, ps[i], 6.8, "right")
        for (j in seq_along(settings)) {
            x <- 0.245 + (j - 1) * 0.165
            d <- if (j <= 2)
                subset(screen, program == ps[i] & setting == settings[j])
            else subset(adj, program == ps[i] & cohort == settings[j])
            stopifnot(nrow(d) == 1)
            v <- max(-4, min(4, sign(log(d$hr_per_sd)) * (-log10(d$p))))
            rect(x, y, 0.164, 0.055, pal[round((v + 4) * 25) + 1], if (d$p < 0.05)
                "#263947"
            else NA)
            if (d$fdr < 0.1)
                grid::grid.circle(x, y, r = grid::unit(0.36, "mm"), gp = grid::gpar(fill = "#263947", col = "#263947"))
        }
    }
    for (j in 1:5) label(0.245 + (j - 1) * 0.165, 0.41, c("TCGA clin.", "TCGA ctx.", "65858 OS", "41613 DSS",
        "4676 MFS*")[j], 6.6, "right", rot = 53)
    for (k in 1:101) rect(0.11 + k * 0.0035, 0.118, 0.0036, 0.035, pal[2 * k - 1])
    label(0.11, 0.065, "−4", 6)
    label(0.284, 0.065, "0", 6)
    label(0.45, 0.065, "4", 6)
    label(0.1, 0.18, "Signed −log10(P)", 6.4)
    label(0.52, 0.18, "Border  P < 0.05", 6.2)
    label(0.52, 0.118, "Dot  BH q < 0.10", 6.2)
    label(0.52, 0.06, "* Exploratory", 6.2)
}

# Panel D
# Supply the corresponding complete revision tables: external_cox.tsv (adj),
# external_fixed_effect.tsv (pooled), external_support.tsv (support),
# fig1_reviewer_survival.tsv (screen), as required by the function signature.
plot_1D <- function(adj, pooled, support) {
    adj <- subset(adj, model_type == "covariate_adjusted")
    pooled <- subset(pooled, scope == "three_endpoint_exploratory")
    support <- subset(support, scope == "excludes_gse4676")
    line <- function(x1, x2, y1, y2, color = "#263947", width = 0.8, lty = 1) grid::grid.lines(c(x1, x2), c(y1, y2),
        gp = grid::gpar(col = color, lwd = width, lty = lty))
    forest <- function(d, y, left, right, color) {
        xx <- function(v) left + (log(v) - log(0.3))/log(4/0.3) * (right - left)
        line(xx(1), xx(1), min(y) - 0.025, max(y) + 0.025, "#9AAAB1", 0.7, 2)
        for (i in seq_along(y)) {
            line(xx(d$lo[i]), xx(d$hi[i]), y[i], y[i], color, 1)
            cx <- grid::unit(xx(d$hr[i]), "npc")
            cy <- grid::unit(y[i], "npc")
            if (i == 4) {
                grid::grid.polygon(cx + grid::unit(c(-0.8, 0, 0.8, 0), "mm"), cy + grid::unit(c(0, 0.8, 0, -0.8), "mm"),
                  gp = grid::gpar(fill = color, col = color))
            }
            else grid::grid.rect(cx, cy, grid::unit(1.1, "mm"), grid::unit(1.1, "mm"), gp = grid::gpar(fill = color, col = color))
        }
    }
    rows <- function(p) {
        d <- adj[match(paste(p, c("gse65858", "gse41613", "gse4676")), paste(adj$program, adj$cohort)),
            ]
        m <- subset(pooled, program == p)
        data.frame(hr = c(d$hr_per_sd, m$meta_hr), lo = c(d$ci_lower, m$meta_ci_lower), hi = c(d$ci_upper,
            m$meta_ci_upper), p = c(d$p, m$meta_p), q = c(d$fdr, NA))
    }
    rect <- function(x, y, w, h, fill, col = NA) grid::grid.rect(x, y, w, h, gp = grid::gpar(fill = fill, col = col))
    label <- function(x, y, s, size = 7, align = "left", col = "#263947", bold = FALSE, rot = 0) grid::grid.text(s,
        x, y, just = align, rot = rot, gp = grid::gpar(fontfamily = "Arial", fontsize = size, col = col, fontface = if (bold)
            "bold"
        else "plain"))
    letter <- function(s) label(0.005, 0.966, s, 12, bold = TRUE)
    letter("D")
    label(0.015, 0.81, "Eligible cohorts", 7.5, bold = TRUE)
    label(0.015, 0.71, "meeting support criteria", 6.8)
    for (i in 1:8) {
        p <- sprintf("PP%02d", i)
        y <- 0.61 - (i - 1) * 0.065
        n <- support$nominal_supporting_cohorts[support$program == p]
        label(0.016, y, p, 7)
        rect(0.103, y, 0.07, 0.037, "#ECF0F1")
        if (n > 0)
            rect(0.068 + 0.0175 * n, y, 0.035 * n, 0.037, "#498981")
        label(0.15, y, paste0(n, "/2"), 7)
    }
    for (k in 1:3) {
        p <- names(c(PP01 = "#4477AA", PP04 = "#16857E", PP08 = "#D66945"))[k]
        l <- 0.209 + (k - 1) * 0.264
        d <- rows(p)
        yy <- c(0.62, 0.49, 0.36, 0.23)
        label(l, 0.86, paste(p, c("Keratinization", "Myeloid", "Stromal/ECM")[k]), 8, bold = TRUE, col = c(PP01 = "#4477AA",
            PP04 = "#16857E", PP08 = "#D66945")[k])
        label(l, 0.74, "Endpoint", 6.5)
        label(l + 0.128, 0.74, "HR (95% CI)", 6.5)
        label(l, yy, c("OS", "DSS", "MFS*", "Pooled*"), 6.9)
        forest(d, yy, l + 0.052, l + 0.118, c(PP01 = "#4477AA", PP04 = "#16857E", PP08 = "#D66945")[k])
        label(l + 0.127, yy, sprintf("%.2f (%.2f–%.2f)", d$hr, d$lo, d$hi), 6.7)
    }
    label(0.21, 0.075, "* Exploratory. GSE4676 falls below the 50-patient threshold. Pooled rows summarize distinct endpoints.",
        7)
}

# Panel E
# Pass the prepared figure-source inputs shown in the function signature.
plot_1E <- function(matched, samples) {
    sources <- list(matched = matched, samples = samples)
    fig1_font_family <- function() "Arial"
    fig1_plain_gp <- function(size = 9.5, color = "#26343D") {
        grid::gpar(fontfamily = fig1_font_family(), fontsize = size, fontface = "plain", col = color)
    }
    fig1_program_colors <- function() {
        stats::setNames(c("#4477AA", "#66CCEE", "#5B5BA8", "#16857E", "#CCBB44", "#AA3377", "#228833",
            "#CC6644"), sprintf("PP%02d", 1:8))
    }
    fig1_row_z <- function(matrix_in) {
        output <- t(scale(t(matrix_in)))
        output[!is.finite(output)] <- 0
        output[output < -2.5] <- -2.5
        output[output > 2.5] <- 2.5
        output
    }
    fig1_matrix_from_long <- function(data, row_field, column_field, value_field, row_order, column_order) {
        output <- matrix(NA, nrow = length(row_order), ncol = length(column_order), dimnames = list(row_order,
            column_order))
        row_index <- match(data[[row_field]], row_order)
        column_index <- match(data[[column_field]], column_order)
        keep <- !is.na(row_index) & !is.na(column_index)
        output[cbind(row_index[keep], column_index[keep])] <- as.numeric(data[[value_field]][keep])
        output
    }
    fig1_score_matrix <- function(sources, modality, sample_order) {
        data <- sources$matched[sources$matched$modality == modality, , drop = FALSE]
        fig1_matrix_from_long(data, "program", "sample_id", "score", sprintf("PP%02d", 1:8), sample_order)
    }
    fig1_tissue_order <- function(sources) {
        raw_order <- sources$samples$sample_id
        protein <- fig1_score_matrix(sources, "Protein", raw_order)
        samples <- sources$samples[match(raw_order, sources$samples$sample_id), , drop = FALSE]
        unlist(lapply(c("Tumor", "Adjacent normal"), function(tissue) {
            ids <- samples$sample_id[samples$tissue == tissue]
            matrix_part <- t(protein[, ids, drop = FALSE])
            ids[stats::hclust(stats::dist(matrix_part), method = "ward.D2")$order]
        }), use.names = FALSE)
    }
    sample_order <- fig1_tissue_order(sources)
    protein <- fig1_row_z(fig1_score_matrix(sources, "Protein", sample_order))
    rna <- fig1_row_z(fig1_score_matrix(sources, "RNA", sample_order))
    combined <- rbind(protein, rna)
    rownames(combined) <- rep(sprintf("PP%02d", 1:8), 2)
    row_split <- factor(rep(c("Protein", "RNA"), each = 8), levels = c("Protein", "RNA"))
    samples <- sources$samples[match(sample_order, sources$samples$sample_id), , drop = FALSE]
    samples$pathological_stage <- sub("^Stage\\s+", "", samples$pathological_stage)
    tissue_levels <- c("Tumor", "Adjacent normal")
    samples$tissue <- factor(samples$tissue, levels = tissue_levels)
    site_levels <- unique(samples$tumor_site)
    stage_levels <- unique(samples$pathological_stage)
    site_colors <- stats::setNames(colorspace::qualitative_hcl(length(site_levels), palette = "Dark 3"),
        site_levels)
    stage_colors <- stats::setNames(colorspace::sequential_hcl(length(stage_levels), palette = "BluGrn"),
        stage_levels)
    site_colors["N/A"] <- "#D9DEE1"
    stage_colors["N/A"] <- "#D9DEE1"
    tissue_colors <- c(Tumor = "#C65D4B", `Adjacent normal` = "#5C88B2")
    program_colors <- fig1_program_colors()
    top_annotation <- ComplexHeatmap::HeatmapAnnotation(Tissue = samples$tissue, Site = samples$tumor_site,
        Stage = samples$pathological_stage, Dominant = samples$dominant_program, col = list(Tissue = tissue_colors,
            Site = site_colors, Stage = stage_colors, Dominant = program_colors), annotation_name_gp = fig1_plain_gp(9.5),
        annotation_name_side = "left", annotation_name_rot = 0, annotation_name_offset = grid::unit(1,
            "mm"), annotation_legend_param = list(Tissue = list(direction = "horizontal", nrow = 1, title_gp = fig1_plain_gp(7.5),
            labels_gp = fig1_plain_gp(7.1), grid_width = grid::unit(2.4, "mm"), grid_height = grid::unit(2.4,
                "mm")), Site = list(direction = "horizontal", nrow = 2, title_gp = fig1_plain_gp(7.5),
            labels_gp = fig1_plain_gp(7.1), grid_width = grid::unit(2.4, "mm"), grid_height = grid::unit(2.4,
                "mm")), Stage = list(direction = "horizontal", nrow = 1, title_gp = fig1_plain_gp(7.5),
            labels_gp = fig1_plain_gp(7.1), grid_width = grid::unit(2.4, "mm"), grid_height = grid::unit(2.4,
                "mm")), Dominant = list(direction = "horizontal", nrow = 2, title_gp = fig1_plain_gp(7.5),
            labels_gp = fig1_plain_gp(7.1), grid_width = grid::unit(2.4, "mm"), grid_height = grid::unit(2.4,
                "mm"))), simple_anno_size = grid::unit(2.1, "mm"))
    candidate_track <- ifelse(rep(sprintf("PP%02d", 1:8), 2) %in% c("PP01", "PP04", "PP08"), "Candidate",
        "Other")
    left_annotation <- ComplexHeatmap::rowAnnotation(Priority = candidate_track, col = list(Priority = c(Candidate = "#172A3A",
        Other = "#D9E0E4")), show_annotation_name = FALSE, show_legend = FALSE, simple_anno_size = grid::unit(2.2,
        "mm"))
    right_annotation <- ComplexHeatmap::rowAnnotation(Program = ComplexHeatmap::anno_text(rep(sprintf("PP%02d",
        1:8), 2), gp = fig1_plain_gp(9.5), just = "left", location = 0, width = grid::unit(10, "mm")),
        show_annotation_name = FALSE)
    color_fun <- circlize::colorRamp2(c(-2.5, 0, 2.5), c("#2166AC", "#F7F7F7", "#B2182B"))
    output <- left_annotation + ComplexHeatmap::Heatmap(combined, name = "row z-score", col = color_fun,
        cluster_rows = FALSE, cluster_columns = FALSE, column_split = factor(samples$tissue, levels = tissue_levels),
        column_gap = grid::unit(2.2, "mm"), row_split = row_split, row_gap = grid::unit(2.2, "mm"), row_title_rot = 0,
        row_title_gp = fig1_plain_gp(10.5), show_row_names = FALSE, show_column_names = FALSE, top_annotation = top_annotation,
        border = TRUE, heatmap_legend_param = list(title_gp = fig1_plain_gp(7.5), labels_gp = fig1_plain_gp(7.1),
            direction = "horizontal", title_position = "topleft", legend_width = grid::unit(24, "mm"),
            at = c(-2.5, 0, 2.5), labels = c("-2.5", "0", "2.5"))) + right_annotation
    attr(output, "sample_counts") <- c(Tumor = 108L, `Adjacent normal` = 46L)
    attr(output, "shows_rho") <- FALSE
    attr(output, "layout_position") <- "row4_left"
    attr(output, "annotation_name_side") <- "left"
    attr(output, "program_rows") <- rep(sprintf("PP%02d", 1:8), 2)
    attr(output, "legend_font_pt") <- 7.1
    attr(output, "heatmap_body_min_mm") <- 54
    output
}

# Panel F
# Pass the prepared figure-source inputs shown in the function signature.
plot_1F <- function(paired) {
    fig1_font_family <- function() "Arial"
    data <- paired
    data$program <- factor(data$program, levels = sprintf("PP%02d", 1:8))
    data$tissue <- factor(data$tissue, levels = c("Tumor", "Adjacent normal"))
    tissue_colors <- c(`Adjacent normal` = "#5C88B2", Tumor = "#C65D4B")
    output <- ggplot2::ggplot(data, ggplot2::aes(x = tissue, y = score_z, fill = tissue, color = tissue)) +
        ggplot2::geom_violin(trim = FALSE, width = 0.82, alpha = 0.48, linewidth = 0.55) + ggplot2::geom_boxplot(width = 0.16,
        outlier.shape = NA, fill = "white", linewidth = 0.55, position = ggplot2::position_dodge(width = 0.9)) +
        ggbeeswarm::geom_quasirandom(width = 0.12, size = 0.75, alpha = 0.42, show.legend = FALSE) +
        ggplot2::facet_wrap(~program, ncol = 2) + ggplot2::scale_x_discrete(labels = c(Tumor = "Tumor",
        `Adjacent normal` = "Normal")) + ggplot2::scale_fill_manual(values = tissue_colors, guide = "none") +
        ggplot2::scale_color_manual(values = tissue_colors, guide = "none") + ggplot2::labs(x = NULL,
        y = "Within-program z-score") + ggplot2::theme_classic(base_family = fig1_font_family(), base_size = 9.5) +
        ggplot2::theme(axis.text = ggplot2::element_text(size = 9.5, face = "plain", color = "#26343D"),
            axis.text.x = ggplot2::element_text(size = 8.5, face = "plain", color = "#26343D", angle = 30,
                hjust = 1, vjust = 1), axis.title = ggplot2::element_text(size = 9.5, face = "plain",
                color = "#26343D"), strip.background = ggplot2::element_rect(fill = "#F1F4F5", color = "#8A959B",
                linewidth = 0.5), strip.text = ggplot2::element_text(size = 9.5, face = "plain", color = "#26343D"),
            panel.spacing = grid::unit(2.2, "mm"), plot.margin = ggplot2::margin(4, 5, 4, 5))
    attr(output, "pair_count") <- 46L
    attr(output, "plots_delta") <- FALSE
    attr(output, "shows_p_value") <- FALSE
    attr(output, "x_labels") <- c("Tumor", "Normal")
    attr(output, "facet_grid") <- c(rows = 4L, columns = 2L)
    attr(output, "x_axis_angle") <- 30
    output
}
