# Figure 2

# Panel A
# Pass the prepared figure-source inputs shown in the function signature.
plot_2A <- function(protein_depth) {
    fig2_theme <- function(base_size = 9) {
        ggplot2::theme_classic(base_size = base_size, base_family = "Arial") + ggplot2::theme(text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), axis.text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), axis.title = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), strip.text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), plot.title = ggplot2::element_blank(), plot.subtitle = ggplot2::element_blank())
    }
    fig2_program_colors <- function() {
        stats::setNames(c("#4477AA", "#66CCEE", "#5B5BA8", "#16857E", "#CCBB44", "#AA3377", "#228833",
            "#CC6644"), sprintf("PP%02d", 1:8))
    }
    data <- protein_depth
    labels <- data[!is.na(data$signature_rank) & data$signature_rank == 1, ]
    label_nudge <- c(PP01 = 1.7, PP02 = -2.1, PP03 = 2.2, PP04 = -1.8, PP05 = -1.8, PP06 = -3, PP07 = -1.7,
        PP08 = -2)
    labels$label_nudge_y <- unname(label_nudge[labels$program])
    colors <- fig2_program_colors()
    plot <- ggplot2::ggplot(data, ggplot2::aes(rank, median_log2_intensity)) + ggplot2::geom_path(ggplot2::aes(colour = quantification_completeness),
        linewidth = 0.48) + ggplot2::geom_point(data = labels, ggplot2::aes(fill = program), shape = 21,
        size = 2, stroke = 0.35, colour = "white", inherit.aes = TRUE) + ggrepel::geom_label_repel(data = labels,
        ggplot2::aes(label = gene_symbol), colour = "black", fill = scales::alpha("white", 0.88), linewidth = 0,
        family = "Arial", fontface = "plain", size = 2.35, min.segment.length = 0, segment.size = 0.25,
        box.padding = 0.42, point.padding = 0.46, nudge_y = labels$label_nudge_y, force = 2.4, force_pull = 0.18,
        max.overlaps = Inf, seed = 19, show.legend = FALSE) + ggplot2::scale_colour_gradient2(low = "#2166AC",
        mid = "#F7F7F7", high = "#B2182B", midpoint = 0.625, limits = c(0.25, 1), oob = scales::squish,
        labels = scales::label_percent(accuracy = 1), name = "Quantified samples", guide = ggplot2::guide_colorbar(title.position = "left",
            title.hjust = 0.5, barwidth = grid::unit(31, "mm"), barheight = grid::unit(2.2, "mm"), ticks.colour = "white",
            frame.colour = NA)) + ggplot2::scale_fill_manual(values = colors, guide = "none") + ggplot2::scale_x_continuous(breaks = c(0,
        2500, 5000, 7500, 10000), labels = scales::label_comma(), expand = ggplot2::expansion(mult = c(0.02,
        0.08))) + ggplot2::labs(x = "Protein rank", y = "Median log2 intensity") + fig2_theme(8.7) +
        ggplot2::theme(axis.text = ggplot2::element_text(size = 8), axis.title = ggplot2::element_text(size = 8.5),
            legend.position = "top", legend.direction = "horizontal", legend.title = ggplot2::element_text(size = 7.6),
            legend.text = ggplot2::element_text(size = 7.3), legend.margin = ggplot2::margin(0, 0, -1.5,
                0, unit = "mm"), plot.margin = ggplot2::margin(0, 2, 1, 1, unit = "mm"))
    attr(plot, "detected_proteins") <- as.integer(nrow(data))
    attr(plot, "retained_proteins") <- as.integer(sum(data$retained_for_nmf))
    attr(plot, "color_scale") <- "blue-white-red"
    attr(plot, "labels_offset_from_rank") <- TRUE
    plot
}

# Panel B
# Pass the prepared figure-source inputs shown in the function signature.
plot_2B <- function(rna_protein) {
    fig2_theme <- function(base_size = 9) {
        ggplot2::theme_classic(base_size = base_size, base_family = "Arial") + ggplot2::theme(text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), axis.text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), axis.title = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), strip.text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), plot.title = ggplot2::element_blank(), plot.subtitle = ggplot2::element_blank())
    }
    fig2_program_colors <- function() {
        stats::setNames(c("#4477AA", "#66CCEE", "#5B5BA8", "#16857E", "#CCBB44", "#AA3377", "#228833",
            "#CC6644"), sprintf("PP%02d", 1:8))
    }
    data <- rna_protein
    labels <- data[!is.na(data$loading_rank) & data$loading_rank == 1, ]
    label_nudge <- c(PP01 = -0.13, PP02 = -0.14, PP03 = -0.13, PP04 = 0.13, PP05 = 0.13, PP06 = -0.15,
        PP07 = -0.14, PP08 = 0.15)
    labels$label_nudge_y <- unname(label_nudge[labels$program])
    colors <- fig2_program_colors()
    median_rho <- stats::median(data$spearman_rho)
    main <- ggplot2::ggplot(data, ggplot2::aes(rank, spearman_rho)) + ggplot2::geom_hline(yintercept = 0,
        colour = "#A2ADB2", linewidth = 0.35) + ggplot2::geom_hline(yintercept = median_rho, colour = "#D65F4C",
        linetype = 2, linewidth = 0.42) + ggplot2::geom_path(colour = "#526B78", linewidth = 0.48) +
        ggplot2::geom_point(data = labels, ggplot2::aes(fill = program), shape = 21, size = 1.9, colour = "white",
            stroke = 0.3) + ggrepel::geom_label_repel(data = labels, ggplot2::aes(label = gene_symbol),
        colour = "black", fill = scales::alpha("white", 0.88), linewidth = 0, family = "Arial", fontface = "plain",
        size = 2.3, min.segment.length = 0, segment.size = 0.25, box.padding = 0.4, point.padding = 0.44,
        nudge_y = labels$label_nudge_y, force = 2.4, force_pull = 0.18, max.overlaps = Inf, seed = 29,
        show.legend = FALSE) + ggplot2::annotate("text", x = max(data$rank) * 0.73, y = median_rho +
        0.045, label = sprintf("median rho = %.2f", median_rho), family = "Arial", fontface = "plain",
        size = 2.45, colour = "#A44337") + ggplot2::scale_fill_manual(values = colors, guide = "none") +
        ggplot2::scale_x_continuous(breaks = c(0, 2500, 5000, 7500), labels = scales::label_comma(),
            expand = ggplot2::expansion(mult = c(0.02, 0.08))) + ggplot2::coord_cartesian(ylim = c(-0.42,
        1.02), clip = "off") + ggplot2::labs(x = "Gene rank", y = "RNA–protein Spearman rho") + fig2_theme(8.7) +
        ggplot2::theme(axis.text = ggplot2::element_text(size = 8), axis.title = ggplot2::element_text(size = 8.5),
            plot.margin = ggplot2::margin(0, 0, 1, 1, unit = "mm"))
    density <- ggplot2::ggplot(data, ggplot2::aes(spearman_rho)) + ggplot2::geom_density(ggplot2::aes(y = ggplot2::after_stat(density)),
        fill = "#9AB8C5", colour = "#526B78", linewidth = 0.42) + ggplot2::geom_vline(xintercept = median_rho,
        colour = "#D65F4C", linetype = 2, linewidth = 0.42) + ggplot2::coord_flip(xlim = c(-0.42, 1.02)) +
        fig2_theme(8.2) + ggplot2::theme(axis.line = ggplot2::element_blank(), axis.text = ggplot2::element_blank(),
        axis.ticks = ggplot2::element_blank(), axis.title = ggplot2::element_blank(), plot.margin = ggplot2::margin(0,
            1, 1, 0, unit = "mm"))
    output <- gridExtra::arrangeGrob(main, density, nrow = 1, widths = c(0.87, 0.13))
    attr(output, "tumor_samples") <- as.integer(unique(data$tumor_samples_total))
    attr(output, "gene_pairs") <- as.integer(nrow(data))
    attr(output, "median_rho") <- median_rho
    attr(output, "labels_offset_from_rank") <- TRUE
    output
}

# Panel C
# Pass the prepared figure-source inputs shown in the function signature.
plot_2C <- function(annotations, consensus) {
    fig2_heatmap_grob <- function(heatmap, ...) {
        grid::grid.grabExpr(ComplexHeatmap::draw(heatmap, newpage = FALSE, ...), wrap = TRUE)
    }
    fig2_plain_gp <- function(size = 9, color = "#26343D") {
        grid::gpar(fontfamily = "Arial", fontsize = size, fontface = "plain", col = color)
    }
    fig2_program_colors <- function() {
        stats::setNames(c("#4477AA", "#66CCEE", "#5B5BA8", "#16857E", "#CCBB44", "#AA3377", "#228833",
            "#CC6644"), sprintf("PP%02d", 1:8))
    }
    colors <- fig2_program_colors()
    consensus <- consensus
    annotation <- annotations[match(rownames(consensus), annotations$sample_id), ]
    tissue_colors <- c(Tumor = "#C95D4B", `Adjacent normal` = "#5B8DB8")
    hierarchy <- stats::hclust(stats::as.dist(1 - consensus), method = "average")
    top_annotation <- ComplexHeatmap::HeatmapAnnotation(Tissue = annotation$tissue, `Dominant PP` = annotation$dominant_program,
        col = list(Tissue = tissue_colors, `Dominant PP` = colors), show_legend = TRUE, show_annotation_name = FALSE,
        annotation_name_gp = fig2_plain_gp(6), simple_anno_size = grid::unit(1.9, "mm"), gap = grid::unit(0.35,
            "mm"), annotation_legend_param = list(Tissue = list(title_gp = fig2_plain_gp(6.2), labels_gp = fig2_plain_gp(5.8),
            grid_width = grid::unit(1.8, "mm"), grid_height = grid::unit(1.8, "mm")), `Dominant PP` = list(title_gp = fig2_plain_gp(6.2),
            labels_gp = fig2_plain_gp(5.8), nrow = 2, grid_width = grid::unit(1.8, "mm"), grid_height = grid::unit(1.8,
                "mm"))))
    heatmap <- ComplexHeatmap::Heatmap(consensus, name = "Consensus", col = circlize::colorRamp2(c(0,
        0.5, 1), c("#FAFBF7", "#E5B45B", "#6B1F74")), cluster_rows = hierarchy, cluster_columns = hierarchy,
        show_row_names = FALSE, show_column_names = FALSE, show_row_dend = TRUE, show_column_dend = TRUE,
        row_dend_width = grid::unit(4, "mm"), column_dend_height = grid::unit(4, "mm"), row_dend_gp = grid::gpar(col = "#52636C",
            lwd = 0.35), column_dend_gp = grid::gpar(col = "#52636C", lwd = 0.35), row_title = NULL,
        column_title = NULL, top_annotation = top_annotation, show_heatmap_legend = TRUE, use_raster = TRUE,
        raster_quality = 3, rect_gp = grid::gpar(col = NA), border = TRUE, border_gp = grid::gpar(col = "#B8C3C8",
            lwd = 0.55), heatmap_legend_param = list(direction = "vertical", title_position = "topleft",
            title_gp = fig2_plain_gp(6.2), labels_gp = fig2_plain_gp(5.8), legend_height = grid::unit(20,
                "mm"), at = c(0, 0.5, 1)))
    output <- fig2_heatmap_grob(heatmap, heatmap_legend_side = "right", annotation_legend_side = "bottom",
        merge_legends = FALSE, padding = grid::unit(c(0.5, 0.5, 0.5, 0.5), "mm"))
    attr(output, "consensus_samples") <- as.integer(nrow(consensus))
    attr(output, "consensus_renderer") <- "ComplexHeatmap::Heatmap"
    attr(output, "cluster_programs") <- sort(unique(annotation$dominant_program))
    attr(output, "annotation_tracks") <- c("Tissue", "Dominant PP")
    attr(output, "top_markers_per_cluster") <- 0L
    attr(output, "continuous_consensus") <- TRUE
    output
}

# Panel D
# Pass the prepared figure-source inputs shown in the function signature.
plot_2D <- function(stability) {
    fig2_theme <- function(base_size = 9) {
        ggplot2::theme_classic(base_size = base_size, base_family = "Arial") + ggplot2::theme(text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), axis.text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), axis.title = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), strip.text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), plot.title = ggplot2::element_blank(), plot.subtitle = ggplot2::element_blank())
    }
    fig2_program_colors <- function() {
        stats::setNames(c("#4477AA", "#66CCEE", "#5B5BA8", "#16857E", "#CCBB44", "#AA3377", "#228833",
            "#CC6644"), sprintf("PP%02d", 1:8))
    }
    data <- stability
    data$program <- factor(data$program, levels = rev(sprintf("PP%02d", 1:8)))
    colors <- fig2_program_colors()
    display_fill <- colors
    display_fill[!names(display_fill) %in% c("PP01", "PP04", "PP08")] <- "#E1E6E9"
    display_line <- colors
    display_line[!names(display_line) %in% c("PP01", "PP04", "PP08")] <- "#9EABB1"
    plot <- ggplot2::ggplot(data, ggplot2::aes(top100_jaccard, program, fill = program, colour = program)) +
        ggplot2::geom_vline(xintercept = 0.5, linetype = 2, colour = "#7A858B", linewidth = 0.4) + ggplot2::geom_violin(scale = "width",
        width = 0.72, alpha = 0.38, linewidth = 0.35, trim = TRUE) + ggbeeswarm::geom_quasirandom(groupOnX = FALSE,
        orientation = "y", width = 0.16, size = 0.55, alpha = 0.3, stroke = 0) + ggplot2::geom_boxplot(width = 0.17,
        outlier.shape = NA, fill = "white", linewidth = 0.38) + ggplot2::scale_fill_manual(values = display_fill,
        guide = "none") + ggplot2::scale_colour_manual(values = display_line, guide = "none") + ggplot2::scale_x_continuous(breaks = c(0,
        0.5, 1)) + ggplot2::coord_cartesian(xlim = c(0, 1.01), clip = "off") + ggplot2::labs(x = "Top-100 Jaccard",
        y = NULL) + fig2_theme(8.7) + ggplot2::theme(axis.text.y = ggplot2::element_text(size = 8.3),
        axis.text.x = ggplot2::element_text(size = 8), axis.title.x = ggplot2::element_text(size = 8.5),
        plot.margin = ggplot2::margin(1, 2, 1, 1, unit = "mm"))
    attr(plot, "programs") <- sprintf("PP%02d", 1:8)
    plot
}

# Panel E
# Pass the prepared figure-source inputs shown in the function signature.
plot_2E <- function(edges) {
    edge_data <- edges
    correlation <- diag(1, length(sprintf("PP%02d", 1:8)))
    dimnames(correlation) <- list(sprintf("PP%02d", 1:8), sprintf("PP%02d", 1:8))
    for (index in seq_len(nrow(edge_data))) {
        source <- edge_data$source[index]
        target <- edge_data$target[index]
        correlation[source, target] <- edge_data$spearman_rho[index]
        correlation[target, source] <- edge_data$spearman_rho[index]
    }
    palette <- (grDevices::colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B")))(201)
    plot_function <- local({
        matrix_to_draw <- correlation
        rownames(matrix_to_draw) <- paste0("  ", rownames(matrix_to_draw))
        colors_to_draw <- palette
        function() {
            old_par <- graphics::par(family = "Arial", mar = c(0.2, 0.2, 0.2, 0.2))
            on.exit(graphics::par(old_par), add = TRUE)
            corrplot::corrplot(matrix_to_draw, method = "color", type = "lower", order = "original",
                diag = FALSE, col = colors_to_draw, col.lim = c(-1, 1), is.corr = TRUE, addCoef.col = "#26343D",
                number.cex = 0.44, number.digits = 2, tl.pos = "ld", tl.col = "#26343D", tl.cex = 0.62,
                tl.offset = 0.25, tl.srt = 0, cl.pos = "b", cl.cex = 0.78, cl.ratio = 0.14, cl.length = 5,
                cl.align.text = "c", cl.offset = 0.6, addgrid.col = "white", mar = c(0.2, 0.2, 0.2, 0.2))
        }
    })
    plot <- gridGraphics::echoGrob(plot_function, name = "fig2_panel_e_signed_correlation")
    attr(plot, "renderer") <- "corrplot::corrplot"
    attr(plot, "pairwise_correlations") <- as.integer(nrow(edge_data))
    attr(plot, "positive_correlations") <- as.integer(sum(edge_data$spearman_rho > 0))
    attr(plot, "negative_correlations") <- as.integer(sum(edge_data$spearman_rho < 0))
    attr(plot, "threshold") <- 0.3
    attr(plot, "threshold_edges") <- as.integer(sum(edge_data$selected))
    attr(plot, "left_margin_lines") <- 0.2
    attr(plot, "color_legend_position") <- "bottom"
    attr(plot, "color_legend_cex") <- 0.65
    plot
}

# Panel F
# Pass the prepared figure-source inputs shown in the function signature.
plot_2F <- function(selected_proteins) {
    fig2_heatmap_grob <- function(heatmap, ...) {
        grid::grid.grabExpr(ComplexHeatmap::draw(heatmap, newpage = FALSE, ...), wrap = TRUE)
    }
    fig2_plain_gp <- function(size = 9, color = "#26343D") {
        grid::gpar(fontfamily = "Arial", fontsize = size, fontface = "plain", col = color)
    }
    fig2_program_colors <- function() {
        stats::setNames(c("#4477AA", "#66CCEE", "#5B5BA8", "#16857E", "#CCBB44", "#AA3377", "#228833",
            "#CC6644"), sprintf("PP%02d", 1:8))
    }
    data <- selected_proteins
    colors <- fig2_program_colors()
    tissue_colors <- c(Tumor = "#C95D4B", `Adjacent normal` = "#5B8DB8")
    sample_meta <- unique(data[, c("sample_id", "tissue", "dominant_program", "sample_group")])
    group_levels <- c(c("PP01", "PP04", "PP08"), "Other")
    sample_meta$sample_group <- factor(sample_meta$sample_group, levels = group_levels)
    sample_order <- order(sample_meta$sample_group, factor(sample_meta$tissue, levels = c("Tumor", "Adjacent normal")),
        factor(sample_meta$dominant_program, levels = sprintf("PP%02d", 1:8)), sample_meta$sample_id)
    sample_meta <- sample_meta[sample_order, ]
    row_meta <- unique(data[, c("program", "loading_rank", "gene_symbol", "protein_feature")])
    row_meta <- row_meta[order(factor(row_meta$program, levels = c("PP01", "PP04", "PP08")), row_meta$loading_rank),
        ]
    row_meta$key <- paste(row_meta$program, row_meta$loading_rank, row_meta$gene_symbol, sep = "|")
    data$key <- paste(data$program, data$loading_rank, data$gene_symbol, sep = "|")
    value <- stats::xtabs(z_score ~ key + sample_id, data = data)
    value <- as.matrix(value[row_meta$key, sample_meta$sample_id, drop = FALSE])
    rownames(value) <- row_meta$gene_symbol
    group_labels <- c(PP01 = "PP01\ndominant", PP04 = "PP04\ndominant", PP08 = "PP08\ndominant", Other = "Other samples")
    column_split <- factor(group_labels[as.character(sample_meta$sample_group)], levels = unname(group_labels))
    row_split <- factor(row_meta$program, levels = c("PP01", "PP04", "PP08"))
    top <- ComplexHeatmap::HeatmapAnnotation(Tissue = sample_meta$tissue, `Dominant PP` = sample_meta$dominant_program,
        col = list(Tissue = tissue_colors, `Dominant PP` = colors), show_annotation_name = TRUE, annotation_name_gp = fig2_plain_gp(6.8),
        simple_anno_size = grid::unit(2.1, "mm"), gap = grid::unit(0.5, "mm"), annotation_legend_param = list(Tissue = list(title_gp = fig2_plain_gp(6.5),
            labels_gp = fig2_plain_gp(6.1)), `Dominant PP` = list(title_gp = fig2_plain_gp(6.5), labels_gp = fig2_plain_gp(6.1),
            nrow = 2)))
    heatmap <- ComplexHeatmap::Heatmap(value, name = "row z-score", col = circlize::colorRamp2(c(-2.5,
        0, 2.5), c("#315E8C", "#F7F7F4", "#B5443C")), row_order = seq_len(nrow(value)), column_order = seq_len(ncol(value)),
        row_split = row_split, column_split = column_split, cluster_rows = FALSE, cluster_columns = FALSE,
        cluster_row_slices = FALSE, cluster_column_slices = FALSE, row_gap = grid::unit(1.2, "mm"), column_gap = grid::unit(1,
            "mm"), row_title = levels(row_split), row_title_rot = 0, row_title_gp = fig2_plain_gp(7.2),
        column_title_gp = fig2_plain_gp(6.4), row_names_gp = fig2_plain_gp(7), show_column_names = FALSE,
        top_annotation = top, use_raster = TRUE, raster_quality = 3, rect_gp = grid::gpar(col = NA),
        border = TRUE, border_gp = grid::gpar(col = "#B8C3C8", lwd = 0.45), heatmap_legend_param = list(direction = "horizontal",
            title_position = "lefttop", title_gp = fig2_plain_gp(6.5), labels_gp = fig2_plain_gp(6.1),
            legend_width = grid::unit(25, "mm"), at = c(-2.5, 0, 2.5)))
    output <- fig2_heatmap_grob(heatmap, heatmap_legend_side = "bottom", annotation_legend_side = "bottom",
        merge_legends = TRUE, padding = grid::unit(c(0.5, 1, 0.5, 0.5), "mm"))
    attr(output, "top_n") <- 5L
    attr(output, "samples") <- as.integer(length(unique(data$sample_id)))
    attr(output, "programs") <- c("PP01", "PP04", "PP08")
    output
}
