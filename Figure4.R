# Figure 4

# Panel A
# Pass the prepared figure-source inputs shown in the function signature.
plot_4A <- function(embedding) {
    fig4_frame_umap <- function(plot, header, header_size = 7.2) {
        cowplot::ggdraw() + cowplot::draw_plot(plot, x = 0.015, y = 0.18, width = 0.97, height = 0.7) +
            cowplot::draw_label(header, x = 0.02, y = 0.965, hjust = 0, vjust = 1, fontfamily = "Arial",
                fontface = "plain", size = header_size, colour = "#1F2E35") + ggplot2::annotate("segment",
            x = 0.055, xend = 0.205, y = 0.085, yend = 0.085, colour = "#26343D", linewidth = 0.42, arrow = grid::arrow(length = grid::unit(0.9,
                "mm"), type = "closed")) + ggplot2::annotate("segment", x = 0.055, xend = 0.055, y = 0.085,
            yend = 0.155, colour = "#26343D", linewidth = 0.42, arrow = grid::arrow(length = grid::unit(0.9,
                "mm"), type = "closed")) + ggplot2::annotate("text", x = 0.13, y = 0.032, label = "UMAP1",
            family = "Arial", fontface = "plain", size = 2.25, colour = "#26343D") + ggplot2::annotate("text",
            x = 0.018, y = 0.12, label = "UMAP2", angle = 90, family = "Arial", fontface = "plain", size = 2.25,
            colour = "#26343D")
    }
    fig4_celltype_colors <- function() {
        c(cancer_cell = "#D55E00", fibroblast = "#5E81AC", t_cell = "#2A9D8F", macrophage = "#8C564B",
            dendritic = "#B07AA1", endothelial = "#4E79A7", b_cell = "#59A14F", mast = "#E3A72F", myocyte = "#A6761D",
            unclassified = "#B8C1C6")
    }
    fig4_celltype_labels <- function() {
        c(cancer_cell = "Cancer cell", fibroblast = "Fibroblast", t_cell = "T cell", macrophage = "Macrophage",
            dendritic = "Dendritic", endothelial = "Endothelial", b_cell = "B cell", mast = "Mast", myocyte = "Myocyte",
            unclassified = "Unclassified")
    }
    fig4_make_sce <- function(embedding) {
        metadata <- embedding
        labels <- fig4_celltype_labels()
        metadata$celltype_display <- unname(labels[metadata$author_cell_compartment])
        metadata$celltype_display[is.na(metadata$celltype_display)] <- metadata$author_cell_compartment[is.na(metadata$celltype_display)]
        metadata$celltype_display <- factor(metadata$celltype_display, levels = unname(labels))
        dummy <- Matrix::Matrix(0, nrow = 1L, ncol = nrow(metadata), sparse = TRUE)
        rownames(dummy) <- "dummy"
        colnames(dummy) <- metadata$cell_id
        sce <- SingleCellExperiment::SingleCellExperiment(assays = list(logcounts = dummy), colData = S4Vectors::DataFrame(metadata,
            row.names = metadata$cell_id))
        SingleCellExperiment::reducedDim(sce, "UMAP") <- as.matrix(metadata[, c("UMAP1", "UMAP2")])
        sce
    }
    sce <- fig4_make_sce(embedding)
    colors <- fig4_celltype_colors()
    labels <- fig4_celltype_labels()
    display_colors <- stats::setNames(unname(colors[names(labels)]), unname(labels))
    plot_with_legend <- dittoSeq::dittoDimPlot(sce, var = "celltype_display", reduction.use = "UMAP",
        size = 0.42, opacity = 0.82, color.panel = unname(display_colors), colors = seq_along(display_colors),
        main = NULL, sub = NULL, xlab = NULL, ylab = NULL, do.label = FALSE, legend.show = TRUE, legend.title = NULL,
        legend.size = 2.4, do.raster = TRUE, raster.dpi = 500, theme = ggplot2::theme_void(base_family = "Arial",
            base_size = 7.5)) + ggplot2::guides(colour = ggplot2::guide_legend(ncol = 2, override.aes = list(size = 2,
        alpha = 1), byrow = TRUE)) + ggplot2::theme(legend.position = "bottom", legend.direction = "vertical",
        legend.text = ggplot2::element_text(size = 6.4, family = "Arial", face = "plain"), legend.spacing.x = grid::unit(0.5,
            "mm"), legend.key.height = grid::unit(2.2, "mm"), legend.key.width = grid::unit(2.2, "mm"),
        plot.margin = ggplot2::margin(0.5, 0.5, 0, 0.5, unit = "mm"))
    legend <- cowplot::get_legend(plot_with_legend)
    map <- plot_with_legend + ggplot2::theme(legend.position = "none", plot.margin = ggplot2::margin(0,
        0, 0, 0))
    framed_map <- fig4_frame_umap(map, "5,902 cells · 18 donors", header_size = 7)
    plot <- cowplot::plot_grid(framed_map, legend, ncol = 1, rel_heights = c(0.8, 0.2), align = "v",
        axis = "lr")
    attr(plot, "renderer") <- "dittoSeq::dittoDimPlot"
    attr(plot, "cells") <- nrow(embedding)
    attr(plot, "identified_donors") <- 18L
    attr(plot, "annotation") <- "author_cell_compartment"
    attr(plot, "umap_annotations") <- "outside-data-block"
    plot
}

# Panel B
# Pass the prepared figure-source inputs shown in the function signature.
plot_4B <- function(embedding) {
    sources <- list(embedding = embedding)
    fig4_frame_umap <- function(plot, header, header_size = 7.2) {
        cowplot::ggdraw() + cowplot::draw_plot(plot, x = 0.015, y = 0.18, width = 0.97, height = 0.7) +
            cowplot::draw_label(header, x = 0.02, y = 0.965, hjust = 0, vjust = 1, fontfamily = "Arial",
                fontface = "plain", size = header_size, colour = "#1F2E35") + ggplot2::annotate("segment",
            x = 0.055, xend = 0.205, y = 0.085, yend = 0.085, colour = "#26343D", linewidth = 0.42, arrow = grid::arrow(length = grid::unit(0.9,
                "mm"), type = "closed")) + ggplot2::annotate("segment", x = 0.055, xend = 0.055, y = 0.085,
            yend = 0.155, colour = "#26343D", linewidth = 0.42, arrow = grid::arrow(length = grid::unit(0.9,
                "mm"), type = "closed")) + ggplot2::annotate("text", x = 0.13, y = 0.032, label = "UMAP1",
            family = "Arial", fontface = "plain", size = 2.25, colour = "#26343D") + ggplot2::annotate("text",
            x = 0.018, y = 0.12, label = "UMAP2", angle = 90, family = "Arial", fontface = "plain", size = 2.25,
            colour = "#26343D")
    }
    fig4_celltype_labels <- function() {
        c(cancer_cell = "Cancer cell", fibroblast = "Fibroblast", t_cell = "T cell", macrophage = "Macrophage",
            dendritic = "Dendritic", endothelial = "Endothelial", b_cell = "B cell", mast = "Mast", myocyte = "Myocyte",
            unclassified = "Unclassified")
    }
    fig4_make_sce <- function(embedding) {
        metadata <- embedding
        labels <- fig4_celltype_labels()
        metadata$celltype_display <- unname(labels[metadata$author_cell_compartment])
        metadata$celltype_display[is.na(metadata$celltype_display)] <- metadata$author_cell_compartment[is.na(metadata$celltype_display)]
        metadata$celltype_display <- factor(metadata$celltype_display, levels = unname(labels))
        dummy <- Matrix::Matrix(0, nrow = 1L, ncol = nrow(metadata), sparse = TRUE)
        rownames(dummy) <- "dummy"
        colnames(dummy) <- metadata$cell_id
        sce <- SingleCellExperiment::SingleCellExperiment(assays = list(logcounts = dummy), colData = S4Vectors::DataFrame(metadata,
            row.names = metadata$cell_id))
        SingleCellExperiment::reducedDim(sce, "UMAP") <- as.matrix(metadata[, c("UMAP1", "UMAP2")])
        sce
    }
    make_program_map <- function(sources, program, show_legend = FALSE) {
        sce <- fig4_make_sce(sources$embedding)
        plot <- dittoSeq::dittoDimPlot(sce, var = program, reduction.use = "UMAP", size = 0.48, opacity = 0.88,
            min.color = "#3B6FB6", max.color = "#D73027", min = -2.5, max = 2.5, order = "increasing",
            main = NULL, sub = NULL, xlab = NULL, ylab = NULL, legend.show = TRUE, legend.title = paste0(program,
                " score"), legend.size = 2.5, do.raster = TRUE, raster.dpi = 500, theme = ggplot2::theme_void(base_family = "Arial",
                base_size = 7.5))
        plot <- suppressMessages(plot + ggplot2::scale_colour_gradient2(low = "#3B6FB6", mid = "#F7F7F7",
            high = "#D73027", midpoint = 0, limits = c(-2.5, 2.5), oob = scales::squish, name = paste0(program,
                " score")))
        plot <- plot + ggplot2::theme(legend.position = if (show_legend)
            "bottom"
        else "none", legend.direction = "horizontal", legend.title = ggplot2::element_text(size = 7.2,
            family = "Arial", face = "plain"), legend.text = ggplot2::element_text(size = 6.8, family = "Arial",
            face = "plain"), legend.key.width = grid::unit(8.5, "mm"), legend.key.height = grid::unit(1.6,
            "mm"), plot.margin = ggplot2::margin(0.5, 0.3, 0, 0.3, unit = "mm"))
        if (!show_legend) {
            plot <- fig4_frame_umap(plot, paste0(program, " · ", c(PP01 = "Epithelial/cancer-cell",
                PP04 = "Myeloid/macrophage", PP08 = "Fibroblast/stromal")[[program]]), header_size = 7.2)
        }
        attr(plot, "renderer") <- "dittoSeq::dittoDimPlot"
        attr(plot, "program") <- program
        attr(plot, "score_limits") <- c(-2.5, 2.5)
        if (!show_legend)
            attr(plot, "umap_annotations") <- "outside-data-block"
        plot
    }
    make_program_map(sources, "PP01")
}

# Panel C
# Pass the prepared figure-source inputs shown in the function signature.
plot_4C <- function(embedding) {
    sources <- list(embedding = embedding)
    fig4_frame_umap <- function(plot, header, header_size = 7.2) {
        cowplot::ggdraw() + cowplot::draw_plot(plot, x = 0.015, y = 0.18, width = 0.97, height = 0.7) +
            cowplot::draw_label(header, x = 0.02, y = 0.965, hjust = 0, vjust = 1, fontfamily = "Arial",
                fontface = "plain", size = header_size, colour = "#1F2E35") + ggplot2::annotate("segment",
            x = 0.055, xend = 0.205, y = 0.085, yend = 0.085, colour = "#26343D", linewidth = 0.42, arrow = grid::arrow(length = grid::unit(0.9,
                "mm"), type = "closed")) + ggplot2::annotate("segment", x = 0.055, xend = 0.055, y = 0.085,
            yend = 0.155, colour = "#26343D", linewidth = 0.42, arrow = grid::arrow(length = grid::unit(0.9,
                "mm"), type = "closed")) + ggplot2::annotate("text", x = 0.13, y = 0.032, label = "UMAP1",
            family = "Arial", fontface = "plain", size = 2.25, colour = "#26343D") + ggplot2::annotate("text",
            x = 0.018, y = 0.12, label = "UMAP2", angle = 90, family = "Arial", fontface = "plain", size = 2.25,
            colour = "#26343D")
    }
    fig4_celltype_labels <- function() {
        c(cancer_cell = "Cancer cell", fibroblast = "Fibroblast", t_cell = "T cell", macrophage = "Macrophage",
            dendritic = "Dendritic", endothelial = "Endothelial", b_cell = "B cell", mast = "Mast", myocyte = "Myocyte",
            unclassified = "Unclassified")
    }
    fig4_make_sce <- function(embedding) {
        metadata <- embedding
        labels <- fig4_celltype_labels()
        metadata$celltype_display <- unname(labels[metadata$author_cell_compartment])
        metadata$celltype_display[is.na(metadata$celltype_display)] <- metadata$author_cell_compartment[is.na(metadata$celltype_display)]
        metadata$celltype_display <- factor(metadata$celltype_display, levels = unname(labels))
        dummy <- Matrix::Matrix(0, nrow = 1L, ncol = nrow(metadata), sparse = TRUE)
        rownames(dummy) <- "dummy"
        colnames(dummy) <- metadata$cell_id
        sce <- SingleCellExperiment::SingleCellExperiment(assays = list(logcounts = dummy), colData = S4Vectors::DataFrame(metadata,
            row.names = metadata$cell_id))
        SingleCellExperiment::reducedDim(sce, "UMAP") <- as.matrix(metadata[, c("UMAP1", "UMAP2")])
        sce
    }
    make_program_map <- function(sources, program, show_legend = FALSE) {
        sce <- fig4_make_sce(sources$embedding)
        plot <- dittoSeq::dittoDimPlot(sce, var = program, reduction.use = "UMAP", size = 0.48, opacity = 0.88,
            min.color = "#3B6FB6", max.color = "#D73027", min = -2.5, max = 2.5, order = "increasing",
            main = NULL, sub = NULL, xlab = NULL, ylab = NULL, legend.show = TRUE, legend.title = paste0(program,
                " score"), legend.size = 2.5, do.raster = TRUE, raster.dpi = 500, theme = ggplot2::theme_void(base_family = "Arial",
                base_size = 7.5))
        plot <- suppressMessages(plot + ggplot2::scale_colour_gradient2(low = "#3B6FB6", mid = "#F7F7F7",
            high = "#D73027", midpoint = 0, limits = c(-2.5, 2.5), oob = scales::squish, name = paste0(program,
                " score")))
        plot <- plot + ggplot2::theme(legend.position = if (show_legend)
            "bottom"
        else "none", legend.direction = "horizontal", legend.title = ggplot2::element_text(size = 7.2,
            family = "Arial", face = "plain"), legend.text = ggplot2::element_text(size = 6.8, family = "Arial",
            face = "plain"), legend.key.width = grid::unit(8.5, "mm"), legend.key.height = grid::unit(1.6,
            "mm"), plot.margin = ggplot2::margin(0.5, 0.3, 0, 0.3, unit = "mm"))
        if (!show_legend) {
            plot <- fig4_frame_umap(plot, paste0(program, " · ", c(PP01 = "Epithelial/cancer-cell",
                PP04 = "Myeloid/macrophage", PP08 = "Fibroblast/stromal")[[program]]), header_size = 7.2)
        }
        attr(plot, "renderer") <- "dittoSeq::dittoDimPlot"
        attr(plot, "program") <- program
        attr(plot, "score_limits") <- c(-2.5, 2.5)
        if (!show_legend)
            attr(plot, "umap_annotations") <- "outside-data-block"
        plot
    }
    make_program_map(sources, "PP04")
}

# Panel D
# Pass the prepared figure-source inputs shown in the function signature.
plot_4D <- function(embedding) {
    sources <- list(embedding = embedding)
    fig4_frame_umap <- function(plot, header, header_size = 7.2) {
        cowplot::ggdraw() + cowplot::draw_plot(plot, x = 0.015, y = 0.18, width = 0.97, height = 0.7) +
            cowplot::draw_label(header, x = 0.02, y = 0.965, hjust = 0, vjust = 1, fontfamily = "Arial",
                fontface = "plain", size = header_size, colour = "#1F2E35") + ggplot2::annotate("segment",
            x = 0.055, xend = 0.205, y = 0.085, yend = 0.085, colour = "#26343D", linewidth = 0.42, arrow = grid::arrow(length = grid::unit(0.9,
                "mm"), type = "closed")) + ggplot2::annotate("segment", x = 0.055, xend = 0.055, y = 0.085,
            yend = 0.155, colour = "#26343D", linewidth = 0.42, arrow = grid::arrow(length = grid::unit(0.9,
                "mm"), type = "closed")) + ggplot2::annotate("text", x = 0.13, y = 0.032, label = "UMAP1",
            family = "Arial", fontface = "plain", size = 2.25, colour = "#26343D") + ggplot2::annotate("text",
            x = 0.018, y = 0.12, label = "UMAP2", angle = 90, family = "Arial", fontface = "plain", size = 2.25,
            colour = "#26343D")
    }
    fig4_celltype_labels <- function() {
        c(cancer_cell = "Cancer cell", fibroblast = "Fibroblast", t_cell = "T cell", macrophage = "Macrophage",
            dendritic = "Dendritic", endothelial = "Endothelial", b_cell = "B cell", mast = "Mast", myocyte = "Myocyte",
            unclassified = "Unclassified")
    }
    fig4_make_sce <- function(embedding) {
        metadata <- embedding
        labels <- fig4_celltype_labels()
        metadata$celltype_display <- unname(labels[metadata$author_cell_compartment])
        metadata$celltype_display[is.na(metadata$celltype_display)] <- metadata$author_cell_compartment[is.na(metadata$celltype_display)]
        metadata$celltype_display <- factor(metadata$celltype_display, levels = unname(labels))
        dummy <- Matrix::Matrix(0, nrow = 1L, ncol = nrow(metadata), sparse = TRUE)
        rownames(dummy) <- "dummy"
        colnames(dummy) <- metadata$cell_id
        sce <- SingleCellExperiment::SingleCellExperiment(assays = list(logcounts = dummy), colData = S4Vectors::DataFrame(metadata,
            row.names = metadata$cell_id))
        SingleCellExperiment::reducedDim(sce, "UMAP") <- as.matrix(metadata[, c("UMAP1", "UMAP2")])
        sce
    }
    make_program_map <- function(sources, program, show_legend = FALSE) {
        sce <- fig4_make_sce(sources$embedding)
        plot <- dittoSeq::dittoDimPlot(sce, var = program, reduction.use = "UMAP", size = 0.48, opacity = 0.88,
            min.color = "#3B6FB6", max.color = "#D73027", min = -2.5, max = 2.5, order = "increasing",
            main = NULL, sub = NULL, xlab = NULL, ylab = NULL, legend.show = TRUE, legend.title = paste0(program,
                " score"), legend.size = 2.5, do.raster = TRUE, raster.dpi = 500, theme = ggplot2::theme_void(base_family = "Arial",
                base_size = 7.5))
        plot <- suppressMessages(plot + ggplot2::scale_colour_gradient2(low = "#3B6FB6", mid = "#F7F7F7",
            high = "#D73027", midpoint = 0, limits = c(-2.5, 2.5), oob = scales::squish, name = paste0(program,
                " score")))
        plot <- plot + ggplot2::theme(legend.position = if (show_legend)
            "bottom"
        else "none", legend.direction = "horizontal", legend.title = ggplot2::element_text(size = 7.2,
            family = "Arial", face = "plain"), legend.text = ggplot2::element_text(size = 6.8, family = "Arial",
            face = "plain"), legend.key.width = grid::unit(8.5, "mm"), legend.key.height = grid::unit(1.6,
            "mm"), plot.margin = ggplot2::margin(0.5, 0.3, 0, 0.3, unit = "mm"))
        if (!show_legend) {
            plot <- fig4_frame_umap(plot, paste0(program, " · ", c(PP01 = "Epithelial/cancer-cell",
                PP04 = "Myeloid/macrophage", PP08 = "Fibroblast/stromal")[[program]]), header_size = 7.2)
        }
        attr(plot, "renderer") <- "dittoSeq::dittoDimPlot"
        attr(plot, "program") <- program
        attr(plot, "score_limits") <- c(-2.5, 2.5)
        if (!show_legend)
            attr(plot, "umap_annotations") <- "outside-data-block"
        plot
    }
    make_program_map(sources, "PP08")
}

# Panel E
# Pass the prepared figure-source inputs shown in the function signature.
plot_4E <- function(top_decile) {
    fig4_theme <- function(base_size = 9) {
        ggplot2::theme_classic(base_size = base_size, base_family = "Arial") + ggplot2::theme(text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), axis.text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), axis.title = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), strip.text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), plot.title = ggplot2::element_blank(), plot.subtitle = ggplot2::element_blank())
    }
    fig4_celltype_labels <- function() {
        c(cancer_cell = "Cancer cell", fibroblast = "Fibroblast", t_cell = "T cell", macrophage = "Macrophage",
            dendritic = "Dendritic", endothelial = "Endothelial", b_cell = "B cell", mast = "Mast", myocyte = "Myocyte",
            unclassified = "Unclassified")
    }
    data <- top_decile
    labels <- fig4_celltype_labels()
    order <- c("cancer_cell", "macrophage", "dendritic", "endothelial", "fibroblast", "t_cell", "b_cell",
        "mast", "unclassified")
    data <- data[data$author_cell_compartment %in% order, ]
    data$program <- factor(data$program, levels = c("PP01", "PP04", "PP08"))
    data$celltype <- factor(unname(labels[data$author_cell_compartment]), levels = rev(unname(labels[order])))
    data$plot_log2_fold <- ifelse(is.finite(data$log2_fold_enrichment), pmax(data$log2_fold_enrichment,
        -4), -4)
    data$direction <- data$fold_enrichment >= 1
    data$point_color <- ifelse(data$direction, unname(c(PP01 = "#4477AA", PP04 = "#16857E", PP08 = "#CC6644")[as.character(data$program)]),
        "#B9C2C7")
    data$positive_label <- ifelse(data$fold_enrichment >= 1.25, ifelse(data$fold_enrichment >= 10, sprintf("%.0f×",
        data$fold_enrichment), sprintf("%.1f×", data$fold_enrichment)), "")
    plot <- ggplot2::ggplot(data, ggplot2::aes(y = celltype)) + ggplot2::geom_vline(xintercept = 0, colour = "#7A878D",
        linetype = 2, linewidth = 0.35) + ggplot2::geom_segment(ggplot2::aes(x = 0, xend = plot_log2_fold,
        yend = celltype), colour = "#CAD1D4", linewidth = 0.65, lineend = "round") + ggplot2::geom_point(ggplot2::aes(x = plot_log2_fold,
        colour = point_color), size = 2.1, alpha = 0.95) + ggplot2::geom_text(ggplot2::aes(x = plot_log2_fold,
        label = positive_label), nudge_x = 0.22, hjust = 0, family = "Arial", fontface = "plain", size = 1.75,
        colour = "#34454D", show.legend = FALSE) + ggplot2::facet_grid(. ~ program) + ggplot2::scale_colour_identity() +
        ggplot2::scale_x_continuous(limits = c(-4.25, 4.1), breaks = c(-4, 0, 4), labels = c("≤−4",
            "0", "4"), expand = c(0, 0)) + ggplot2::labs(x = "log2 observed / expected among top-score cells",
        y = NULL) + fig4_theme(7.2) + ggplot2::theme(axis.text.x = ggplot2::element_text(size = 7.5),
        axis.text.y = ggplot2::element_text(size = 7.8), axis.title.x = ggplot2::element_text(size = 8),
        axis.ticks.y = ggplot2::element_blank(), strip.background = ggplot2::element_rect(fill = "#EEF2F3",
            colour = "#BAC5C9", linewidth = 0.35), strip.text = ggplot2::element_text(size = 8, margin = ggplot2::margin(0.8,
            0, 0.8, 0, unit = "mm")), panel.spacing.x = grid::unit(3.5, "mm"), plot.margin = ggplot2::margin(0.5,
            2.5, 0.5, 0.5, unit = "mm"))
    attr(plot, "renderer") <- "ggplot2 top-decile compartment lollipop"
    attr(plot, "programs") <- c("PP01", "PP04", "PP08")
    attr(plot, "top_quantile") <- 0.9
    attr(plot, "minimum_compartment_cells") <- 50L
    plot
}

# Panel F
# Pass the prepared figure-source inputs shown in the function signature.
plot_4F <- function(patient_specificity, patient_summary) {
    fig4_theme <- function(base_size = 9) {
        ggplot2::theme_classic(base_size = base_size, base_family = "Arial") + ggplot2::theme(text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), axis.text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), axis.title = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), strip.text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), plot.title = ggplot2::element_blank(), plot.subtitle = ggplot2::element_blank())
    }
    data <- patient_specificity[patient_specificity$eligible, ]
    summary <- patient_summary
    target_labels <- c(PP01 = "Cancer cell", PP04 = "Macrophage", PP08 = "Fibroblast")
    data$program <- factor(data$program, levels = c("PP01", "PP04", "PP08"))
    summary$program <- factor(summary$program, levels = c("PP01", "PP04", "PP08"))
    summary$annotation <- sprintf("%d/%d positive\nBH-FDR = %s", summary$positive_donors, summary$n_donors,
        format.pval(summary$wilcoxon_fdr, digits = 2, eps = 0.001))
    annotation_y <- max(data$mean_delta) + 0.55
    plot_y_max <- max(data$mean_delta) + 1.15
    plot <- ggplot2::ggplot(data, ggplot2::aes(x = program, y = mean_delta)) + ggplot2::geom_hline(yintercept = 0,
        linetype = 2, colour = "#7A878D", linewidth = 0.4) + ggbeeswarm::geom_quasirandom(ggplot2::aes(colour = program),
        orientation = "x", width = 0.16, size = 2.15, alpha = 0.92, shape = 21, fill = "white", stroke = 0.7,
        show.legend = FALSE) + ggplot2::geom_errorbar(data = summary, ggplot2::aes(x = program, ymin = ci_low,
        ymax = ci_high), inherit.aes = FALSE, width = 0.15, linewidth = 0.85, colour = "#26343D") + ggplot2::geom_point(data = summary,
        ggplot2::aes(x = program, y = median_delta, fill = program), inherit.aes = FALSE, shape = 23,
        size = 3, colour = "#26343D", stroke = 0.65) + ggplot2::geom_text(data = summary, ggplot2::aes(x = program,
        y = annotation_y, label = annotation), inherit.aes = FALSE, family = "Arial", fontface = "plain",
        size = 2.3, lineheight = 0.92, colour = "#3F5058") + ggplot2::scale_fill_manual(values = c(PP01 = "#4477AA",
        PP04 = "#16857E", PP08 = "#CC6644")) + ggplot2::scale_colour_manual(values = c(PP01 = "#4477AA",
        PP04 = "#16857E", PP08 = "#CC6644")) + ggplot2::scale_x_discrete(labels = paste0(c("PP01", "PP04",
        "PP08"), "\n", unname(target_labels[c("PP01", "PP04", "PP08")])), expand = ggplot2::expansion(add = 0.45)) +
        ggplot2::scale_y_continuous(limits = c(-0.15, plot_y_max), breaks = seq(0, 6, by = 2), expand = c(0,
            0)) + ggplot2::labs(x = NULL, y = "Within-donor score difference") + fig4_theme(8) + ggplot2::theme(axis.text.x = ggplot2::element_text(size = 8,
        lineheight = 0.92), axis.text.y = ggplot2::element_text(size = 7.8), axis.title.y = ggplot2::element_text(size = 8,
        lineheight = 0.95), axis.ticks.x = ggplot2::element_blank(), legend.position = "none", plot.margin = ggplot2::margin(0.5,
        1, 0.5, 1, unit = "mm"))
    attr(plot, "renderer") <- "vertical donor dot-and-whisker with bootstrap median"
    attr(plot, "programs") <- c("PP01", "PP04", "PP08")
    attr(plot, "donor_counts") <- stats::setNames(summary$n_donors, summary$program)
    attr(plot, "all_positive") <- all(summary$positive_donors == summary$n_donors)
    attr(plot, "cell_level_p_values") <- FALSE
    plot
}

# Panel G
# Pass the prepared figure-source inputs shown in the function signature.
plot_4G <- function(anchor_expression, anchors) {
    fig4_theme <- function(base_size = 9) {
        ggplot2::theme_classic(base_size = base_size, base_family = "Arial") + ggplot2::theme(text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), axis.text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), axis.title = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), strip.text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), plot.title = ggplot2::element_blank(), plot.subtitle = ggplot2::element_blank())
    }
    fig4_celltype_labels <- function() {
        c(cancer_cell = "Cancer cell", fibroblast = "Fibroblast", t_cell = "T cell", macrophage = "Macrophage",
            dendritic = "Dendritic", endothelial = "Endothelial", b_cell = "B cell", mast = "Mast", myocyte = "Myocyte",
            unclassified = "Unclassified")
    }
    fig4_make_seurat_anchor_object <- function(anchor_expression, anchors) {
        genes <- anchors$gene_symbol[order(factor(anchors$program, levels = c("PP01", "PP04", "PP08")),
            anchors$anchor_order)]
        expression <- t(as.matrix(anchor_expression[, genes, drop = FALSE]))
        storage.mode(expression) <- "double"
        rownames(expression) <- genes
        colnames(expression) <- anchor_expression$cell_id
        counts <- Matrix::Matrix((expression > 0) * 1, sparse = TRUE)
        object <- suppressWarnings(Seurat::CreateSeuratObject(counts = counts, project = "Fig4Anchors",
            min.cells = 0, min.features = 0))
        data_layer <- Matrix::Matrix(expression * log(2), sparse = TRUE)
        object <- Seurat::SetAssayData(object, assay = "RNA", layer = "data", new.data = data_layer)
        labels <- fig4_celltype_labels()
        display <- unname(labels[anchor_expression$author_cell_compartment])
        display[is.na(display)] <- anchor_expression$author_cell_compartment[is.na(display)]
        main_order <- c("Cancer cell", "Macrophage", "Dendritic", "Endothelial", "Fibroblast", "T cell",
            "B cell", "Mast", "Unclassified")
        object$celltype_display <- factor(display, levels = main_order)
        retained_cells <- colnames(object)[!is.na(object$celltype_display)]
        object[, retained_cells]
    }
    anchors <- anchors
    anchors <- anchors[order(factor(anchors$program, levels = c("PP01", "PP04", "PP08")), anchors$anchor_order),
        ]
    object <- fig4_make_seurat_anchor_object(anchor_expression, anchors)
    feature_list <- split(anchors$gene_symbol, factor(anchors$program, levels = c("PP01", "PP04", "PP08")))
    names(feature_list) <- paste0(c("PP01", "PP04", "PP08"), "  ", c(PP01 = "Epithelial/cancer-cell",
        PP04 = "Myeloid/macrophage", PP08 = "Fibroblast/stromal"))
    plot <- suppressWarnings(Seurat::DotPlot(object, features = feature_list, group.by = "celltype_display",
        cols = c("#DCE7EC", "#B2182B"), col.min = -2.5, col.max = 2.5, dot.min = 0, dot.scale = 5.4,
        scale = TRUE)) + ggplot2::labs(x = NULL, y = NULL, colour = "Scaled average\nexpression", size = "% detected") +
        ggplot2::guides(colour = ggplot2::guide_colourbar(direction = "horizontal", title.position = "top",
            title.hjust = 0.5, barwidth = grid::unit(21, "mm"), barheight = grid::unit(1.8, "mm")), size = ggplot2::guide_legend(direction = "horizontal",
            title.position = "top", title.hjust = 0.5, nrow = 1, override.aes = list(colour = "#8E1D2C"))) +
        fig4_theme(7.5) + ggplot2::theme(axis.text.x = ggplot2::element_text(size = 7.5, angle = 45,
        hjust = 1, vjust = 1), axis.text.y = ggplot2::element_text(size = 7.7), axis.ticks = ggplot2::element_blank(),
        axis.line = ggplot2::element_blank(), strip.background = ggplot2::element_rect(fill = "#EEF2F3",
            colour = "#BAC5C9", linewidth = 0.35), strip.text = ggplot2::element_text(size = 7.6, margin = ggplot2::margin(0.7,
            0, 0.7, 0, unit = "mm")), legend.position = "bottom", legend.direction = "horizontal", legend.box = "horizontal",
        legend.box.just = "center", legend.title = ggplot2::element_text(size = 7), legend.text = ggplot2::element_text(size = 6.8),
        legend.key.height = grid::unit(2.8, "mm"), legend.spacing.x = grid::unit(1.2, "mm"), panel.grid = ggplot2::element_blank(),
        panel.background = ggplot2::element_blank(), plot.margin = ggplot2::margin(0.4, 0.8, 0.3, 0.5,
            unit = "mm"))
    attr(plot, "renderer") <- "Seurat::DotPlot"
    attr(plot, "programs") <- c("PP01", "PP04", "PP08")
    attr(plot, "anchors_per_program") <- 6L
    attr(plot, "genes") <- anchors$gene_symbol
    attr(plot, "annotation") <- "author_cell_compartment; n >= 50"
    plot
}

# Panel H
# Supply the corresponding complete revision tables: external_cox.tsv (adj),
# external_fixed_effect.tsv (pooled), external_support.tsv (support),
# fig1_reviewer_survival.tsv (screen), as required by the function signature.
plot_4H <- function(adj, pooled) {
    adj <- subset(adj, model_type == "covariate_adjusted")
    pooled <- subset(pooled, scope == "three_endpoint_exploratory")
    rows <- function(p) {
        d <- adj[match(paste(p, c("gse65858", "gse41613", "gse4676")), paste(adj$program, adj$cohort)),
            ]
        m <- subset(pooled, program == p)
        data.frame(hr = c(d$hr_per_sd, m$meta_hr), lo = c(d$ci_lower, m$meta_ci_lower), hi = c(d$ci_upper,
            m$meta_ci_upper), p = c(d$p, m$meta_p), q = c(d$fdr, NA))
    }
    label <- function(x, y, s, size = 7, align = "left", col = "#263947", bold = FALSE, rot = 0) grid::grid.text(s,
        x, y, just = align, rot = rot, gp = grid::gpar(fontfamily = "Arial", fontsize = size, col = col, fontface = if (bold)
            "bold"
        else "plain"))
    letter <- function(s) label(0.005, 0.966, s, 12, bold = TRUE)
    letter("H")
    label(0.04, 0.86, "Evidence across three protein programs", 8.4, bold = TRUE)
    for (i in 1:3) {
        p <- names(c(PP01 = "#4477AA", PP04 = "#16857E", PP08 = "#D66945"))[i]
        x <- 0.48 + (i - 1) * 0.207
        label(x, 0.71, p, 8, "centre", c(PP01 = "#4477AA", PP04 = "#16857E", PP08 = "#D66945")[i], TRUE)
        vals <- c(c("0.40", "0.39", "0.75")[i], c("13/13", "7/7", "14/14")[i], c("−1.19", "+0.19",
            "+0.47")[i], sprintf("%.2f", rows(p)$hr[4]))
        label(x, c(0.595, 0.49, 0.385, 0.28), vals, 8, "centre")
    }
    label(0.04, c(0.595, 0.49, 0.385, 0.28), c("Tumor RNA transfer (ρ)", "Localized donors", "Tumor–normal (Δ)",
        "Pooled HR*"), 7.2)
    label(0.04, 0.15, "* Exploratory summary of OS, DSS and MFS.", 6.9)
    label(0.04, 0.08, "Endpoint-specific estimates appear in Figures 1 and 5.", 6.9)
}
