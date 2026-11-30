# Figure 5

# Panel A
plot_5A <- function(context) {
    sources <- list(context = context)
    fig5_main_theme <- function(base_size = 9) {
        ggplot2::theme_classic(base_size = base_size, base_family = "Arial") + ggplot2::theme(text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), axis.text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), axis.title = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), strip.text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), plot.title = ggplot2::element_blank(), plot.subtitle = ggplot2::element_blank())
    }
    make_panel_a <- function(sources) {
        data <- sources$context
        data$program <- factor(data$program, levels = c("PP04", "PP08"))
        data$feature_key <- paste(data$program, sprintf("%02d", data$context_order), data$feature_label,
            sep = "|")
        ordered <- unlist(lapply(c("PP04", "PP08"), function(program) {
            rev(data$feature_key[data$program == program][order(data$context_order[data$program == program])])
        }), use.names = FALSE)
        data$feature_key <- factor(data$feature_key, levels = unique(ordered))
        data$rho_label <- sprintf("rₛ = %.2f", data$spearman_rho)
        display_fdr_bound <- ceiling(max(data$fdr) * 10000)/10000
        plot <- ggplot2::ggplot(data, ggplot2::aes(y = feature_key)) + ggplot2::geom_vline(xintercept = 0,
            colour = "#7A878D", linetype = 2, linewidth = 0.35) + ggplot2::geom_segment(ggplot2::aes(x = 0,
            xend = spearman_rho, yend = feature_key), colour = "#CED6D9", linewidth = 0.85, lineend = "round") +
            ggplot2::geom_point(ggplot2::aes(x = spearman_rho, fill = program), shape = 21, size = 3.25,
                colour = "white", stroke = 0.55, alpha = 0.96) + ggplot2::geom_text(ggplot2::aes(x = spearman_rho,
            label = rho_label), nudge_x = 0.035, hjust = 0, family = "Arial", fontface = "plain", size = 2.2,
            colour = "#34454D") + ggplot2::facet_wrap(~program, ncol = 1, scales = "free_y") + ggplot2::scale_fill_manual(values = c(PP04 = "#16857E",
            PP08 = "#CC6644")) + ggplot2::scale_y_discrete(labels = function(value) sub("^PP[0-9]+\\|[0-9]+\\|",
            "", value)) + ggplot2::scale_x_continuous(limits = c(0, 0.76), breaks = c(0, 0.3, 0.6), expand = c(0,
            0)) + ggplot2::labs(x = "Spearman correlation with program score", y = NULL, caption = paste0("Selected lineage-relevant positive correlations;\nall BH-FDR ≤ ",
            sub("^0", "", sprintf("%.4f", display_fdr_bound)))) + ggplot2::guides(fill = "none") + fig5_main_theme(7.6) +
            ggplot2::theme(axis.text.x = ggplot2::element_text(size = 7.5), axis.text.y = ggplot2::element_text(size = 7.2),
                axis.title.x = ggplot2::element_text(size = 7.8), axis.ticks.y = ggplot2::element_blank(),
                strip.background = ggplot2::element_rect(fill = "#EEF2F3", colour = "#BAC5C9", linewidth = 0.35),
                strip.text = ggplot2::element_text(size = 7.8, margin = ggplot2::margin(0.6, 0, 0.6,
                  0, unit = "mm")), legend.position = "none", plot.caption = ggplot2::element_text(family = "Arial",
                  face = "plain", size = 6.6, colour = "#3F5058", hjust = 0.5, margin = ggplot2::margin(1,
                    0, 0, 0, unit = "mm")), panel.spacing.y = grid::unit(1.8, "mm"), plot.margin = ggplot2::margin(0.4,
                  2.2, 0.4, 0.5, unit = "mm"))
        attr(plot, "renderer") <- "ggplot2 biological-context lollipop"
        attr(plot, "programs") <- c("PP04", "PP08")
        attr(plot, "all_positive") <- all(data$spearman_rho > 0)
        attr(plot, "all_fdr_supported") <- all(data$fdr < 0.05)
        attr(plot, "max_display_fdr") <- max(data$fdr)
        attr(plot, "effect_label") <- "Spearman r_s"
        attr(plot, "point_size_encoding") <- "constant"
        plot
    }
    plot <- make_panel_a(sources) + ggplot2::labs(caption = NULL) + ggplot2::theme(plot.caption = ggplot2::element_blank(),
        plot.margin = ggplot2::margin(0.4, 2.2, 0.8, 0.5, unit = "mm"))
    attr(plot, "bottom_annotation_removed") <- TRUE
    plot
}

# Panel B

plot_5B <- function(adj, pooled) {
    adj <- subset(adj, model_type == "covariate_adjusted")
    pooled <- subset(pooled, scope == "three_endpoint_exploratory")
    fmtp <- function(x) ifelse(is.na(x), "—", ifelse(x < 0.001, "<0.001", sprintf("%.3f", x)))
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
    rect <- function(x, y, w, h, fill, col = NA) grid::grid.rect(x, y, w, h, gp = grid::gpar(fill = fill, col = col))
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
    letter("B")
    x <- c(0.034, 0.16, 0.37, 0.62, 0.825, 0.916)
    label(x, 0.822, c("Program", "Cohort / endpoint", "n/events", "HR (95% CI)", "P", "BH q"), 7, bold = TRUE)
    for (k in 1:2) {
        p <- c("PP04", "PP08")[k]
        d <- rows(p)
        yy <- 0.739 - (k - 1) * 0.353 - (0:3) * 0.079
        rect(0.497, yy[4], 0.94, 0.074, if (k == 1)
            "#EAF3F1"
        else "#F7EEEA")
        label(x[1], yy, rep(p, 4), 7.2, col = c(PP01 = "#4477AA", PP04 = "#16857E", PP08 = "#D66945")[p])
        label(x[2], yy, c("65858 OS", "41613 DSS", "4676 MFS*", "Pooled*"), 7)
        label(x[3], yy, c("270/94", "97/30", "38/17", "3 cohorts"), 7)
        forest(d, yy, 0.48, 0.61, c(PP01 = "#4477AA", PP04 = "#16857E", PP08 = "#D66945")[p])
        label(x[4], yy, sprintf("%.2f (%.2f–%.2f)", d$hr, d$lo, d$hi), 6.9)
        label(x[5], yy, fmtp(d$p), 6.7)
        label(x[6], yy, fmtp(d$q), 6.7)
    }
    label(0.035, 0.053, "* Exploratory. HR per SD of the fixed program score.", 7)
}

# Panel C
plot_5C <- function(marker_expression, markers) {
    stopifnot(is.logical(markers$priority_display), !anyNA(markers$priority_display))
    gene_labels <- stats::setNames(ifelse(markers$priority_display,
        paste0(markers$gene_symbol, "*"), markers$gene_symbol), markers$gene_symbol)
    sources <- list(marker_expression = marker_expression, markers = markers)
    fig5_main_theme <- function(base_size = 9) {
        ggplot2::theme_classic(base_size = base_size, base_family = "Arial") + ggplot2::theme(text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), axis.text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), axis.title = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), strip.text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), plot.title = ggplot2::element_blank(), plot.subtitle = ggplot2::element_blank())
    }
    fig5_main_celltype_labels <- function() {
        c(cancer_cell = "Cancer cell", macrophage = "Macrophage", dendritic = "Dendritic", endothelial = "Endothelial",
            fibroblast = "Fibroblast", t_cell = "T cell", b_cell = "B cell", mast = "Mast", unclassified = "Unclassified")
    }
    fig5_main_make_seurat_object <- function(sources) {
        markers <- sources$markers
        genes <- markers$gene_symbol[order(match(markers$program, c("PP04", "PP08")), markers$marker_order)]
        input <- sources$marker_expression
        expression <- t(as.matrix(input[, genes, drop = FALSE]))
        storage.mode(expression) <- "double"
        rownames(expression) <- genes
        colnames(expression) <- input$cell_id
        counts <- Matrix::Matrix((expression > 0) * 1, sparse = TRUE)
        object <- suppressWarnings(Seurat::CreateSeuratObject(counts = counts, project = "Fig5MainMarkers",
            min.cells = 0, min.features = 0))
        object <- Seurat::SetAssayData(object, assay = "RNA", layer = "data", new.data = Matrix::Matrix(expression *
            log(2), sparse = TRUE))
        labels <- fig5_main_celltype_labels()
        display <- unname(labels[input$author_cell_compartment])
        display[is.na(display)] <- input$author_cell_compartment[is.na(display)]
        object$celltype_display <- factor(display, levels = unname(labels))
        keep <- colnames(object)[!is.na(object$celltype_display)]
        object[, keep]
    }
    make_panel_c <- function(sources) {
        markers <- sources$markers
        markers <- markers[order(match(markers$program, c("PP04", "PP08")), markers$marker_order), ]
        object <- fig5_main_make_seurat_object(sources)
        feature_list <- split(markers$gene_symbol, factor(markers$program, levels = c("PP04", "PP08")))
        names(feature_list) <- c("PP04  Macrophage-enriched candidates", "PP08  Fibroblast-enriched candidates")
        plot <- suppressWarnings(Seurat::DotPlot(object, features = feature_list, group.by = "celltype_display",
            cols = c("#DDE9EE", "#B2182B"), col.min = -2.5, col.max = 2.5, dot.min = 0, dot.scale = 6,
            scale = TRUE)) + ggplot2::scale_x_discrete(labels = gene_labels) + ggplot2::labs(x = NULL, y = NULL, colour = "Scaled average\nexpression",
            size = "% detected") + ggplot2::guides(colour = ggplot2::guide_colourbar(direction = "horizontal",
            title.position = "top", title.hjust = 0.5, barwidth = grid::unit(28, "mm"), barheight = grid::unit(2,
                "mm")), size = ggplot2::guide_legend(direction = "horizontal", title.position = "top",
            title.hjust = 0.5, nrow = 1, override.aes = list(colour = "#8E1D2C"))) + fig5_main_theme(8) +
            ggplot2::theme(axis.text.x = ggplot2::element_text(size = 7.6, angle = 42, hjust = 1, vjust = 1),
                axis.text.y = ggplot2::element_text(size = 8.2), axis.ticks = ggplot2::element_blank(),
                axis.line = ggplot2::element_blank(), strip.background = ggplot2::element_rect(fill = "#EEF2F3",
                  colour = "#BAC5C9", linewidth = 0.35), strip.text = ggplot2::element_text(size = 8.4,
                  margin = ggplot2::margin(0.7, 0, 0.7, 0, unit = "mm")), legend.position = "bottom",
                legend.direction = "horizontal", legend.box = "horizontal", legend.box.just = "center",
                legend.title = ggplot2::element_text(size = 7.6), legend.text = ggplot2::element_text(size = 7.2),
                legend.key.height = grid::unit(2.8, "mm"), legend.spacing.x = grid::unit(1.5, "mm"),
                panel.grid = ggplot2::element_blank(), panel.background = ggplot2::element_blank(), plot.margin = ggplot2::margin(0.4,
                  1, 0.4, 0.6, unit = "mm"))
        attr(plot, "renderer") <- "Seurat::DotPlot target-localized HPA-supported markers"
        attr(plot, "programs") <- c("PP04", "PP08")
        attr(plot, "markers_per_program") <- lengths(feature_list)
        attr(plot, "cells") <- nrow(sources$marker_expression)
        attr(plot, "strip_labels") <- names(feature_list)
        plot
    }
    plot <- make_panel_c(sources) + ggplot2::theme(panel.border = ggplot2::element_rect(fill = NA, colour = "#26343D",
        linewidth = 0.45), panel.grid.major = ggplot2::element_blank(), panel.grid.minor = ggplot2::element_blank(),
        panel.background = ggplot2::element_blank(), axis.line = ggplot2::element_blank())
    attr(plot, "panel_border") <- TRUE
    attr(plot, "panel_grid") <- FALSE
    plot
}

# Panel D
plot_5D <- function(markers) {
    fig5_main_theme <- function(base_size = 9) {
        ggplot2::theme_classic(base_size = base_size, base_family = "Arial") + ggplot2::theme(text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), axis.text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), axis.title = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), strip.text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), plot.title = ggplot2::element_blank(), plot.subtitle = ggplot2::element_blank())
    }
    stopifnot(is.logical(markers$priority_display), !anyNA(markers$priority_display))
    data <- markers
    data$gene_label <- ifelse(data$priority_display, paste0(data$gene_symbol, "*"), data$gene_symbol)
    data$program <- factor(data$program, levels = c("PP04", "PP08"))
    data$program_label <- factor(paste0(data$program, "  ", c(PP04 = "Macrophage", PP08 = "Fibroblast")[data$program]),
        levels = c("PP04  Macrophage", "PP08  Fibroblast"))
    data$target_detected <- 100 * data$target_pct
    plot <- ggplot2::ggplot(data, ggplot2::aes(x = protein_loading_rank, y = target_delta, label = gene_label,
        size = target_detected, fill = program)) + ggplot2::geom_point(shape = 21, colour = "white",
        stroke = 0.55, alpha = 0.95) + ggrepel::geom_text_repel(family = "Arial", fontface = "plain",
        size = 2.15, colour = "#26343D", box.padding = 0.26, point.padding = 0.18, min.segment.length = 0,
        segment.size = 0.25, segment.color = "#AAB6BB", max.overlaps = Inf, seed = 1805, force = 1.4,
        max.time = 4, max.iter = 80000) + ggplot2::facet_wrap(~program_label, ncol = 1, scales = "free_y") + ggplot2::scale_fill_manual(values = c(PP04 = "#16857E",
        PP08 = "#CC6644"), guide = "none") + ggplot2::scale_size_continuous(name = "% target cells detected",
        limits = c(0, 100), range = c(2.2, 5.2), breaks = c(25, 50, 75)) + ggplot2::scale_x_reverse(limits = c(31,
        0), breaks = c(30, 20, 10, 1), expand = c(0, 0)) +
        ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.13, 0.13))) +
        ggplot2::guides(size = ggplot2::guide_legend(override.aes = list(shape = 21, fill = "#73868D", colour = "white"))) +
        ggplot2::labs(x = "NMF loading rank (1 = highest)",
        y = "Target-cell Δ expression") + fig5_main_theme(7.8) + ggplot2::theme(axis.text = ggplot2::element_text(size = 7.4),
        axis.title = ggplot2::element_text(size = 7.7), strip.background = ggplot2::element_rect(fill = "#EEF2F3",
            colour = "#BAC5C9", linewidth = 0.35), strip.text = ggplot2::element_text(size = 7.8, margin = ggplot2::margin(0.5,
            0, 0.5, 0, unit = "mm")), legend.position = "bottom", legend.direction = "horizontal", legend.title = ggplot2::element_text(size = 7),
        legend.text = ggplot2::element_text(size = 6.8), legend.key.height = grid::unit(2.5, "mm"), panel.spacing.y = grid::unit(1.6,
            "mm"), plot.margin = ggplot2::margin(0.4, 0.8, 0.3, 0.6, unit = "mm"))
    attr(plot, "renderer") <- "ggrepel protein-loading versus target-localization prioritization map"
    attr(plot, "programs") <- c("PP04", "PP08")
    attr(plot, "genes") <- data$gene_symbol
    attr(plot, "outcome_independent") <- TRUE
    attr(plot, "x_encoding") <- "actual NMF loading rank; 1 highest"
    plot
}

# Panel E
plot_5E <- function(candidates, compact = TRUE) {
    fig5_main_theme <- function(base_size = 9) {
        ggplot2::theme_classic(base_size = base_size, base_family = "Arial") + ggplot2::theme(text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), axis.text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), axis.title = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), strip.text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), plot.title = ggplot2::element_blank(), plot.subtitle = ggplot2::element_blank())
    }
    fig5_variant_spread_label_y <- function(y, min_gap, lower, upper) {
        order_index <- order(y)
        spread <- y[order_index]
        spread[1L] <- max(spread[1L], lower)
        if (length(spread) > 1L) {
            for (index in 2:length(spread)) {
                spread[index] <- max(spread[index], spread[index - 1L] + min_gap)
            }
        }
        if (spread[length(spread)] > upper) {
            spread[length(spread)] <- upper
            if (length(spread) > 1L) {
                for (index in (length(spread) - 1L):1L) {
                  spread[index] <- min(spread[index], spread[index + 1L] - min_gap)
                }
            }
        }
        if (spread[1L] < lower - 1e-10)
            stop("PP04 label rails do not fit")
        output <- numeric(length(y))
        output[order_index] <- spread
        output
    }
    fig5_variant_make_pp04_label_rails <- function(labels, min_gap = 0.78, lower = 0.65, upper = 9.5) {
        output <- labels
        highest_effect <- order(-output$protein_paired_effect, output$gene_symbol)
        output$label_side <- "right"
        output$label_side[highest_effect[seq_len(6L)]] <- "left"
        output$label_x <- ifelse(output$label_side == "left", -0.08, 1.4)
        output$label_hjust <- ifelse(output$label_side == "left", 1, 0)
        output$segment_x <- ifelse(output$label_side == "left", -0.04, 1.36)
        output$label_y <- ave(output$volcano_y, output$label_side, FUN = function(values) {
            fig5_variant_spread_label_y(values, min_gap, lower, upper)
        })
        output
    }
    fig5_variant_volcano_label_candidates <- function(data, compact = TRUE) {
        data[fig5_variant_bool(data$concordant_tumor_up), , drop = FALSE]
    }
    fig5_variant_bool <- function(value) {
        if (is.logical(value))
            return(value)
        tolower(as.character(value)) %in% c("true", "t", "1", "yes")
    }
    programs <- c("PP04", "PP08")
    data <- candidates[candidates$program %in% programs, , drop = FALSE]
    data$program <- factor(data$program, levels = programs)
    data$concordant_tumor_up <- fig5_variant_bool(data$concordant_tumor_up)
    data$ih_reliable <- fig5_variant_bool(data$ih_reliable)
    data$drug_target_class <- fig5_variant_bool(data$drug_target_class)
    data$volcano_y <- -log10(pmax(data$protein_paired_fdr, .Machine$double.xmin))
    data$ih_status <- factor(ifelse(data$ih_reliable, "Reliable IH", "Other / unknown IH"), levels = c("Other / unknown IH",
        "Reliable IH"))
    data$drug_status <- factor(ifelse(data$drug_target_class, "Drug-target annotation", "No drug-target annotation"),
        levels = c("No drug-target annotation", "Drug-target annotation"))
    x_min <- min(-0.35, floor((min(data$protein_paired_effect, na.rm = TRUE) - 0.05) * 10)/10)
    x_max <- ceiling((max(data$protein_paired_effect, na.rm = TRUE) + 0.65) * 10)/10
    y_max <- ceiling((max(data$volcano_y, na.rm = TRUE) + 3) * 2)/2
    rna_limit <- ceiling(max(abs(data$rna_paired_effect), na.rm = TRUE) * 2)/2
    labels <- fig5_variant_volcano_label_candidates(data, compact)
    labels$label_side <- NA
    for (program in programs) {
        indices <- which(as.character(labels$program) == program)
        ordered <- indices[order(labels$volcano_y[indices], labels$protein_paired_effect[indices], labels$protein_loading_rank[indices])]
        labels$label_side[ordered] <- rep(c("left", "right"), length.out = length(ordered))
    }
    pp04_rails <- fig5_variant_make_pp04_label_rails(labels[as.character(labels$program) == "PP04", ,
        drop = FALSE])
    pp08_labels <- labels[as.character(labels$program) == "PP08", , drop = FALSE]
    pp08_repel_data <- data[as.character(data$program) == "PP08", , drop = FALSE]
    pp08_label_match <- match(pp08_repel_data$gene_symbol, pp08_labels$gene_symbol)
    pp08_repel_data$repel_label <- ifelse(is.na(pp08_label_match), "", as.character(pp08_labels$gene_symbol[pp08_label_match]))
    pp08_repel_data$repel_side <- ifelse(is.na(pp08_label_match), NA, pp08_labels$label_side[pp08_label_match])
    pp08_repel_data$repel_hjust <- 0.5
    pp08_repel_data$repel_hjust[pp08_repel_data$repel_side == "left" & !is.na(pp08_repel_data$repel_side)] <- 1
    pp08_repel_data$repel_hjust[pp08_repel_data$repel_side == "right" & !is.na(pp08_repel_data$repel_side)] <- 0
    pp08_repel_data$repel_nudge_x <- 0
    pp08_repel_data$repel_nudge_x[pp08_repel_data$repel_side == "left" & !is.na(pp08_repel_data$repel_side)] <- -0.24
    pp08_repel_data$repel_nudge_x[pp08_repel_data$repel_side == "right" & !is.na(pp08_repel_data$repel_side)] <- 0.24
    label_counts <- vapply(programs, function(program) sum(as.character(labels$program) == program),
        integer(1))
    facet_labels <- stats::setNames(paste0(programs, " · ", unname(c(PP04 = "Myeloid / neutrophil",
        PP08 = "Stromal / ECM")[programs]), "\n", label_counts, " concordant proteins"), programs)
    plot <- ggplot2::ggplot(data, ggplot2::aes(x = protein_paired_effect, y = volcano_y)) + ggplot2::geom_vline(xintercept = 0.25,
        linetype = 3, linewidth = 0.35, colour = "#66777E") + ggplot2::geom_vline(xintercept = 0, linewidth = 0.25,
        colour = "#AEB9BD") + ggplot2::geom_hline(yintercept = -log10(0.05), linetype = 3, linewidth = 0.35,
        colour = "#66777E") + ggplot2::geom_point(ggplot2::aes(fill = rna_paired_effect, colour = ih_status,
        shape = drug_status), size = if (compact)
        2.25
    else 2.7, stroke = 0.85, alpha = 0.94) + ggplot2::geom_segment(data = pp04_rails, ggplot2::aes(x = protein_paired_effect,
        y = volcano_y, xend = segment_x, yend = label_y), inherit.aes = FALSE, linewidth = 0.18, colour = "#9AA7AC") +
        ggplot2::geom_text(data = pp04_rails, ggplot2::aes(x = label_x, y = label_y, label = gene_symbol,
            hjust = label_hjust), inherit.aes = FALSE, family = "Arial", fontface = "plain", size = if (compact)
            1.4
        else 1.8, colour = "#26343D") + ggrepel::geom_text_repel(data = pp08_repel_data, ggplot2::aes(label = repel_label,
        hjust = repel_hjust), family = "Arial", fontface = "plain", size = if (compact)
        1.4
    else 1.8, colour = "#26343D", show.legend = FALSE, box.padding = grid::unit(0.65, "mm"), point.padding = grid::unit(1.1,
        "mm"), min.segment.length = 0, segment.size = 0.18, segment.color = "#9AA7AC", max.overlaps = Inf,
        nudge_x = pp08_repel_data$repel_nudge_x, direction = "y", seed = 506, force = 8, force_pull = 0.05,
        max.time = 30, max.iter = 1e+05) + ggplot2::facet_wrap(~program, nrow = 1, labeller = ggplot2::as_labeller(facet_labels)) +
        ggplot2::scale_fill_gradient2(low = "#3F79A6", mid = "#F7F7F7", high = "#D05F51", midpoint = 0,
            limits = c(-rna_limit, rna_limit), name = "RNA effect") + ggplot2::scale_colour_manual(values = c(`Other / unknown IH` = "#B7C1C5",
        `Reliable IH` = "#1D2E35"), labels = c("Other / unknown", "Reliable"), name = "IH") + ggplot2::scale_shape_manual(values = c(`No drug-target annotation` = 21,
        `Drug-target annotation` = 22), labels = c("No", "Yes"), name = "Drug target") + ggplot2::scale_x_continuous(limits = c(x_min,
        x_max), expand = ggplot2::expansion(mult = c(0, 0.015))) + ggplot2::scale_y_continuous(limits = c(0,
        y_max), expand = ggplot2::expansion(mult = c(0, 0.015))) + ggplot2::labs(x = "Protein paired tumor−normal effect (SD)",
        y = expression(-log[10]("protein q")), caption = NULL) + fig5_main_theme(if (compact)
        6.5
    else 7.5) + ggplot2::theme(axis.text = ggplot2::element_text(size = if (compact)
        7
    else 7.5), axis.title = ggplot2::element_text(size = if (compact)
        7.4
    else 8), strip.background = ggplot2::element_rect(fill = "#EEF2F3", colour = "#BAC5C9", linewidth = 0.35),
        strip.text = ggplot2::element_text(size = if (compact)
            8.1
        else 8.6, lineheight = 0.92, margin = ggplot2::margin(0.45, 0, 0.45, 0, unit = "mm")), legend.position = "bottom",
        legend.direction = "horizontal", legend.box = "horizontal", legend.title = ggplot2::element_text(size = 6.2),
        legend.text = ggplot2::element_text(size = 5.8), legend.key.height = grid::unit(2, "mm"), legend.key.width = grid::unit(3.5,
            "mm"), plot.caption = ggplot2::element_blank(), panel.grid = ggplot2::element_blank(), plot.margin = ggplot2::margin(0.5,
            0.8, 0.8, 0.6, unit = "mm")) + ggplot2::guides(fill = ggplot2::guide_colourbar(direction = "horizontal",
        title.position = "top", barwidth = grid::unit(if (compact)
            16
        else 22, "mm"), barheight = grid::unit(1.8, "mm"), order = 1), colour = ggplot2::guide_legend(direction = "horizontal",
        title.position = "top", order = 2, override.aes = list(shape = 21, fill = "white", size = 2.2)),
        shape = ggplot2::guide_legend(direction = "horizontal", title.position = "top", order = 3, override.aes = list(fill = "white",
            colour = "#1D2E35", size = 2.2)))
    attr(plot, "renderer") <- "dual protein-centric paired tumor-normal volcano"
    attr(plot, "programs") <- programs
    attr(plot, "candidate_n") <- as.integer(nrow(data))
    attr(plot, "x_variable") <- "protein_paired_effect"
    attr(plot, "y_variable") <- "protein_paired_fdr"
    attr(plot, "rna_fill_variable") <- "rna_paired_effect"
    attr(plot, "effect_threshold") <- 0.25
    attr(plot, "fdr_threshold") <- 0.05
    attr(plot, "label_candidate_n") <- as.integer(nrow(labels))
    attr(plot, "label_counts") <- label_counts
    attr(plot, "label_method") <- "PP04 deterministic rails; PP08 ggrepel"
    attr(plot, "pp04_label_layout") <- "deterministic two-rail"
    attr(plot, "pp04_label_counts") <- c(left = 6L, right = 6L)
    attr(plot, "pp04_label_rail_x") <- c(left = -0.08, right = 1.4)
    attr(plot, "pp04_label_min_gap") <- 0.78
    attr(plot, "label_repel_programs") <- "PP08"
    attr(plot, "label_obstacle_n") <- as.integer(nrow(pp08_repel_data))
    attr(plot, "label_nudge_x_abs") <- 0.24
    attr(plot, "label_box_padding_mm") <- 0.65
    attr(plot, "label_point_padding_mm") <- 1.1
    attr(plot, "label_force") <- 8
    attr(plot, "shape_legend_values") <- c(circle = 21, square = 22)
    attr(plot, "legend_encodings") <- c("RNA paired effect", "IH reliability", "Drug-target annotation")
    attr(plot, "strip_text_pt") <- 8.1
    attr(plot, "axis_text_pt") <- 7
    attr(plot, "bottom_caption") <- FALSE
    attr(plot, "antibody_count_displayed") <- FALSE
    attr(plot, "nmf_size_displayed") <- FALSE
    attr(plot, "outcome_independent") <- TRUE
    plot
}
