# Figure 3

# Panel A
# Pass the prepared figure-source inputs shown in the function signature.
plot_3A <- function(enrichment) {
    fig3_theme <- function(base_size = 9) {
        ggplot2::theme_classic(base_size = base_size, base_family = "Arial") + ggplot2::theme(text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), axis.text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), axis.title = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), strip.text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), plot.title = ggplot2::element_blank(), plot.subtitle = ggplot2::element_blank())
    }
    fig3_program_labels <- function() {
        stats::setNames(c("Keratinization", "RNA processing", "Mitochondrial", "Myeloid/neutrophil",
            "Epithelial diff.", "Secretory ER–Golgi", "T/NK immune", "Stromal/ECM"), sprintf("PP%02d",
            1:8))
    }
    fig3_program_colors <- function() {
        stats::setNames(c("#4477AA", "#66CCEE", "#5B5BA8", "#16857E", "#CCBB44", "#AA3377", "#228833",
            "#CC6644"), sprintf("PP%02d", 1:8))
    }
    programs <- c("PP01", "PP04", "PP08")
    colors <- fig3_program_colors()
    labels <- fig3_program_labels()
    enrichment <- enrichment[enrichment$program %in% programs, ]
    enrichment$program <- factor(enrichment$program, levels = programs)
    enrichment <- enrichment[order(enrichment$program, enrichment$term_order), ]
    enrichment$gene_ratio <- enrichment$overlap_fraction_program
    build_program_plot <- function(program, show_legend = FALSE) {
        frame <- enrichment[enrichment$program == program, ]
        frame$pathway_label <- vapply(frame$display_label, function(value) {
            paste(strwrap(value, width = 17), collapse = "\n")
        }, character(1))
        frame$pathway_label <- factor(frame$pathway_label, levels = rev(frame$pathway_label))
        frame$facet <- factor(paste0(program, "  ", labels[program]), levels = paste0(program, "  ",
            labels[program]))
        ggplot2::ggplot(frame, ggplot2::aes(gene_ratio, pathway_label)) + ggplot2::geom_point(ggplot2::aes(colour = -log10(fdr),
            size = overlap_n), alpha = 0.96) + ggplot2::geom_text(ggplot2::aes(label = sprintf("OR %.1f",
            odds_ratio)), nudge_x = 0.022, hjust = 0, family = "Arial", fontface = "plain", size = 1.55,
            colour = "#26343D", show.legend = FALSE) + ggplot2::facet_wrap(~facet, nrow = 1) + ggplot2::scale_x_continuous(limits = c(0,
            0.43), breaks = c(0, 0.2, 0.4), labels = scales::percent_format(accuracy = 1), expand = c(0,
            0)) + ggplot2::scale_colour_gradient(low = "#E7C55E", high = "#762A83", limits = c(0, 50),
            oob = scales::squish, name = "−log10 FDR") + ggplot2::scale_size_continuous(range = c(1.8,
            4.8), limits = c(0, 70), breaks = c(10, 30, 50), name = "Overlap (n)") + ggplot2::labs(x = "Gene ratio",
            y = NULL) + fig3_theme(6.5) + ggplot2::theme(axis.text.x = ggplot2::element_text(size = 5.7),
            axis.text.y = ggplot2::element_text(size = 5.25, lineheight = 0.9), axis.title.x = ggplot2::element_text(size = 6),
            axis.ticks.y = ggplot2::element_blank(), strip.background = ggplot2::element_rect(fill = scales::alpha(colors[program],
                0.12), colour = colors[program], linewidth = 0.45), strip.text = ggplot2::element_text(size = 6,
                colour = colors[program], margin = ggplot2::margin(0.9, 0.5, 0.9, 0.5, unit = "mm")),
            legend.position = if (show_legend)
                "bottom"
            else "none", legend.box = "horizontal", legend.title = ggplot2::element_text(size = 5.3),
            legend.text = ggplot2::element_text(size = 5), legend.key.height = grid::unit(2.4, "mm"),
            legend.key.width = grid::unit(3, "mm"), plot.margin = ggplot2::margin(0.2, 1.2, 0.2, 0.5,
                unit = "mm")) + ggplot2::guides(colour = ggplot2::guide_colourbar(order = 1, direction = "horizontal",
            title.position = "top", barheight = grid::unit(1.5, "mm"), barwidth = grid::unit(17, "mm")),
            size = ggplot2::guide_legend(order = 2, direction = "horizontal", title.position = "top",
                nrow = 1, override.aes = list(colour = "#6C7980")))
    }
    legend_plot <- build_program_plot(programs[1], show_legend = TRUE)
    shared_legend <- cowplot::get_legend(legend_plot)
    program_grobs <- lapply(programs, function(program) {
        ggplot2::ggplotGrob(build_program_plot(program, show_legend = FALSE))
    })
    body <- gridExtra::arrangeGrob(grobs = program_grobs, nrow = 1)
    output <- gridExtra::arrangeGrob(body, shared_legend, ncol = 1, heights = grid::unit(c(44, 9), "mm"))
    attr(output, "renderer") <- "cowplot shared-legend enrichment dotplot"
    attr(output, "programs") <- programs
    attr(output, "pathways_per_program") <- 5L
    attr(output, "x_metric") <- "gene ratio"
    attr(output, "enrichment_test") <- "MSigDB over-representation analysis; BH-FDR"
    output
}

# Panel B
# Pass the prepared figure-source inputs shown in the function signature.
plot_3B <- function(transfer_edges) {
    fig3_plain_gp <- function(size = 9, color = "#26343D") {
        grid::gpar(fontfamily = "Arial", fontsize = size, fontface = "plain", col = color)
    }
    fig3_program_labels <- function() {
        stats::setNames(c("Keratinization", "RNA processing", "Mitochondrial", "Myeloid/neutrophil",
            "Epithelial diff.", "Secretory ER–Golgi", "T/NK immune", "Stromal/ECM"), sprintf("PP%02d",
            1:8))
    }
    fig3_program_colors <- function() {
        stats::setNames(c("#4477AA", "#66CCEE", "#5B5BA8", "#16857E", "#CCBB44", "#AA3377", "#228833",
            "#CC6644"), sprintf("PP%02d", 1:8))
    }
    data <- transfer_edges[order(factor(transfer_edges$program, levels = c("PP01", "PP04",
        "PP08")), transfer_edges$loading_rank), ]
    graph <- igraph::graph_from_data_frame(data.frame(from = data$program, to = data$gene_symbol, weight = data$weight),
        directed = FALSE)
    colors <- fig3_program_colors()
    labels <- fig3_program_labels()
    centers <- c(PP01 = pi/2, PP04 = pi/2 + 2 * pi/3, PP08 = pi/2 + 4 * pi/3)
    coordinates <- matrix(NA, nrow = igraph::vcount(graph), ncol = 2, dimnames = list(igraph::V(graph)$name,
        c("x", "y")))
    gene_program <- stats::setNames(data$program, data$gene_symbol)
    for (program in c("PP01", "PP04", "PP08")) {
        coordinates[program, ] <- 0.25 * c(cos(centers[[program]]), sin(centers[[program]]))
        genes <- data$gene_symbol[data$program == program]
        spread <- if (program == "PP01")
            1.03
        else 0.76
        angles <- seq(centers[[program]] - spread, centers[[program]] + spread, length.out = length(genes))
        coordinates[genes, ] <- cbind(cos(angles), sin(angles))
    }
    vertex_names <- igraph::V(graph)$name
    is_program <- vertex_names %in% c("PP01", "PP04", "PP08")
    vertex_program <- ifelse(is_program, vertex_names, unname(gene_program[vertex_names]))
    edge_program <- data$program[match(paste(igraph::ends(graph, igraph::E(graph))[, 1], igraph::ends(graph,
        igraph::E(graph))[, 2]), paste(data$program, data$gene_symbol))]
    if (anyNA(edge_program)) {
        ends <- igraph::ends(graph, igraph::E(graph))
        edge_program <- ifelse(ends[, 1] %in% c("PP01", "PP04", "PP08"), ends[, 1], ends[, 2])
    }
    edge_width <- scales::rescale(igraph::E(graph)$weight, to = c(0.75, 3.2))
    plot_function <- local({
        graph_to_draw <- graph
        layout_to_draw <- coordinates
        vertex_fill <- unname(colors[vertex_program])
        vertex_frame <- unname(colors[vertex_program])
        gene_names <- vertex_names[!is_program]
        gene_xy <- layout_to_draw[gene_names, , drop = FALSE]
        edge_col <- grDevices::adjustcolor(unname(colors[edge_program]), alpha.f = 0.53)
        edge_lwd <- edge_width
        function() {
            old_par <- graphics::par(family = "Arial", mar = c(0.2, 0.2, 0.2, 0.2), xpd = NA)
            on.exit(graphics::par(old_par), add = TRUE)
            igraph::plot.igraph(graph_to_draw, layout = layout_to_draw, rescale = FALSE, xlim = c(-1.48,
                1.48), ylim = c(-1.32, 1.32), asp = 1, vertex.size = ifelse(is_program, 20, 4.7), vertex.color = vertex_fill,
                vertex.frame.color = vertex_frame, vertex.label = NA, edge.width = edge_lwd, edge.color = edge_col,
                edge.curved = 0.07, edge.arrow.mode = 0)
            for (gene in gene_names) {
                x <- gene_xy[gene, 1]
                y <- gene_xy[gene, 2]
                radius <- sqrt(x^2 + y^2)
                x_text <- 1.13 * x/radius
                y_text <- 1.13 * y/radius
                position <- if (x > 0.22)
                  4L
                else if (x < -0.22)
                  2L
                else if (y >= 0)
                  3L
                else 1L
                graphics::text(x_text, y_text, labels = gene, pos = position, offset = 0.1, cex = 0.34,
                  family = "Arial", col = "#1E2B32", xpd = NA)
            }
        }
    })
    graph_grob <- gridGraphics::echoGrob(plot_function, name = "fig3_panel_b_circular_bipartite")
    legend_children <- grid::gList()
    for (index in seq_along(c("PP01", "PP04", "PP08"))) {
        program <- c("PP01", "PP04", "PP08")[index]
        x <- (index - 0.5)/length(c("PP01", "PP04", "PP08"))
        legend_children <- grid::gList(legend_children, grid::pointsGrob(x = grid::unit(x, "npc"), y = grid::unit(0.82,
            "npc"), pch = 21, size = grid::unit(2.5, "mm"), gp = grid::gpar(fill = colors[program], col = colors[program],
            lwd = 0.5)), grid::textGrob(paste0(program, "\n", labels[program]), x = grid::unit(x, "npc"),
            y = grid::unit(0.5, "npc"), just = c("center", "center"), gp = fig3_plain_gp(5.4)))
    }
    legend_children <- grid::gList(legend_children, grid::segmentsGrob(x0 = grid::unit(0.36, "npc"),
        x1 = grid::unit(0.43, "npc"), y0 = grid::unit(0.15, "npc"), y1 = grid::unit(0.15, "npc"), gp = grid::gpar(col = "#7A8C94",
            lwd = 0.8)), grid::segmentsGrob(x0 = grid::unit(0.47, "npc"), x1 = grid::unit(0.54, "npc"),
        y0 = grid::unit(0.15, "npc"), y1 = grid::unit(0.15, "npc"), gp = grid::gpar(col = "#7A8C94",
            lwd = 2.8)), grid::textGrob("NMF loading", x = grid::unit(0.64, "npc"), y = grid::unit(0.15,
        "npc"), just = c("center", "center"), gp = fig3_plain_gp(5.2, "#52636C")))
    legend <- grid::gTree(children = legend_children, name = "fig3_panel_b_external_program_legend")
    output <- gridExtra::arrangeGrob(graph_grob, legend, ncol = 1, heights = grid::unit(c(40, 13), "mm"))
    attr(output, "renderer") <- "igraph::plot.igraph"
    attr(output, "layout") <- "radial bipartite"
    attr(output, "program_labels_inside_graph") <- FALSE
    attr(output, "gene_labels_outside_nodes") <- TRUE
    attr(output, "legend_position") <- "outside-bottom"
    attr(output, "programs") <- c("PP01", "PP04", "PP08")
    attr(output, "top_n") <- 8L
    attr(output, "nodes") <- as.integer(igraph::vcount(graph))
    attr(output, "edges") <- as.integer(igraph::ecount(graph))
    output
}

# Panel C
# Pass the prepared figure-source inputs shown in the function signature.
plot_3C <- function(gene_bootstrap, gene_concordance) {
    fig3_theme <- function(base_size = 9) {
        ggplot2::theme_classic(base_size = base_size, base_family = "Arial") + ggplot2::theme(text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), axis.text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), axis.title = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), strip.text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), plot.title = ggplot2::element_blank(), plot.subtitle = ggplot2::element_blank())
    }
    fig3_program_colors <- function() {
        stats::setNames(c("#4477AA", "#66CCEE", "#5B5BA8", "#16857E", "#CCBB44", "#AA3377", "#228833",
            "#CC6644"), sprintf("PP%02d", 1:8))
    }
    data <- gene_concordance[gene_concordance$program %in% c("PP01", "PP04", "PP08"),
        ]
    data$program <- factor(data$program, levels = c("PP01", "PP04", "PP08"))
    bootstrap <- gene_bootstrap[gene_bootstrap$comparison_type == "program_median", ]
    bootstrap <- bootstrap[match(c("PP01", "PP04", "PP08"), bootstrap$program), ]
    bootstrap$program <- factor(bootstrap$program, levels = c("PP01", "PP04", "PP08"))
    colors <- fig3_program_colors()
    plot <- ggplot2::ggplot(data, ggplot2::aes(program, spearman_rho, fill = program, colour = program)) +
        ggplot2::geom_hline(yintercept = 0, linetype = 2, colour = "#7A858B", linewidth = 0.4) + ggplot2::geom_violin(width = 0.78,
        scale = "width", trim = TRUE, alpha = 0.34, linewidth = 0.38) + ggbeeswarm::geom_quasirandom(groupOnX = TRUE,
        orientation = "x", width = 0.17, size = 0.38, alpha = 0.18, stroke = 0, show.legend = FALSE) +
        ggplot2::geom_errorbar(data = bootstrap, ggplot2::aes(x = program, ymin = ci_low, ymax = ci_high,
            colour = program), inherit.aes = FALSE, width = 0.12, linewidth = 0.72) + ggplot2::geom_point(data = bootstrap,
        ggplot2::aes(x = program, y = estimate, fill = program), inherit.aes = FALSE, shape = 23, size = 3.1,
        stroke = 0.55, colour = "#26343D") + ggplot2::geom_text(data = bootstrap, ggplot2::aes(x = program,
        y = ci_high + 0.045, label = sprintf("%.2f", estimate)), inherit.aes = FALSE, family = "Arial",
        fontface = "plain", size = 2.2, colour = "#26343D") + ggplot2::scale_fill_manual(values = colors,
        guide = "none") + ggplot2::scale_colour_manual(values = colors, guide = "none") + ggplot2::scale_y_continuous(breaks = c(-0.5,
        0, 0.5, 1), limits = c(-0.55, 1.03), expand = c(0, 0)) + ggplot2::labs(x = NULL, y = "Gene-level RNA–protein Spearman rho") +
        fig3_theme(9) + ggplot2::theme(axis.text.x = ggplot2::element_text(size = 8), axis.text.y = ggplot2::element_text(size = 8),
        axis.title.y = ggplot2::element_text(size = 8.2), plot.margin = ggplot2::margin(0.5, 2, 1, 1,
            unit = "mm"))
    attr(plot, "genes_per_program") <- 200L
    attr(plot, "programs") <- c("PP01", "PP04", "PP08")
    attr(plot, "orientation") <- "vertical"
    attr(plot, "comparison_method") <- "sample bootstrap of median gene-wise Spearman rho"
    attr(plot, "bootstrap_replicates") <- 1000L
    attr(plot, "pairwise_comparisons") <- gene_bootstrap[gene_bootstrap$comparison_type ==
        "median_difference", ]
    plot
}

# Panel D
# Pass the prepared figure-source inputs shown in the function signature.
plot_3D <- function(matched_scores, recoverability) {
    fig3_theme <- function(base_size = 9) {
        ggplot2::theme_classic(base_size = base_size, base_family = "Arial") + ggplot2::theme(text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), axis.text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), axis.title = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), strip.text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), plot.title = ggplot2::element_blank(), plot.subtitle = ggplot2::element_blank())
    }
    fig3_program_labels <- function() {
        stats::setNames(c("Keratinization", "RNA processing", "Mitochondrial", "Myeloid/neutrophil",
            "Epithelial diff.", "Secretory ER–Golgi", "T/NK immune", "Stromal/ECM"), sprintf("PP%02d",
            1:8))
    }
    data <- matched_scores[matched_scores$program %in% c("PP01", "PP04", "PP08"), ]
    recoverability <- recoverability[match(c("PP01", "PP04", "PP08"), recoverability$program),
        ]
    labels <- fig3_program_labels()
    data$facet <- factor(paste0(data$program, "  ", labels[data$program]), levels = paste0(c("PP01",
        "PP04", "PP08"), "  ", labels[c("PP01", "PP04", "PP08")]))
    annotation <- data.frame(facet = factor(paste0(recoverability$program, "  ", labels[recoverability$program]),
        levels = paste0(c("PP01", "PP04", "PP08"), "  ", labels[c("PP01", "PP04", "PP08")])), text = sprintf("rho = %.2f\nBH-FDR = %.1e\nn = %d",
        recoverability$spearman_rho, recoverability$spearman_fdr, recoverability$matched_samples), stringsAsFactors = FALSE)
    plot <- ggplot2::ggplot(data, ggplot2::aes(protein_score, rna_score)) + ggplot2::geom_hline(yintercept = 0,
        colour = "#D9DEE1", linewidth = 0.35) + ggplot2::geom_vline(xintercept = 0, colour = "#D9DEE1",
        linewidth = 0.35) + ggplot2::geom_smooth(method = "lm", formula = y ~ x, se = TRUE, colour = "#4B5F68",
        fill = "#B8C6CC", alpha = 0.25, linewidth = 0.55) + ggplot2::geom_point(ggplot2::aes(fill = tissue),
        shape = 21, colour = "white", stroke = 0.25, size = 1.75, alpha = 0.85) + ggplot2::geom_text(data = annotation,
        ggplot2::aes(x = -Inf, y = Inf, label = text), inherit.aes = FALSE, hjust = -0.08, vjust = 1.1,
        family = "Arial", fontface = "plain", size = 2.2, colour = "#26343D") + ggplot2::facet_wrap(~facet,
        nrow = 1, scales = "free") + ggplot2::scale_fill_manual(values = c(Tumor = "#C95D4B", `Adjacent normal` = "#5B8DB8"),
        name = "Tissue") + ggplot2::labs(x = "Protein program score", y = "RNA program score") + fig3_theme(9) +
        ggplot2::theme(axis.text = ggplot2::element_text(size = 8), axis.title = ggplot2::element_text(size = 8.7),
            strip.background = ggplot2::element_rect(fill = "#EEF2F3", colour = "#C5CED2", linewidth = 0.4),
            strip.text = ggplot2::element_text(size = 8.3, margin = ggplot2::margin(1.2, 1, 1.2, 1, unit = "mm")),
            panel.spacing = grid::unit(3.2, "mm"), legend.position = "bottom", legend.title = ggplot2::element_text(size = 7.5),
            legend.text = ggplot2::element_text(size = 7.3), legend.key.height = grid::unit(2.4, "mm"),
            plot.margin = ggplot2::margin(0.5, 2, 0, 1, unit = "mm"))
    attr(plot, "programs") <- c("PP01", "PP04", "PP08")
    attr(plot, "matched_samples_per_program") <- 154L
    attr(plot, "tissue_counts") <- c(Tumor = 108L, `Adjacent normal` = 46L)
    plot
}

# Panel E
# Pass the prepared figure-source inputs shown in the function signature.
plot_3E <- function(gene_concordance) {
    fig3_theme <- function(base_size = 9) {
        ggplot2::theme_classic(base_size = base_size, base_family = "Arial") + ggplot2::theme(text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), axis.text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), axis.title = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), strip.text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), plot.title = ggplot2::element_blank(), plot.subtitle = ggplot2::element_blank())
    }
    fig3_program_labels <- function() {
        stats::setNames(c("Keratinization", "RNA processing", "Mitochondrial", "Myeloid/neutrophil",
            "Epithelial diff.", "Secretory ER–Golgi", "T/NK immune", "Stromal/ECM"), sprintf("PP%02d",
            1:8))
    }
    fig3_program_colors <- function() {
        stats::setNames(c("#4477AA", "#66CCEE", "#5B5BA8", "#16857E", "#CCBB44", "#AA3377", "#228833",
            "#CC6644"), sprintf("PP%02d", 1:8))
    }
    candidates <- gene_concordance[gene_concordance$program %in% c("PP01", "PP04", "PP08") &
        gene_concordance$loading_rank <= 50 & gene_concordance$spearman_rho > 0 & gene_concordance$spearman_fdr_by_program <
        0.05, ]
    candidates$anchor_score <- candidates$weight * candidates$spearman_rho
    data <- do.call(rbind, lapply(c("PP01", "PP04", "PP08"), function(program) {
        frame <- candidates[candidates$program == program, ]
        frame <- frame[order(-frame$anchor_score, frame$loading_rank), ]
        head(frame, 6)
    }))
    data <- data[order(factor(data$program, levels = c("PP01", "PP04", "PP08")), -data$anchor_score),
        ]
    colors <- fig3_program_colors()
    labels <- fig3_program_labels()
    z <- atanh(pmax(-0.999, pmin(0.999, data$spearman_rho)))
    se <- 1/sqrt(data$matched_samples - 3)
    data$ci_low <- tanh(z - 1.96 * se)
    data$ci_high <- tanh(z + 1.96 * se)
    data$facet <- factor(paste0(data$program, "\n", labels[data$program]), levels = paste0(c("PP01",
        "PP04", "PP08"), "\n", labels[c("PP01", "PP04", "PP08")]))
    data$gene_label_text <- sprintf("%s  [L%d]", data$gene_symbol, data$loading_rank)
    data$gene_label <- factor(data$gene_label_text, levels = rev(unique(data$gene_label_text)))
    plot <- ggplot2::ggplot(data, ggplot2::aes(y = gene_label, colour = program)) + ggplot2::geom_vline(xintercept = 0,
        linetype = 2, colour = "#87949A", linewidth = 0.38) + ggplot2::geom_segment(ggplot2::aes(x = ci_low,
        xend = ci_high, yend = gene_label), linewidth = 0.82, lineend = "round") + ggplot2::geom_point(ggplot2::aes(x = spearman_rho),
        size = 2.15) + ggplot2::geom_text(ggplot2::aes(x = 1.1, label = sprintf("%.2f", spearman_rho)),
        hjust = 1, family = "Arial", fontface = "plain", size = 2.05, colour = "#26343D") + ggplot2::facet_wrap(~facet,
        nrow = 1, scales = "free_y") + ggplot2::scale_colour_manual(values = colors, guide = "none") +
        ggplot2::scale_x_continuous(limits = c(-0.05, 1.14), breaks = c(0, 0.25, 0.5, 0.75, 1), labels = c("0",
            ".25", ".50", ".75", "1")) + ggplot2::labs(x = "Gene-level RNA–protein rho (approximate 95% CI)",
        y = NULL) + fig3_theme(8.2) + ggplot2::theme(axis.text.x = ggplot2::element_text(size = 7.2),
        axis.text.y = ggplot2::element_text(size = 7.2), axis.title.x = ggplot2::element_text(size = 7.8),
        strip.background = ggplot2::element_rect(fill = "#EEF2F3", colour = "#C4CDD1", linewidth = 0.4),
        strip.text = ggplot2::element_text(size = 7.2, lineheight = 0.92, margin = ggplot2::margin(0.7,
            1, 0.7, 1, unit = "mm")), panel.spacing = grid::unit(4.2, "mm"), plot.margin = ggplot2::margin(0.5,
            2.5, 0.6, 1, unit = "mm"))
    attr(plot, "renderer") <- "ggplot2 transferable-anchor concordance forest"
    attr(plot, "programs") <- c("PP01", "PP04", "PP08")
    attr(plot, "top_markers_per_program") <- 6L
    attr(plot, "candidate_loading_rank") <- 50L
    attr(plot, "selection_rule") <- "top loading-weight × rho among positive BH-FDR < 0.05 candidates"
    attr(plot, "selected_markers") <- data[, c("program", "gene_symbol", "loading_rank", "spearman_rho",
        "anchor_score")]
    attr(plot, "matched_samples") <- 154L
    attr(plot, "ci_method") <- "Fisher-transformed approximate 95% CI"
    plot
}

# Panel F
# Pass the prepared figure-source inputs shown in the function signature.
plot_3F <- function(tissue_recoverability) {
    fig3_theme <- function(base_size = 9) {
        ggplot2::theme_classic(base_size = base_size, base_family = "Arial") + ggplot2::theme(text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), axis.text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), axis.title = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), strip.text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), plot.title = ggplot2::element_blank(), plot.subtitle = ggplot2::element_blank())
    }
    data <- tissue_recoverability
    data$program <- factor(data$program, levels = rev(c("PP01", "PP04", "PP08")))
    data$tissue <- factor(data$tissue, levels = c("Tumor", "Adjacent normal"))
    tissue_colors <- c(Tumor = "#C95D4B", `Adjacent normal` = "#5B8DB8")
    dodge <- ggplot2::position_dodge(width = 0.46)
    plot <- ggplot2::ggplot(data, ggplot2::aes(spearman_rho, program, colour = tissue, group = tissue)) +
        ggplot2::geom_vline(xintercept = 0.3, linetype = 2, colour = "#7A858B", linewidth = 0.42) + ggplot2::geom_errorbar(ggplot2::aes(xmin = spearman_ci_low,
        xmax = spearman_ci_high), orientation = "y", position = dodge, width = 0.16, linewidth = 0.72) +
        ggplot2::geom_point(ggplot2::aes(fill = tissue, shape = tissue), position = dodge, size = 2.7,
            stroke = 0.55) + ggplot2::geom_text(ggplot2::aes(x = pmin(spearman_ci_high + 0.035, 1.01),
        label = sprintf("%.2f", spearman_rho)), position = dodge, hjust = 0, family = "Arial", fontface = "plain",
        size = 2, colour = "#26343D", show.legend = FALSE) + ggplot2::scale_colour_manual(values = tissue_colors,
        name = NULL) + ggplot2::scale_fill_manual(values = tissue_colors, name = NULL) + ggplot2::scale_shape_manual(values = c(Tumor = 21,
        `Adjacent normal` = 22), name = NULL) + ggplot2::scale_x_continuous(limits = c(0, 1.08), breaks = c(0,
        0.3, 0.6, 0.9), expand = c(0, 0)) + ggplot2::labs(x = "Tissue-stratified protein–RNA score rho",
        y = NULL) + fig3_theme(8) + ggplot2::theme(axis.text.x = ggplot2::element_text(size = 7), axis.text.y = ggplot2::element_text(size = 7.6),
        axis.title.x = ggplot2::element_text(size = 7.2), legend.position = "bottom", legend.box = "horizontal",
        legend.text = ggplot2::element_text(size = 6.5), legend.key.height = grid::unit(2.7, "mm"), legend.key.width = grid::unit(4.5,
            "mm"), plot.margin = ggplot2::margin(1.2, 1.5, 0.4, 1, unit = "mm"))
    attr(plot, "renderer") <- "ggplot2 tissue-stratified score-recovery forest"
    attr(plot, "programs") <- c("PP01", "PP04", "PP08")
    attr(plot, "tissues") <- c("Tumor", "Adjacent normal")
    attr(plot, "bootstrap_replicates") <- 2000L
    attr(plot, "transfer_gate") <- 0.3
    attr(plot, "all_nominally_significant") <- all(data$spearman_p < 0.05)
    plot
}
