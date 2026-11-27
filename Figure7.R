# Figure 7

# Panel A
# Pass the prepared figure-source inputs shown in the function signature.
plot_7A <- function(trajectories, trajectory_summaries) {
    fig7_theme <- function(base_size = 8.8) {
        ggplot2::theme_classic(base_size = base_size, base_family = "Arial") + ggplot2::theme(text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), axis.text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D", size = 8.5), axis.title = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D", size = 9), strip.text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D", size = 8.5), plot.title = ggplot2::element_blank(), plot.subtitle = ggplot2::element_blank())
    }
    fig7_format_p <- function(value) {
        ifelse(is.na(value), "NA", ifelse(value < 0.001, "<0.001", sprintf("%.3f", value)))
    }
    fig7_p_label <- function(value) {
        formatted <- fig7_format_p(value)
        ifelse(formatted == "<0.001", "P<0.001", paste0("P=", formatted))
    }
    fig7_cohort_label <- function(value) {
        ifelse(value == "gse195832_bulk", "GSE195832", "GSE281729")
    }
    data <- trajectories
    data$facet_label <- factor(paste(fig7_cohort_label(data$cohort), data$program, sep = " · "), levels = c("GSE195832 · PP04",
        "GSE195832 · PP08", "GSE281729 · PP04", "GSE281729 · PP08"))
    long <- rbind(transform(data[, c("cohort", "patient_id", "program", "facet_label")], timepoint = "Pre",
        score = data$pre_score), transform(data[, c("cohort", "patient_id", "program", "facet_label")],
        timepoint = "Post", score = data$post_score))
    long$timepoint <- factor(long$timepoint, levels = c("Pre", "Post"))
    long$program <- factor(long$program, levels = c("PP04", "PP08"))
    summary <- trajectory_summaries
    summary$facet_label <- factor(paste(fig7_cohort_label(summary$cohort), summary$program, sep = " · "),
        levels = levels(data$facet_label))
    summary$annotation <- paste0("n=", summary$n_pairs, " · ", fig7_p_label(summary$wilcoxon_p))
    medians <- rbind(transform(summary[, c("program", "facet_label")], timepoint = "Pre", score = summary$pre_median),
        transform(summary[, c("program", "facet_label")], timepoint = "Post", score = summary$post_median))
    medians$timepoint <- factor(medians$timepoint, levels = c("Pre", "Post"))
    plot <- ggplot2::ggplot(long, ggplot2::aes(x = timepoint, y = score, group = interaction(facet_label,
        patient_id))) + ggplot2::geom_line(colour = "#9FAEB3", linewidth = 0.32, alpha = 0.42) + ggplot2::geom_point(ggplot2::aes(fill = program),
        shape = 21, size = 1.15, stroke = 0.25, colour = "white", alpha = 0.74) + ggplot2::geom_line(data = medians,
        ggplot2::aes(x = timepoint, y = score, group = facet_label, colour = program), inherit.aes = FALSE,
        linewidth = 1.05) + ggplot2::geom_point(data = medians, ggplot2::aes(x = timepoint, y = score,
        fill = program), inherit.aes = FALSE, shape = 23, size = 2.8, colour = "#26343D", stroke = 0.5) +
        ggplot2::geom_text(data = summary, ggplot2::aes(x = 1.5, y = Inf, label = annotation), inherit.aes = FALSE,
            vjust = 1.3, family = "Arial", size = 2.65, colour = "#34454D") + ggplot2::facet_wrap(~facet_label,
        ncol = 2, scales = "free_y") + ggplot2::scale_fill_manual(values = c(PP04 = "#16857E", PP08 = "#CC6644")) +
        ggplot2::scale_colour_manual(values = c(PP04 = "#16857E", PP08 = "#CC6644")) + ggplot2::labs(x = NULL,
        y = "Candidate-gene score") + ggplot2::guides(fill = "none", colour = "none") + fig7_theme(8.8) +
        ggplot2::theme(axis.text.x = ggplot2::element_text(size = 8.5), axis.text.y = ggplot2::element_text(size = 8.5),
            axis.title.y = ggplot2::element_text(size = 9), strip.background = ggplot2::element_blank(),
            strip.text = ggplot2::element_text(size = 8.5, margin = ggplot2::margin(0.5, 0, 0.5, 0, unit = "mm")),
            panel.spacing = grid::unit(1.6, "mm"), plot.margin = ggplot2::margin(0.8, 0.7, 0.6, 0.6,
                unit = "mm"))
    attr(plot, "display_type") <- "paired treatment trajectories"
    attr(plot, "facet_n") <- 4L
    attr(plot, "biological_unit") <- "patient"
    attr(plot, "font_family") <- "Arial"
    attr(plot, "axis_text_pt") <- 8.8
    attr(plot, "strip_boxes") <- FALSE
    attr(plot, "visible_text") <- c("Candidate-gene score", levels(data$facet_label), summary$annotation,
        "Pre", "Post")
    plot
}

# Panel B
# Pass the prepared figure-source inputs shown in the function signature.
plot_7B <- function(response_annotations, response_values) {
    sources <- list(response_annotations = response_annotations, response_values = response_values)
    fig7_response_heatmap_plot <- function(sources, show_legend = TRUE) {
        data <- sources$response_values
        data$standardized_value <- pmax(-2.5, pmin(2.5, data$standardized_value))
        labels <- unique(data[order(data$feature_order), c("feature_label", "feature_order")])
        data$feature_label <- factor(data$feature_label, levels = rev(labels$feature_label))
        ggplot2::ggplot(data, ggplot2::aes(x = patient_order, y = feature_label, fill = standardized_value)) +
            ggplot2::geom_tile(colour = "white", linewidth = 0.08) + ggplot2::geom_vline(xintercept = 22.5,
            colour = "#26343D", linewidth = 0.42) + ggplot2::geom_hline(yintercept = 5.5, colour = "#8B999F",
            linewidth = 0.42) + ggplot2::scale_fill_gradient2(low = "#315A6B", mid = "#F8FAFA", high = "#B85646",
            midpoint = 0, limits = c(-2.5, 2.5), breaks = c(-2.5, 0, 2.5)) + ggplot2::scale_x_continuous(expand = c(0,
            0)) + ggplot2::labs(x = "Patients ordered by primary-site pTR", y = NULL, fill = "Row-scaled\nbaseline value") +
            ggplot2::guides(fill = ggplot2::guide_colourbar(direction = "horizontal", title.position = "top",
                barwidth = grid::unit(24, "mm"), barheight = grid::unit(1.8, "mm"), ticks.colour = "#5F6D73")) +
            fig7_theme(8.8) + ggplot2::theme(axis.text.x = ggplot2::element_blank(), axis.text.y = ggplot2::element_text(size = 8.5),
            axis.ticks = ggplot2::element_blank(), axis.line = ggplot2::element_blank(), axis.title.x = ggplot2::element_text(size = 8.8),
            legend.position = if (show_legend)
                "bottom"
            else "none", legend.direction = "horizontal", legend.justification = c(0.5, 0.5), legend.title = ggplot2::element_text(size = 7.6),
            legend.text = ggplot2::element_text(size = 7.5), legend.margin = ggplot2::margin(-0.5, 0,
                -0.5, 0, unit = "mm"), panel.grid = ggplot2::element_blank(), plot.margin = ggplot2::margin(0,
                0.6, 0.4, 0.4, unit = "mm"))
    }
    fig7_theme <- function(base_size = 8.8) {
        ggplot2::theme_classic(base_size = base_size, base_family = "Arial") + ggplot2::theme(text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), axis.text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D", size = 8.5), axis.title = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D", size = 9), strip.text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D", size = 8.5), plot.title = ggplot2::element_blank(), plot.subtitle = ggplot2::element_blank())
    }
    fig7_response_annotation_plot <- function(sources, show_legend = TRUE) {
        data <- sources$response_annotations
        long <- rbind(data.frame(patient_order = data$patient_order, track = "Primary-site pTR", category = data$response_label),
            data.frame(patient_order = data$patient_order, track = "Treatment", category = data$treatment_label))
        long$track <- factor(long$track, levels = c("Treatment", "Primary-site pTR"))
        colors <- c(`Minor/none (<20%)` = "#CFD7DA", `Major (>=20%)` = "#527E94", Nivolumab = "#DDEEEB",
            `Nivolumab + IDO inhibitor` = "#4C9B92")
        legend_labels <- c(`Minor/none (<20%)` = "<20% pTR", `Major (>=20%)` = ">=20% pTR", Nivolumab = "Nivolumab",
            `Nivolumab + IDO inhibitor` = "Nivolumab + IDOi")
        ggplot2::ggplot(long, ggplot2::aes(x = patient_order, y = track, fill = category)) + ggplot2::geom_tile(colour = "white",
            linewidth = 0.12) + ggplot2::geom_vline(xintercept = 22.5, colour = "#26343D", linewidth = 0.42) +
            ggplot2::scale_fill_manual(values = colors, breaks = names(colors), labels = legend_labels) +
            ggplot2::scale_x_continuous(expand = c(0, 0)) + ggplot2::labs(x = NULL, y = NULL, fill = NULL) +
            ggplot2::guides(fill = ggplot2::guide_legend(nrow = 2, byrow = TRUE, keywidth = grid::unit(2.6,
                "mm"), keyheight = grid::unit(2.4, "mm"))) + fig7_theme(8.8) + ggplot2::theme(axis.text.x = ggplot2::element_blank(),
            axis.text.y = ggplot2::element_text(size = 8.5), axis.ticks = ggplot2::element_blank(), axis.line = ggplot2::element_blank(),
            legend.position = if (show_legend)
                "bottom"
            else "none", legend.direction = "horizontal", legend.text = ggplot2::element_text(size = 7.5),
            legend.spacing.x = grid::unit(0.7, "mm"), legend.margin = ggplot2::margin(0, 0, 0, 0, unit = "mm"),
            panel.grid = ggplot2::element_blank(), plot.margin = ggplot2::margin(0.3, 0.6, 0.2, 0.4,
                unit = "mm"))
    }
    fig7_extract_bottom_legend <- function(plot) {
        gtable <- ggplot2::ggplotGrob(plot)
        index <- which(gtable$layout$name == "guide-box-bottom")
        if (length(index) != 1L || inherits(gtable$grobs[[index]], "zeroGrob")) {
            stop("Figure 7 annotation legend is unavailable")
        }
        gtable$grobs[[index]]
    }
    annotation_legend <- fig7_extract_bottom_legend(fig7_response_annotation_plot(sources, show_legend = TRUE))
    heatmap_legend <- fig7_extract_bottom_legend(fig7_response_heatmap_plot(sources, show_legend = TRUE))
    annotation_grob <- ggplot2::ggplotGrob(fig7_response_annotation_plot(sources, show_legend = FALSE))
    heatmap_grob <- ggplot2::ggplotGrob(fig7_response_heatmap_plot(sources, show_legend = FALSE))
    shared_widths <- grid::unit.pmax(annotation_grob$widths, heatmap_grob$widths)
    annotation_grob$widths <- shared_widths
    heatmap_grob$widths <- shared_widths
    legend_row <- gridExtra::arrangeGrob(annotation_legend, heatmap_legend, nrow = 1, widths = grid::unit(c(80,
        36), "mm"))
    panel <- gridExtra::arrangeGrob(annotation_grob, heatmap_grob, legend_row, ncol = 1, heights = grid::unit(c(12,
        52, 12), "mm"))
    attr(panel, "display_type") <- "annotated patient response map"
    attr(panel, "patient_n") <- 36L
    attr(panel, "feature_n") <- 10L
    attr(panel, "heatmap_engine") <- "ggplot2::geom_tile"
    attr(panel, "plot_widths_aligned") <- TRUE
    attr(panel, "continuous_legend_visible") <- TRUE
    attr(panel, "discrete_legend_visible") <- TRUE
    attr(panel, "annotation_direct_labels") <- FALSE
    attr(panel, "legend_layout") <- "single bottom row"
    attr(panel, "clinical_legend_rows") <- 2L
    attr(panel, "font_family") <- "Arial"
    attr(panel, "axis_text_pt") <- 8.8
    attr(panel, "strip_boxes") <- FALSE
    attr(panel, "visible_text") <- c("Primary-site pTR", "Treatment", "Minor/none (<20%)", "Major (>=20%)",
        "Nivolumab", "Nivolumab + IDO inhibitor", "Patients ordered by primary-site pTR", unique(sources$response_values$feature_label))
    panel
}

# Panel C
# Pass the prepared figure-source inputs shown in the function signature.
plot_7C <- function(concordance, concordance_summaries) {
    fig7_theme <- function(base_size = 8.8) {
        ggplot2::theme_classic(base_size = base_size, base_family = "Arial") + ggplot2::theme(text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), axis.text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D", size = 8.5), axis.title = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D", size = 9), strip.text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D", size = 8.5), plot.title = ggplot2::element_blank(), plot.subtitle = ggplot2::element_blank())
    }
    fig7_format_p <- function(value) {
        ifelse(is.na(value), "NA", ifelse(value < 0.001, "<0.001", sprintf("%.3f", value)))
    }
    fig7_p_label <- function(value) {
        formatted <- fig7_format_p(value)
        ifelse(formatted == "<0.001", "P<0.001", paste0("P=", formatted))
    }
    fig7_cohort_label <- function(value) {
        ifelse(value == "gse195832_bulk", "GSE195832", "GSE281729")
    }
    data <- concordance
    data$facet_label <- factor(paste(fig7_cohort_label(data$cohort), data$program, sep = " · "), levels = c("GSE195832 · PP04",
        "GSE195832 · PP08", "GSE281729 · PP04", "GSE281729 · PP08"))
    summary <- concordance_summaries
    summary$facet_label <- factor(paste(fig7_cohort_label(summary$cohort), summary$program, sep = " · "),
        levels = levels(data$facet_label))
    summary$annotation <- paste0("rho=", sprintf("%.2f", summary$spearman_rho), " · ", fig7_p_label(summary$spearman_p))
    plot <- ggplot2::ggplot(data, ggplot2::aes(x = top200_post_treatment_change, y = candidate_score_post_treatment_change,
        colour = program)) + ggplot2::geom_hline(yintercept = 0, colour = "#AAB5BA", linewidth = 0.3,
        linetype = 2) + ggplot2::geom_vline(xintercept = 0, colour = "#AAB5BA", linewidth = 0.3, linetype = 2) +
        ggplot2::geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.75, alpha = 0.85) +
        ggplot2::geom_point(size = 1.25, alpha = 0.68) + ggplot2::geom_text(data = summary, ggplot2::aes(x = -Inf,
        y = Inf, label = annotation, colour = program), inherit.aes = FALSE, hjust = -0.08, vjust = 1.25,
        family = "Arial", size = 2.55) + ggplot2::facet_wrap(~facet_label, ncol = 2, scales = "free") +
        ggplot2::scale_colour_manual(values = c(PP04 = "#16857E", PP08 = "#CC6644")) + ggplot2::labs(x = "Parent top-200 program change",
        y = "Four-gene candidate score change") + ggplot2::guides(colour = "none") + fig7_theme(8.8) +
        ggplot2::theme(axis.text = ggplot2::element_text(size = 8.5), axis.title = ggplot2::element_text(size = 8.8),
            strip.background = ggplot2::element_blank(), strip.text = ggplot2::element_text(size = 8.4,
                margin = ggplot2::margin(0.45, 0, 0.45, 0, unit = "mm")), panel.spacing = grid::unit(1.5,
                "mm"), plot.margin = ggplot2::margin(0.6, 0.8, 0.7, 0.6, unit = "mm"))
    attr(plot, "display_type") <- "parent-program candidate-score concordance"
    attr(plot, "facet_n") <- 4L
    attr(plot, "top200_displayed") <- TRUE
    attr(plot, "claim_scope") <- "internal concordance; not independent validation"
    attr(plot, "font_family") <- "Arial"
    attr(plot, "axis_text_pt") <- 8.8
    attr(plot, "strip_boxes") <- FALSE
    attr(plot, "visible_text") <- c("Parent top-200 program change", "Four-gene candidate score change",
        levels(data$facet_label), summary$annotation)
    plot
}

# Panel D
# Pass the prepared figure-source inputs shown in the function signature.
plot_7D <- function(response_models) {
    fig7_theme <- function(base_size = 8.8) {
        ggplot2::theme_classic(base_size = base_size, base_family = "Arial") + ggplot2::theme(text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), axis.text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D", size = 8.5), axis.title = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D", size = 9), strip.text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D", size = 8.5), plot.title = ggplot2::element_blank(), plot.subtitle = ggplot2::element_blank())
    }
    fig7_format_p <- function(value) {
        ifelse(is.na(value), "NA", ifelse(value < 0.001, "<0.001", sprintf("%.3f", value)))
    }
    fig7_p_label <- function(value) {
        formatted <- fig7_format_p(value)
        ifelse(formatted == "<0.001", "P<0.001", paste0("P=", formatted))
    }
    p <- {
        data <- response_models[response_models$model_specification == "treatment_arm_adjusted" &
            response_models$predictor_type == "candidate_gene_score", , drop = FALSE]
        if (nrow(data) != 2L || !identical(sort(as.character(data$program)), sort(c("PP04", "PP08")))) {
            stop("Figure 7 Panel D requires one adjusted score model per program")
        }
        data$display_label <- factor(paste(data$program, "score"), levels = c("PP08 score", "PP04 score"))
        data$p_label <- fig7_p_label(data$wald_p)
        plot <- ggplot2::ggplot(data, ggplot2::aes(y = display_label)) + ggplot2::geom_vline(xintercept = 1,
            colour = "#7E8B91", linewidth = 0.45, linetype = 2) + ggplot2::geom_segment(ggplot2::aes(x = wald_odds_ratio_ci_low,
            xend = wald_odds_ratio_ci_high, yend = display_label, colour = program), linewidth = 0.75) +
            ggplot2::geom_point(ggplot2::aes(x = odds_ratio, fill = program), shape = 22, size = 3.8,
                stroke = 0.65, colour = "white") + ggplot2::geom_text(ggplot2::aes(x = 5.8, label = p_label),
            hjust = 1, family = "Arial", size = 2.75, colour = "#34454D") + ggplot2::scale_x_log10(limits = c(0.07,
            6.2), breaks = c(0.1, 0.25, 0.5, 1, 2, 5), labels = c("0.1", "0.25", "0.5", "1", "2", "5")) +
            ggplot2::scale_colour_manual(values = c(PP04 = "#16857E", PP08 = "#CC6644")) + ggplot2::scale_fill_manual(values = c(PP04 = "#16857E",
            PP08 = "#CC6644")) + ggplot2::labs(x = "Arm-adjusted OR per SD for major pTR", y = NULL) +
            ggplot2::guides(colour = "none", fill = "none") + fig7_theme(8.8) + ggplot2::theme(axis.text.x = ggplot2::element_text(size = 8.5),
            axis.text.y = ggplot2::element_text(size = 8.5), axis.title.x = ggplot2::element_text(size = 8.8),
            axis.ticks.y = ggplot2::element_blank(), strip.background = ggplot2::element_blank(), panel.grid.major.y = ggplot2::element_line(colour = "#EEF1F2",
                linewidth = 0.35), plot.margin = ggplot2::margin(5, 0.7, 4, 0.5, unit = "mm"))
        attr(plot, "display_type") <- "arm-adjusted primary-site pTR forest"
        attr(plot, "predictor_n") <- 2L
        attr(plot, "predictor_scope") <- "prespecified program scores"
        attr(plot, "gene_level_models_retained_in_source") <- TRUE
        attr(plot, "bottom_caption_visible") <- FALSE
        attr(plot, "font_family") <- "Arial"
        attr(plot, "axis_text_pt") <- 8.8
        attr(plot, "strip_boxes") <- FALSE
        attr(plot, "visible_text") <- c("Arm-adjusted OR per SD for major pTR", as.character(data$display_label),
            data$p_label)
        plot
    }
    p + ggplot2::labs(x = "Arm-adjusted OR per SD for primary-site pTR ≥20%")
}

# Panel E
# Pass the prepared figure-source inputs shown in the function signature.
plot_7E <- function(transcriptome_effects) {
    sources <- list(transcriptome_effects = transcriptome_effects)
    fig7_theme <- function(base_size = 8.8) {
        ggplot2::theme_classic(base_size = base_size, base_family = "Arial") + ggplot2::theme(text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), axis.text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D", size = 8.5), axis.title = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D", size = 9), strip.text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D", size = 8.5), plot.title = ggplot2::element_blank(), plot.subtitle = ggplot2::element_blank())
    }
    fig7_candidate_effects <- function(sources) {
        data <- sources$transcriptome_effects[sources$transcriptome_effects$candidate_gene, , drop = FALSE]
        if (nrow(data) != 16L || length(unique(data$gene_symbol)) != 8L || !identical(sort(unique(data$cohort)),
            c("gse195832_bulk", "gse281729"))) {
            stop("Figure 7 candidate-effect source must contain 16 estimates")
        }
        data$program <- factor(data$candidate_program, levels = c("PP04", "PP08"))
        data$cohort <- factor(data$cohort, levels = c("gse195832_bulk", "gse281729"))
        data$cohort_label <- factor(ifelse(data$cohort == "gse195832_bulk", "GSE195832 (n=28)", "GSE281729 (n=30)"),
            levels = c("GSE195832 (n=28)", "GSE281729 (n=30)"))
        data$gene_symbol <- factor(data$gene_symbol, levels = rev(c("ITGAM", "FGR", "MMP9", "PTPRJ",
            "SULF1", "THBS2", "CTHRC1", "COL5A1")))
        data
    }
    data <- fig7_candidate_effects(sources)
    positive_n <- sum(data$log2_fold_change > 0)
    plot <- ggplot2::ggplot(data, ggplot2::aes(x = log2_fold_change, y = gene_symbol)) + ggplot2::geom_vline(xintercept = 0,
        colour = "#87959B", linewidth = 0.5, linetype = 2) + ggplot2::geom_hline(yintercept = 4.5, colour = "#D4DADD",
        linewidth = 0.4) + ggplot2::geom_line(ggplot2::aes(group = gene_symbol), colour = "#AEB9BD",
        linewidth = 0.85) + ggplot2::geom_point(ggplot2::aes(fill = program, shape = cohort_label), size = 3.2,
        stroke = 0.65, colour = "white") + ggplot2::annotate("text", x = Inf, y = Inf, label = paste0(positive_n,
        "/16 estimates >0"), hjust = 1.05, vjust = 1.25, family = "Arial", size = 2.75, colour = "#34454D") +
        ggplot2::scale_x_continuous(limits = c(-0.1, 0.8), breaks = c(0, 0.2, 0.4, 0.6, 0.8), expand = ggplot2::expansion(mult = c(0,
            0.02))) + ggplot2::scale_fill_manual(values = c(PP04 = "#16857E", PP08 = "#CC6644"), name = "Program") +
        ggplot2::scale_shape_manual(values = c(`GSE195832 (n=28)` = 21, `GSE281729 (n=30)` = 24), name = "Cohort") +
        ggplot2::labs(x = "Paired post/pre log2 fold change", y = NULL) + ggplot2::guides(fill = ggplot2::guide_legend(order = 1,
        nrow = 1, title.position = "left", override.aes = list(shape = 21, size = 2.8)), shape = ggplot2::guide_legend(order = 2,
        nrow = 1, title.position = "left", override.aes = list(fill = "#64767E", size = 2.8))) + fig7_theme(8.8) +
        ggplot2::theme(axis.text = ggplot2::element_text(size = 8.5), axis.text.y = ggplot2::element_text(size = 8.5,
            face = "italic"), axis.title.x = ggplot2::element_text(size = 8.8), axis.ticks.y = ggplot2::element_blank(),
            strip.background = ggplot2::element_blank(), legend.position = "bottom", legend.box = "vertical",
            legend.box.just = "left", legend.title = ggplot2::element_text(size = 7.5), legend.text = ggplot2::element_text(size = 7.5),
            legend.key.height = grid::unit(2.6, "mm"), legend.key.width = grid::unit(3.4, "mm"), legend.margin = ggplot2::margin(-0.4,
                0, -0.8, 0, unit = "mm"), plot.margin = ggplot2::margin(1, 0.8, 0.5, 0.8, unit = "mm"))
    attr(plot, "display_type") <- "candidate treatment-effect dumbbell"
    attr(plot, "cohort_n") <- 2L
    attr(plot, "gene_n") <- 8L
    attr(plot, "effect_n") <- 16L
    attr(plot, "positive_effect_n") <- as.integer(positive_n)
    attr(plot, "font_family") <- "Arial"
    attr(plot, "axis_text_pt") <- 8.8
    attr(plot, "strip_boxes") <- FALSE
    attr(plot, "visible_text") <- c("Paired post/pre log2 fold change", paste0(positive_n, "/16 estimates >0"),
        "Program", "Cohort", levels(data$cohort_label), c("PP04", "PP08"), c("ITGAM", "FGR", "MMP9",
            "PTPRJ", "SULF1", "THBS2", "CTHRC1", "COL5A1"))
    plot
}

# Panel F
# Pass the prepared figure-source inputs shown in the function signature.
plot_7F <- function(transcriptome_effects) {
    sources <- list(transcriptome_effects = transcriptome_effects)
    fig7_theme <- function(base_size = 8.8) {
        ggplot2::theme_classic(base_size = base_size, base_family = "Arial") + ggplot2::theme(text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D"), axis.text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D", size = 8.5), axis.title = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D", size = 9), strip.text = ggplot2::element_text(family = "Arial",
            face = "plain", colour = "#26343D", size = 8.5), plot.title = ggplot2::element_blank(), plot.subtitle = ggplot2::element_blank())
    }
    fig7_format_p <- function(value) {
        ifelse(is.na(value), "NA", ifelse(value < 0.001, "<0.001", sprintf("%.3f", value)))
    }
    fig7_p_label <- function(value) {
        formatted <- fig7_format_p(value)
        ifelse(formatted == "<0.001", "P<0.001", paste0("P=", formatted))
    }
    fig7_candidate_effects <- function(sources) {
        data <- sources$transcriptome_effects[sources$transcriptome_effects$candidate_gene, , drop = FALSE]
        if (nrow(data) != 16L || length(unique(data$gene_symbol)) != 8L || !identical(sort(unique(data$cohort)),
            c("gse195832_bulk", "gse281729"))) {
            stop("Figure 7 candidate-effect source must contain 16 estimates")
        }
        data$program <- factor(data$candidate_program, levels = c("PP04", "PP08"))
        data$cohort <- factor(data$cohort, levels = c("gse195832_bulk", "gse281729"))
        data$cohort_label <- factor(ifelse(data$cohort == "gse195832_bulk", "GSE195832 (n=28)", "GSE281729 (n=30)"),
            levels = c("GSE195832 (n=28)", "GSE281729 (n=30)"))
        data$gene_symbol <- factor(data$gene_symbol, levels = rev(c("ITGAM", "FGR", "MMP9", "PTPRJ",
            "SULF1", "THBS2", "CTHRC1", "COL5A1")))
        data
    }
    fig7_candidate_effects_wide <- function(sources) {
        data <- fig7_candidate_effects(sources)
        data$gene_symbol <- as.character(data$gene_symbol)
        data$program <- as.character(data$program)
        left <- data[data$cohort == "gse195832_bulk", c("gene_symbol", "program", "log2_fold_change"),
            drop = FALSE]
        right <- data[data$cohort == "gse281729", c("gene_symbol", "program", "log2_fold_change"), drop = FALSE]
        names(left)[3] <- "gse195832_bulk"
        names(right)[3] <- "gse281729"
        wide <- merge(left, right, by = c("gene_symbol", "program"), all = FALSE, sort = FALSE)
        if (nrow(wide) != 8L) {
            stop("Figure 7 concordance source must contain eight genes")
        }
        wide$program <- factor(wide$program, levels = c("PP04", "PP08"))
        wide
    }
    if (!requireNamespace("ggrepel", quietly = TRUE)) {
        stop("Package ggrepel is required for Figure 7 Panel F")
    }
    data <- fig7_candidate_effects_wide(sources)
    spearman <- stats::cor.test(data$gse195832_bulk, data$gse281729, method = "spearman", exact = TRUE)
    rho <- unname(spearman$estimate)
    concordant_n <- sum(sign(data$gse195832_bulk) == sign(data$gse281729))
    annotation <- paste0("rho=", sprintf("%.2f", rho), " · exact ", fig7_p_label(spearman$p.value))
    plot <- ggplot2::ggplot(data, ggplot2::aes(x = gse195832_bulk, y = gse281729)) + ggplot2::geom_abline(slope = 1,
        intercept = 0, colour = "#B9C2C6", linewidth = 0.55) + ggplot2::geom_hline(yintercept = 0, colour = "#87959B",
        linewidth = 0.45, linetype = 2) + ggplot2::geom_vline(xintercept = 0, colour = "#87959B", linewidth = 0.45,
        linetype = 2) + ggplot2::geom_point(ggplot2::aes(fill = program), shape = 21, size = 3.3, stroke = 0.65,
        colour = "white") + ggrepel::geom_text_repel(ggplot2::aes(label = gene_symbol, colour = program),
        family = "Arial", fontface = "italic", size = 2.55, box.padding = grid::unit(0.45, "mm"), point.padding = grid::unit(0.6,
            "mm"), min.segment.length = 0, segment.size = 0.25, segment.color = "#87959B", max.overlaps = Inf,
        seed = 707, force = 3, show.legend = FALSE) + ggplot2::annotate("text", x = 0.02, y = 0.74, label = annotation,
        hjust = 0, vjust = 1, family = "Arial", size = 2.65, colour = "#34454D") + ggplot2::scale_x_continuous(limits = c(-0.1,
        0.8), breaks = c(0, 0.2, 0.4, 0.6, 0.8)) + ggplot2::scale_y_continuous(limits = c(-0.1, 0.8),
        breaks = c(0, 0.2, 0.4, 0.6, 0.8)) + ggplot2::scale_colour_manual(values = c(PP04 = "#16857E",
        PP08 = "#CC6644")) + ggplot2::scale_fill_manual(values = c(PP04 = "#16857E", PP08 = "#CC6644"),
        name = "Program") + ggplot2::labs(x = "GSE195832 paired-limma log2 fold change", y = "GSE281729 paired-limma log2 fold change") +
        ggplot2::guides(colour = "none", fill = ggplot2::guide_legend(direction = "horizontal", title.position = "left",
            override.aes = list(shape = 21, size = 2.8, colour = "white"))) + fig7_theme(8.8) + ggplot2::theme(axis.text = ggplot2::element_text(size = 8.5),
        axis.title = ggplot2::element_text(size = 8.8), strip.background = ggplot2::element_blank(),
        legend.position = "bottom", legend.direction = "horizontal", legend.title = ggplot2::element_text(size = 7.5),
        legend.text = ggplot2::element_text(size = 7.5), legend.key.height = grid::unit(2.5, "mm"), legend.key.width = grid::unit(3.4,
            "mm"), legend.margin = ggplot2::margin(-0.4, 0, -0.8, 0, unit = "mm"), plot.margin = ggplot2::margin(7,
            0.8, 0.5, 4, unit = "mm"))
    attr(plot, "display_type") <- "cross-cohort paired-limma effect concordance"
    attr(plot, "gene_n") <- 8L
    attr(plot, "spearman_rho") <- rho
    attr(plot, "spearman_p") <- unname(spearman$p.value)
    attr(plot, "concordant_gene_n") <- as.integer(concordant_n)
    attr(plot, "correlation_annotation") <- annotation
    attr(plot, "effect_estimator") <- "paired limma"
    attr(plot, "replication_claim") <- FALSE
    attr(plot, "tag_clearance_mm") <- 7
    attr(plot, "font_family") <- "Arial"
    attr(plot, "axis_text_pt") <- 8.8
    attr(plot, "strip_boxes") <- FALSE
    attr(plot, "visible_text") <- c("GSE195832 paired-limma log2 fold change", "GSE281729 paired-limma log2 fold change",
        annotation, "Program", c("PP04", "PP08"), c("ITGAM", "FGR", "MMP9", "PTPRJ", "SULF1", "THBS2",
            "CTHRC1", "COL5A1"))
    plot
}
