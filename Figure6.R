# Figure 6

# Panel A
# Pass the prepared figure-source inputs shown in the function signature.
plot_6A <- function(inventory, representative_image_path, representative_spots) {
    fig6_spatial_attach_panel_contract <- function(panel, subtitle = "", ...) {
        attributes <- list(...)
        attr(panel, "font_family") <- "Arial"
        attr(panel, "subtitle") <- subtitle
        for (name in names(attributes)) attr(panel, name) <- attributes[[name]]
        panel
    }
    fig6_spatial_score_map <- function(spots, field, title, colors, limits) {
        value <- spots[[field]]
        cap <- max(abs(stats::quantile(value, c(0.02, 0.98), na.rm = TRUE)))
        ggplot2::ggplot(spots, ggplot2::aes(x = x, y = y, colour = .data[[field]])) + ggplot2::geom_point(size = 0.52,
            alpha = 0.95, stroke = 0) + ggplot2::scale_colour_gradientn(colours = colors, limits = c(-cap,
            cap), oob = scales::squish, breaks = c(-cap, 0, cap), labels = c("Low", "0", "High"), guide = ggplot2::guide_colourbar(direction = "horizontal",
            title.position = "top", barwidth = grid::unit(13, "mm"), barheight = grid::unit(1.4, "mm"),
            ticks.colour = NA)) + ggplot2::coord_fixed(xlim = limits$x, ylim = limits$y, expand = FALSE,
            clip = "on") + ggplot2::labs(title = title) + fig6_spatial_blank_map_theme()
    }
    fig6_spatial_blank_map_theme <- function() {
        ggplot2::theme_void(base_family = "Arial") + ggplot2::theme(plot.title = ggplot2::element_text(family = "Arial",
            size = 8.2, face = "plain", hjust = 0.5, colour = "#24343D", margin = ggplot2::margin(b = 2)),
            plot.subtitle = ggplot2::element_blank(), plot.caption = ggplot2::element_blank(), legend.position = "bottom",
            legend.title = ggplot2::element_blank(), legend.text = ggplot2::element_text(family = "Arial",
                size = 5.8), legend.key.width = grid::unit(7.5, "mm"), legend.key.height = grid::unit(1.5,
                "mm"), plot.margin = ggplot2::margin(2, 1.5, 1, 1.5))
    }
    fig6_spatial_map_limits <- function(spots, image) {
        width <- dim(image)[2L]
        height <- dim(image)[1L]
        list(x = c(0, width), y = c(height, 0))
    }
    fig6_spatial_orient_histology <- function(image) {
        image[dim(image)[1]:1, , , drop = FALSE]
    }
    fig6_spatial_read_gzip_png <- function(path) {
        connection <- gzfile(path, open = "rb")
        on.exit(close(connection))
        bytes <- readBin(connection, what = "raw", n = 100000000L)
        png::readPNG(bytes)
    }
    spots <- representative_spots
    image <- fig6_spatial_read_gzip_png(representative_image_path)
    image <- fig6_spatial_orient_histology(image)
    limits <- fig6_spatial_map_limits(spots, image)
    selected <- inventory[inventory$section_id == unique(spots$section_id), ]
    histology <- ggplot2::ggplot() + ggplot2::annotation_raster(image, xmin = limits$x[1], xmax = limits$x[2],
        ymin = limits$y[2], ymax = limits$y[1]) + ggplot2::coord_fixed(xlim = limits$x, ylim = limits$y,
        expand = FALSE) + ggplot2::labs(title = paste0("H&E · ", selected$section_id, "/", selected$patient_id)) +
        fig6_spatial_blank_map_theme() + ggplot2::theme(legend.position = "none")
    maps <- list(histology, fig6_spatial_score_map(spots, "pp04_score", "PP04", list(PP04 = c("#F3F7F6",
        "#B7DDD7", "#3FA397", "#075F5A"), myeloid = c("#F5F8F8", "#C8D9DD", "#729CAC", "#315A6B"), PP08 = c("#FBF4F0",
        "#F3C8B7", "#E28B68", "#A94227"), caf = c("#F9F5EC", "#EAD5A8", "#C8994C", "#825C25"))$PP04,
        limits), fig6_spatial_score_map(spots, "myeloid_score", "Myeloid reference", list(PP04 = c("#F3F7F6",
        "#B7DDD7", "#3FA397", "#075F5A"), myeloid = c("#F5F8F8", "#C8D9DD", "#729CAC", "#315A6B"), PP08 = c("#FBF4F0",
        "#F3C8B7", "#E28B68", "#A94227"), caf = c("#F9F5EC", "#EAD5A8", "#C8994C", "#825C25"))$myeloid,
        limits), fig6_spatial_score_map(spots, "pp08_score", "PP08", list(PP04 = c("#F3F7F6", "#B7DDD7",
        "#3FA397", "#075F5A"), myeloid = c("#F5F8F8", "#C8D9DD", "#729CAC", "#315A6B"), PP08 = c("#FBF4F0",
        "#F3C8B7", "#E28B68", "#A94227"), caf = c("#F9F5EC", "#EAD5A8", "#C8994C", "#825C25"))$PP08,
        limits), fig6_spatial_score_map(spots, "caf_score", "CAF reference", list(PP04 = c("#F3F7F6",
        "#B7DDD7", "#3FA397", "#075F5A"), myeloid = c("#F5F8F8", "#C8D9DD", "#729CAC", "#315A6B"), PP08 = c("#FBF4F0",
        "#F3C8B7", "#E28B68", "#A94227"), caf = c("#F9F5EC", "#EAD5A8", "#C8994C", "#825C25"))$caf, limits))
    panel <- gridExtra::arrangeGrob(grobs = lapply(maps, ggplot2::ggplotGrob), nrow = 1)
    fig6_spatial_attach_panel_contract(panel, map_order = c("H&E", "PP04", "Myeloid reference", "PP08",
        "CAF reference"), representative_section = unique(spots$section_id), histology_transform = "vertical_flip",
        biological_unit = "spot maps; representative section selected objectively")
}

# Panel B
# Pass the prepared figure-source inputs shown in the function signature.
plot_6B <- function(trajectory_summary) {
    fig6_spatial_attach_panel_contract <- function(panel, subtitle = "", ...) {
        attributes <- list(...)
        attr(panel, "font_family") <- "Arial"
        attr(panel, "subtitle") <- subtitle
        for (name in names(attributes)) attr(panel, name) <- attributes[[name]]
        panel
    }
    fig6_spatial_theme <- function(base_size = 8.2) {
        ggplot2::theme_bw(base_size = base_size, base_family = "Arial") + ggplot2::theme(plot.title = ggplot2::element_text(size = base_size +
            1.2, face = "plain", hjust = 0, margin = ggplot2::margin(b = 3)), plot.subtitle = ggplot2::element_blank(),
            plot.caption = ggplot2::element_blank(), axis.title = ggplot2::element_text(size = base_size,
                face = "plain"), axis.text = ggplot2::element_text(size = base_size - 0.7, colour = "#26363D"),
            panel.grid = ggplot2::element_blank(), panel.border = ggplot2::element_rect(colour = "#50616A",
                fill = NA, linewidth = 0.38), legend.title = ggplot2::element_text(size = base_size -
                0.5), legend.text = ggplot2::element_text(size = base_size - 0.8), plot.margin = ggplot2::margin(3,
                4, 3, 4))
    }
    summary <- trajectory_summary
    summary$program <- factor(summary$program, levels = c("PP04", "PP08"))
    summary$program_label <- factor(ifelse(summary$program == "PP04", "PP04 · Myeloid reference", "PP08 · CAF reference"),
        levels = c("PP04 · Myeloid reference", "PP08 · CAF reference"))
    plot <- ggplot2::ggplot(summary, ggplot2::aes(x = decile, y = median_score, group = program)) + ggplot2::geom_hline(yintercept = 0,
        colour = "#B7C0C4", linewidth = 0.3) + ggplot2::geom_ribbon(ggplot2::aes(ymin = ci_low, ymax = ci_high,
        fill = program), alpha = 0.18, colour = NA) + ggplot2::geom_line(ggplot2::aes(colour = program),
        linewidth = 1.05) + ggplot2::geom_point(ggplot2::aes(colour = program, fill = program), shape = 21,
        size = 1.55, stroke = 0.4) + ggplot2::facet_wrap(~program_label, nrow = 1) + ggplot2::scale_colour_manual(values = c(PP04 = "#11877E",
        PP08 = "#D26A45"), guide = "none") + ggplot2::scale_fill_manual(values = c(PP04 = "#11877E",
        PP08 = "#D26A45"), guide = "none") + ggplot2::scale_x_continuous(breaks = c(1, 5, 10), limits = c(1,
        10)) + ggplot2::labs(title = "Graded program–niche alignment", x = "Independent niche-reference decile",
        y = "Median standardized program score") + fig6_spatial_theme(7.7) + ggplot2::theme(plot.title = ggplot2::element_text(size = 9,
        face = "plain", hjust = 0, margin = ggplot2::margin(b = 3, l = 11)), strip.background = ggplot2::element_rect(fill = "#F2F5F5",
        colour = "#8B9AA0", linewidth = 0.3), strip.text = ggplot2::element_text(size = 6.8, colour = "#2A3B43"),
        axis.text.x = ggplot2::element_text(size = 7.5), axis.text.y = ggplot2::element_text(size = 7.5),
        panel.spacing.x = grid::unit(3, "mm"))
    fig6_spatial_attach_panel_contract(plot, biological_unit = "patient", display_type = "two-facet graded niche trajectory",
        programs = c("PP04", "PP08"), deciles = 1:10, facet_n = 2L, individual_patient_lines = FALSE,
        p_value_unit = "none", axis_text_pt = 7.5, annotation_text = "Patient medians with bootstrap 95% intervals across fixed niche deciles")
}

# Panel C
# Pass the prepared figure-source inputs shown in the function signature.
plot_6C <- function(association_summary, patient_associations) {
    fig6_spatial_attach_panel_contract <- function(panel, subtitle = "", ...) {
        attributes <- list(...)
        attr(panel, "font_family") <- "Arial"
        attr(panel, "subtitle") <- subtitle
        for (name in names(attributes)) attr(panel, name) <- attributes[[name]]
        panel
    }
    fig6_spatial_theme <- function(base_size = 8.2) {
        ggplot2::theme_bw(base_size = base_size, base_family = "Arial") + ggplot2::theme(plot.title = ggplot2::element_text(size = base_size +
            1.2, face = "plain", hjust = 0, margin = ggplot2::margin(b = 3)), plot.subtitle = ggplot2::element_blank(),
            plot.caption = ggplot2::element_blank(), axis.title = ggplot2::element_text(size = base_size,
                face = "plain"), axis.text = ggplot2::element_text(size = base_size - 0.7, colour = "#26363D"),
            panel.grid = ggplot2::element_blank(), panel.border = ggplot2::element_rect(colour = "#50616A",
                fill = NA, linewidth = 0.38), legend.title = ggplot2::element_text(size = base_size -
                0.5), legend.text = ggplot2::element_text(size = base_size - 0.8), plot.margin = ggplot2::margin(3,
                4, 3, 4))
    }
    data <- patient_associations
    summary <- association_summary
    program_levels <- c("PP08", "PP04")
    label_values <- c(PP04 = "PP04–myeloid", PP08 = "PP08–CAF")
    data$program <- factor(data$program, levels = program_levels)
    data$program_label <- factor(unname(label_values[as.character(data$program)]), levels = unname(label_values[program_levels]))
    summary$program <- factor(summary$program, levels = program_levels)
    summary$program_label <- factor(unname(label_values[as.character(summary$program)]), levels = unname(label_values[program_levels]))
    summary$positive_label <- paste0(summary$positive_n, "/", summary$total_n)
    medians <- setNames(summary$median_partial_rho, as.character(summary$program))[c("PP04", "PP08")]
    positive_counts <- setNames(summary$positive_label, as.character(summary$program))[c("PP04", "PP08")]
    plot <- ggplot2::ggplot(data, ggplot2::aes(x = partial_rho, y = program_label, colour = program)) +
        ggplot2::geom_vline(xintercept = 0, colour = "#9BA9AF", linewidth = 0.35) + ggplot2::geom_point(position = ggplot2::position_jitter(height = 0.085,
        width = 0, seed = 20260720L), size = 1.7, alpha = 0.72) + ggplot2::geom_errorbar(data = summary,
        ggplot2::aes(y = program_label, xmin = ci_low, xmax = ci_high, colour = program), inherit.aes = FALSE,
        orientation = "y", width = 0, linewidth = 0.85) + ggplot2::geom_point(data = summary, ggplot2::aes(x = median_partial_rho,
        y = program_label, colour = program), inherit.aes = FALSE, shape = 23, size = 3, fill = "white",
        stroke = 0.65) + ggplot2::geom_text(data = summary, ggplot2::aes(x = 0.92, y = program_label,
        label = positive_label), inherit.aes = FALSE, family = "Arial", size = 2, hjust = 0.5, colour = "#34454C") +
        ggplot2::scale_colour_manual(values = c(PP04 = "#11877E", PP08 = "#D26A45"), guide = "none") +
        ggplot2::scale_x_continuous(limits = c(-0.03, 1.03), breaks = c(0, 0.4, 0.8), expand = ggplot2::expansion(mult = c(0,
            0))) + ggplot2::labs(title = "Consistent across patients", x = "Target-niche partial rₛ",
        y = NULL) + fig6_spatial_theme(7.2) + ggplot2::theme(plot.title = ggplot2::element_text(size = 8.7,
        face = "plain", hjust = 0, margin = ggplot2::margin(b = 3, l = 12)), axis.text.y = ggplot2::element_text(size = 7.5),
        axis.text.x = ggplot2::element_text(size = 7.5), axis.ticks.y = ggplot2::element_blank(), plot.margin = ggplot2::margin(3,
            3, 3, 3))
    fig6_spatial_attach_panel_contract(plot, biological_unit = "patient", display_type = "patient target-niche association distribution",
        patient_n = 10L, point_n = as.integer(nrow(data)), medians = medians, positive_counts = positive_counts,
        p_value_unit = "patient", p_values_displayed = FALSE, axis_text_pt = 7.5, annotation_text = paste(names(positive_counts),
            positive_counts, collapse = "\n"))
}

# Panel D
# Pass the prepared figure-source inputs shown in the function signature.
plot_6D <- function(patient_states, state_summary) {
    fig6_spatial_attach_panel_contract <- function(panel, subtitle = "", ...) {
        attributes <- list(...)
        attr(panel, "font_family") <- "Arial"
        attr(panel, "subtitle") <- subtitle
        for (name in names(attributes)) attr(panel, name) <- attributes[[name]]
        panel
    }
    fig6_spatial_theme <- function(base_size = 8.2) {
        ggplot2::theme_bw(base_size = base_size, base_family = "Arial") + ggplot2::theme(plot.title = ggplot2::element_text(size = base_size +
            1.2, face = "plain", hjust = 0, margin = ggplot2::margin(b = 3)), plot.subtitle = ggplot2::element_blank(),
            plot.caption = ggplot2::element_blank(), axis.title = ggplot2::element_text(size = base_size,
                face = "plain"), axis.text = ggplot2::element_text(size = base_size - 0.7, colour = "#26363D"),
            panel.grid = ggplot2::element_blank(), panel.border = ggplot2::element_rect(colour = "#50616A",
                fill = NA, linewidth = 0.38), legend.title = ggplot2::element_text(size = base_size -
                0.5), legend.text = ggplot2::element_text(size = base_size - 0.8), plot.margin = ggplot2::margin(3,
                4, 3, 4))
    }
    fig6_spatial_format_p <- function(value) {
        if (length(value) != 1L || !is.finite(value))
            return("p = NA")
        if (value < 0.001)
            return("p < 0.001")
        paste0("p = ", formatC(value, format = "f", digits = 3L))
    }
    data <- patient_states
    summary <- state_summary
    state_levels <- c("core", "transitory", "edge")
    state_labels <- c(core = "Core", transitory = "Transitory", edge = "Leading edge")
    data$state <- factor(data$state, levels = state_levels)
    summary$state <- factor(summary$state, levels = state_levels)
    p_value <- unique(summary$edge_vs_core_p)
    positive_n <- unique(summary$edge_higher_core_n)
    total_n <- unique(summary$total_n)
    annotation <- sprintf("%d of %d patients higher · %s", positive_n, total_n, fig6_spatial_format_p(p_value))
    plot <- ggplot2::ggplot(data, ggplot2::aes(x = state, y = mean_pp08, group = patient_id)) + ggplot2::geom_hline(yintercept = 0,
        colour = "#B7C0C4", linewidth = 0.3) + ggplot2::geom_line(colour = c(PP04 = "#11877E", PP08 = "#D26A45")[["PP08"]],
        alpha = 0.24, linewidth = 0.46) + ggplot2::geom_point(colour = c(PP04 = "#11877E", PP08 = "#D26A45")[["PP08"]],
        fill = "white", shape = 21, size = 1.4, stroke = 0.38, alpha = 0.76) + ggplot2::geom_line(data = summary,
        ggplot2::aes(x = state, y = median_score, group = 1), inherit.aes = FALSE, colour = "#96371F",
        linewidth = 1.12) + ggplot2::geom_point(data = summary, ggplot2::aes(x = state, y = median_score),
        inherit.aes = FALSE, shape = 21, size = 2.9, stroke = 0.58, colour = "#752A19", fill = "white") +
        ggplot2::annotate("label", x = 1.04, y = Inf, label = annotation, hjust = 0, vjust = 1.2, family = "Arial",
            size = 2.35, linewidth = 0, fill = "#FFFFFFE8", colour = "#34444B") + ggplot2::scale_x_discrete(labels = state_labels) +
        ggplot2::labs(title = "PP08 rises toward the leading edge", x = NULL, y = "Standardized PP08 score") +
        fig6_spatial_theme(8) + ggplot2::theme(plot.title = ggplot2::element_text(size = 9.2, face = "plain",
        hjust = 0, margin = ggplot2::margin(b = 3, l = 12)), axis.text.x = ggplot2::element_text(size = 7.7),
        axis.text.y = ggplot2::element_text(size = 7.7), axis.ticks.x = ggplot2::element_blank(), plot.margin = ggplot2::margin(3,
            4, 3, 3))
    fig6_spatial_attach_panel_contract(plot, biological_unit = "patient", p_value_unit = "patient", display_type = "paired PP08 spatial-state progression",
        patient_n = 10L, state_levels = unname(state_labels[state_levels]), point_n = as.integer(nrow(data)),
        axis_text_pt = 7.7, geomx_displayed = FALSE, annotation_text = annotation)
}

# Panel E
# Pass the prepared figure-source inputs shown in the function signature.
plot_6E <- function(candidate_summary) {
    fig6_spatial_attach_panel_contract <- function(panel, subtitle = "", ...) {
        attributes <- list(...)
        attr(panel, "font_family") <- "Arial"
        attr(panel, "subtitle") <- subtitle
        for (name in names(attributes)) attr(panel, name) <- attributes[[name]]
        panel
    }
    fig6_spatial_theme <- function(base_size = 8.2) {
        ggplot2::theme_bw(base_size = base_size, base_family = "Arial") + ggplot2::theme(plot.title = ggplot2::element_text(size = base_size +
            1.2, face = "plain", hjust = 0, margin = ggplot2::margin(b = 3)), plot.subtitle = ggplot2::element_blank(),
            plot.caption = ggplot2::element_blank(), axis.title = ggplot2::element_text(size = base_size,
                face = "plain"), axis.text = ggplot2::element_text(size = base_size - 0.7, colour = "#26363D"),
            panel.grid = ggplot2::element_blank(), panel.border = ggplot2::element_rect(colour = "#50616A",
                fill = NA, linewidth = 0.38), legend.title = ggplot2::element_text(size = base_size -
                0.5), legend.text = ggplot2::element_text(size = base_size - 0.8), plot.margin = ggplot2::margin(3,
                4, 3, 4))
    }
    summary <- candidate_summary
    summary$gene_symbol <- factor(summary$gene_symbol, levels = rev(c("ITGAM", "FGR", "MMP9", "PTPRJ",
        "SULF1", "THBS2", "CTHRC1", "COL5A1")))
    summary$program_label <- factor(ifelse(summary$program == "PP04", "PP04 → myeloid", "PP08 → CAF"),
        levels = c("PP04 → myeloid", "PP08 → CAF"))
    medians <- setNames(summary$median_partial_rho, as.character(summary$gene_symbol))
    legend_title <- "Target-niche partial rₛ"
    plot <- ggplot2::ggplot(summary, ggplot2::aes(x = median_partial_rho, y = gene_symbol, colour = program)) +
        ggplot2::geom_vline(xintercept = 0, colour = "#9BA9AF", linewidth = 0.35) + ggplot2::geom_errorbar(ggplot2::aes(xmin = ci_low,
        xmax = ci_high), orientation = "y", width = 0, linewidth = 0.75) + ggplot2::geom_point(shape = 21,
        size = 2.6, fill = "white", stroke = 0.62) + ggplot2::facet_wrap(~program_label, nrow = 1, scales = "free_y",
        drop = TRUE) + ggplot2::scale_colour_manual(values = c(PP04 = "#11877E", PP08 = "#D26A45"), guide = "none") +
        ggplot2::scale_x_continuous(limits = c(0, 0.36), breaks = c(0, 0.1, 0.2, 0.3), labels = c("0",
            "0.1", "0.2", "0.3"), expand = ggplot2::expansion(mult = c(0, 0))) + ggplot2::labs(title = "Figure 5 candidates retain spatial niche alignment",
        x = legend_title, y = NULL) + fig6_spatial_theme(7.8) + ggplot2::theme(plot.title = ggplot2::element_text(size = 9.2,
        face = "plain", hjust = 0, margin = ggplot2::margin(b = 2, l = 12)), strip.background = ggplot2::element_rect(fill = "#F1F4F5",
        colour = "#607078", linewidth = 0.3), strip.text = ggplot2::element_text(size = 7.5, colour = "#314149"),
        axis.text.x = ggplot2::element_text(size = 7.5), axis.text.y = ggplot2::element_text(size = 7.8),
        axis.ticks.y = ggplot2::element_blank(), panel.spacing.x = grid::unit(4, "mm"), plot.margin = ggplot2::margin(2,
            4, 2, 3))
    fig6_spatial_attach_panel_contract(plot, biological_unit = "patient", p_value_unit = "patient", display_type = "two-facet candidate forest",
        facet_n = 2L, candidate_n = 8L, candidate_order = c("ITGAM", "FGR", "MMP9", "PTPRJ", "SULF1",
            "THBS2", "CTHRC1", "COL5A1"), shared_x_scale = TRUE, scale_zero_anchored = TRUE, medians = medians,
        p_values_displayed = FALSE, confidence_intervals_displayed = TRUE, axis_text_pt = 7.5, legend_title = legend_title,
        annotation_text = "Median patient-level partial rₛ with bootstrap 95% CI")
}
