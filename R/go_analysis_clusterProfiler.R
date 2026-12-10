#' @title GO Enrichment Analysis Tools
#' @name go_analysis
#' @description A collection of functions for GO enrichment analysis and visualization
#' @import ggplot2
#' @import clusterProfiler
#' @importFrom stats reorder
#' @importFrom methods is
#' @importFrom writexl write_xlsx
#' @importFrom grDevices pdf
#' @docType _PACKAGE
NULL

#' Perform Gene Ontology (GO) Enrichment Analysis
#'
#' @description Runs GO over-representation analysis and simplifies the results.
#' @param gene_ids Vector of target identifiers.
#' @param orgdb OrgDb object for the organism.
#' @param ont GO ontology, one of "BP", "CC", or "MF".
#' @param keyType Target ID type. NULL selects GID when available and SYMBOL otherwise.
#'   TXNAME input is mapped to GID when both keys are available.
#' @param pvalueCutoff P-value cutoff passed to enrichGO.
#' @param qvalueCutoff Q-value cutoff passed to enrichGO.
#' @param simplify_cutoff Similarity cutoff for simplifying GO terms.
#' @param universe Vector of eligible identifiers. NULL uses the enrichGO default.
#' @param universe_keyType Background ID type. Defaults to the resolved keyType.
#' @param return_diagnostics Return the enrichment result and coverage statistics as a list.
#' @details A supplied universe must contain every mapped target after ID conversion.
#'   Coverage uses GOALL annotations for the selected ontology. Ambiguous ID
#'   conversions raise an error.
#' @return An enrichResult or NULL by default. With return_diagnostics = TRUE,
#'   a list with result and diagnostics, including when enrichment returns NULL.
#' @export
pGO <- function(
    gene_ids,
    orgdb,
    ont = "BP",
    keyType = NULL,
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.2,
    simplify_cutoff = 0.7,
    universe = NULL,
    universe_keyType = NULL,
    return_diagnostics = FALSE
) {
    if (!methods::is(orgdb, "OrgDb")) {
        stop("orgdb must be an OrgDb object", call. = FALSE)
    }
    ont <- match.arg(ont, c("BP", "CC", "MF"))
    key_types <- AnnotationDbi::keytypes(orgdb)
    if (is.null(keyType)) {
        keyType <- if ("GID" %in% key_types) "GID" else "SYMBOL"
    }
    if (is.null(universe_keyType)) {
        universe_keyType <- keyType
    }
    for (type in list(keyType, universe_keyType)) {
        if (!is.character(type) || length(type) != 1L || !type %in% key_types) {
            stop("ID types must be one of: ", paste(key_types, collapse = ", "),
                 call. = FALSE)
        }
    }
    analysis_key <- keyType
    if (all(c("TXNAME", "GID") %in% key_types) &&
        (keyType == "TXNAME" || (!is.null(universe) && universe_keyType == "TXNAME"))) {
        analysis_key <- "GID"
    }

    target <- go_map_ids(gene_ids, orgdb, keyType, analysis_key)
    background <- if (!is.null(universe)) {
        go_map_ids(universe, orgdb, universe_keyType, analysis_key)
    }

    if (!is.null(background)) {
        if (!length(background$genes)) {
            stop("universe contains no IDs that map to the analysis key", call. = FALSE)
        }
        outside <- setdiff(target$genes, background$genes)
        if (length(outside)) {
            stop(length(outside), " mapped target genes are outside universe: ",
                 paste(utils::head(outside), collapse = ", "), call. = FALSE)
        }
    }

    mapped_genes <- union(target$genes, background$genes)
    annotated <- character()
    if (length(mapped_genes)) {
        go <- suppressMessages(AnnotationDbi::select(
            orgdb, keys = mapped_genes, keytype = analysis_key,
            columns = c("GOALL", "ONTOLOGYALL")
        ))
        annotated <- unique(go[[analysis_key]][
            which(!is.na(go$GOALL) & go$ONTOLOGYALL == ont)
        ])
    }
    diagnostics <- list(
        ontology = ont,
        analysis_keyType = analysis_key,
        target = go_coverage(target, annotated),
        universe = if (!is.null(background)) go_coverage(background, annotated)
    )

    analysis_universe <- if (!is.null(background)) intersect(background$genes, annotated)
    if (!is.null(background) && !length(analysis_universe)) {
        stop("universe contains no mapped genes annotated for ", ont, call. = FALSE)
    }
    result <- NULL
    if (!length(target$genes)) {
        warning("No target IDs map to the analysis key.", call. = FALSE)
    } else if (length(intersect(target$genes, annotated))) {
        result <- tryCatch({
            enriched <- clusterProfiler::enrichGO(
                gene = target$genes,
                universe = analysis_universe,
                OrgDb = orgdb,
                keyType = analysis_key,
                ont = ont,
                pvalueCutoff = pvalueCutoff,
                qvalueCutoff = qvalueCutoff
            )
            if (is.null(enriched) || nrow(enriched@result) == 0L) {
                NULL
            } else {
                simplified <- clusterProfiler::simplify(
                    enriched, cutoff = simplify_cutoff, by = "p.adjust", select_fun = min
                )
                if (is.null(simplified) || nrow(simplified@result) == 0L) enriched else simplified
            }
        }, error = function(e) {
            warning("Error in GO analysis: ", conditionMessage(e), call. = FALSE)
            NULL
        })
    }
    if (return_diagnostics) {
        return(list(result = result, diagnostics = diagnostics))
    }
    if (!is.null(result)) {
        attr(result, "go_diagnostics") <- diagnostics
    }
    result
}

go_map_ids <- function(ids, orgdb, from, to) {
    if (!is.null(ids) && (!(is.character(ids) || is.numeric(ids) || is.factor(ids)) ||
        !is.null(dim(ids)))) {
        stop("IDs must be a character, numeric, or factor vector", call. = FALSE)
    }
    clean <- trimws(as.character(ids))
    clean <- unique(clean[!is.na(clean) & nzchar(clean)])
    matched <- if (length(clean)) intersect(clean, AnnotationDbi::keys(orgdb, keytype = from))
    genes <- as.character(matched)

    if (length(matched) && from != to) {
        mapping <- suppressMessages(AnnotationDbi::select(
            orgdb, keys = matched, keytype = from, columns = to
        ))
        mapping <- unique(mapping[!is.na(mapping[[to]]) & nzchar(mapping[[to]]),
                                  c(from, to), drop = FALSE])
        if (anyDuplicated(mapping[[from]])) {
            ambiguous <- unique(mapping[[from]][duplicated(mapping[[from]])])
            stop("Ambiguous ", from, " to ", to, " mapping: ",
                 paste(utils::head(ambiguous), collapse = ", "), call. = FALSE)
        }
        matched <- mapping[[from]]
        genes <- unique(mapping[[to]])
    }
    list(input = clean, matched = matched, genes = genes, keyType = from)
}

go_coverage <- function(mapped, annotated) {
    inputs <- length(mapped$input)
    matched <- length(mapped$matched)
    genes <- length(mapped$genes)
    with_go <- length(intersect(mapped$genes, annotated))
    list(
        input_keyType = mapped$keyType,
        unique_input_ids = inputs,
        matched_input_ids = matched,
        id_match_rate = if (inputs) matched / inputs else NA_real_,
        unmapped_ids = setdiff(mapped$input, mapped$matched),
        unique_mapped_genes = genes,
        genes_with_go = with_go,
        go_coverage_rate = if (genes) with_go / genes else NA_real_
    )
}

#' Create a Bar Plot for GO Enrichment Results
#'
#' @description Generates a customized bar plot for GO enrichment analysis results
#'
#' @param data A data frame containing GO enrichment results
#' @param mapping Aesthetic mapping
#' @param barfill Color of bars
#' @param baralpha Bar transparency
#' @param title_name Plot title
#' @param fontsize Base font size
#' @param text_angle Text rotation angle
#' @param text_size Text size
#' @param show_count Show gene counts (logical)
#'
#' @return A ggplot object
#' @export
gobar <- function(
    data,
    mapping = aes(
        x = reorder(Description, -log10(p.adjust)),
        y = -log10(p.adjust),
        label = Description
    ),
    barfill = "#ff4d79",
    baralpha = 0.9,
    title_name = "",
    fontsize = 12,
    text_angle = 0,
    text_size = 5,
    show_count = TRUE
) {
    # Check required packages
    if (!requireNamespace("ggplot2", quietly = TRUE)) {
        stop("ggplot2 package is required but not installed.")
    }

    # Create base plot
    p <- ggplot(data, mapping) +
        geom_bar(
            stat = "identity",
            position = position_stack(reverse = TRUE),
            fill = barfill,
            alpha = baralpha
        ) +
        theme_minimal() +
        coord_flip() +
        labs(
            x = "",
            y = "-log10(padj)",
            title = title_name
        ) +
        theme(
            text = element_text(size = fontsize),
            legend.position = "none",
            panel.grid.major.y = element_blank(),
            panel.grid.minor.y = element_blank(),
            axis.text.y = element_text(size = fontsize)
        )

    # Add gene counts if requested
    if (show_count) {
        p <- p + geom_text(
            aes(label = sprintf("%s\n(n=%d)", Description, Count)),
            hjust = 0,
            position = position_stack(vjust = 0.5),
            size = text_size,
            angle = text_angle
        )
    } else {
        p <- p + geom_text(
            aes(label = Description),
            hjust = 0,
            position = position_stack(vjust = 0.5),
	    size = text_size,
            angle = text_angle
        )
    }

    return(p)
}

#' Plot GO Enrichment Results with Multiple Visualization Options
#'
#' @param go_result GO enrichment result object
#' @param plot_type Type of plot ("bar", "dot", "network", "heatmap")
#' @param top_n Number of top terms to plot
#' @param output_file Output file path (optional)
#' @param ... Additional parameters passed to plotting functions
#'
#' @return A plot object or NULL if no results
#' @export
plotGO <- function(
    go_result,
    plot_type = "bar",
    top_n = 15,
    output_file = NULL,
    ...
) {
    if (is.null(go_result) || nrow(go_result@result) == 0) {
        warning("No GO enrichment results to plot.")
        return(NULL)
    }

    # Extract top N results
    plot_data <- go_result@result[
        order(go_result@result$p.adjust)[1:min(top_n, nrow(go_result@result))],
    ]

    # Create plot based on type
    p <- switch(
        plot_type,
        "bar" = gobar(plot_data, ...),
        # "dot" = dotplot(go_result, showCategory = top_n, ...),
        # "network" = emapplot(go_result, showCategory = top_n, ...),
        # "heatmap" = heatplot(go_result, showCategory = top_n, ...),
        stop("Invalid plot type")
    )

    # Save plot if output file specified
    if (!is.null(output_file)) {
        ggsave(output_file, p, ...)
    }

    return(p)
}

#' Export GO Enrichment Results
#'
#' @param go_result GO enrichment result object or a list of GO result objects
#' @param file Output file path (must end in .xlsx or .csv)
#' @param sheets Named list of data frames for Excel export (optional)
#'
#' @return Invisible NULL
#' @export
export_GO <- function(go_result, file, sheets = NULL) {
    if (is.null(go_result)) {
        warning("No GO enrichment results to export.")
        return(invisible(NULL))
    }

    # Function to extract results from a single GO result
    extract_results <- function(go_obj) {
        if (is.null(go_obj)) return(NULL)
        go_obj@result
    }

    # Handle different input types
    if (grepl("\\.xlsx$", file)) {
        if (is.list(go_result) && !is(go_result, "enrichResult")) {
            # Handle list of GO results
            sheets <- lapply(go_result, extract_results)

            # If the list is named, use those names for sheets
            if (!is.null(names(go_result))) {
                names(sheets) <- names(go_result)
            } else {
                # Create default sheet names if list is unnamed
                names(sheets) <- paste0("GO_Results_", seq_along(sheets))
            }
        } else {
            # Handle single GO result
            if (is.null(sheets)) {
                sheets <- list(GO_Results = extract_results(go_result))
            }
        }
        writexl::write_xlsx(sheets, path = file)

    } else if (grepl("\\.csv$", file)) {
        if (is.list(go_result) && !is(go_result, "enrichResult")) {
            warning("Multiple GO results cannot be exported to a single CSV file. Only the first result will be exported.")
            results <- extract_results(go_result[[1]])
        } else {
            results <- extract_results(go_result)
        }
        write.csv(results, file = file, row.names = FALSE)
    } else {
        stop("Unsupported file format. Use .xlsx or .csv")
    }

    message(sprintf("Results exported to %s", file))
    return(invisible(NULL))
}

#' Run Batch GO Analysis
#'
#' @param gene_lists List of gene vectors with unique, non-empty names.
#' @param orgdb OrgDb object.
#' @param ... Additional parameters passed to pGO, including universe_keyType
#'   and return_diagnostics.
#' @param universe NULL, a shared background vector, or a list of backgrounds
#'   named exactly as gene_lists. An explicit NULL entry uses the OrgDb default.
#' @return A named list of pGO outputs.
#' @export
batch_GO <- function(gene_lists, orgdb, ..., universe = NULL) {
    groups <- names(gene_lists)
    if (!is.list(gene_lists) || is.null(groups) || anyNA(groups) ||
        any(!nzchar(groups)) || anyDuplicated(groups)) {
        stop("gene_lists must be a list with unique, non-empty names", call. = FALSE)
    }
    backgrounds <- if (is.list(universe)) {
        if (anyDuplicated(names(universe)) || !setequal(names(universe), groups)) {
            stop("universe list names must match gene_lists exactly", call. = FALSE)
        }
        universe[groups]
    } else {
        rep(list(universe), length(groups))
    }
    results <- Map(function(genes, background, group) {
        tryCatch(
            pGO(genes, orgdb, ..., universe = background),
            error = function(e) stop(group, ": ", conditionMessage(e), call. = FALSE)
        )
    }, gene_lists, backgrounds, groups)
    results
}
