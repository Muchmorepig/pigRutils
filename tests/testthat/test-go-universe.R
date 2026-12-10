test_that("batch matches each background by name and accepts a shared vector", {
    functions <- new.env()
    environment(batch_GO) <- functions
    functions$pGO <- function(gene_ids, orgdb, ..., universe) universe
    targets <- list(a = "geneA", b = "geneB")
    expect_identical(
        batch_GO(targets, NULL, universe = list(b = "geneB", a = NULL)),
        list(a = NULL, b = "geneB")
    )
    expect_identical(
        batch_GO(targets, NULL, universe = c("geneA", "geneB")),
        list(a = c("geneA", "geneB"), b = c("geneA", "geneB"))
    )
    expect_error(batch_GO(targets, NULL, universe = list(a = "geneA")), "match")
    expect_error(batch_GO(list(a = "geneA", a = "geneB"), NULL), "unique")
})

test_that("Marchantia TXNAME inputs collapse to GID and report separate coverage", {
    skip_if_not_installed("org.Mp.tak.db", minimum_version = "7.1.2")
    db <- org.Mp.tak.db::org.Mp.tak.db
    tx <- AnnotationDbi::keys(db, keytype = "TXNAME")
    mapping <- suppressMessages(AnnotationDbi::select(
        db, keys = tx, keytype = "TXNAME", columns = "GID"
    ))
    mapping <- unique(mapping[stats::complete.cases(mapping), c("TXNAME", "GID")])
    unique_tx <- !duplicated(mapping$TXNAME) & !duplicated(mapping$TXNAME, fromLast = TRUE)
    mapping <- mapping[unique_tx, ]
    go <- suppressMessages(AnnotationDbi::select(
        db, keys = unique(mapping$GID), keytype = "GID",
        columns = c("GOALL", "ONTOLOGYALL")
    ))
    bp <- unique(go$GID[which(!is.na(go$GOALL) & go$ONTOLOGYALL == "BP")])
    multi <- mapping$GID[duplicated(mapping$GID) & mapping$GID %in% bp][[1]]
    isoforms <- mapping$TXNAME[mapping$GID == multi][1:2]
    unannotated <- setdiff(mapping$GID, bp)[[1]]
    background <- c(head(bp, 500), multi, unannotated, "unknown-id", multi)
    out <- pGO(c(isoforms, isoforms[[1]], "unknown-id", "", NA), db,
               keyType = "TXNAME", universe_keyType = "GID",
               universe = background, return_diagnostics = TRUE)
    expect_identical(out$diagnostics$analysis_keyType, "GID")
    expect_equal(out$diagnostics$target$id_match_rate, 2 / 3)
    expect_identical(out$diagnostics$target$unique_mapped_genes, 1L)
    expect_identical(out$diagnostics$target$unmapped_ids, "unknown-id")
    expect_equal(out$diagnostics$target$go_coverage_rate, 1)
    expected_bg <- intersect(background, bp)
    expect_equal(out$diagnostics$universe$genes_with_go, length(expected_bg))
    expect_equal(out$diagnostics$universe$go_coverage_rate,
                 length(expected_bg) / (length(expected_bg) + 1L))

    reverse <- pGO(multi, db, universe = isoforms, universe_keyType = "TXNAME",
                   return_diagnostics = TRUE)
    expect_identical(reverse$diagnostics$universe$unique_mapped_genes, 1L)
    empty <- pGO(unannotated, db, universe = background, return_diagnostics = TRUE)
    expect_null(empty$result)
    expect_equal(empty$diagnostics$target$go_coverage_rate, 0)
    expect_error(pGO(multi, db, universe = setdiff(bp, multi)), "outside universe")
    expect_error(pGO(multi, db, universe = character()), "no IDs")
    expect_error(pGO(unannotated, db, universe = unannotated), "no mapped genes annotated")
})

test_that("custom background reaches enrichGO for Arabidopsis TAIR keys", {
    skip_if_not_installed("org.At.tair.db")
    db <- org.At.tair.db::org.At.tair.db
    term <- "GO:0006355"
    annotations <- AnnotationDbi::mapIds(
        db, keys = term, keytype = "GOALL", column = "TAIR", multiVals = "list"
    )
    term_genes <- unique(stats::na.omit(annotations[[term]]))
    expect_gte(length(term_genes), 10L)
    all_ids <- AnnotationDbi::keys(db, keytype = "TAIR")
    foreground <- head(term_genes, 15)
    background <- unique(c(head(term_genes, 40), head(setdiff(all_ids, term_genes), 300)))
    direct <- clusterProfiler::enrichGO(
        foreground, db, keyType = "TAIR", ont = "BP", universe = background,
        pvalueCutoff = 1, qvalueCutoff = 1
    )
    expected <- clusterProfiler::simplify(direct, cutoff = 0.7, by = "p.adjust", select_fun = min)
    if (is.null(expected) || nrow(expected@result) == 0L) expected <- direct
    out <- pGO(foreground, db, keyType = "TAIR", pvalueCutoff = 1,
               qvalueCutoff = 1, universe = background, return_diagnostics = TRUE)
    expect_s4_class(out$result, "enrichResult")
    expect_equal(out$result@result, expected@result)
    expect_setequal(out$result@universe, direct@universe)
    legacy <- pGO(foreground, db, "BP", "TAIR", 1, 1, 0.7)
    expect_s4_class(legacy, "enrichResult")
    expect_null(attr(legacy, "go_diagnostics")$universe)
})

test_that("Marchantia transcript input produces the same ORA as direct GID input", {
    skip_if_not_installed("org.Mp.tak.db", minimum_version = "7.1.2")
    db <- org.Mp.tak.db::org.Mp.tak.db
    term <- "GO:0006355"
    term_genes <- AnnotationDbi::mapIds(
        db, keys = term, keytype = "GOALL", column = "GID", multiVals = "list"
    )[[term]]
    term_genes <- unique(stats::na.omit(term_genes))
    expect_gte(length(term_genes), 40L)
    foreground <- head(term_genes, 15)
    transcript <- AnnotationDbi::mapIds(
        db, keys = foreground, keytype = "GID", column = "TXNAME", multiVals = "first"
    )
    expect_false(anyNA(transcript))
    all_ids <- AnnotationDbi::keys(db, keytype = "GID")
    background <- c(head(term_genes, 40), head(setdiff(all_ids, term_genes), 300))
    direct <- clusterProfiler::enrichGO(
        foreground, db, keyType = "GID", ont = "BP", universe = background,
        pvalueCutoff = 1, qvalueCutoff = 1
    )
    expected <- clusterProfiler::simplify(direct, cutoff = 0.7, by = "p.adjust", select_fun = min)
    if (is.null(expected) || nrow(expected@result) == 0L) expected <- direct

    out <- pGO(unname(transcript), db, keyType = "TXNAME", universe_keyType = "GID",
               universe = background, pvalueCutoff = 1, qvalueCutoff = 1,
               return_diagnostics = TRUE)
    expect_s4_class(out$result, "enrichResult")
    expect_true(nrow(out$result@result) > 0L)
    expect_setequal(out$result@universe, direct@universe)
    expect_equal(out$result@result, expected@result)
})
