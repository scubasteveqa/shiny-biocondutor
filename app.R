library(shiny)
library(bslib)
library(S4Vectors)
library(ShortRead)

ui <- page_sidebar(
  title = "Bioconductor Package Smoke Test",
  sidebar = sidebar(
    width = 280,
    h4("Package Versions"),
    verbatimTextOutput("package_versions"),
    hr(),
    h4("S4Vectors Demo"),
    numericInput("rle_size", "RLE sample size:", value = 50, min = 10, max = 200),
    sliderInput("rle_levels", "Number of levels:", min = 2, max = 10, value = 5),
    hr(),
    h4("ShortRead Demo"),
    numericInput("num_reads", "Number of reads:", value = 5, min = 1, max = 20),
    numericInput("read_length", "Read length:", value = 30, min = 10, max = 100),
  ),

  layout_columns(
    value_box("S4Vectors", textOutput("s4v_ver"), theme = "primary"),
    value_box("ShortRead", textOutput("sr_ver"), theme = "info"),
    value_box("Biostrings", textOutput("bs_ver"), theme = "success"),
    col_widths = c(4, 4, 4)
  ),
  layout_columns(
    card(
      card_header("S4Vectors - Run Length Encoding"),
      verbatimTextOutput("s4v_result")
    ),
    card(
      card_header("S4Vectors - DataFrame"),
      verbatimTextOutput("s4v_dataframe")
    ),
    col_widths = c(6, 6)
  ),
  layout_columns(
    card(
      card_header("ShortRead - Synthetic Reads"),
      verbatimTextOutput("shortread_result")
    ),
    card(
      card_header("ShortRead - Quality Summary"),
      verbatimTextOutput("shortread_quality")
    ),
    col_widths = c(6, 6)
  )
)

server <- function(input, output, session) {

  output$s4v_ver <- renderText(as.character(packageVersion("S4Vectors")))
  output$sr_ver <- renderText(as.character(packageVersion("ShortRead")))
  output$bs_ver <- renderText(as.character(packageVersion("Biostrings")))

  output$package_versions <- renderText({
    pkgs <- c("S4Vectors", "ShortRead", "Biostrings", "BiocGenerics", "IRanges")
    versions <- sapply(pkgs, function(pkg) {
      tryCatch(
        paste0(pkg, ": ", packageVersion(pkg)),
        error = function(e) paste0(pkg, ": not installed")
      )
    })
    paste(versions, collapse = "\n")
  })

  # S4Vectors RLE demo
  output$s4v_result <- renderText({
    vals <- sample(letters[seq_len(input$rle_levels)], input$rle_size, replace = TRUE)
    rle_obj <- S4Vectors::Rle(vals)
    paste(
      paste0("Run-length encoded vector (", input$rle_size, " elements):"),
      paste0("  Number of runs: ", S4Vectors::nrun(rle_obj)),
      paste0("  Run values: ", paste(S4Vectors::runValue(rle_obj), collapse = ", ")),
      paste0("  Run lengths: ", paste(S4Vectors::runLength(rle_obj), collapse = ", ")),
      paste0("  Unique values: ", length(unique(S4Vectors::runValue(rle_obj)))),
      sep = "\n"
    )
  })

  # S4Vectors DataFrame demo
  output$s4v_dataframe <- renderText({
    df <- S4Vectors::DataFrame(
      gene = paste0("gene_", seq_len(10)),
      score = round(runif(10, 0, 100), 2),
      strand = sample(c("+", "-"), 10, replace = TRUE)
    )
    paste(
      "S4Vectors::DataFrame (10 genes):",
      paste0("  Dimensions: ", nrow(df), " x ", ncol(df)),
      paste0("  Column names: ", paste(colnames(df), collapse = ", ")),
      paste0("  Class: ", class(df)),
      "",
      "  First 5 rows:",
      paste0("    ", capture.output(print(head(df, 5))), collapse = "\n"),
      sep = "\n"
    )
  })

  # ShortRead synthetic reads
  output$shortread_result <- renderText({
    n <- input$num_reads
    len <- input$read_length

    seqs <- sapply(seq_len(n), function(i) {
      paste(sample(c("A", "T", "C", "G"), len, replace = TRUE), collapse = "")
    })
    quals <- sapply(seq_len(n), function(i) {
      paste(sample(c("I", "H", "G", "F", "E"), len, replace = TRUE), collapse = "")
    })
    ids <- paste0("read_", seq_len(n))

    reads <- ShortRead::ShortRead(
      sread = Biostrings::DNAStringSet(seqs),
      quality = Biostrings::BStringSet(quals),
      id = Biostrings::BStringSet(ids)
    )

    seq_display <- sapply(seq_len(min(n, 5)), function(i) {
      s <- as.character(ShortRead::sread(reads)[i])
      if (nchar(s) > 40) s <- paste0(substr(s, 1, 40), "...")
      paste0("    ", ids[i], ": ", s)
    })

    paste(
      paste0("Generated ", n, " reads of length ", len, ":"),
      paste0("  Total reads: ", length(reads)),
      paste0("  Read widths: ", paste(unique(ShortRead::width(reads)), collapse = ", ")),
      "",
      "  Sequences (first 5):",
      paste(seq_display, collapse = "\n"),
      sep = "\n"
    )
  })

  # ShortRead quality summary
  output$shortread_quality <- renderText({
    n <- input$num_reads
    len <- input$read_length

    seqs <- sapply(seq_len(n), function(i) {
      paste(sample(c("A", "T", "C", "G"), len, replace = TRUE), collapse = "")
    })
    quals <- sapply(seq_len(n), function(i) {
      paste(sample(c("I", "H", "G", "F", "E"), len, replace = TRUE), collapse = "")
    })

    dna <- Biostrings::DNAStringSet(seqs)
    freq <- Biostrings::alphabetFrequency(dna)
    totals <- colSums(freq[, c("A", "C", "G", "T")])
    total_bases <- sum(totals)

    paste(
      "Nucleotide composition:",
      paste0("  A: ", totals["A"], " (", round(100 * totals["A"] / total_bases, 1), "%)"),
      paste0("  C: ", totals["C"], " (", round(100 * totals["C"] / total_bases, 1), "%)"),
      paste0("  G: ", totals["G"], " (", round(100 * totals["G"] / total_bases, 1), "%)"),
      paste0("  T: ", totals["T"], " (", round(100 * totals["T"] / total_bases, 1), "%)"),
      paste0("  Total bases: ", total_bases),
      paste0("  GC content: ", round(100 * (totals["G"] + totals["C"]) / total_bases, 1), "%"),
      sep = "\n"
    )
  })
}

shinyApp(ui, server)
