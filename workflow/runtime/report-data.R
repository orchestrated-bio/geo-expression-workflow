library_path <- Sys.getenv("GEO_R_LIBRARY")
if (nzchar(library_path)) .libPaths(c(library_path, .Library), include.site = FALSE)
cohort <- jsonlite::read_json("cohort.json", simplifyVector = TRUE)
summary <- jsonlite::read_json("summary.json", simplifyVector = TRUE)
read_result <- function(path) read.delim(path, check.names = FALSE)

comparison_labels <- function(comparison) {
  roles <- c("denominator", "numerator")
  labels <- comparison$display_labels
  if (is.null(labels)) labels <- comparison[roles]
  unlist(labels[roles])
}

pca_inspector <- function(pca, labels) {
  tags <- htmltools::tags
  svg_tag <- htmltools::tag
  coords <- read_result("pca.tsv")
  pairs <- read_result("pca-pairs.tsv")
  qc <- read_result("sample-qc.tsv")
  samples <- cohort$samples
  units <- samples$unit[match(pairs$denominator, samples$sample)]
  sample_pair <- match(coords$sample, pairs$denominator)
  missing <- is.na(sample_pair)
  sample_pair[missing] <- match(coords$sample[missing], pairs$numerator)

  x_ticks <- pretty(coords$PC1, n = 4L)
  y_ticks <- pretty(coords$PC2, n = 4L)
  x_range <- range(x_ticks)
  y_range <- range(y_ticks)
  scale <- min(421 / diff(x_range), 246 / diff(y_range))
  x <- function(value) 267 + scale * (value - mean(x_range))
  y <- function(value) 139 - scale * (value - mean(y_range))
  segment <- function(x1, y1, x2, y2, ...) {
    svg_tag("line", list(x1 = x1, y1 = y1, x2 = x2, y2 = y2, ...))
  }
  text <- function(x, y, value, ...) svg_tag("text", list(x = x, y = y, ..., value))
  grid_x <- lapply(x_ticks, function(tick) {
    htmltools::tagList(segment(x(tick), 13, x(tick), 265, class = "pca-grid"),
                       text(x(tick), 280, tick, `text-anchor` = "middle"))
  })
  grid_y <- lapply(y_ticks, function(tick) {
    htmltools::tagList(segment(52, y(tick), 486, y(tick), class = "pca-grid"),
                       text(46, y(tick) + 4, tick, `text-anchor` = "end"))
  })
  links <- lapply(seq_len(nrow(pairs)), function(i) {
    segment(x(pairs$PC1[i]), y(pairs$PC2[i]), x(pairs$after_PC1[i]), y(pairs$after_PC2[i]),
            class = "pca-link", `data-pair` = i)
  })
  points <- lapply(seq_len(nrow(coords)), function(i) {
    role <- coords$role[i]
    symbol <- if (role == "denominator") svg_tag("circle", list(r = 4.6)) else
      svg_tag("path", list(d = "M 0 -5.6 L 5 3.9 L -5 3.9 Z"))
    svg_tag("g", list(class = paste("pca-point", role), `data-pair` = sample_pair[i],
                      transform = sprintf("translate(%.2f %.2f)", x(coords$PC1[i]), y(coords$PC2[i])),
                      svg_tag("title", list(paste(coords$sample[i], labels[[role]], sep = " · "))),
                      svg_tag("circle", list(class = "pca-hit-area", r = 8)), symbol))
  })
  plot <- svg_tag("svg", list(viewBox = "0 0 500 322", role = "img", `aria-labelledby` = "geo-pca-title",
                             svg_tag("title", list(id = "geo-pca-title", "Principal component plot of selected samples")),
                             grid_x, grid_y,
                             text(267, 308, sprintf("PC1 · %.1f%%", pca$variance[1]), `text-anchor` = "middle"),
                             text(14, 139, sprintf("PC2 · %.1f%%", pca$variance[2]), `text-anchor` = "middle",
                                  transform = "rotate(-90 14 139)"),
                             links, points))
  legend <- lapply(names(labels), function(role) {
    tags$span(tags$i(class = role, `aria-hidden` = "true"), labels[[role]])
  })
  details <- lapply(seq_len(nrow(pairs)), function(i) {
    ids <- c(pairs$denominator[i], pairs$numerator[i])
    rows <- qc[match(ids, qc$sample), ]
    tags$ul(class = "pca-pair-details", `data-pair` = i, hidden = NA,
            lapply(seq_along(ids), function(j) {
              tags$li(tags$strong(labels[[j]]),
                      tags$a(href = paste0("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=", ids[j]), ids[j]),
                      tags$span(sprintf("%s counts · %s genes detected",
                                        format(rows$count_total[j], big.mark = ",", scientific = FALSE, trim = TRUE),
                                        format(rows$genes_detected[j], big.mark = ",", trim = TRUE))))
            }))
  })
  script <- r"---(
(() => {
  const root = document.getElementById("geo-pca-inspector");
  const fallback = root.closest(".pca-figure").querySelector(".pca-static");
  const select = root.querySelector("select");
  const showLinks = root.querySelector("input[type=checkbox]");
  const points = root.querySelectorAll(".pca-point");
  const links = root.querySelectorAll(".pca-link");
  const details = root.querySelectorAll(".pca-pair-details");
  function update() {
    for (const point of points) point.classList.toggle("is-selected", point.dataset.pair === select.value);
    for (const link of links) link.classList.toggle("is-selected", link.dataset.pair === select.value);
    for (const pair of details) pair.hidden = pair.dataset.pair !== select.value;
    root.classList.toggle("show-pair-links", showLinks.checked);
  }
  select.addEventListener("change", update);
  showLinks.addEventListener("change", update);
  for (const point of points) point.addEventListener("click", () => {
    select.value = point.dataset.pair;
    update();
  });
  update();
  root.hidden = false;
  fallback.hidden = true;
})();
)---"
  options <- lapply(order(units), function(i) tags$option(value = i, units[i]))
  htmltools::tagList(
    tags$div(id = "geo-pca-inspector", class = "pca-interactive", hidden = NA, plot,
             tags$div(class = "pca-legend", legend),
             tags$div(class = "pca-controls",
                      tags$label("Inspect a matched pair", tags$select(tags$option(value = "", "Choose a pair"), options)),
                      tags$label(tags$input(type = "checkbox", checked = if (isTRUE(pca$show_pair_links)) NA else NULL),
                                 "Show all pair links")),
             tags$div(`aria-live` = "polite", details)),
    tags$script(htmltools::HTML(script))
  )
}
