tt <- vroom::vroom("/Users/chris/Downloads/feature_counts_tsv/feature_counts.tsv")

# correlated
brathering::plot2(tt[,c(9,10)])


Sys.setenv(
  PATH = paste(
    "/Users/chris/miniconda3/bin",
    Sys.getenv("PATH"),
    sep = .Platform$path.sep
  )
)

getwd()

ids <- unique(na.omit(as.character(tt$Geneid)))
ids <- sub("\\.[0-9]+$", "", ids)  # Remove version suffixes

idssplit <- brathering::split_chunks(ids, size = 1000)
names(idssplit) <- 1:79
parallel::mclapply(names(idssplit)[9:79], function(x) {
  system2(
    "gget",
    args = c("info", shQuote(idssplit[[x]]), "-u", "-n", "--csv"),
    stdout = paste0("gget_genes", x, ".csv")
  )
}, mc.cores = 12)

# failed indices - zero size - repeat
ff <- list.files("/Users/chris/Documents/R_packages/scexpr",
           "gget",
           full.names = T)
rep <- which(file.info(ff)$size == 0)

parallel::mclapply(names(idssplit)[rep], function(x) {
  system2(
    "gget",
    args = c("info", shQuote(idssplit[[x]]), "-u", "-n", "--csv"),
    stdout = paste0("gget_genes", x, ".csv")
  )
}, mc.cores = 12)
