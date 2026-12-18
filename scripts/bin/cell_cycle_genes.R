g1s <- c(
  "MCM2", "MCM4", "MCM5", "MCM6", "CDC6", "CDC45", "GINS2", "PRIM1",
  "POLA1", "RFC2", "RPA2", "PCNA", "FEN1", "TYMS", "RRM1", "RRM2",
  "EXO1", "DSCC1", "TIPIN", "CLSPN", "SLBP", "CCNE2", "E2F8", "NASP",
  "UHRF1", "CDCA7", "DTL", "MLF1IP", "HELLS", "ATAD2", "UBR7", "POLD3",
  "MSH2", "RAD51", "RAD51AP1", "BRIP1", "BLM", "USP1", "CASP8AP2",
  "CHAF1B", "WDR76", "UNG", "GMNN"
)

g2m <- c(
  "CDK1", "CCNB2", "CDC25C", "AURKB", "AURKA", "BUB1", "TTK", "NEK2",
  "TOP2A", "KIF11", "KIF2C", "KIF20B", "KIF23", "GTSE1", "G2E3",
  "GAS2L3", "CDCA3", "ECT2", "HJURP", "CBX5"
)

mitotic <- c(
  "NDC80", "NUF2", "CENPA", "CENPE", "CENPF", "SMC4", "NCAPD2", "TACC3",
  "TPX2", "NUSAP1", "PSRC1", "CKAP2", "CKAP2L", "CKAP5", "TUBB4B",
  "DLGAP5", "HMMR", "RANGAP1", "ANLN", "LBR", "TMPO"
)

mitotic_exit <- c(
  "CDC20", "UBE2C", "BIRC5", "CKS1B", "CKS2", "CDCA2", "CDCA8",
  "HN1", "FAM64A", "ANP32E", "MKI67"
)

chromatin_architectural <- c("CTCF", "HMGB2")

cell_cycle_modules <- list(
  g1s                  = g1s,
  g2m                  = g2m,
  mitotic              = mitotic,
  mitotic_exit         = mitotic_exit,
  chromatin_architectural = chromatin_architectural
)