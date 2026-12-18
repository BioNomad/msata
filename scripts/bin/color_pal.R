# Discrete Colour palettes ------------------------

modality_cols <- c(
  "Bulk RNA-seq"    = "#994853",
  #"Isoform RNA-seq" = "#F28E2B",
  "Microarray"      = "#19a59d",
  "snRNA-seq"       = "#574143")|> 
  scales::alpha(.5)

diag_cols <- c("ASD" = "#E15759", 
               "TD" = "#5399b0",
               "PDDNOS" = "#783c3f",
               "NonTD"="#754972",
               "Other"="grey90",
               "Mother"="#5f67b8") |>
  scales::alpha(.5)

blood_diag_cols <- c(
  "ASD" = "#E15759", 
  "TD" = "#5399b0",
  "ASDMO" = "#CEA0B5FF", 
  "TDMO" ="#2E92A2FF"
) |>
  scales::alpha(.5)

sex_cols  <- c("Male" = "#22374a", 
               "Female" = "#c195ba",
               "Not reported" = "grey90")

tissue_cols <- c(
  "Brain: in vitro neural"="#61BEA4FF",
  "Brain: organoids"="#B6E7E0FF", 
  "Blood / immune" ="#AA3F5DFF",
  "Digestive"="#DAA5ACFF", 
  "Brain: postmortem (snRNA-seq)"="#445c4a", 
  "Brain: postmortem"="#2E92A2FF",
  "Pluripotent stem cells"="#FFB651FF",
  "Somatic cell lines"="#D85A44FF"
) 

dev_cols <- c(
  "Late Adulthood"="#2B1419", 
  "Middle Adulthood" = "#73545A",
  "Young Adulthood"="#C399A2FF", 
  "Adolescence"= "#E3CACFFF",
  "Late Childhood"="#41507BFF", 
  "Early Childhood"="#7D87B2FF", 
  "Neonatal"="#C2CAE3FF",
  "in vitro"="#ABCCBEFF",
  "Not reported"="grey90") 

blood_dev_cols <- c(
  "Adolescence"= "#E3CACFFF",
  "Late Childhood"="#41507BFF", 
  "Early Childhood"="#7D87B2FF", 
  "Neonatal"="#C2CAE3FF",
  "Third Trimester"="#453d47",
  "Second Trimester"="#af9cb5",
  "First Trimester"="#cfb8d6"
)

level_cols <- c(
  "GENE"="#C2697FFF",
  "ISOFORM"="#FDDFA4FF",
  "DTU"="#B4B9E0FF"
)

blood_cell_cols <- c(
  "#22374a",
  "#d3e6e3",
  "#b5cae2",
  "#c08521",
  "#bca5ae",
  "#31837b",
  "#783c3f",
  "#009bf9",
  "#495886",
  "#C2697FFF"
)
# Might Be Useful ------------

c("#C2697FFF",
  "#FDDFA4FF", 
  "#B4B9E0FF", 
  "#513965FF", 
  "#201B43FF", 
  "#2C3778FF")

c(
  "#33645FFF",
  "#9D1B1FFF",
  "#CEA0B5FF", 
  "#F6F5F1FF",
  "#7B7987FF",
  "#1D2731FF")

c("#A8CDECFF", 
  "#F6955EFF", 
  "#682C37FF",
  "#9B6981FF",
  "#7887A4FF",
  "#A89F8EFF")

c("#F6B6C2FF",
  "#A6A0F2FF",
  "#FBE7B8FF",
  "#6DEDDDFF",
  "#3E6992FF",
  "#FCD47CFF")


c("#B8396BFF",
  "#FFD1D7FF", 
  "#FFF5CCFF", 
  "#76BAE0FF", 
  "#B28F81FF", 
  "#54483EFF")

c("#E3C1CBFF",
  "#AD5A6BFF", 
  "#C993A2FF", 
  "#365C83FF", 
  "#384351FF", 
  "#4D8F8BFF", 
  "#CDD6ADFF")

c("#FBE697FF", 
  "#F3AE6DFF", 
  "#516888FF", 
  "#C9DACAFF", 
  "#14232AFF", 
  "#557780FF", 
  "#1F304AFF", 
  "#802729FF")
