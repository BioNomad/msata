# RNA-seq Pre-processing ---------------------

  
## Setup ---------------------
  
### Libraries and Scripts Required ---------------------
library(tidyverse)
library(tidybulk)
library(openxlsx)
library(janitor)
library(ggpubr)
library(ggsci)
library(ggh4x)
library(scales)
library(patchwork)
library(SummarizedExperiment)
library(biomaRt)
library(GEOquery)
library(ggsci)

invisible(lapply(
  list.files(path = "./scripts/bin/",
             pattern="*.R",full.names = TRUE),
  source))



### Import Data ---------------------

# grab gene level data
rnaseq_dirs <- list.files("./data",pattern = "^GSE")
rnaseq_dirs <- rnaseq_dirs[!rnaseq_dirs %in% "GSE148450"]

counts <- lapply(rnaseq_dirs,function(dir){
  read_tsv(
    paste0("./data/",dir,"/salmon.merged.gene_counts.tsv")) |> 
    dplyr::select(-gene_name) 
}) |> 
  purrr::reduce(inner_join,by="gene_id") |> 
  column_to_rownames("gene_id")

# isolate gene feature data
gene_features <- read_tsv(
  "./data/GSE102741/salmon.merged.gene_counts.tsv") |> 
  dplyr::select(gene_id,gene_name) |> 
  as.data.frame() |> 
  (\(df){rownames(df)=df$gene_id;df})()


### In vivo Studies ---------------------


# warning: dsm not stated
wright_2017 <- getGEO("GSE102741")[[1]] |> 
  pData() |> 
  (\(df) {df$sra <- gsub(".*=","",df$relation.1); df})() |> 
  (\(df) {rownames(df) = df$sra;df})() |> 
  mutate(age=as.numeric(`age:ch1`)) |>
  mutate(diagnosis=case_when(
    grepl("ASD",`disease status:ch1`) ~ "ASD",
    grepl("control",`disease status:ch1`) ~ "TD",
  )) |> 
  mutate(race=`race:ch1`) |>
  mutate(sex=case_when(
    grepl("Female",`Sex:ch1`) ~ "female",
    grepl("Male",`Sex:ch1`) ~ "male"
  )) |> 
  mutate(tissue="dorsolateral prefrontal cortex") |> 
  mutate(gse_id="GSE102741") |> 
  mutate(study="Wright et al. 2017") |> 
  mutate(age_map=round(age,digits = 2) |> as.character()) |> 
  inner_join(
    read.xlsx("./data/GSE102741/wright_2017_sup.xlsx") |>
      mutate(age_map=Age.at.Death |> 
               round(digits = 2) |> 
               as.character()),
    by = "age_map"
  ) |> 
  mutate(pmi=PMI) |> 
  mutate(source="in vivo") |> 
  (\(df) {rownames(df) = df$sra;df})() |>
  dplyr::select(
    sra,age,diagnosis,race,sex,tissue,gse_id,study,pmi,source
  )

hughes_2022 <- getGEO("GSE140702")[[1]] |> 
  pData() |> 
  (\(df) {df$sra <- gsub(".*=","",df$relation.1); df})() |> 
  (\(df) {rownames(df) = df$sra;df})() |> 
  mutate(diagnosis=case_when(
    grepl("Full Autistic Disorder",`diagnosis:ch1`) ~ "ASD",
    grepl("Typical",`diagnosis:ch1`) ~ "TD",
    grepl("Pervasive Developmental Disorder",`diagnosis:ch1`) ~ "PDDNOS"
  )) |> 
  mutate(age=as.numeric(`subject age (ears):ch1`)) |> 
  mutate(subject_id=title) |> 
  mutate(sex=case_when(
    is.na(`Sex:ch1`) ~ `subject sex:ch1`,
    is.na(`subject sex:ch1`) ~ `Sex:ch1`
  )) |> 
  mutate(sex=case_when(
    sex == "Male" ~ "male",
    sex == "Female" ~ "female"
  )) |> 
  mutate(tissue="PBMC") |> 
  mutate(gse_id="GSE140702") |>
  mutate(study="Hughes et al. 2022") |>
  mutate(treatment=`treatment:ch1`) |> 
  mutate(dsm="DSM-IVTR") |> 
  mutate(source="in vivo") |> 
  dplyr::select(
    sra,age,diagnosis,subject_id,sex,tissue,gse_id,study,treatment,dsm,source
  )

# TODO - will need to map from extra file to get the srr-srx mapping
zhu_2022 <- getGEO("GSE178205")[[1]] |> 
  pData()|> 
  (\(df) {df$sra <- gsub(".*=","",df$relation.1); df})() |> 
  (\(df) {rownames(df) = df$sra;df})() |>
  mutate(diagnosis=`genotype:ch1`) |> 
  filter(diagnosis %in% c("TD","ASD")) |> 
  inner_join(
    read.xlsx("./data/GSE178205/zhu_2022_sup.xlsx") |> 
      mutate(title=gsub("AUT_","autism ",Sample)) |> 
      mutate(title=gsub("CTRL_","control ",title)) |> 
      mutate(sex=case_when(
        Sex == "M" ~ "male",
        Sex == "F" ~ "female"
      )) |> 
      mutate(age=as.numeric(`Age.(yrs)`)) |>
      mutate(tissue=Section) |> 
      mutate(methyltype_22q13.33 = SV.genotype) |> 
      mutate(race=`Race/Ethnicity`),
    by = "title"
  ) |> 
  mutate(gse_id="GSE178205") |>
  mutate(study="Zhu et al. 2022") |>
  inner_join(
    read.csv("./data/GSE178205/zhu_2022_extra_map.csv") |> 
      dplyr::select(Run,Sample.Name),
    by=c("geo_accession"="Sample.Name")
  ) |> 
  mutate(sra=Run) |> 
  (\(df){rownames(df) = df$sra;df})() |> 
  mutate(pmi=PMI) |> 
  mutate(source="in vivo") |> 
  dplyr::select(
    sra,age,diagnosis,sex,tissue,gse_id,study,methyltype_22q13.33,race,pmi,source
  )


brandenburg_2022 <- getGEO("GSE211154")[[1]] |> 
  pData() |> 
  mutate(sra = gsub(".*=","",`relation.1`)) |> 
  (\(df) {rownames(df) = df$sra;df})() |>
  mutate(description=paste0("s",description)) |> 
  inner_join(
    read.xlsx("./data/GSE211154/brandenburg_2022_sup.xlsx") |> 
      mutate(description=paste0("s",Case)),
    by="description"
  ) |> 
  (\(df) {rownames(df) = df$sra;df})() |> 
  mutate(diagnosis=case_when(
    grepl("autism",`condition:ch1`) ~ "ASD",
    grepl("control",`condition:ch1`) ~ "TD",
  )) |>
  mutate(tissue=`cell type:ch1`) |> 
  mutate(pmi=`PMI.(H)`) |> 
  mutate(sex=case_when(
    Sex == "M" ~ "male",
    Sex == "F" ~ "female")) |> 
  mutate(age=as.numeric(`Age.at.Death.(Y)`)) |>
  mutate(race=`Self-Reported.Ancestry`) |> 
  mutate(gse_id="GSE211154") |>
  mutate(study="Brandenburg et al. 2022") |>
  mutate(source="in vivo") |> 
  dplyr::select(
    sra,age,diagnosis,sex,tissue,gse_id,study,race,pmi,source
  )

# these are sibling controls
tomaiuolo_2023 <- getGEO("GSE212645")[[1]] |> 
  pData() |> 
  (\(df) {df$sra <- gsub(".*=","",df$relation.1); df})() |> 
  (\(df) {rownames(df) = df$sra;df})() |> 
  mutate(diagnosis=case_when(
    grepl("ASD",`genotype:ch1`) ~ "ASD",
    grepl("SIB",`genotype:ch1`) ~ "TD",
  )) |>
  mutate(tissue=`cell type:ch1`) |> 
  mutate(family=`family:ch1`) |> 
  mutate(puberty=`puberty:ch1`) |> 
  mutate(sex=case_when(
    `Sex:ch1` == "M" ~ "male",
    `Sex:ch1` == "F" ~ "female"
  )) |> 
  mutate(treatment=`treatment:ch1`) |> 
  mutate(gse_id="GSE212645") |>
  mutate(study="Tomaiuolo et al. 2023") |>
  mutate(dsm="DSM-5") |> 
  mutate(source="in vivo") |> 
  dplyr::select(
    sra,diagnosis,tissue,family,puberty,sex,treatment,gse_id,study,dsm,source
  )


aksoylu_2023 <- getGEO("GSE236761")[[1]] |> 
  pData() |> 
  (\(df) {df$sra <- gsub(".*=","",df$relation.1); df})() |> 
  (\(df) {rownames(df) = df$sra;df})() |>
  mutate(diagnosis=case_when(
    grepl("ASD",`condition:ch1`) ~ "ASD",
    grepl("Control",`condition:ch1`) ~ "TD",
  )) |> 
  mutate(rna_fraction=`fraction:ch1`) |> 
  mutate(tissue="Cortex BA19",
         tissue=ifelse(rna_fraction=="polysomal RNA",
                       paste(rna_fraction," ",tissue,sep=""),
                       tissue)) |> 
  mutate(gse_id="GSE236761") |>
  mutate(study="Aksoylu et al. 2023") |>
  mutate(source="in vivo") |> 
  mutate(sex="male") |> 
  dplyr::select(
    sra,diagnosis,rna_fraction,sex,tissue,gse_id,study,source
  ) 



### In vitro Studies ---------------------


dykxhoorn_2018 <- getGEO("GSE124308")[[1]] |> 
  pData() |> 
  (\(df) {df$sra <- gsub(".*=","",df$relation.1); df})() |> 
  (\(df) {rownames(df) = df$sra;df})() |> 
  mutate(diagnosis=case_when(
    grepl("ASD",`disease state:ch1`) ~ "ASD",
    grepl("control",`disease state:ch1`) ~ "TD",
  )) |>
  mutate(race=`ethnicity:ch1`) |> 
  mutate(sex=`gender:ch1`) |> 
  mutate(ipsc_source=`iPSc source:ch1`) |> 
  mutate(programming_method=`reprogramming method:ch1`) |> 
  mutate(tissue="iPSC-derived neurons") |>
  mutate(gse_id="GSE124308") |>
  mutate(study="Dykxhoorn et al. 2018") |>
  mutate(source="in vitro") |> 
  dplyr::select(
    sra,diagnosis,race,sex,ipsc_source,programming_method,tissue,gse_id,study,source
  )

# this study contains paired data so same lines
# over time
mariani_2015 <- getGEO("GSE61476")[[1]] |> 
  pData() |> 
  (\(df) {df$sra <- gsub(".*=","",df$relation.1); df})() |> 
  (\(df) {rownames(df) = df$sra;df})() |> 
  mutate(diagnosis=case_when(
    grepl("autism",`donor's disease state:ch1`) ~ "ASD",
    grepl("unaffected",`donor's disease state:ch1`) ~ "TD",
  )) |>
  mutate(tissue=`cell type:ch1`) |> 
  mutate(cell_line=`donor id:ch1`) |> 
  mutate(sex=`donor's gender:ch1`) |> 
  mutate(days_in_vitro=`number of days in vitro in terminal differentiation conditions:ch1`) |> 
  mutate(days_in_vitro=as.numeric(days_in_vitro)) |> 
  mutate(gse_id="GSE61476") |>
  mutate(study="Mariani et al. 2015") |>
  mutate(source="in vitro") |> 
  dplyr::select(
    sra,diagnosis,tissue,cell_line,sex,days_in_vitro,gse_id,study,source
  )


baldwin_2020 <- getGEO("GSE143155")[[1]] |> 
  pData() |> 
  (\(df) {df$sra <- gsub(".*=","",df$relation.1); df})() |> 
  (\(df) {rownames(df) = df$sra;df})() |> 
  mutate(diagnosis=case_when(
    grepl("ASD +",`condition:ch1`) ~ "ASD",
    grepl("ASD -",`condition:ch1`) ~ "TD",
  )) |>
  mutate(tissue=case_when(
    `cell type:ch1` == "neuron" ~ "induced neuron",
    `cell type:ch1` == "fibroblast" ~ "fibroblast"
  )) |>
  mutate(cell_line=`patient id:ch1`) |>
  mutate(sex=`Sex:ch1`) |> 
  mutate(treatment=`treatment:ch1`) |>
  mutate(gse_id="GSE143155") |>
  mutate(study="Baldwin et al. 2020") |>
  mutate(source="in vitro") |> 
  dplyr::select(
    sra,diagnosis,tissue,cell_line,sex,treatment,gse_id,study,source
  )

lim_2022 <- getGEO("GSE200851")[[1]] |> 
  pData() |> 
  (\(df) {df$sra <- gsub(".*=","",df$relation.1); df})() |> 
  (\(df) {rownames(df) = df$sra;df})() |> 
  mutate(diagnosis=case_when(
    grepl("15q11-13",`genotype:ch1`) ~ "ASD_15q11_13",
    grepl("16p11.2",`genotype:ch1`) ~ "ASD_16p11_2_del",
    grepl("Control",`genotype:ch1`) ~ "TD"
  )) |>
  mutate(tissue=`cell type:ch1`) |> 
  mutate(cell_line=gsub(
    "Cerebral organoid cells, | Replicate.*",
    "",
    title)) |> 
  mutate(replicate=paste0("rep",str_trim(gsub(".*Replicate|, Day.*","",title)))) |> 
  mutate(days_in_vitro=gsub(".*, Day |\\)$","",title),
         days_in_vitro=as.numeric(days_in_vitro)) |> 
  mutate(gse_id="GSE200851") |>
  mutate(study="Lim et al. 2022") |>
  # removing donors 12, 20 due to sex ambiguity
  filter(!cell_line %in% c("Donor 12","Donor 20")) |>
  # adding sex based on gene expression
  mutate(sex=case_when(
    cell_line %in% c(
      "Donor 5",
      "Donor 18",
      "Donor 22",
      "Donor 1",
      "Donor 19",
      "Donor 13",
      "Donor 21",
      "Donor 24",
      "Donor 4",
      "Donor 7",
      "Donor 23",
      "Donor 6"
    ) ~ "male",
    .default="female"
  )) |> 
  mutate(source="in vitro") |> 
  dplyr::select(
    sra,diagnosis,tissue,cell_line,sex,replicate,days_in_vitro,gse_id,study,source
  )


gries_oliveira_2021 <- getGEO("GSE142670")[[1]] |> 
  pData() |> 
  (\(df) {df$sra <- gsub(".*=","",df$relation.1); df})() |> 
  (\(df) {rownames(df) = df$sra;df})() |> 
  mutate(diagnosis=case_when(
    grepl("ASD",`disease status:ch1`) ~ "ASD",
    grepl("Control",`disease status:ch1`) ~ "TD"
  )) |>
  mutate(tissue=`cell type:ch1`) |> 
  mutate(cell_line=gsub(
    "\\..*",
    "",
    title)) |> 
  mutate(replicate=gsub(
    ".*\\.",
    "",
    title)) |> 
  mutate(days_in_vitro=gsub(".*, Day |\\)$","",title),
         days_in_vitro=as.numeric(days_in_vitro)) |> 
  mutate(gse_id="GSE142670") |>
  mutate(study="Griesi-Oliveira et al. 2021") |>
  # adding sex based on paper
  mutate(sex="male") |> 
  mutate(source="in vitro") |> 
  dplyr::select(
    sra,diagnosis,tissue,cell_line,sex,replicate,gse_id,study,source
  )


urresti_2021 <- getGEO("GSE142174")[[1]] |> 
  pData() |> 
  (\(df) {df$sra <- gsub(".*=","",df$relation.1); df})() |> 
  (\(df) {rownames(df) = df$sra;df})() |> 
  mutate(diagnosis=case_when(
    grepl("DELETION",`16p11.2 cnv:ch1`) ~ "ASD_16p11_2_del",
    grepl("DUPLICATION",`16p11.2 cnv:ch1`) ~ "ASD_16p11_2_dup",
    grepl("CONTROL",`16p11.2 cnv:ch1`) ~ "TD"
  )) |>
  mutate(tissue=`tissue:ch1`) |> 
  mutate(cell_line=gsub(
    ".*Dup_|.*Del_|.*control_|_rep.*",
    "",
    title)) |> 
  mutate(replicate=gsub(
    ".*Dup_|.*Del_|.*control_|.*_rep",
    "rep",
    title)) |> 
  mutate(days_in_vitro=case_when(
    grepl("iPSCs",`tissue:ch1`) ~ 0,
    grepl("1M cerebral organoids",`tissue:ch1`) ~ 30,
    grepl("3M cerebral organoids",`tissue:ch1`) ~ 90
    
  )) |> 
  mutate(gse_id="GSE142174") |>
  mutate(study="Urresti et al. 2021") |>
  # adding sex based on paper
  mutate(sex="male") |> 
  mutate(source="in vitro") |> 
  dplyr::select(
    sra,diagnosis,tissue,cell_line,sex,replicate,
    days_in_vitro,gse_id,study,source
  )

meta <- bind_rows(
  aksoylu_2023,
  brandenburg_2022,
  hughes_2022,
  tomaiuolo_2023,
  wright_2017,
  zhu_2022,
  dykxhoorn_2018,
  mariani_2015,
  baldwin_2020,
  lim_2022,
  gries_oliveira_2021,
  urresti_2021
) |> 
  mutate(
    diagnosis = case_when(
      study == "Hughes et al. 2022" ~ paste(diagnosis,treatment,sep="_"),
      .default = diagnosis
    )
  ) |> 
  mutate(
    # derive general tissue class for quick filtering
    general_tissue = case_when(
      tissue %in% c("peripheral blood") ~ "blood",
      tissue %in% c("Cortex BA19","Cortex BA9",
                    "cerebellar Purkinje cells",
                    "dorsolateral prefrontal cortex") ~ "brain",
      tissue %in% c("induced neuron","iPSC-derived neural progenitors",
                    "iPSC-derived neurons",
                    "iPSC-derived;mixed neuronal cells",
                    "iPSC-derived;neuron",
                    "iPSC-derived;NPC",
                    "iPSCs") ~ "neuronal cell line",
      tissue %in% c("1M cerebral organoids",
                    "3M cerebral organoids",
                    "Cerebral organoids") ~ "organoid",
      TRUE ~ tissue
    ),
    # map developmental stage for consistency with NGS
    dev_stage = case_when(
      age <= 6 ~ "Early Childhood",
      age > 6 & age <= 12 ~ "Late Childhood",
      age > 12 & age <= 20 ~ "Adolescence",
      age > 20 & age <= 40 ~ "Young Adulthood",
      age > 40 & age <= 60 ~ "Middle Adulthood",
      age > 60 & age <= 100 ~ "Late Adulthood",
      study == "Aksoylu et al. 2023" ~ "Late Childhood",
      TRUE ~ NA_character_
    ),
    # order developmental stage factor to match NGS
    dev_stage = factor(
      dev_stage,
      levels = c(
        "Neonatal",
        "Early Childhood",
        "Late Childhood",
        "Adolescence",
        "Young Adulthood",
        "Middle Adulthood",
        "Late Adulthood",
        "None"
      )
    )) |> 
  mutate(tissue = case_when(
    study == "Hughes et al. 2022" ~ "Monocytes",
    tissue == "iPSC-derived neurons" ~ "iPSC-Derived Neuron",
    tissue == "iPSC-derived neural progenitors" ~ "iPSC-Derived NPC",
    tissue == "iPSC-derived;NPC" ~ "iPSC-Derived NPC",
    tissue == "iPSC-derived;mixed neuronal cells" ~ "iPSC-Derived Neuron",
    tissue == "iPSC-derived;neuron" ~ "iPSC-Derived Neuron",
    tissue == "cerebellar Purkinje cells" ~ "Cerebellar Purkinje Cells",
    tissue == "peripheral blood" ~ "Blood",
    tissue == "dorsolateral prefrontal cortex" ~ "Dorsolateral Prefrontal Cortex",
    tissue == "induced neuron" ~ "iPSC-Derived Neuron",
    tissue == "fibroblast" ~ "Fibroblast",
    tissue == "Cerebral organoids" ~ "Cerebral Organoids",
    tissue == "1M cerebral organoids" ~ "1M Cerebral Organoids",
    tissue == "3M cerebral organoids" ~ "3M Cerebral Organoids",
    tissue == "polysomal RNA Cortex BA19" ~ "Polysomal RNA Cortex BA19",
    .default = tissue
  )) |> 
  mutate(
    tissue_group = case_when(
      # Postmortem brain (in vivo CNS)
      str_detect(str_to_lower(tissue),
                 "cortex|prefrontal|frontal cortex|temporal cortex|cerebellum|purkinje"
      ) ~ "Brain: postmortem",
      
      # Neural organoids
      str_detect(str_to_lower(tissue),
                 "organoid"
      ) ~ "Brain: organoids",
      
      # iPSC / hESC-derived neural 
      str_detect(str_to_lower(tissue),
                 "ipsc-derived|induced neuron|neural progenitor|npc|mixed neuronal"
      ) ~ "Brain: in vitro neural",
      
      # Pluripotent stem cells
      str_detect(str_to_lower(tissue),
                 "^ipscs?$|^ipsc$|hesc"
      ) ~ "Pluripotent stem cells",
      
      # Blood or immune
      
      str_detect(str_to_lower(tissue),
                 "blood|pbmc|monocytes|leukocyte|lymphocyte"
      ) ~ "Blood / immune",
      
      # Somatic cell lines
      str_detect(str_to_lower(tissue),
                 "fibroblast|lymphoblast"
      ) ~ "Somatic cell lines",
      
      # Other peripheral tissues
      str_detect(str_to_lower(tissue),
                 "colon|ileum"
      ) ~ "Digestive",
      
      TRUE ~ "Other / unknown"
    )
  )

# filter counts for only samples in meta
counts <- counts[,colnames(counts) %in% rownames(meta)]

# filter meta for only samples in counts
meta <- meta[rownames(meta) %in% colnames(counts),]

# match sample order between counts and meta
counts <- counts[,match(rownames(meta),colnames(counts))]

# match feature order between counts and feature df
gene_features <- gene_features[match(rownames(counts),rownames(gene_features)),]

# ensure sample order matches and stop if it does not
stopifnot(all(rownames(meta) == colnames(counts)))

# ensure that feature order matches and stop if it does not
stopifnot(all(rownames(gene_features) == rownames(counts)))



### Isoform Data ---------------------

# grab isoform level data
isoforms <- lapply(rnaseq_dirs,function(dir){
  read_tsv(
    paste0("./data/",dir,"/salmon.merged.transcript_counts.tsv")) |> 
    dplyr::select(-gene_id) 
}) |> 
  purrr::reduce(inner_join,by="tx") |> 
  column_to_rownames("tx")

# isolate isoform feature data
iso_features <- read_tsv(
  "./data/GSE102741/salmon.merged.transcript_counts.tsv") |> 
  dplyr::select(gene_id,tx) |> 
  as.data.frame() |> 
  left_join(
    read_tsv(
      "./data/GSE102741/salmon.merged.gene_counts.tsv") |> 
      dplyr::select(gene_id,gene_name),
    by="gene_id"
  ) |> 
  (\(df){rownames(df)=df$tx;df})() 

# filter isoforms for only samples in meta
isoforms <- isoforms[,colnames(isoforms) %in% rownames(meta)]

# filter meta for only samples in isoforms
meta <- meta[rownames(meta) %in% colnames(isoforms),]

# match sample order between isoforms and meta
isoforms <- isoforms[,match(rownames(meta),colnames(isoforms))]

# match feature order between isoforms and feature df
iso_features <- iso_features[match(rownames(isoforms),rownames(iso_features)),]

# ensure sample order matches and stop if it does not
stopifnot(all(rownames(meta) == colnames(isoforms)))

# ensure that feature order matches and stop if it does not
stopifnot(all(rownames(iso_features) == rownames(isoforms)))


### Create Summarized Experiment Object ---------------------

# create SummarizedExperiment object
gene_se <- SummarizedExperiment(
  assays = list(counts = as.matrix(counts)), 
  colData = meta, 
  rowData = gene_features)

isoform_se <- SummarizedExperiment(
  assays = list(counts = as.matrix(isoforms)), 
  colData = meta, 
  rowData = iso_features)


## Save Data ---------------------

# save the gene summarized experiment object
saveRDS(gene_se,file="./results/base_obj/gene_se.rds")

# save the isoform summarized experiment object
saveRDS(isoform_se,file="./results/base_obj/isoform_se.rds")


