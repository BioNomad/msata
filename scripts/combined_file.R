# Microarray Pre-processing ------------------

  
## Libraries and Scripts Required -------------
library(tidyverse)
library(openxlsx)
library(janitor)
library(ggpubr)
library(patchwork)
library(UpSetR)
library(SummarizedExperiment)
library(clusterProfiler)
library(biomaRt)
library(factoextra)
library(sva)
library(GEOquery)
library(org.Hs.eg.db)

invisible(lapply(
  list.files(path = "./scripts/bin/",
             pattern="*.R",full.names = TRUE),
  source))


## Load Transcriptomic Data -------------

### Blood Studies ---------------------

# kong et al. 2012
kong_2012 <- getGEO("GSE18123")
kong_2012_1 <- kong_2012$`GSE18123-GPL570_series_matrix.txt.gz`
kong_2012_2 <- kong_2012$`GSE18123-GPL6244_series_matrix.txt.gz`
rm(kong_2012)

# mordaunt et al. 2019
mordaunt_2019 <- getGEO("GSE123302")
mordaunt_2019 <- mordaunt_2019$GSE123302_series_matrix.txt.gz

# walker et al. 2016
walker_2016 <- getGEO("GSE87847")  
walker_2016 <- walker_2016$GSE87847_series_matrix.txt.gz

# gregg et al. 2008
gregg_2008 <- getGEO("GSE6575")
gregg_2008 <- gregg_2008$GSE6575_series_matrix.txt.gz

# zhu et al. 2021
zhu_2021 <- getGEO("GSE148450")
zhu_2021 <- zhu_2021$GSE148450_series_matrix.txt.gz


### Leukocyte Studies -------------------


# luo et al. 2012
luo_2012 <- getGEO("GSE37772")
luo_2012 <- luo_2012$GSE37772_series_matrix.txt.gz

# pramparo et al. 2015
pramparo_2015 <- getGEO("GSE42133")
pramparo_2015 <- pramparo_2015$GSE42133_series_matrix.txt.gz

# alter et al. 2011
alter_2011 <- getGEO("GSE25507")
alter_2011 <- alter_2011$GSE25507_series_matrix.txt.gz

# gazestani et al. 2019
gazestani_2019 <- getGEO("GSE111175")
gazestani_2019 <- gazestani_2019$GSE111175_series_matrix.txt.gz

# hu et al. 2009
hu_2009_tmp <- getGEO("GSE15402")
hu_2009_tmp <- hu_2009_tmp$GSE15402_series_matrix.txt.gz

fixed_hu_2009_fdata <- read_tsv("./data/GPL3427.annot",skip = 27) |>
  head(-1) 


# fixing hu 2009 due to corrupted probe names
hu_2009 <- ExpressionSet(
  assayData = exprs(hu_2009_tmp) |>
    (\(mat){rownames(mat)=NULL;
    rownames(mat)=fixed_hu_2009_fdata$ID;
    mat})(),
  phenoData = AnnotatedDataFrame(pData(hu_2009_tmp)),
  featureData = AnnotatedDataFrame(fixed_hu_2009_fdata |> 
                                     (\(df){rownames(df)=df$ID;df})())
)


# kuwano et al. 2011
kuwano_2011 <- getGEO("GSE26415")
kuwano_2011 <- kuwano_2011$GSE26415_series_matrix.txt.gz


### Misc. Studies --------------


# liu et al. 2017
liu_2017 <- getGEO("GSE65106")
liu_2017 <- liu_2017$GSE65106_series_matrix.txt.gz

# kuan 2012 - expression data not available
# kuan_2012 <- getGEO("GSE43076")
# kuan_2012 <- kuan_2012$`GSE43076-GPL6480_series_matrix.txt.gz`

# voineagu 2011
voineagu_2011 <- getGEO("GSE28521")
voineagu_2011 <- voineagu_2011$GSE28521_series_matrix.txt.gz


## Meta Data Processing --------------

### Blood -----------------
kong_2012_1_meta <- pData(kong_2012_1) %>% 
  dplyr::select(title,geo_accession,`age at blood drawing (months):ch1`,
                `diagnosis:ch1`,`gender:ch1`,`genetic testing:ch1`,
                `medications/vitamin names:ch1`,`race:ch1`,`hours (minutes since last caloric intake):ch1`) %>% 
  `colnames<-`(c(
    "title","geo_accession","age",
    "diagnosis_tmp","sex","genetic testing",
    "medications","race","hours since last caloric intake"
  )) %>% 
  mutate(age=as.numeric(age)/12) %>% 
  mutate(diagnosis_fine=case_when(
    diagnosis_tmp=="ASPERGER'S DISORDER" ~ "ASPD",
    diagnosis_tmp=="AUTISM" ~ "ASD",
    diagnosis_tmp=="PDD-NOS" ~ "PDDNOS",
    diagnosis_tmp=="CONTROL" ~ "TD"
  )) %>% 
  mutate(diagnosis=case_when(
    diagnosis_fine=="ASPD" ~ "ASD",
    diagnosis_fine=="ASD" ~ "ASD",
    diagnosis_fine=="PDDNOS" ~ "ASD",
    diagnosis_fine=="TD" ~ "TD"
  )) %>% 
  dplyr::select(-diagnosis_tmp) %>% 
  mutate(tissue="blood") %>% 
  mutate(batch="kong_2012_1") %>% 
  mutate(study="Kong et al. 2012 Cohort 1") |> 
  mutate(source="in vivo")

kong_2012_2_meta <- pData(kong_2012_2) %>% 
  dplyr::select(title,geo_accession,`age at blood drawing (months):ch1`,
                `diagnosis:ch1`,`gender:ch1`,`genetic testing:ch1`,
                `medications/vitamin names:ch1`,`race:ch1`,`hours (minutes since last caloric intake):ch1`) %>% 
  `colnames<-`(c(
    "title","geo_accession","age",
    "diagnosis_tmp","sex","genetic testing",
    "medications","race","hours since last caloric intake"
  )) %>% 
  mutate(age=as.numeric(age)/12) %>% 
  mutate(diagnosis_fine=case_when(
    diagnosis_tmp=="ASPERGER'S DISORDER" ~ "ASPD",
    diagnosis_tmp=="AUTISM" ~ "ASD",
    diagnosis_tmp=="PDD-NOS" ~ "PDDNOS",
    diagnosis_tmp=="CONTROL" ~ "TD"
  )) %>% 
  mutate(diagnosis=case_when(
    diagnosis_fine=="ASPD" ~ "ASD",
    diagnosis_fine=="ASD" ~ "ASD",
    diagnosis_fine=="PDDNOS" ~ "ASD",
    diagnosis_fine=="TD" ~ "TD"
  )) %>% 
  dplyr::select(-diagnosis_tmp) %>% 
  mutate(tissue="blood") %>% 
  mutate(batch="kong_2012_2")%>% 
  mutate(study="Kong et al. 2012 Cohort 2") |> 
  mutate(source="in vivo")

mordaunt_2019_meta <- pData(mordaunt_2019) %>% 
  dplyr::select(title,geo_accession,
                `diagnosis:ch1`,`Sex:ch1`,
                `array batch:ch1`,`study:ch1`) %>% 
  `colnames<-`(c(
    "title","geo_accession","diagnosis","sex","batch","sub_batch"
  )) %>% 
  mutate(diagnosis=gsub("Non-TD","NonTD",diagnosis)) %>% 
  mutate(batch="mordaunt_2019")%>% 
  mutate(tissue="cord blood") %>% 
  mutate(study="Mordaunt et al. 2019") |> 
  mutate(source="in vivo")


walker_2016_meta <- pData(walker_2016) %>% 
  dplyr::select(title,geo_accession,`sample type:ch1`,`Sex:ch1`,source_name_ch1 ) %>% 
  `colnames<-`(c(
    "title","geo_accession","diagnosis_tmp","sex","tissue"
  )) %>% 
  mutate(tissue=gsub("whole blood","blood",tissue)) %>% 
  mutate(diagnosis=case_when(
    diagnosis_tmp=="Autism Spectrum Disorder" ~ "ASD",
    diagnosis_tmp=="typically developing" ~ "TD"
  )) %>% 
  dplyr::select(-diagnosis_tmp) %>% 
  mutate(batch="walker_2016")%>% 
  mutate(study="Walker et al. 2016") |> 
  mutate(source="in vivo")


gregg_2008_meta <- pData(gregg_2008) %>% 
  dplyr::select(title,geo_accession,characteristics_ch1) %>% 
  mutate(sex=case_when(
    grepl(", Female",characteristics_ch1) ~ "female",
    grepl(", Male",characteristics_ch1) ~ "male"
  )) %>% 
  mutate(diagnosis_fine=case_when(
    grepl("Autism no regression",characteristics_ch1) ~ "ASD No-Reg",
    grepl("Autism with regression",characteristics_ch1) ~ "ASD Reg",
    grepl("mental retardation or developmental delay",characteristics_ch1) ~ "NonTD",
    grepl("General population",characteristics_ch1) ~ "TD"
  )) %>% 
  mutate(diagnosis=case_when(
    grepl("Autism no regression",characteristics_ch1) ~ "ASD",
    grepl("Autism with regression",characteristics_ch1) ~ "ASD",
    grepl("mental retardation or developmental delay",characteristics_ch1) ~ "NonTD",
    grepl("General population",characteristics_ch1) ~ "TD"
  )) %>% 
  dplyr::select(-characteristics_ch1) %>% 
  mutate(tissue="blood") %>% 
  mutate(batch="gregg_2008")%>% 
  mutate(study="Gregg et al. 2008") |> 
  mutate(source="in vivo")


zhu_2021_meta <- pData(zhu_2021) %>% 
  inner_join(.,
             inner_join(data.frame(
               cel_file_name= list.files(
                 path = "./data/GSE148450/"
                 ,pattern = ".CEL")
             ) %>%
               # create a file name id column
               mutate(file_id=sapply(cel_file_name,function(x){
                 gsub("-HuGene.*|GSM......._","",x)
               })) %>%
               # create a column for GEO ID
               mutate(geo_accession=as.character(sapply(cel_file_name,function(x){
                 strsplit(x,"_|-")[[1]][1]
               }))),
             readxl::read_excel(
               ".s/data/GSE148450/Supplementary_Table_1_Sample_variables.xlsx",
               skip = 1,
               sheet = "Table 2") %>%
               # create a file name id column
               mutate(file_id=sapply(CEL_FileName,function(x){
                 gsub("-HuGene.*|GSM......._","",x)
               })),
             by="file_id"),
             by="geo_accession") %>%
  mutate(trimester=cut(x = .$Gestational_age_maternal_blood_draw,
                       breaks = c(
                         0,
                         90,
                         180,
                         max(.$Gestational_age_maternal_blood_draw)),
                       labels = c(
                         "First Trimester",
                         "Second Trimester",
                         "Third Trimester"))) %>% 
  dplyr::select(title,geo_accession,`diagnosis:ch1`,`Sex:ch1`,trimester,Batch) %>% 
  `colnames<-`(c(
    "title","geo_accession","diagnosis","sex","trimester","Batch"
  )) %>% 
  mutate(sex=case_when(
    sex=="M" ~ "male",
    sex=="F" ~ "female"
  )) %>% 
  mutate(diagnosis=case_when(
    diagnosis == "ASD" ~ "ASDMO",
    diagnosis == "TD" ~ "TDMO",
    diagnosis == "NonTD" ~ "NonTDMO"
  )) %>% 
  mutate(batch=paste(trimester,Batch)) %>% 
  mutate(tissue="maternal blood") %>% 
  mutate(study="Zhu et al. 2021") %>% 
  `rownames<-`(.$geo_accession) |> 
  mutate(source="in vivo")




### Leukocyte ----------------------

# luo et al. 2012
luo_2012_meta <- pData(luo_2012) %>% 
  dplyr::select(title,geo_accession,`gender:ch1`,`age:ch1`,`cell line:ch1`,`batch:ch1`,`autism trait:ch1`) %>% 
  `colnames<-`(c(
    "title","geo_accession","sex","age","tissue","batch","diagnosis_tmp"
  )) %>% 
  mutate(diagnosis=case_when(
    diagnosis_tmp=="Autism" ~ "ASD",
    diagnosis_tmp=="Control" ~ "TD"
  )) %>%
  mutate(age=as.numeric(age)) %>% 
  dplyr::select(-diagnosis_tmp) %>% 
  mutate(batch=paste("luo_2012",batch))%>% 
  mutate(study="Luo et al. 2012") |> 
  mutate(source= "in vitro")


# pramparo et al. 2015
pramparo_2015_meta <- pData(pramparo_2015) %>% 
  dplyr::select(title,geo_accession,`gender:ch1`,`dx (diagnosis):ch1`,`cell type:ch1`) %>% 
  `colnames<-`(c(
    "title","geo_accession","sex","diagnosis_tmp","tissue"
  )) %>% 
  mutate(diagnosis=case_when(
    diagnosis_tmp=="ASD" ~ "ASD",
    diagnosis_tmp=="Control" ~ "TD"
  )) %>% 
  dplyr::select(-diagnosis_tmp) %>% 
  mutate(batch="pramparo_2015")%>% 
  mutate(study="Pramparo et al. 2015") |> 
  mutate(source= "in vivo")

# alter et al. 2011
alter_2011_meta <- pData(alter_2011) %>% 
  dplyr::select(title,geo_accession,`subject age:ch1`,`paternal age:ch1`,`maternal age:ch1`,
                `group:ch1`,`scan batch:ch1`,source_name_ch1) %>% 
  `colnames<-`(c(
    "title","geo_accession","age","paternal_age","maternal_age",
    "diagnosis_tmp","batch","tissue"
  )) %>% 
  mutate(diagnosis=case_when(
    diagnosis_tmp=="autism" ~ "ASD",
    diagnosis_tmp=="control" ~ "TD"
  )) %>% 
  mutate(age=as.numeric(age)) %>% 
  mutate(sex="male") %>% 
  dplyr::select(-diagnosis_tmp) %>% 
  mutate(batch=paste("alter_2011",batch))%>% 
  mutate(study="Alter et al. 2011") |> 
  mutate(source= "in vivo")



# gazestani et al. 2019
gazestani_2019_meta <- pData(gazestani_2019) %>% 
  dplyr::select(title,geo_accession,`diagnosis:ch1`,`gender:ch1`,`cell type:ch1`,
                `age (months):ch1`,`ados_coso:ch1`) %>% 
  `colnames<-`(c(
    "title","geo_accession","diagnosis_tmp","sex","tissue",
    "age","ados_coso"
  )) %>% 
  mutate(age=as.numeric(age)/12) %>% 
  mutate(sex=case_when(
    sex=="M"~"male"
  )) %>% 
  mutate(diagnosis_fine=case_when(
    diagnosis_tmp=="ASD" ~ "ASD",
    diagnosis_tmp=="TD" ~ "TD",
    diagnosis_tmp=="AutFeat" ~ "NonTD",
    diagnosis_tmp=="PDDNOS" ~ "PDDNOS",
    diagnosis_tmp=="PreemieNoDelay" ~ "TD",
    diagnosis_tmp=="LD" ~ "NonTD"
  )) %>% 
  mutate(diagnosis=case_when(
    diagnosis_tmp=="ASD" ~ "ASD",
    diagnosis_tmp=="TD" ~ "TD",
    diagnosis_tmp=="AutFeat" ~ "NonTD",
    diagnosis_tmp=="PDDNOS" ~ "ASD",
    diagnosis_tmp=="PreemieNoDelay" ~ "TD",
    diagnosis_tmp=="LD" ~ "NonTD"
  )) %>% 
  dplyr::select(-diagnosis_tmp) %>% 
  mutate(batch="gazestani_2019")%>% 
  mutate(study="Gazestani et al. 2019") |> 
  mutate(source= "in vivo")

# hu et al. 2009
hu_2009_meta <- pData(hu_2009) %>% 
  dplyr::select(title,geo_accession,source_name_ch1) %>% 
  mutate(diagnosis_fine=case_when(
    source_name_ch1 == "LCL derived from autistic – mild" ~ "ASPD",
    source_name_ch1 == "LCL derived from autistic – savant" ~ "ASPDS",
    source_name_ch1 == "LCL derived from autistic – severe language impaired" ~ "ASD",
    source_name_ch1 == "LCL derived from nonautistic control" ~ "TD"
  )) %>% 
  mutate(diagnosis=case_when(
    source_name_ch1 == "LCL derived from autistic – mild" ~ "ASD",
    source_name_ch1 == "LCL derived from autistic – savant" ~ "ASD",
    source_name_ch1 == "LCL derived from autistic – severe language impaired" ~ "ASD",
    source_name_ch1 == "LCL derived from nonautistic control" ~ "TD"
  ))  %>% 
  dplyr::select(-source_name_ch1) %>% 
  mutate(tissue="lymphoblastoid cell line") %>% 
  mutate(batch="hu_2009")%>% 
  mutate(study="Hu et al. 2009") |> 
  mutate(source="in vitro")


# kuwano et al. 2011
kuwano_2011_meta <- pData(kuwano_2011) %>% 
  dplyr::select(title,geo_accession,`sample type:ch1`) %>% 
  left_join(.,
            read.xlsx("./data/kuwano_2011_sup.xlsx") %>% 
              dplyr::select(Full_ID,Age,Gender) %>% 
              `colnames<-`(c("Full_ID","age","sex")),
            by=c("title"="Full_ID")) %>% 
  mutate(diagnosis=case_when(
    `sample type:ch1`=="ASD"~"ASD",
    `sample type:ch1`=="control"~"TD",
    `sample type:ch1`=="control (ctrlMO)"~"TDMO",
    `sample type:ch1`=="healthy women who had children with ASD (asdMO)"~"ASDMO"
  )) %>% 
  mutate(sex=case_when(
    sex=="F"~"female",
    sex=="M"~"male"
  )) %>% 
  dplyr::select(-`sample type:ch1`) %>% 
  mutate(tissue="leukocyte") %>% 
  mutate(batch="kuwano_2011")%>% 
  mutate(study="Kuwano et al. 2011") %>% 
  `rownames<-`(.$geo_accession) |> 
  mutate(source="in vivo")


### Misc. Studies --------------------


# liu et al. 2017
liu_2017_meta <- pData(liu_2017) |> 
  dplyr::select(
    title,
    geo_accession,
    `disease type:ch1`,
    `donor sex:ch1`,
    `donor age:ch1`,
    `cell type:ch1`,
    `batch:ch1`
  ) %>%
  `colnames<-`(c(
    "title", "geo_accession", "diagnosis_tmp", "sex", "age", "tissue", "batch"
  )) %>%
  mutate(
    diagnosis = case_when(
      diagnosis_tmp %in% c("ASD", "Autism", "Autistic") ~ "ASD",
      diagnosis_tmp %in% c("Normal", "Control", "TD") ~ "TD",
      TRUE ~ diagnosis_tmp
    ),
    sex = tolower(sex),
    age = suppressWarnings(as.numeric(age)),
    tissue = ifelse(is.na(tissue), "fibroblast", tissue),
    batch = paste0("liu_2017_", batch),
    gse_id = "GSE65106",
    study = "Liu et al. 2017",
    source = "in vitro"
  ) %>%
  dplyr::select(
    geo_accession, title, diagnosis,
    sex, age, tissue, gse_id, study,
    batch, source
  ) %>%
  `rownames<-`(.$geo_accession)

# kuan 2012 - expression data not available


# voineagu 2011
voineagu_2011_meta <- pData(voineagu_2011) %>%
  dplyr::select(
    title,
    geo_accession,
    `disease status:ch1`,
    `tissue (brain region):ch1`
  ) %>%
  `colnames<-`(c(
    "title", "geo_accession", "diagnosis_tmp", "tissue"
  )) %>%
  # merge with supplemental metadata here
  mutate(
    diagnosis = case_when(
      diagnosis_tmp %in% c("autism", "ASD") ~ "ASD",
      diagnosis_tmp %in% c("control", "TD") ~ "TD",
      TRUE ~ diagnosis_tmp
    ),
    batch = "voineagu_2011",
    gse_id = "GSE28521",
    study = "Voineagu et al. 2011",
    source = "in vivo",
    mapping_col=gsub("C_|A_|_T|_F|_C","",title)
  ) |> 
  left_join(
    readxl::read_excel("./data/voineagu_2011_sup.xlsx"),
    by=c("mapping_col"="brain_bank_id")
  ) |> 
  mutate(sex=case_when(
    sex=="M"~ "male",
    sex=="F"~"female"
  ),
  age=as.numeric(age),
  pmi=as.numeric(pmi)) |> 
  dplyr::select(
    geo_accession, title, diagnosis,
    sex, age,pmi, tissue, gse_id, study,
    batch, source
  ) %>%
  `rownames<-`(.$geo_accession)


### Combine Meta Data --------------------

meta <- dplyr::bind_rows(
  alter_2011_meta,
  gazestani_2019_meta,
  gregg_2008_meta,
  hu_2009_meta,
  kong_2012_1_meta,
  kong_2012_2_meta,
  kuwano_2011_meta,
  luo_2012_meta,
  mordaunt_2019_meta,
  pramparo_2015_meta,
  walker_2016_meta,
  zhu_2021_meta,
  liu_2017_meta,
  voineagu_2011_meta
) %>%
  # harmonize column names to match NGS convention
  dplyr::rename(
    sra = geo_accession,                 # GEO accession 
    age = age,                           # numeric age (years)
    diagnosis = diagnosis,               # ASD, TD, etc.
    sex = sex,                           # male / female
    tissue = tissue,                     # tissue type
    gse_id = study,                      # GEO study accession
    study = study,                       # human-readable study name
    batch = batch                        # technical or platform batch
  ) %>%
  mutate(
    # if age missing or not numeric, set NA
    age = suppressWarnings(as.numeric(age)),
    
    # map developmental stage for consistency with NGS
    dev_stage = case_when(
      age <= 6 ~ "Early Childhood",
      age > 6 & age <= 12 ~ "Late Childhood",
      age > 12 & age <= 20 ~ "Adolescence",
      age > 20 & age <= 40 ~ "Young Adulthood",
      age > 40 & age <= 60 ~ "Middle Adulthood",
      age > 60 & age <= 100 ~ "Late Adulthood",
      study == "Zhu et al. 2021" ~ "Young Adulthood",
      study == "Mordaunt et al. 2019" ~ "Neonatal",
      study == "Pramparo et al. 2015" ~ "Early Childhood",
      study == "Gregg et al. 2008" ~ "Early Childhood",
      TRUE ~ NA_character_
    ),
    
    # derive general tissue class for quick filtering
    general_tissue = case_when(
      tissue %in% c("blood", "maternal blood", "cord blood") ~ "blood",
      tissue %in% c("Cerebellum" ,"Frontal cortex", "Temporal cortex") ~ "brain",
      tissue %in% c("colon", "terminal ileum") ~ "digestive",
      TRUE ~ tissue
    )
  ) %>%
  mutate(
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
    )
  ) |> 
  # change the word controls to TD
  mutate(diagnosis=gsub(
    "controls|WT","TD",
    diagnosis)) |> 
  mutate(
    tissue = case_when(
      tissue == "lymphoblast cell lines (LCLs)" ~ "Lymphoblast Cell Line",
      tissue == "leukocyte" ~ "Leukocyte",
      tissue == "blood" ~ "Blood",
      tissue == "lymphocytes" ~ "Lymphocytes",
      tissue == "cord blood" ~ "Cord Blood",
      tissue == "colon" ~ "Colon",
      tissue == "terminal ileum" ~ "Terminal Ileum",
      tissue == "maternal blood" ~ "Maternal Blood",
      tissue == "Frontal cortex" ~ "Frontal Cortex",
      tissue == "Temporal cortex" ~ "Temporal Cortex",
      tissue == "iPSC-derived NPC" ~ "iPSC-Derived NPC",
      tissue == "iPSC-derived neuron" ~ "iPSC-Derived Neuron",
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
                 "blood|pbmc|leukocyte|lymphocyte"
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



## Expression Data Processing --------------------

alter_2011_exp <- aggregate_geo(
  geo=alter_2011,
  id_col = "ID",
  symbol_col = "Gene Symbol",
  pattern_rm_after = "///")

gazestani_2019_exp <- aggregate_geo(
  geo=gazestani_2019,
  id_col = "ID",
  symbol_col = "Symbol",
  pattern_rm_after = "///")

gregg_2008_exp <- aggregate_geo(
  geo=gregg_2008,
  id_col = "ID",
  symbol_col = "Gene Symbol",
  pattern_rm_after = "///")

hu_2009_exp <- aggregate_geo(
  geo=hu_2009,
  id_col = "ID",
  symbol_col = "Gene symbol",
  pattern_rm_after = "///")

kong_2012_1_exp <- aggregate_geo(
  geo=kong_2012_1,
  id_col = "ID",
  symbol_col = "Gene Symbol",
  pattern_rm_after = "///")

kong_2012_2_exp <- aggregate_geo(
  geo=kong_2012_2,
  id_col = "ID",
  symbol_col = "gene_assignment",
  pattern_second_between = "//")

kuwano_2011_exp <- aggregate_geo(
  geo=kuwano_2011,
  id_col = "ID",
  symbol_col = "GENE_SYMBOL")

luo_2012_exp <- aggregate_geo(
  geo=luo_2012,
  id_col = "ID",
  symbol_col = "Symbol")

mordaunt_2019_exp <- aggregate_geo(
  geo=mordaunt_2019,
  id_col = "ID",
  symbol_col = "SYMBOL",
  column_to_map = "GB_ACC",
  fromType = "REFSEQ" )

pramparo_2015_exp <- aggregate_geo(
  geo=pramparo_2015,
  id_col = "ID",
  symbol_col = "Symbol")

walker_2016_exp <- aggregate_geo(
  geo=walker_2016,
  id_col = "ID",
  symbol_col = "ORF")

zhu_2021_exp <- aggregate_geo(
  geo=zhu_2021,
  id_col = "ID",
  symbol_col = "SPOT_ID")

liu_2017_exp <- aggregate_geo(
  geo=liu_2017,
  id_col = "ID",
  symbol_col = "gene_assignment",
  pattern_second_between = "//"
)

voineagu_2011_exp <- aggregate_geo(
  geo=voineagu_2011,
  id_col = "ID",
  symbol_col = "ILMN_Gene"
)

feature_list <- lapply( 
  list(
    "alter_2011"      = alter_2011_exp,
    "gazestani_2019"  = gazestani_2019_exp,
    "gregg_2008"      = gregg_2008_exp,
    "hu_2009"         = hu_2009_exp,
    "kong_2012_1"     = kong_2012_1_exp,
    "kong_2012_2"     = kong_2012_2_exp,
    "kuwano_2011"     = kuwano_2011_exp,
    "luo_2012"        = luo_2012_exp,
    "mordaunt_2019"   = mordaunt_2019_exp,
    "pramparo_2015"   = pramparo_2015_exp,
    "walker_2016"     = walker_2016_exp,
    "zhu_2021"        = zhu_2021_exp,
    "liu_2017"        = liu_2017_exp,
    "voineagu_2011"   = voineagu_2011_exp
  ),
  function(geo) {
    rownames(geo)
  }
)


### Combined Expression Data --------------------

combined_exp <- list(
  "alter_2011"      = alter_2011_exp      |> t() |> as.data.frame(),
  "gazestani_2019"  = gazestani_2019_exp  |> t() |> as.data.frame(),
  "gregg_2008"      = gregg_2008_exp      |> t() |> as.data.frame(),
  "hu_2009"         = hu_2009_exp |> t() |> as.data.frame(),
  "kong_2012_1"     = kong_2012_1_exp     |> t() |> as.data.frame(),
  "kong_2012_2"     = kong_2012_2_exp     |> t() |> as.data.frame(),
  "kuwano_2011"     = kuwano_2011_exp     |> t() |> as.data.frame(),
  "luo_2012"        = luo_2012_exp        |> t() |> as.data.frame(),
  "mordaunt_2019"   = mordaunt_2019_exp   |> t() |> as.data.frame(),
  "pramparo_2015"   = pramparo_2015_exp   |> t() |> as.data.frame(),
  "walker_2016"     = walker_2016_exp     |> t() |> as.data.frame(),
  "zhu_2021"        = zhu_2021_exp        |> t() |> as.data.frame(),
  "liu_2017"        = liu_2017_exp        |> t() |> as.data.frame(),
  "voineagu_2011"   = voineagu_2011_exp   |> t() |> as.data.frame()
) |> 
  bind_rows() |> 
  t() |> 
  as.data.frame()

exp <- combined_exp |> 
  mutate_all(as.numeric)

# cleaning up miss-mapped gene names in study provided feature data
bad_features <- c('V1','1-Dec','1-Mar','10-Mar','11-Mar','15E1.2',"2'-PDE",'2-Mar','3-Mar','4-Mar','5-Mar','6-Mar','7-Mar','7A5','8-Mar','9-Mar')

exp <- exp[!rownames(exp) %in% bad_features,]


### Map Feature Data --------------------
# # this appraoch seems to constantly be broken:
# mart <- useMart("ENSEMBL_MART_ENSEMBL")
# mart <- useDataset("hsapiens_gene_ensembl", mart)
# 
# fdata <- data.frame(
#   gene_name=unique(rownames(exp))
# ) |> 
#   left_join(
#     (getBM(
#       mart = mart,
#       attributes = c(
#         "hgnc_symbol",
#         "gene_biotype",
#         "chromosome_name",
#         "band",
#         "description"
#       ),
#       filter = "hgnc_symbol",
#       values = unique(rownames(exp)),
#       uniqueRows = TRUE
#     ) |> 
#       filter(!grepl("^H|^G",chromosome_name)) |> 
#       mutate(factor=gene_biotype,
#              factor=factor(factor,levels=c(
#                'protein_coding','lncRNA','transcribed_unprocessed_pseudogene',
#                'transcribed_processed_pseudogene',
#                'transcribed_unitary_pseudogene','unprocessed_pseudogene',
#                'processed_pseudogene','unitary_pseudogene','TEC','IG_C_gene',
#                'IG_D_gene','IG_V_gene','IG_V_pseudogene','IG_J_gene','miRNA',
#                'misc_RNA','snRNA','ribozyme','scaRNA','snoRNA','TR_C_gene',
#                'TR_V_gene','TR_V_pseudogene','translated_processed_pseudogene',
#                'IG_C_pseudogene','Mt_rRNA','Mt_tRNA','rRNA_pseudogene','rRNA',
#                'TR_J_gene','vault_RNA'
#              ))) |> 
#       group_by(hgnc_symbol) |>
#       arrange(factor) |> 
#       slice_head(n = 1)),
#     by=c("gene_name"="hgnc_symbol"))
# 
# rownames(fdata) <- fdata$gene_name

fdata <- data.frame(gene_name = unique(rownames(exp))) |>
  left_join(
    AnnotationDbi::select(
      org.Hs.eg.db,
      keys = unique(rownames(exp)),
      keytype = "SYMBOL",
      columns = c("GENETYPE", "CHR", "MAP", "GENENAME")
    ) |>
      dplyr::distinct(SYMBOL, .keep_all = TRUE) |>
      dplyr::rename(gene_biotype = GENETYPE,
                    chromosome_name = CHR,
                    band = MAP,
                    description = GENENAME),
    by = c("gene_name" = "SYMBOL")
  )

rownames(fdata) <- fdata$gene_name

## Create Summarized Experiment Object -------------------


# filter exp for only samples in meta
exp <- exp[,colnames(exp) %in% rownames(meta)]

# filter meta for only samples in exp
meta <- meta[rownames(meta) %in% colnames(exp),]

# match sample order between exp and meta
exp <- exp[,match(rownames(meta),colnames(exp))]

# match feature order between exp and feature df
fdata <- fdata[match(rownames(exp),rownames(fdata)),]

# ensure sample order matches and stop if it does not
stopifnot(all(rownames(meta) == colnames(exp)))

# ensure that feature order matches and stop if it does not
stopifnot(all(rownames(fdata) == rownames(exp)))

microarray_se <- SummarizedExperiment(
  assays = list(exp=exp),
  colData = meta,
  rowData = fdata
)


## Save Data ----------------

saveRDS(microarray_se,file="./results/base_obj/microarray_se.rds")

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


# Single-Nuclei Preprocessing -----------------
  
## Setup -----------------
  
### Libraries and Scripts Required -----------------

library(tidyverse)
library(tidybulk)
library(openxlsx)
library(janitor)
library(ggpubr)
library(ggridges)
library(ggsci)
library(ggh4x)
library(scales)
library(patchwork)
library(SummarizedExperiment)
library(biomaRt)
library(GEOquery)
library(ggsci)
library(furrr)

invisible(lapply(
  list.files(path = "./scripts/bin/",
             pattern="*.R",full.names = TRUE),
  source))


### Import Data -----------------

pb_counts_pm_v_2019 <- readRDS("./results/pm_pb_data/pb_counts_pm_v_2019_f.rds")

pb_counts_pm_w_2024 <- readRDS("./results/pm_pb_data/pb_counts_pm_w_2024_f.rds")

pb_counts_bo_j_2023 <- readRDS("./results/pm_pb_data/pb_counts_bo_j_2023_f.rds")

# Load Supplement
pm_v_2019_sup <- readRDS("./results/pm_pb_data/pm_v_2019_sup.rds")

pm_w_2024_sup <- readRDS("./results/pm_pb_data/pm_w_2024_sup.rds")


### Convert To SE -----------------

pb_counts_pm_v_2019_meta <- data.frame(
  sample=pb_counts_pm_v_2019 |> colnames()
) |> 
  separate(sample,
           into = c("cell_type","region","patient","diagnosis"),
           sep = "_",
           remove = F) |> 
  left_join(pm_v_2019_sup |> 
              mutate(patient=as.character(patient)),
            by="patient") |> 
  mutate(age=as.numeric(age),
         pmi=as.numeric(pmi),
         study="Velmeshev et al. 2019",
         diagnosis=case_when(
           diagnosis=="Control" ~ "TD",
           .default = diagnosis
         )) |> 
  (\(df){
    rownames(df)=df$sample
    df
  })() 

pb_counts_pm_w_2024_meta <- data.frame(
  sample=pb_counts_pm_w_2024 |> colnames()
) |> 
  separate(sample,
           into = c("cell_type","region","patient","diagnosis"),
           sep = "_",
           remove = F) |> 
  mutate(region=gsub("\\/","_",region),
         region=case_when(
           region == "BA4_6" ~ "PMC/pMC",
           region == "BA9" ~ "PFC",
           .default = region)) |> 
  left_join(pm_w_2024_sup,
            by="patient") |> 
  mutate(age=as.numeric(age),
         pmi=as.numeric(pmi),
         study="Wamsley et al. 2024",
         diagnosis=case_when(
           diagnosis=="CTL" ~ "TD",
           .default = diagnosis
         )) |> 
  (\(df){
    rownames(df)=df$sample
    df
  })() 

pb_counts_bo_j_2023_meta <- data.frame(
  sample=pb_counts_bo_j_2023 |> colnames()
) |> 
  separate(sample,
           into = c("cell_type","day","patient","diagnosis"),
           sep = "_",
           remove = F) |> 
  mutate(region="Organoid") |>
  mutate(study="Jourdon et al. 2023",
         diagnosis=case_when(
           diagnosis=="Control" ~ "TD",
           .default = diagnosis
         )) |> 
  (\(df){
    rownames(df)=df$sample
    df
  })()

# ensure sample order matches and stop if it does not
# Velmeshev 2019
stopifnot(all(rownames(pb_counts_pm_v_2019_meta) == colnames(pb_counts_pm_v_2019)))

# Wamsely 2024
stopifnot(all(rownames(pb_counts_pm_w_2024_meta) == colnames(pb_counts_pm_w_2024)))

# Jourdan 2023
stopifnot(all(rownames(pb_counts_bo_j_2023_meta) == colnames(pb_counts_bo_j_2023)))

# Create SE objects
pm_v_2019_se <- SummarizedExperiment(
  assays = list(counts=pb_counts_pm_v_2019),
  colData = pb_counts_pm_v_2019_meta
)

pm_w_2024_se <- SummarizedExperiment(
  assays = list(counts=pb_counts_pm_w_2024),
  colData = pb_counts_pm_w_2024_meta
)

# Remove sample from BA44_45 given low representation 
pm_w_2024_se <- pm_w_2024_se[,pm_w_2024_se$region != "BA44_45"]

bo_j_2023_se <- SummarizedExperiment(
  assays = list(counts=pb_counts_bo_j_2023),
  colData = pb_counts_bo_j_2023_meta
)


## Save Data -----------------

# save the se objects
saveRDS(bo_j_2023_se,file="./results/base_obj/bo_j_2023_se.rds")
saveRDS(pm_v_2019_se,file="./results/base_obj/pm_v_2019_se.rds")
saveRDS(pm_w_2024_se,file="./results/base_obj/pm_w_2024_se.rds")
# Quality Control ---------------------

## Load Libraries -----------------------

library(tidyverse)
library(tidybulk)
library(openxlsx)
library(ggpubr)
library(ggsci)
library(ggh4x)
library(ggnewscale)
library(scales)
library(patchwork)
library(SummarizedExperiment)
library(matrixStats)

invisible(lapply(
  list.files(
    path = "./scripts/bin/",
    pattern = "*.R", full.names = TRUE
  ),
  source
))



## Import Data ------------
gene_se       <- readRDS("./results/base_obj/gene_se.rds")
isoform_se    <- readRDS("./results/base_obj/isoform_se.rds")
microarray_se <- readRDS("./results/base_obj/microarray_se.rds")


## Gene-Level QC ------------------
qc_gene_df <- qc_basic_metrics(gene_se, level = "gene") |>
  left_join(
    pivot_sample(gene_se) |> dplyr::select(-starts_with("PC")),
    by = ".sample"
  ) |>
  left_join(
    qc_pca_mahalanobis(
      mat         = assay(gene_se),
      top_n_genes = 10000,
      n_pc        = 5
    ),
    by = ".sample"
  ) |>
  left_join(qc_sex_markers(gene_se), by = ".sample") |>
  mutate(
    detected_prop = detected / nrow(assay(gene_se)),
    mito_flag     = mito_pct > median(mito_pct, na.rm = TRUE) + 5 * mad(mito_pct, na.rm = TRUE),
    ribo_flag     = ribo_pct > median(ribo_pct, na.rm = TRUE) + 5 * mad(ribo_pct, na.rm = TRUE),
    lib_flag      = lib_size < 1e5,
    any_flag      = mito_flag | ribo_flag | lib_flag | replace_na(outlier, FALSE)
  )

gene_se <- update_coldata(gene_se, qc_gene_df)



## Microarray QC ----------------------
qc_micro_df <- qc_microarray(microarray_se)
microarray_se <- update_coldata(microarray_se, qc_micro_df)



## Isoform-Level QC -------------------------
gene_qc_cols <- setdiff(colnames(qc_gene_df), colnames(pivot_sample(isoform_se)))
gene_qc_cols <- gene_qc_cols[!grepl("^PC", gene_qc_cols)]

qc_isoform_df <- qc_isoform(isoform_se, gene_se) |>
  left_join(
    qc_gene_df |> dplyr::select(.sample, all_of(gene_qc_cols)),
    by = ".sample"
  )

isoform_se <- update_coldata(isoform_se, qc_isoform_df)

## Update Metadata -------------------------------

gene_se$dev_stage <- dplyr::case_when(
  
  # Griesi-Oliveira et al. 2021
  gene_se$study == "Griesi-Oliveira et al. 2021" &
    gene_se$tissue == "iPSC-Derived NPC" ~ "1 Month",      
  gene_se$study == "Griesi-Oliveira et al. 2021" &
    gene_se$tissue == "iPSC-Derived Neuron" ~ "2 Months",     
  
  # Urresti et al. 2021
  gene_se$study == "Urresti et al. 2021" &
    gene_se$tissue %in% c("iPSCs", "Pluripotent stem cells") ~ "0 Months",
  gene_se$study == "Urresti et al. 2021" &
    gene_se$tissue == "1M Cerebral Organoids" ~ "1 Month",
  gene_se$study == "Urresti et al. 2021" &
    gene_se$tissue == "3M Cerebral Organoids" ~ "3 Months",
  
  
  # Default: keep existing real stage
  .default = gene_se$dev_stage
)

gene_se$dev_stage <- factor(
  gene_se$dev_stage,
  levels=c(
    "0 Months",
    "1 Month",
    "2 Months",
    "3 Months",
    "Neonatal","Early Childhood","Late Childhood",
    "Adolescence","Young Adulthood","Middle Adulthood","Late Adulthood","None"
  )
)


microarray_se$dev_stage <- dplyr::case_when(
  # Liu et al. 2017
  microarray_se$study == "Liu et al. 2017" &
    microarray_se$tissue %in% c("iPSC", "Pluripotent stem cells") ~ "0 Months",
  microarray_se$study == "Liu et al. 2017" &
    microarray_se$tissue == "iPSC-Derived NPC" ~ "1 Month",
  microarray_se$study == "Liu et al. 2017" &
    microarray_se$tissue == "iPSC-Derived Neuron" ~ "2 Months",
  
  # Default: keep existing real stage
  .default = microarray_se$dev_stage
)

microarray_se$dev_stage <- factor(
  microarray_se$dev_stage,
  levels=c(
    "0 Months",
    "1 Month",
    "2 Months",
    "3 Months",
    "Neonatal","Early Childhood","Late Childhood",
    "Adolescence","Young Adulthood","Middle Adulthood","Late Adulthood","None"
  )
)

## Filter Outliers ------------
message("Number of Gene SE Outliers: ",
        nrow(gene_se |> 
               pivot_sample() |> 
               filter(any_flag)))

message("Number of Isoform SE Outliers: ",
        nrow(isoform_se |> 
               pivot_sample() |> 
               filter(any_flag)))

gene_se <- gene_se[,gene_se$any_flag != TRUE]
isoform_se <- isoform_se[,isoform_se$any_flag != TRUE]

# Save Data -------------------
saveRDS(gene_se,       file = "./results/qc/gene_se.rds")
saveRDS(isoform_se,    file = "./results/qc/isoform_se.rds")
saveRDS(microarray_se, file = "./results/qc/microarray_se.rds")
# Load Libraries -------------------
library(tidyverse)
library(tidybulk)
library(patchwork)
library(SummarizedExperiment)

invisible(lapply(
  list.files(path = "./scripts/bin/",
             pattern="*.R",full.names = TRUE),
  source))

### Import Data ------------------
gene_se <- readRDS("./results/qc/gene_se.rds")
isoform_se <- readRDS("./results/qc/isoform_se.rds")
microarray_se <- readRDS("./results/qc/microarray_se.rds")

pm_v_2019_se <- readRDS("./results/base_obj/pm_v_2019_se.rds")
pm_w_2024_se <- readRDS("./results/base_obj/pm_w_2024_se.rds")
bo_j_2023_se <- readRDS("./results/base_obj/bo_j_2023_se.rds")


# adjusted objects
child_se_adjusted  <- readRDS("./results/blood_dev/child_se_adjusted.rds")
mother_se_adjusted <- readRDS("./results/blood_dev/mother_se_adjusted.rds")

# Harmonise sex labels ------------------------─
harmonise_sex <- function(x) {
  dplyr::case_when(
    tolower(x) %in% c("male", "m", "xy")  ~ "Male",
    tolower(x) %in% c("female", "f", "xx") ~ "Female",
    TRUE                                    ~ "Not reported"
  )
}

# Harmonize Diagnosis --------------------
harmonise_diagnosis <- function(x) {
  dplyr::case_when(
    x == "TD"                                          ~ "TD",
    x %in% c("ASD", "ASD_LPS", "ASD_LTA", "ASD_NT",
             "ASD_15q11_13", "ASD_16p11_2_del",
             "ASD_16p11_2_dup")                       ~ "ASD",
    x %in% c("PDDNOS_LPS", "PDDNOS_LTA", "PDDNOS_NT") ~ "PDDNOS",
    x %in% c("NonTD", "NonTDMO")                      ~ "NonTD",
    x %in% c("ASDMO", "TDMO")                         ~ "Mother",
    TRUE                                               ~ "Other"
  )
}

#  Build a unified sample table --------

# Bulk RNA-seq (gene-level)
bulk_df <- gene_se |>
  tidybulk::pivot_sample() |>
  dplyr::select(.sample, tissue_group, diagnosis, sex, age,dev_stage) |>
  dplyr::mutate(
    modality    = "Bulk RNA-seq",
    sex_label   = harmonise_sex(sex),
    tissue_group = tissue_group,
    diagnosis = harmonise_diagnosis(diagnosis)
  )

# Isoform RNA-seq — same samples as bulk, add modality label only
# iso_df <- isoform_se |>
#   tidybulk::pivot_sample() |>
#   dplyr::select(.sample, tissue_group, diagnosis, sex, age) |>
#   dplyr::mutate(
#     modality  = "Isoform RNA-seq",
#     sex_label = harmonise_sex(sex),
#     diagnosis = harmonise_diagnosis(diagnosis)
#     
#   )

# Microarray
arr_df <- microarray_se |>
  tidybulk::pivot_sample() |>
  dplyr::select(.sample, tissue_group, diagnosis, sex, age,dev_stage) |>
  dplyr::mutate(
    modality  = "Microarray",
    sex_label = harmonise_sex(sex),
    diagnosis = harmonise_diagnosis(diagnosis)
    
  )

# snRNA-seq — deduplicate to unique patient per study/region
snrna_df <- list(
  pm_v_2019_se |>
    tidybulk::pivot_sample() |>
    dplyr::distinct(patient, study, .keep_all = TRUE) |>
    dplyr::mutate(tissue_group = "Brain: postmortem (snRNA-seq)"),
  pm_w_2024_se |>
    tidybulk::pivot_sample() |>
    dplyr::distinct(patient, study, .keep_all = TRUE) |>
    dplyr::mutate(tissue_group = "Brain: postmortem (snRNA-seq)")
) |>
  dplyr::bind_rows() |>
  dplyr::select(.sample, tissue_group, diagnosis, sex, age) |>
  dplyr::mutate(
    modality  = "snRNA-seq",
    sex_label = harmonise_sex(sex),
    diagnosis = harmonise_diagnosis(diagnosis)
  )|> 
  mutate(
    # map developmental stage for consistency with NGS
    dev_stage = case_when(
      age <= 6 ~ "Early Childhood",
      age > 6 & age <= 12 ~ "Late Childhood",
      age > 12 & age <= 20 ~ "Adolescence",
      age > 20 & age <= 40 ~ "Young Adulthood",
      age > 40 & age <= 60 ~ "Middle Adulthood",
      age > 60 & age <= 100 ~ "Late Adulthood"
    ),
    dev_stage = ifelse(is.na(dev_stage),"Not reported",dev_stage)
  )


combined_df <- dplyr::bind_rows(
  bulk_df, 
  #iso_df,
  arr_df,
  snrna_df) |>
  dplyr::mutate(
    modality    = factor(
      modality, 
      levels = c(
        "Bulk RNA-seq",
        #"Isoform RNA-seq", 
        "Microarray", 
        "snRNA-seq")),
    sex_label   = factor(
      sex_label, 
      levels = c("Male", "Female", "Not reported")),
    diagnosis   = diagnosis,
    dev_stage = ifelse(is.na(dev_stage),"Not reported",dev_stage),
    dev_stage = case_when(tissue_group %in% c(
      "Brain: in vitro neural" ,"Somatic cell lines","Brain: organoids","Pluripotent stem cells"
    ) ~ "in vitro",
    .default = dev_stage)
  ) 


p_sex       <- make_donut(combined_df, "sex_label",          sex_cols,       "Sex")
p_diagnosis <- make_donut(combined_df, "diagnosis",    diag_cols, "Diagnosis")
p_tissue    <- make_donut(combined_df, "tissue_group", tissue_cols |> scales::alpha(.5),    "Tissue")
p_dev    <- make_donut(combined_df, "dev_stage", dev_cols,    "Developmental Stage")

p_mode    <- make_donut(combined_df, "modality", modality_cols,    "Modality")

# for figure 2:
make_donut_highlight(combined_df |> 
                       mutate(is_rna = ifelse(
                         modality == "Bulk RNA-seq",
                         "Bulk RNA-seq",
                         "Other Modalities"
                       )), 
                     fill_var="is_rna", 
                     fill_vals=c(
                       "#99485380",
                       "grey30"
                     ), 
                     title="Modality",
                     highlight="Bulk RNA-seq",
                     explode = 0.5)+
  theme(legend.position = "bottom",
        legend.title.position = "top",
        legend.direction = "vertical")

# for figure 3:
make_donut_highlight(combined_df |> 
                       mutate(in_vitro=ifelse(
                         tissue_group %in% c(
                           "Brain: in vitro neural",
                           "Pluripotent stem cells",
                           "Brain: organoids"
                         ), "In Vitro", "Other Tissues"
                       )), 
                     fill_var="in_vitro", 
                     fill_vals=c(
                       "#80B0E0FF","grey30"
                     ),  
                     title="Model Type",
                     highlight="In Vitro",
                     explode = 0.5)+
  theme(legend.position = "bottom",
        legend.direction = "vertical")

# for figure 4:
make_donut_highlight(combined_df |> 
                       mutate(blood=ifelse(
                         (.sample %in% c(
                           colnames(child_se_adjusted),
                           colnames(mother_se_adjusted)
                         )),
                         "Blood",
                         "Other Tissues"
                         )), 
                     fill_var="blood", 
                     fill_vals=c(
                       "#802729FF","grey30"
                     ),  
                     title=NULL,
                     highlight="Blood",
                     explode = 0.5)+
  theme(legend.position = "bottom",
        legend.direction = "vertical")

# for figure 5:
make_donut_highlight(combined_df |> 
                       mutate(snrnaseq=ifelse(
                         tissue_group %in% c( "Brain: postmortem (snRNA-seq)"),
                         "Brain: postmortem (snRNA-seq)",
                         "Other Tissues"
                       )), 
                     fill_var= "snrnaseq", 
                     fill_vals=c(
                       "#8080A8FF","grey30"
                     ),  
                     title=NULL,
                     highlight= "Brain: postmortem (snRNA-seq)",
                     explode = 0.5)+
  theme(legend.position = "bottom",
        legend.direction = "vertical")

p_sex / p_diagnosis / p_tissue / p_dev / p_mode

# PFC image -------------
library(ggseg)
pfc_regions <- c(
  "superior frontal",
  "rostral middle frontal",
  "caudal middle frontal",
  "pars opercularis",
  "pars triangularis",
  "pars orbitalis",
  "lateral orbitofrontal",
  "frontal pole"
)

ggplot() +
  geom_brain(
    atlas = dk(),
    data = tibble::tibble(region = pfc_regions, pfc = TRUE),
    hemi = "left",
    view = "lateral",
    aes(fill = pfc)
  ) +
  scale_fill_manual(values = c("TRUE" = "#8080A8FF"), na.value = "grey95") +
  theme_void() +
  theme(legend.position = "none")+
  labs(
    #title="Velmeshev et al. 2019",
    title="Wamsley et al. 2024"
  )

# Isoforms by tissue --------
pivot_sample(isoform_se) |> 
  ggplot(aes(
    x=fct_reorder(tissue_group,isoform_per_gene,.fun = median),
    y=isoform_per_gene,
    fill=tissue_group))+
  geom_boxplot()+
  theme_custom()+
  guides(fill="none")+
  scale_fill_manual(values = tissue_cols)+
  labs(x="",y="No. of Isoforms Per Gene")+
  ggpubr::rotate_x_text(angle=60)

# Isoforms Per Sex -----------

pivot_sample(isoform_se) |> 
  mutate(sex=harmonise_sex(sex)) |> 
  ggplot(aes(
    y=fct_reorder(sex,isoform_per_gene,.fun = median),
    x=isoform_per_gene,
    fill=sex))+
  geom_boxplot()+
  theme_custom()+
  guides(fill="none")+
  scale_fill_manual(values = sex_cols|> scales::alpha(.7))+
  labs(y="",
       x="No. of Isoforms Per Gene")+
  ggpubr::rotate_x_text(angle=60)+
  facet_grid(tissue_group~.,
             space="free",
             scales="free")+
  theme(strip.text.y = element_text(angle = 0))

# Isoforms Per Dev Stage ------------
pivot_sample(isoform_se) |> 
  mutate(sex=harmonise_sex(sex),diagnosis=harmonise_diagnosis(diagnosis)) |> 
  filter(!is.na(dev_stage)) |> 
  ggplot(aes(
    y=fct_reorder(dev_stage,isoform_per_gene,.fun = median),
    x=isoform_per_gene,
    fill=dev_stage))+
  geom_boxplot()+
  theme_custom()+
  guides(fill="none")+
  scale_fill_manual(values = dev_cols |> scales::alpha(.7))+
  labs(y="",
       x="No. of Isoforms Per Gene")+
  ggpubr::rotate_x_text(angle=60)+
  facet_grid(tissue_group~.,
             space="free",
             scales="free")+
  theme(strip.text.y = element_text(angle = 0))

# Isforms Per Diagnosis ---------------
pivot_sample(isoform_se) |> 
  mutate(sex=harmonise_sex(sex),diagnosis=harmonise_diagnosis(diagnosis)) |> 
  ggplot(aes(
    y=fct_reorder(diagnosis,isoform_per_gene,.fun = median),
    x=isoform_per_gene,
    fill=diagnosis))+
  geom_boxplot()+
  theme_custom()+
  guides(fill="none")+
  scale_fill_manual(values = diag_cols |> scales::alpha(.7))+
  labs(y="",
       x="No. of Isoforms Per Gene")+
  ggpubr::rotate_x_text(angle=60)+
  facet_grid(tissue_group~.,
             space="free",
             scales="free")+
  theme(strip.text.y = element_text(angle = 0))


# Genes by tissue --------
pivot_sample(isoform_se) |> 
  #mutate(gene_detected=log2(gene_detected+1)) |> 
  ggplot(aes(
    x=fct_reorder(tissue_group,gene_detected,.fun = median),
    y=gene_detected,
    fill=tissue_group))+
  geom_boxplot()+
  theme_custom()+
  guides(fill="none")+
  scale_fill_manual(values = tissue_cols)+
  labs(x="",y="No. of Genes Detected")+
  ggpubr::rotate_x_text(angle=60)

# Genes Per Sex -----------

pivot_sample(isoform_se) |> 
  mutate(sex=harmonise_sex(sex)) |> 
  ggplot(aes(
    y=fct_reorder(sex,gene_detected,.fun = median),
    x=gene_detected,
    fill=sex))+
  geom_boxplot()+
  theme_custom()+
  guides(fill="none")+
  scale_fill_manual(values = sex_cols|> scales::alpha(.7))+
  labs(y="",
       x="No. of Genes Detected")+
  ggpubr::rotate_x_text(angle=60)+
  facet_grid(tissue_group~.,
             space="free",
             scales="free")+
  theme(strip.text.y = element_text(angle = 0))

# Genes Per Dev Stage ------------
pivot_sample(isoform_se) |> 
  mutate(sex=harmonise_sex(sex),diagnosis=harmonise_diagnosis(diagnosis)) |> 
  filter(!is.na(dev_stage)) |> 
  ggplot(aes(
    y=fct_reorder(dev_stage,gene_detected,.fun = median),
    x=gene_detected,
    fill=dev_stage))+
  geom_boxplot()+
  theme_custom()+
  guides(fill="none")+
  scale_fill_manual(values = dev_cols |> scales::alpha(.7))+
  labs(y="",
       x="No. of Genes Detected")+
  ggpubr::rotate_x_text(angle=60)+
  facet_grid(tissue_group~.,
             space="free",
             scales="free")+
  theme(strip.text.y = element_text(angle = 0))

# Genes Per Diagnosis ---------------
pivot_sample(isoform_se) |> 
  mutate(sex=harmonise_sex(sex),diagnosis=harmonise_diagnosis(diagnosis)) |> 
  ggplot(aes(
    y=fct_reorder(diagnosis,gene_detected,.fun = median),
    x=gene_detected,
    fill=diagnosis))+
  geom_boxplot()+
  theme_custom()+
  guides(fill="none")+
  scale_fill_manual(values = diag_cols |> scales::alpha(.7))+
  labs(y="",
       x="No. of Genes Detected")+
  ggpubr::rotate_x_text(angle=60)+
  facet_grid(tissue_group~.,
             space="free",
             scales="free")+
  theme(strip.text.y = element_text(angle = 0))

# Gene x Isoforms ---------------
pivot_sample(isoform_se) |> 
  mutate(sex=harmonise_sex(sex),diagnosis=harmonise_diagnosis(diagnosis)) |> 
  ggplot(aes(
    y=isoform_detected,
    x=gene_detected,
    color=isoform_detected*gene_detected))+
  geom_point()+
  theme_custom()+
  #guides(fill="none")+ 
  viridis::scale_color_viridis(discrete = F, option = "magma")+
  labs(y="No. of Isoforms Detected",
       x="No. of Genes Detected",
       color="No. of Genes * Isoforms Detected")+
  ggpubr::rotate_x_text(angle=60)+
  geom_abline(intercept = 0, slope = 1, color = "grey25", linetype = "dashed")+
  theme(strip.text.y = element_text(angle = 0))

pivot_sample(isoform_se) |> 
  mutate(sex=harmonise_sex(sex),diagnosis=harmonise_diagnosis(diagnosis)) |> 
  ggplot(aes(
    y=isoform_detected,
    x=gene_detected,
    color=tissue_group))+
  geom_point()+
  theme_custom()+
  #guides(fill="none")+ 
  #viridis::scale_color_viridis(discrete = F, option = "magma")+
  scale_color_manual(values=tissue_cols)+
  labs(y="No. of Isoforms Detected",
       x="No. of Genes Detected",
       color="")+
  ggpubr::rotate_x_text(angle=60)+
  geom_abline(intercept = 0, slope = 1, color = "grey25", linetype = "dashed")+
  theme(strip.text.y = element_text(angle = 0))

# Gene Coverage ---------------

as.data.frame(
  list(Microarray = (microarray_se |> 
    (\(se){
      se <- se[na.omit(assay(se)) |> rownames(),]
      assay(se,"exp_nonneg") <- assay(se,"exp")+abs(assay(se) |> min(na.rm = T))
      assay(se,"log") <- log2(assay(se,"exp_nonneg")+1)
      se
    })() |> nrow()),
  "Bulk RNA-seq"= (gene_se |> nrow())
))


data.frame(
  modality=c("Microarray","Bulk RNA-seq","snRNA-seq"),
  n=c(
    (microarray_se |> 
       (\(se){
         se <- se[na.omit(assay(se)) |> rownames(),]
         assay(se,"exp_nonneg") <- assay(se,"exp")+abs(assay(se) |> min(na.rm = T))
         assay(se,"log") <- log2(assay(se,"exp_nonneg")+1)
         se
       })() |> nrow()),
    (gene_se |> nrow()),
    (Reduce(intersect,
            list(
              rownames(bo_j_2023_se),
              rownames(pm_v_2019_se),
              rownames(pm_w_2024_se)
            )) |> length())
  )
) |> 
  ggplot(aes(
    x=n,
    y=reorder(modality,n),
    fill=modality
  ))+
  geom_col()+
  theme_custom()+
  scale_fill_manual(values=modality_cols |> scales::alpha(.7))+
  guides(fill="none")+
  labs(
    x="No. of Genes",
    y="",
    fill="Modality"
  )


library(ComplexUpset)

gene_overlap <- list(
  "Microarray"=(microarray_se |> 
                  (\(se){
                    se <- se[na.omit(assay(se)) |> rownames(),]
                    assay(se,"exp_nonneg") <- assay(se,"exp")+abs(assay(se) |> min(na.rm = T))
                    assay(se,"log") <- log2(assay(se,"exp_nonneg")+1)
                    se
                  })() |> rowData() |> as.data.frame() |> pull(gene_name)),
  "Bulk RNA-seq"=(gene_se |> rowData() |> as.data.frame() |> pull(gene_name)),
  "snRNA-seq"=Reduce(intersect,
                     list(
                       rownames(bo_j_2023_se),
                       rownames(pm_v_2019_se),
                       rownames(pm_w_2024_se)
                     )) ) |>
  UpSetR::fromList() |>
  as.data.frame()

ComplexUpset::upset(data = gene_overlap,intersect = names(gene_overlap),
                    name = "",
                    width_ratio = 0.4,
                    min_size = 1,)

# PCA of Omics Datasets --------

gene_se |> 
  (\(se){
    assay(se,"log") <- log2(assay(se,"counts")+1)
    se
  })() |>
  reduce_dimensions(top = 1000,method = "pca",.abundance=log) |>
  pivot_sample() |> 
  ggplot(aes(
    x=PC1,
    y=PC2,
    color=tissue_group
  ))+
  geom_point()+
  theme_custom()+
  scale_color_manual(values = tissue_cols |> scales::alpha(.7))+
  labs(
    color=""
  )

microarray_se |> 
  (\(se){
    se <- se[na.omit(assay(se)) |> rownames(),]
    assay(se,"exp_nonneg") <- assay(se,"exp")+abs(assay(se) |> min(na.rm = T))
    assay(se,"log") <- log2(assay(se,"exp_nonneg")+1)
    se
  })() |> 
  reduce_dimensions(top = 1000,method = "pca",.abundance=log) |>
  pivot_sample() |> 
  ggplot(aes(
    x=PC1,
    y=PC2,
    color=tissue_group
  ))+
  geom_point()+
  theme_custom()+
  scale_color_manual(values = tissue_cols)+
  labs(
    color=""
  )

# PCA By Study --------------

# Old: Barplots -----------
combined_df |>
  dplyr::count(tissue_group, modality) |>
  group_by(tissue_group) |> 
  mutate(sum=sum(n)) |> 
  ungroup() |> 
  ggplot(aes(x = n,
             y = reorder(tissue_group, sum),
             fill = modality)) +
  geom_col(position = "stack") +
  scale_fill_manual(values = modality_cols) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(
    x    = "No. of samples",
    y    = NULL,
    fill = "Modality",
    title = "Samples per tissue group"
  ) +
  theme_custom() +
  theme(legend.position = "right")


combined_df |>
  dplyr::count(tissue_group, sex_label) |>
  group_by(tissue_group) |> 
  mutate(sum=sum(n)) |> 
  ungroup() |> 
  ggplot(aes(x = n,
             y = reorder(tissue_group, sum),
             fill = sex_label)) +
  geom_col(position = "stack") +
  scale_fill_manual(values = sex_cols) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(
    x    = "No. of samples",
    y    = NULL,
    fill = "Sex",
    title = "Samples per tissue group"
  ) +
  theme_custom() +
  theme(legend.position = "right")


combined_df |>
  dplyr::count(tissue_group, diagnosis) |>
  group_by(tissue_group) |> 
  mutate(sum=sum(n)) |> 
  ungroup() |> 
  ggplot(aes(x = n,
             y = reorder(tissue_group, sum),
             fill = diagnosis)) +
  geom_col(position = "stack") +
  scale_fill_manual(values = diag_cols) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(
    x    = "No. of samples",
    y    = NULL,
    fill = "Diagnosis",
    title = "Samples per tissue group"
  ) +
  theme_custom() +
  theme(legend.position = "right")

# GWAS Expression Preprocessing -----------------

## Setup -----------------

### Libraries and Scripts Required -----------------
library(tidyverse)
library(tidybulk)
library(SummarizedExperiment)
library(furrr)
library(factoextra)


invisible(lapply(
  list.files(path = "./scripts/bin/",
             pattern="*.R",full.names = TRUE),
  source))

### Import Data -----------------
gene_se       <- readRDS("./results/qc/gene_se.rds")
isoform_se    <- readRDS("./results/qc/isoform_se.rds")
microarray_se <- readRDS("./results/qc/microarray_se.rds")

# SFARI
sfari <- read.csv("./results/sfari/SFARI-Gene_genes_07-12-2026release_08-06-2026export.csv")
sfari_genes <- sfari$gene.symbol |> unique()


# Msigdbr
msig <- msigdbr::msigdbr(species = "human",collection = "C5")

## GWAS Genes -----------------
gwas_genes <- get_gwas("autism") |>
  pull(MAPPED_GENE) |>
  unique()

## Picking k Clusters ----------------

fviz_nbclust(
  gene_se[rowData(gene_se)$gene_name %in% sfari_genes, ] |>
    pivot_se() |>
    group_by(tissue, gene_name) |>
    summarise(
      med_exp = median(log2(counts + 1), na.rm = TRUE),
      .groups = "drop"
    ) |>
    group_by(gene_name) |>
    mutate(z = scale(med_exp)[, 1]) |>
    ungroup() |>
    filter(!is.na(z)) |>
    dplyr::select(tissue, gene_name, z) |>
    tidyr::pivot_wider(
      names_from = gene_name,
      values_from = z
    ) |>
    tibble::column_to_rownames("tissue") |>
    as.matrix() |>
    (\(x) x[rowSums(is.na(x)) == 0, ])(),
  kmeans,
  method = "gap_stat",
  verbose = T,
  print.summary = T,
  nboot = 100,
  barfill = "#C2697FFF",
  barcolor = "#C2697FFF",
  linecolor = "#C2697FFF"
)+
  theme_custom()+
  labs(
    title="ASD Rare Variants"
  )


fviz_nbclust(
  gene_se[rowData(gene_se)$gene_name %in% gwas_genes, ] |>
    pivot_se() |>
    group_by(tissue, gene_name) |>
    summarise(
      med_exp = median(log2(counts + 1), na.rm = TRUE),
      .groups = "drop"
    ) |>
    group_by(gene_name) |>
    mutate(z = scale(med_exp)[, 1]) |>
    ungroup() |>
    filter(!is.na(z)) |>
    dplyr::select(tissue, gene_name, z) |>
    tidyr::pivot_wider(
      names_from = gene_name,
      values_from = z
    ) |>
    tibble::column_to_rownames("tissue") |>
    as.matrix() |>
    (\(x) x[rowSums(is.na(x)) == 0, ])() |> t(),
  kmeans,
  method = "gap_stat",
  k.max = 10,
  verbose = T,
  print.summary = T,
  nboot = 100,
  #maxSE=list(method = "firstmax", SE.factor = 1),
  barfill = "#C2697FFF",
  barcolor = "#C2697FFF",
  linecolor = "#C2697FFF"
)+
  theme_custom()+
  labs(
    title="ASD Common Variants"
  )


## GWAS Clusters -----------------
gwas_groups <- cluster_se_genes(
  se    = gene_se,
  genes = gwas_genes,
  k     = 3L
)

## SFARI Clusters ----------------
sfari_groups <- cluster_se_genes(
  se    = gene_se,
  genes = sfari_genes,
  k     = 3L
)

## Enrichment -----------------
gwas_gene_lst <- gwas_groups |>
  mutate(cluster = paste("Cluster", cluster)) |>
  (\(df) split(df, df$cluster))() |>
  map(~ pull(.x, gene))

sfari_gene_lst <- sfari_groups |>
  mutate(cluster = paste("Cluster", cluster)) |>
  (\(df) split(df, df$cluster))() |>
  map(~ pull(.x, gene))

# Fetch term data once in main session
options(timeout = 10000)
go_term_data <- {
  options(GO_ANNOTATION_URL = "https://ftp.ebi.ac.uk/pub/databases/GO/goa/HUMAN")
  fenr::fetch_go(species = "goa_human")
}

gwas_gene_enr <- map(names(gwas_gene_lst),~{
  run_fenr(
    selected_genes = gwas_gene_lst[[.x]],
    universe_genes = unique(rowData(gene_se)$gene_name),
    db          = "GO",
    term_data = go_term_data,
    species     = "goa_human",
    feature_col = "gene_symbol"
  ) |> 
    mutate(cluster=.x)
}) |> 
  bind_rows(.id = "group")

gwas_gene_enr <- gwas_gene_enr |> 
  filter(p_adjust<0.1,
         n_with_sel>5,
         N_with<1000)

sfari_gene_enr <- map(names(sfari_gene_lst),~{
  run_fenr(
    selected_genes = sfari_gene_lst[[.x]],
    universe_genes = unique(rowData(gene_se)$gene_name),
    db          = "GO",
    term_data = go_term_data,
    species     = "goa_human",
    feature_col = "gene_symbol"
  ) |> 
    mutate(cluster=.x)
}) |> 
  bind_rows(.id = "group")

sfari_gene_enr <- sfari_gene_enr |> 
  filter(p_adjust<0.1,
         n_with_sel>5,
         N_with<1000)

## No MHC Sensitivity Test --------
gwas_gene_no_mhc <- gwas_gene_lst |> map(~{.x[!grepl("^HLA",.x)]})

gwas_gene_no_mhc_enr <- map(names(gwas_gene_no_mhc),~{
  run_fenr(
    selected_genes = gwas_gene_no_mhc[[.x]],
    universe_genes = unique(rowData(gene_se)$gene_name),
    db          = "GO",
    term_data = go_term_data,
    species     = "goa_human",
    feature_col = "gene_symbol"
  ) |> 
    mutate(cluster=.x)
}) |> 
  bind_rows(.id = "group") |> 
  filter(p_adjust<0.1,
         n_with_sel>5,
         N_with<1000)


sfari_gene_no_mhc <- sfari_gene_lst |> map(~{.x[!grepl("^HLA",.x)]})

sfari_gene_no_mhc_enr <- map(names(sfari_gene_no_mhc),~{
  run_fenr(
    selected_genes = sfari_gene_no_mhc[[.x]],
    universe_genes = unique(rowData(gene_se)$gene_name),
    db          = "GO",
    term_data = go_term_data,
    species     = "goa_human",
    feature_col = "gene_symbol"
  ) |> 
    mutate(cluster=.x)
}) |> 
  bind_rows(.id = "group") |> 
  filter(p_adjust<0.1,
         n_with_sel>5,
         N_with<1000)


## HPA Cell-Type Expression -----------------
hpa <- read_tsv("./data/rna_single_cell_type.tsv")

hpa_gwas_summary <- hpa |>
  left_join(gwas_groups, by = c("Gene name" = "gene")) |>
  filter(`Gene name` %in% gwas_groups$gene) |>
  group_by(`Cell type`, cluster) |>
  reframe(med = median(nCPM)) |>
  group_by(cluster) |>
  arrange(desc(med)) |>
  #slice_head(n = 10) |>
  ungroup() |>
  mutate(cluster = paste("Cluster", cluster))

hpa_sfari_summary <- hpa |>
  left_join(sfari_groups, by = c("Gene name" = "gene")) |>
  filter(`Gene name` %in% sfari_groups$gene) |>
  group_by(`Cell type`, cluster) |>
  reframe(med = median(nCPM)) |>
  group_by(cluster) |>
  arrange(desc(med)) |>
  #slice_head(n = 10) |>
  ungroup() |>
  mutate(cluster = paste("Cluster", cluster))

## HPA No MHC --------------

hpa_gwas_no_mhc_summary <- hpa |>
  inner_join(gwas_groups |> 
               filter(!grepl("^HLA",gene)), 
             by = c("Gene name" = "gene")) |>
  filter(`Gene name` %in% (gwas_groups |>
                             filter(!grepl("^HLA",gene)) |> 
                             pull(gene))) |>
  group_by(`Cell type`, cluster) |>
  reframe(med = median(nCPM)) |>
  group_by(cluster) |>
  arrange(desc(med)) |>
  slice_head(n = 10) |>
  ungroup() |>
  mutate(cluster = paste("Cluster", cluster)) 

hpa_sfari_no_mhc_summary <- hpa |>
  inner_join(sfari_groups |> 
               filter(!grepl("^HLA",gene)),
             by = c("Gene name" = "gene")) |>
  filter(`Gene name` %in% (sfari_groups |> 
                             filter(!grepl("^HLA",gene)) |>
                             pull(gene))) |>
  group_by(`Cell type`, cluster) |>
  reframe(med = median(nCPM)) |>
  group_by(cluster) |>
  arrange(desc(med)) |>
  slice_head(n = 10) |>
  ungroup() |>
  mutate(cluster = paste("Cluster", cluster)) 

## Blood Cells -------------------
blood_immune_cells <- c(
  "cDC",
  "monocytes",
  "Kupffer cells",
  "Microglia",
  "B-cells",
  "Macrophages",
  "Megakaryocyte progenitors",
  "T-cells",
  "Hematopoietic stem cells",
  "Plasma cells",
  "Erythrocyte progenitors",
  "Mast cells",
  "NK-cells",
  "Monocyte progenitors",
  "Thymocytes",
  "pDCs",
  "Innate lymphoid cells",
  "Neutrophil progenitors",
  "Neutrophils",
  "Megakaryocyte-Erythroid progenitors",
  "Megakaryocytes",
  "Platelets",
  "Erythrocytes",
  "Hofbauer cells"
)

brain_cells <- c(
  "Brain inhibitory neurons",
  "Brain excitatory neurons",
  "Other brain neurons",
  "Oligodendrocyte progenitor cells",
  "Astrocytes",
  "Oligodendrocytes",
  "Ependymal cells",
  "Microglia",
  "Bergmann glia",
  "Choroid plexus epithelial cells",
  "Müller glia",
  "Schwann cells",
  "Pericytes"
)


hpa_sfari_gen_summary <- hpa |>
  filter(`Gene name` %in% unique(unlist(sfari_gene_lst))) |>
  group_by(`Cell type`) |>
  reframe(med = median(nCPM)) 

hpa_gwas_gen_summary <- hpa |>
  filter(`Gene name` %in% unique(unlist(gwas_gene_lst))) |>
  group_by(`Cell type`) |>
  reframe(med = median(nCPM)) 

hpa_gwas_summary |>
  dplyr::filter(`Cell type` %in% blood_immune_cells) |> 
  view()


hpa_gwas_summary |>
  dplyr::filter(`Cell type` %in% blood_immune_cells) |> 
  view()

hpa_gwas_summary |>
  dplyr::filter(`Cell type` %in% blood_immune_cells) |>   
  filter(cluster=="Cluster 1") |> 
  ggplot(aes(
    x=med,
    y=reorder(`Cell type`,med)))+
  geom_col()+
  theme_custom()+
  labs(
    title = "GWAS - C1"
  )

hpa_gwas_gen_summary |>
  dplyr::filter(`Cell type` %in% blood_immune_cells) |>   
  ggplot(aes(
    x=med,
    y=reorder(`Cell type`,med)))+
  geom_col()+
  theme_custom()+
  labs(
    title = "GWAS"
  )


hpa_sfari_gen_summary |>
  dplyr::filter(`Cell type` %in% blood_immune_cells) |>   
  ggplot(aes(
    x=med,
    y=reorder(`Cell type`,med)))+
  geom_col()+
  theme_custom()+
  labs(
    title = "SFARI"
  )

hpa_gaba_diff_gwas_summary <- hpa |>
  filter(`Gene name` %in% c(
    msig |> 
      filter(gs_name == "GOBP_SYNAPTIC_TRANSMISSION_GABAERGIC") |> 
      pull(gene_symbol)
  )) |>
  group_by(`Cell type`) |>
  reframe(med = median(nCPM)) 

hpa_glut_diff_gwas_summary <- hpa |>
  filter(`Gene name` %in% c(
    msig |> 
      filter(gs_name == "GOBP_SYNAPTIC_TRANSMISSION_GLUTAMATERGIC") |> 
      pull(gene_symbol)
  )) |>
  group_by(`Cell type`) |>
  reframe(med = median(nCPM)) 

"GOCC_SYNAPSE" |>
  (\(term){
    hpa |>
      filter(`Gene name` %in% c(
        msig |> 
          filter(gs_name == term) |> 
          pull(gene_symbol)
      )) |>
      group_by(`Cell type`) |>
      reframe(med = median(nCPM)) |> 
      filter(`Cell type` %in% blood_immune_cells) |>
      ggplot(aes(
        x=med,
        y=reorder(`Cell type`,med)))+
      geom_col()+
      theme_custom()+
      labs(title=term)
    })()


"GOCC_IMMUNOLOGICAL_SYNAPSE" |>
  (\(term){
    hpa |>
      filter(`Gene name` %in% c(
        msig |> 
          filter(gs_name == term) |> 
          pull(gene_symbol)
      )) |>
      group_by(`Cell type`) |>
      reframe(med = median(nCPM)) |> 
      filter(`Cell type` %in% brain_cells) |>
      ggplot(aes(
        x=med,
        y=reorder(`Cell type`,med)))+
      geom_col()+
      labs(title=term)
  })()


"GOCC_EXCITATORY_SYNAPSE" |>
  (\(term){
    hpa |>
      filter(`Gene name` %in% c(
        msig |> 
          filter(gs_name == term) |> 
          pull(gene_symbol)
      )) |>
      group_by(`Cell type`) |>
      reframe(med = median(nCPM)) |> 
      filter(`Cell type` %in% blood_immune_cells) |>
      view()
  })()
## Save Data -----------------
saveRDS(gwas_groups,    "./results/gwas/gwas_groups.rds")
saveRDS(sfari_groups,   "./results/gwas/sfari_groups.rds")

saveRDS(gwas_gene_enr,  "./results/gwas/gwas_gene_enr.rds")
saveRDS(sfari_gene_enr, "./results/gwas/sfari_gene_enr.rds")

saveRDS(gwas_gene_no_mhc_enr,  "./results/gwas/gwas_gene_no_mhc_enr.rds")
saveRDS(sfari_gene_no_mhc_enr, "./results/gwas/sfari_gene_no_mhc_enr.rds")

saveRDS(gwas_gene_lst,  "./results/gwas/gwas_gene_lst.rds")
saveRDS(sfari_gene_lst, "./results/gwas/sfari_gene_lst.rds")

saveRDS(hpa_gwas_summary,  "./results/gwas/hpa_gwas_summary.rds")
saveRDS(hpa_sfari_summary, "./results/gwas/hpa_sfari_summary.rds")

saveRDS(hpa_gwas_no_mhc_summary,  "./results/gwas/hpa_gwas_no_mhc_summary.rds")
saveRDS(hpa_sfari_no_mhc_summary, "./results/gwas/hpa_sfari_no_mhc_summary.rds")
# ASD Risk Gene Analysis ----------------

## Libraries and Scripts Required -----------------
library(tidyverse)
library(tidybulk)
library(SummarizedExperiment)
library(furrr)


invisible(lapply(
  list.files(path = "./scripts/bin/",
             pattern="*.R",full.names = TRUE),
  source))

## Import Data -----------------
gene_se       <- readRDS("./results/qc/gene_se.rds")

# SFARI
sfari <- read.csv("./results/sfari/SFARI-Gene_genes_07-12-2026release_08-06-2026export.csv")
sfari_genes <- sfari$gene.symbol |> unique()


gwas_groups       <- readRDS("./results/gwas/gwas_groups.rds")
sfari_groups      <- readRDS("./results/gwas/sfari_groups.rds")


gwas_gene_enr     <- readRDS("./results/gwas/gwas_gene_enr.rds")
sfari_gene_enr    <- readRDS("./results/gwas/sfari_gene_enr.rds")

gwas_gene_lst     <- readRDS("./results/gwas/gwas_gene_lst.rds")
sfari_gene_lst    <- readRDS("./results/gwas/sfari_gene_lst.rds")

gwas_genes <- unlist(gwas_gene_lst)
sfari_genes <- unlist(sfari_gene_lst)

hpa_gwas_summary  <- readRDS("./results/gwas/hpa_gwas_summary.rds")
hpa_sfari_summary <- readRDS("./results/gwas/hpa_sfari_summary.rds")

gwas_dotplot_data <- readRDS("./results/gwas/gwas_dotplot_data.rds")
sfari_dotplot_data <- readRDS("./results/gwas/sfari_dotplot_data.rds")

## GWAS Clusters -------

gene_se[rowData(gene_se)$gene_name %in% gwas_genes, ] |>
  pivot_se() |>
  group_by(tissue, gene_name) |>
  summarise(
    med_exp = median(log2(counts + 1), na.rm = TRUE),
    .groups = "drop"
  ) |>
  group_by(gene_name) |>
  mutate(z = scale(med_exp)[, 1]) |>
  ungroup() |>
  filter(!is.na(z)) |>
  dplyr::select(tissue, gene_name, z) |>
  tidyr::pivot_wider(
    names_from = gene_name,
    values_from = z
  ) |>
  tibble::column_to_rownames("tissue") |>
  as.matrix() |>
  (\(x) x[rowSums(is.na(x)) == 0, ])() |>
  (\(x)
   pheatmap::pheatmap(
     x,
     scale = "none",
     clustering_distance_rows = "correlation",
     clustering_distance_cols = "correlation",
     clustering_method = "ward.D2",
     color = colorRampPalette(c("#101563","white","#6b0e20"))(50),
     border_color = NA,
     show_colnames = F,
     main="ASD - Common Variants",
     treeheight_row = 0,
     treeheight_col = 0 ,
     
     annotation_col =
       gwas_groups |>
       dplyr::select(gene, Cluster = cluster) |>
       dplyr::filter(gene %in% colnames(x)) |>
       mutate(Cluster = factor(Cluster)) |>
       tibble::column_to_rownames("gene"),
     
     annotation_colors = list(
       Cluster = c(
         "1" = "#484850FF",
         "2" = "#D8D8D8FF",
         "3" = "#EB6F92FF"
         
         # "1" = "lightblue",
         # "2" = "#FFF0F5",
         # "3" = "hotpink4"
       )
     )
   )
  )()

## SFARI Clusters -------

gene_se[rowData(gene_se)$gene_name %in% sfari_genes, ] |>
  pivot_se() |>
  group_by(tissue, gene_name) |>
  summarise(
    med_exp = median(log2(counts + 1), na.rm = TRUE),
    .groups = "drop"
  ) |>
  group_by(gene_name) |>
  mutate(z = scale(med_exp)[, 1]) |>
  ungroup() |>
  filter(!is.na(z)) |>
  dplyr::select(tissue, gene_name, z) |>
  tidyr::pivot_wider(
    names_from = gene_name,
    values_from = z
  ) |>
  tibble::column_to_rownames("tissue") |>
  as.matrix() |>
  (\(x) x[rowSums(is.na(x)) == 0, ])() |>
  (\(x)
   pheatmap::pheatmap(
     x,
     scale = "none",
     clustering_distance_rows = "correlation",
     clustering_distance_cols = "correlation",
     clustering_method = "ward.D2",
     color = colorRampPalette(c("#101563","white","#6b0e20"))(50),
     border_color = NA,
     show_colnames = F,
     main="ASD - Rare Variants",
     treeheight_row = 0,
     treeheight_col = 0 ,
     
     annotation_col =
       sfari_groups |>
       dplyr::select(gene, Cluster = cluster) |>
       dplyr::filter(gene %in% colnames(x)) |>
       mutate(Cluster = factor(Cluster)) |>
       tibble::column_to_rownames("gene"),
     
     annotation_colors = list(
       Cluster = c(
         "1"="#585878FF",
         "2"="#E0C8E0FF",
         "3"="#580800FF"
       )
     )
   )
  )()
## GWAS HPA ------------
hpa_gwas_summary |>
  group_by(cluster) |> 
  arrange(desc(med)) |> 
  slice_head(n=10) |> 
  mutate(
    `Cell type`=tidytext::reorder_within(
      `Cell type`,med,cluster
    )) |>  
  ggplot(aes(
    x = med,
    y = `Cell type`,
    fill = med
  )) +
  geom_col(color = "black", linewidth = 0.005) +
  facet_wrap(cluster~., scales = "free_y",ncol = 1) +
  tidytext::scale_y_reordered() +
  scale_fill_gradientn(colors = rev(palettes$light_bliss)) +
  theme_custom(legend = "right") +
  labs(x = "Median nCPM",
       y = "",
       fill="Median nCPM",
       title="ASD Common"
  )+
  #scale_x_continuous(breaks = c(0,6,12))+
  theme(strip.text.x = element_text(
    face = "bold"
  ))

## SFARI HPA ------------
hpa_sfari_summary |>
  group_by(cluster) |> 
  arrange(desc(med)) |> 
  slice_head(n=10) |> 
  mutate(
    `Cell type`=tidytext::reorder_within(
      `Cell type`,med,cluster
    )) |>  
  ggplot(aes(
    x = med,
    y = `Cell type`,
    fill = med
  )) +
  geom_col(color = "black", linewidth = 0.005) +
  facet_wrap(cluster~., scales = "free_y",ncol = 1) +
  tidytext::scale_y_reordered() +
  scale_fill_gradientn(colors = rev(palettes$light_bliss)) +
  theme_custom(legend = "right") +
  labs(x = "Median nCPM",
       y = "",
       fill="Median nCPM",
       title="ASD Rare"
  )+
  #scale_x_continuous(breaks = c(0,6,12))+
  theme(strip.text.x = element_text(
    face = "bold"
  ))

## GWAS Enrichment Barplot ------------
gwas_gene_enr |>
  mutate(logp=-log10(p_adjust+1e-20)) |> 
  group_by(cluster) |> 
  arrange(desc(logp)) |> 
  slice_head(n=10) |>
  mutate(
    term_name=tidytext::reorder_within(
      str_trunc(term_name,width=40),logp,cluster
    )) |>  
  ggplot(aes(
    x = logp,
    y = term_name,
    fill = logp
  )) +
  geom_col(color = "black", linewidth = 0.005,
           width=0.9) +
  facet_wrap(cluster~., scales = "free_y",ncol = 1) +
  tidytext::scale_y_reordered() +
  scale_fill_gradientn(colors = rev(c(
    "#03001e","#1d2b64","#FCFDBFFF"
  ))) +
  theme_custom(legend = "right") +
  labs(x = expression("-Log"[10]*"P"),
       y = "",
       fill=expression("-Log"[10]*"P"),
       title="ASD Common"
  )+
  #scale_x_continuous(breaks = c(0,6,12))+
  theme(strip.text.x = element_text(
    face = "bold"
  ))

## SFARI Enrichment Barplot ------------
sfari_gene_enr |>
  mutate(logp=-log10(p_adjust+1e-20)) |> 
  group_by(cluster) |> 
  arrange(desc(logp)) |> 
  slice_head(n=10) |>
  mutate(
    term_name=tidytext::reorder_within(
      str_trunc(term_name,width=40),logp,cluster
    )) |>  
  ggplot(aes(
    x = logp,
    y = term_name,
    fill = logp
  )) +
  geom_col(color = "black", linewidth = 0.005,
           width=0.9) +
  facet_wrap(cluster~., scales = "free_y",ncol = 1) +
  tidytext::scale_y_reordered() +
  scale_fill_gradientn(colors = rev(c(
    "#03001e","#1d2b64","#FCFDBFFF"
  ))) +
  theme_custom(legend = "right") +
  labs(x = expression("-Log"[10]*"P"),
       y = "",
       fill=expression("-Log"[10]*"P"),
       title="ASD Rare"
  )+
  #scale_x_continuous(breaks = c(0,6,12))+
  theme(strip.text.x = element_text(
    face = "bold"
  ))

## Cluster Overlaps ----------

cluster_cols <- c(
  "GWAS 1"  = "#484850FF",
  "GWAS 2"  = "#D8D8D8FF",
  "GWAS 3"  = "#EB6F92FF",
  "SFARI 1" = "#585878FF",
  "SFARI 2" = "#E0C8E0FF",
  "SFARI 3" = "#580800FF"
)

overlap_circos <- function(sets_df, 
                           title, 
                           low            = "grey90",
                           mid            = "#F4B6C8",
                           high           = "#6b0e20",
                           edge_width = "jaccard") {
  sets_df |>
    dplyr::distinct() |>
    with(split(item, set)) |>
    get_pairwise_overlaps() |>
    dplyr::filter(
      grepl("^GWAS", source),
      grepl("^SFARI", target),
      num_shared > 0
    ) |>
    (\(ov)
     circos_plot(
       df             = ov,
       vertex_df      = data.frame(
         name = names(cluster_cols),
         set  = names(cluster_cols)
       ),
       edge_color     = "jaccard",
       edge_width     = edge_width,
       node_col       = "set",
       colors         = cluster_cols,
       low            = low,
       mid            = mid,
       high           = high,
       limits         = c(0, max(ov$jaccard)),
       midpoint       = max(ov$jaccard) / 2,
       edge_col_lab   = "Jaccard",
       node_col_lab   = "Cluster",
       max_edge_width = 3,
       min_edge_width = 0.3
     ) +
       ggplot2::labs(title = title)
    )()
}


## Gene overlap
dplyr::bind_rows(
  gwas_groups  |> dplyr::mutate(set = paste("GWAS", gsub("\\D", "", cluster))),
  sfari_groups |> dplyr::mutate(set = paste("SFARI", gsub("\\D", "", cluster)))
) |>
  dplyr::select(item = gene, set) |>
  overlap_circos(title = "Gene Overlap Between Clusters",
                 high="#000004FF",
                 mid="#B63679FF",
                 low="#FCFDBFFF")

## Pathway overlap
dplyr::bind_rows(
  gwas_gene_enr  |> dplyr::mutate(set = paste("GWAS", gsub("\\D", "", cluster))),
  sfari_gene_enr |> dplyr::mutate(set = paste("SFARI", gsub("\\D", "", cluster)))
) |>
  dplyr::filter(p_adjust < 0.05) |>
  dplyr::select(item = term_name, set) |>
  overlap_circos(title = "Pathway Overlap Between Clusters",
                 high="#000004FF",
                 mid="#B63679FF",
                 low="#FCFDBFFF")

## Enrichment Dotplot -------
gwas_gene_enr |> 
  filter(grepl("synap|neuron|dendrit|axon",term_name)) |> 
  group_by(cluster) |> 
  reframe(
    med_logp=median(-log10(p_adjust)),
    n_genes=median(n_with_sel),
    cat="Neuronal Structure"
  ) |> 
  bind_rows(
    gwas_gene_enr |> 
      filter(grepl("chromatin|histone|SWI|SNF",term_name)) |> 
      group_by(cluster) |> 
      reframe(
        med_logp=median(-log10(p_adjust)),
        n_genes=median(n_with_sel),
        cat="Chromatin Remodeling"
      )
  )|> 
  bind_rows(
    gwas_gene_enr |> 
      filter(grepl("junction|adhesion|cell.cell|adherens|anchoring",term_name)) |> 
      group_by(cluster) |> 
      reframe(
        med_logp=median(-log10(p_adjust)),
        n_genes=median(n_with_sel),
        cat="Adhesion"
      )
  ) |> 
  bind_rows(
    gwas_gene_enr |> 
      filter(grepl("transcri|DNA.binding|coregulat|corepressor|cis.regulat",term_name)) |> 
      group_by(cluster) |> 
      reframe(
        med_logp=median(-log10(p_adjust)),
        n_genes=median(n_with_sel),
        cat="Transcription Factor Activity"
      )
  ) |> 
  bind_rows(
    gwas_gene_enr |> 
      filter(grepl("ubiquitin|proteol|proteasom|catabol|protein stabil",term_name)) |> 
      group_by(cluster) |> 
      reframe(
        med_logp=median(-log10(p_adjust)),
        n_genes=median(n_with_sel),
        cat="Ubiquitination"
      )
  ) |> 
  bind_rows(
    gwas_gene_enr |> 
      filter(grepl("mitochondr|oxidat",term_name)) |> 
      group_by(cluster) |> 
      reframe(
        med_logp=median(-log10(p_adjust)),
        n_genes=median(n_with_sel),
        cat="Mitochondria"
      )
  )|> 
  bind_rows(
    gwas_gene_enr |> 
      filter(grepl("lyso|vesicle|endosom|trafficking|transmembrane transport",term_name)) |> 
      group_by(cluster) |> 
      reframe(
        med_logp=median(-log10(p_adjust)),
        n_genes=median(n_with_sel),
        cat="Membrane Trafficking"
      )
  )|> 
  bind_rows(
    gwas_gene_enr |> 
      filter(grepl("cili|axonem|flagell",term_name)) |> 
      group_by(cluster) |> 
      reframe(
        med_logp=median(-log10(p_adjust)),
        n_genes=median(n_with_sel),
        cat="Cilium"
      )
  ) |> 
  bind_rows(
    gwas_gene_enr |> 
      filter(grepl("MHC|antigen",term_name)) |> 
      group_by(cluster) |> 
      reframe(
        med_logp=median(-log10(p_adjust)),
        n_genes=median(n_with_sel),
        cat="Antigen Presentation"
      )
  ) |> 
  ggplot(aes(
    x=cluster,
    y=cat,
    size=n_genes,
    fill=med_logp
  ))+
  geom_point(shape=21,color="black")+
  theme_custom()+
  scale_fill_gradientn(colors=palettes$purple_paradise |> rev())+
  labs(
    x="",
    y="",
    size="Median Count",
    fill=expression("Median -Log"[10]*"P")
  )+
  theme(axis.text.x = element_text(angle=90,vjust=.3))

## Developmental Time Dotplots ---------

### GWAS ----------
gwas_dotplot_data |>
  mutate(
    avg.exp=ifelse(avg.exp=="Inf",1.907542e+300,avg.exp),
    stage=factor(stage,levels=c(
      "Fetal (1st trimester)",
      "Fetal (2nd trimester)",
      "Fetal (3rd trimester)",
      "Neonatal",
      "Childhood (1-6Y)",
      "Childhood (6-12Y)" ,
      "Adolescence (12-20Y)",
      "Adult (20-40Y)",
      "Adult (40-60Y)",
      "Adult (60-80Y)",
      "Adult (>80Y)" 
    ))) |> 
  inner_join(
    # gwas_groups |> 
    #            filter(!grepl("^HLA",gene),
    gwas_groups
    ,
    by=c(
      "features.plot"="gene"
    )) |> 
  mutate(cluster=paste("Cluster",cluster)) |> 
  filter(
    id != "Others") |>
  mutate(log_exp=log2(avg.exp+1)) |> 
  group_by(stage,id,cluster) |> 
  reframe(med_exp=median(avg.exp.scaled,na.rm=T),
          med_pct=median(pct.exp)) |> 
  ggplot(aes(
    x = stage,
    y = reorder(id, med_pct),
    size = med_pct,
    fill = med_exp       
  )) +
  geom_point(
    shape = 21,
    color = "black",   # border color
    stroke = 0.6       # border thickness
  ) +
  theme_classic() +
  scale_fill_gradientn(
    colors = c(
      "#360033",
      "#0b8793",
      "#FFFDE4"
    ) |> rev()
  ) +
  scale_size_continuous(
    name = "Median Pct. Exp.",   
    range = c(1.75, 6),          
    breaks = c(5,20,40,60,80)     
  )+
  facet_grid(cluster~.)+
  theme(
    axis.text.x = element_text(angle = 60, hjust = 1),
    axis.text = element_text(size = 12,color="black"),
    strip.background.y = element_rect(fill="white"),
    strip.text.y = element_text(face = "bold"),
    plot.title = element_text(face = "bold"),
    axis.ticks.x = element_blank()
  ) +
  labs(
    x = "",
    y = "",
    size = "Median Pct. Exp.",
    title ="ASD Common",
    fill = expression("Median Exp.")
  )


### SFARI ----------
sfari_dotplot_data |>
  mutate(
    avg.exp=ifelse(avg.exp=="Inf",1.907542e+300,avg.exp),
    stage=factor(stage,levels=c(
      "Fetal (1st trimester)",
      "Fetal (2nd trimester)",
      "Fetal (3rd trimester)",
      "Neonatal",
      "Childhood (1-6Y)",
      "Childhood (6-12Y)" ,
      "Adolescence (12-20Y)",
      "Adult (20-40Y)",
      "Adult (40-60Y)",
      "Adult (60-80Y)",
      "Adult (>80Y)" 
    ))) |> 
  inner_join(
    # sfari_groups |> 
    #           filter(!grepl("^HLA",gene)),
    sfari_groups,
            by=c(
              "features.plot"="gene"
            )) |> 
  mutate(cluster=paste("Cluster",cluster)) |> 
  filter(
    id != "Others") |>
  mutate(log_exp=log2(avg.exp+1)) |> 
  group_by(stage,id,cluster) |> 
  reframe(med_exp=median(avg.exp.scaled,na.rm=T),
          med_pct=median(pct.exp)) |> 
  ggplot(aes(
    x = stage,
    y = reorder(id, med_pct),
    size = med_pct,
    fill = med_exp       
  )) +
  geom_point(
    shape = 21,
    color = "black",   # border color
    stroke = 0.6       # border thickness
  ) +
  theme_classic() +
  scale_fill_gradientn(
    colors = c(
      "#360033",
      "#0b8793",
      "#FFFDE4"
    ) |> rev()
  ) +
  facet_grid(cluster~.)+
  scale_size_continuous(
    name = "Median Pct. Exp.",   
    range = c(1.75, 6),          
    breaks = c(5,20,40,60,80)     
  )+
  theme(
    axis.text.x = element_text(angle = 60, hjust = 1),
    axis.text = element_text(size = 12,color="black"),
    strip.background.y = element_rect(fill="white"),
    strip.text.y = element_text(face = "bold"),
    plot.title = element_text(face = "bold")
  ) +
  labs(
    x = "",
    y = "",
    size = "Median Pct. Exp.",
    title = "ASD Rare",
    fill = expression("Median Exp.")
  )

## Consensus Enrichment Terms -----------
early_dev_terms <- intersect((sfari_gene_enr |> filter(cluster == "Cluster 1") |> pull(term_name)), (gwas_gene_enr |> filter(cluster == "Cluster 1") |> pull(term_name)))

brain_terms <- intersect((sfari_gene_enr |> filter(cluster == "Cluster 3") |> pull(term_name)), (gwas_gene_enr |> filter(cluster == "Cluster 2") |> pull(term_name)))


blood_terms <- intersect((sfari_gene_enr |> filter(cluster == "Cluster 2") |> pull(term_name)), (gwas_gene_enr |> filter(cluster == "Cluster 3") |> pull(term_name)))

# early neurodev
sfari_gene_enr |> 
  filter(term_name %in%  early_dev_terms) |> 
  bind_rows(
    gwas_gene_enr |> 
      filter(term_name %in% early_dev_terms)
  ) |> 
  group_by(term_name) |> 
  reframe(
    med_logp=median(-log10(p_adjust+1e-20))
  ) |> 
  arrange(desc(med_logp)) |> 
  slice_head(n=10) |> 
  mutate(c_clust = "In Vitro Models") |> 
  
  # postmortem brain
  bind_rows(
    sfari_gene_enr |> 
      filter(term_name %in%  brain_terms) |> 
      bind_rows(
        gwas_gene_enr |> 
          filter(term_name %in% brain_terms)
      ) |> 
      group_by(term_name) |> 
      reframe(
        med_logp=median(-log10(p_adjust+1e-20))
      ) |> 
      arrange(desc(med_logp)) |> 
      slice_head(n=10) |> 
      mutate(c_clust = "Postmortem Brain")
  ) |> 
  
  # blood
  bind_rows(
    sfari_gene_enr |> 
      filter(term_name %in%  blood_terms) |> 
      bind_rows(
        gwas_gene_enr |> 
          filter(term_name %in% blood_terms)
      ) |> 
      group_by(term_name) |> 
      reframe(
        med_logp=median(-log10(p_adjust+1e-20))
      ) |> 
      arrange(desc(med_logp)) |> 
      slice_head(n=10) |> 
      mutate(c_clust = "Blood")
  ) |> 
  mutate(
    term_name=tidytext::reorder_within(
      str_trunc(term_name,width=40),med_logp,c_clust
    )) |>  
  ggplot(aes(
    x = med_logp,
    y = term_name,
    fill = med_logp
  )) +
  geom_col(color = "black", linewidth = 0.005,
           width=0.9) +
  facet_wrap(c_clust~., 
             scales = "free_y",
             # remove this
             space="free_y",
             ncol = 1) +
  tidytext::scale_y_reordered() +
  scale_fill_gradientn(colors = rev(c(
    "#03001e","#1d2b64","#FCFDBFFF"
  ))) +
  theme_custom(legend = "right") +
  labs(x = expression("Median -Log"[10]*"P"),
       y = "",
       fill=expression("Median -Log"[10]*"P"),
       #title="ASD Common"
  )+
  #scale_x_continuous(breaks = c(0,6,12))+
  theme(strip.text.x = element_text(
    face = "bold",size=11
  ))


## Consensus Cell Types ---------
hpa_gwas_summary |> 
  filter(`Cell type` != "Other brain neurons") |> 
  mutate(c_clust = case_when(
    cluster == "Cluster 1"  ~ "In Vitro Models",
    cluster == "Cluster 2"  ~ "Postmortem Brain",
    cluster == "Cluster 3"  ~ "Blood",
  )) |> 
  group_by(c_clust) |> 
  mutate(rank=percent_rank(med)) |> 
  ungroup() |> 
  dplyr::select(`Cell type`,c_clust,gwas_rank=rank) |> 
  inner_join(
    hpa_sfari_summary |>
      filter(`Cell type` != "Other brain neurons") |> 
      mutate(c_clust = case_when(
        cluster == "Cluster 1"  ~ "In Vitro Models",
        cluster == "Cluster 3"  ~ "Postmortem Brain",
        cluster == "Cluster 2"  ~ "Blood",
      )) |> 
      group_by(c_clust) |> 
      mutate(rank=percent_rank(med)) |> 
      ungroup() |> 
      dplyr::select(`Cell type`,c_clust,sfari_rank=rank),
    by=c("Cell type"="Cell type",
         "c_clust"="c_clust")
  ) |> 
  mutate(diff=abs(gwas_rank - sfari_rank)) |> 
  #filter(diff<.3) |> 
  rowwise() |>
  mutate(consensus_rank = median(c(gwas_rank, sfari_rank))) |>
  ungroup() |>  
  group_by(c_clust) |> 
  arrange(desc(consensus_rank)) |> 
  slice_head(n=10) |> 
  mutate(
    `Cell type`=tidytext::reorder_within(
      `Cell type`,consensus_rank,c_clust
    )) |> 
  ggplot(aes(
    x = consensus_rank,
    y = `Cell type`,
    fill = consensus_rank
  )) +
  geom_col(color = "black", linewidth = 0.005,width=.9) +
  facet_wrap(c_clust~., scales = "free_y",ncol = 1) +
  tidytext::scale_y_reordered() +
  scale_fill_gradientn(colors = rev(palettes$mako)) +
  theme_custom(legend = "right") +
  labs(x = "Median Rank",
       y = "",
       fill="Median Rank"
  )+
  #scale_x_continuous(breaks = c(0,6,12))+
  theme(strip.text.x = element_text(
    face = "bold",size=12
  ))

## Consensus Developmental Expression --------------
prep_dotplot <- function(data, groups, clusters) {
  data |>
    mutate(
      stage = factor(stage, levels = c(
        "Fetal (1st trimester)",
        "Fetal (2nd trimester)",
        "Fetal (3rd trimester)",
        "Neonatal",
        "Childhood (1-6Y)",
        "Childhood (6-12Y)",
        "Adolescence (12-20Y)",
        "Adult (20-40Y)",
        "Adult (40-60Y)",
        "Adult (60-80Y)",
        "Adult (>80Y)"
      ))
    ) |>
    inner_join(
      groups,
      by = c("features.plot" = "gene")
    ) |>
    filter(id != "Others") |>
    mutate(c_clust = unname(clusters[paste("Cluster", cluster)])) |>
    group_by(stage, id, c_clust) |>
    reframe(
      med_exp = median(avg.exp.scaled, na.rm = TRUE),
      med_pct = median(pct.exp)
    )
}

bind_rows(
  prep_dotplot(
    gwas_dotplot_data,
    gwas_groups,
    c(
      "Cluster 1" = "In Vitro Models",
      "Cluster 2" = "Postmortem Brain",
      "Cluster 3" = "Blood"
    )
  ),
  prep_dotplot(
    sfari_dotplot_data,
    sfari_groups,
    c(
      "Cluster 1" = "In Vitro Models",
      "Cluster 3" = "Postmortem Brain",
      "Cluster 2" = "Blood"
    )
  )
) |>
  group_by(stage, id, c_clust) |>
  reframe(
    med_exp = median(med_exp, na.rm = TRUE),
    med_pct = median(med_pct, na.rm = TRUE)
  ) |>
  mutate(
    c_clust = factor(
      c_clust,
      levels = c("In Vitro Models", "Postmortem Brain", "Blood")
    )
  ) |>
  ggplot(aes(
    x = stage,
    y = reorder(id, med_pct),
    size = med_pct,
    fill = med_exp
  )) +
  geom_point(
    shape = 21,
    color = "black",
    stroke = 0.6
  ) +
  theme_classic() +
  scale_fill_gradientn(
    colors = c(
      "#360033",
      "#0b8793",
      "#FFFDE4"
    ) |> rev()
  ) +
  scale_size_continuous(
    name = "Median Pct. Exp.",
    range = c(1.75, 6),
    breaks = c(5, 20, 40, 60, 80)
  ) +
  facet_grid(c_clust ~ .) +
  theme(
    axis.text.x = element_text(angle = 60, hjust = 1),
    axis.text = element_text(size = 12, color = "black"),
    strip.background.y = element_rect(fill = "white"),
    strip.text.y = element_text(face = "bold"),
    plot.title = element_text(face = "bold"),
    axis.ticks.x = element_blank()
  ) +
  labs(
    x = "",
    y = "",
    size = "Median Pct. Exp.",
    title = "ASD Common & Rare",
    fill = "Median Exp."
  )
# Early Neurodev Analysis ----------------

## Libraries and Scripts Required -----------------
library(tidyverse)
library(tidybulk)
library(SummarizedExperiment)
library(furrr)


invisible(lapply(
  list.files(path = "./scripts/bin/",
             pattern="*.R",full.names = TRUE),
  source))

## Import Data -----------------
gene_se       <- readRDS("./results/qc/gene_se.rds")
isoform_se       <- readRDS("./results/qc/isoform_se.rds")
microarray_se       <- readRDS("./results/qc/microarray_se.rds")

## Differential Gene Expression ------------------

### iPSCs ---------------------
ipsc_degs <- c("ASD_16p11_2_del", "ASD_16p11_2_dup") |>
  purrr::map(\(diag) {
    gene_se[, gene_se$tissue == "iPSCs"] |>
      (\(se) {
        se <- se[, se$diagnosis %in% c("TD", diag)]   
        se$diagnosis <- factor(se$diagnosis, levels = c("TD", diag))
        if (length(unique(se$study)) > 1) {           
          se <- adjust_abundance(                     
            se,
            .factor_unwanted   = study,
            .factor_of_interest = diagnosis
          )
        }
        se
      })() |>
      identify_abundant() |> 
      keep_abundant() |> 
      (\(se){
        assay(se,"counts") <- assay(se,"counts") |>
          as.data.frame() |> 
          mutate_all(as.integer) |> 
          as.matrix()
        res <- se |> 
          test_differential_expression(
            ~ diagnosis,
            method = "DESeq2"
          ) |> 
          (\(se) se@metadata$tidybulk$DESeq2_fit)() |> 
          inner_join(
            tidybulk::pivot_transcript(se),
            by=c("transcript"=".feature")
          )
      })()  |>
      dplyr::mutate(diagnosis = diag)
  }) |>
  purrr::list_rbind() |> 
  mutate(tissue="iPSCs")


### iPSC NPC ----------------
ipsc_npc_degs <- c("ASD") |>
  purrr::map(\(diag) {
    gene_se[, gene_se$tissue == "iPSC-Derived NPC"] |>
      (\(se) {
        se <- se[, se$diagnosis %in% c("TD", diag)]   
        se$diagnosis <- factor(se$diagnosis, levels = c("TD", diag))
        if (length(unique(se$study)) > 1) {           
          se <- adjust_abundance(                     
            se,
            .factor_unwanted   = study,
            .factor_of_interest = diagnosis,
            method = "combat"
          )
        }
        se
      })() |>
      identify_abundant() |> 
      keep_abundant() |> 
      (\(se){
        assay(se,"counts") <- assay(se,"counts") |>
          as.data.frame() |> 
          mutate_all(as.integer) |> 
          as.matrix()
        res <- se |> 
          test_differential_expression(
            ~ diagnosis,
            method = "DESeq2"
          ) |> 
          (\(se) se@metadata$tidybulk$DESeq2_fit)() |> 
          inner_join(
            tidybulk::pivot_transcript(se),
            by=c("transcript"=".feature")
          )
      })()  |>
      dplyr::mutate(diagnosis = diag)
  }) |>
  purrr::list_rbind() |> 
  mutate(tissue="iPSC-Derived NPC")


### iPSC Neuron ----------------
ipsc_neuron_degs <- c("ASD") |>
  purrr::map(\(diag) {
    gene_se[, gene_se$tissue == "iPSC-Derived Neuron"] |>
      (\(se) {
        se <- se[, se$diagnosis %in% c("TD", diag)]   
        se$diagnosis <- factor(se$diagnosis, levels = c("TD", diag))
        if (length(unique(se$study)) > 1) {           
          se <- adjust_abundance(                     
            se,
            .factor_unwanted   = study,
            .factor_of_interest = diagnosis,
            method = "combat"
          )
        }
        se
      })() |>
      identify_abundant() |> 
      keep_abundant() |> 
      (\(se){
        assay(se,"counts") <- assay(se,"counts") |>
          as.data.frame() |> 
          mutate_all(as.integer) |> 
          as.matrix()
        res <- se |> 
          test_differential_expression(
            ~ diagnosis,
            method = "DESeq2"
          ) |> 
          (\(se) se@metadata$tidybulk$DESeq2_fit)() |> 
          inner_join(
            tidybulk::pivot_transcript(se),
            by=c("transcript"=".feature")
          )
      })()  |>
      dplyr::mutate(diagnosis = diag)
  }) |>
  purrr::list_rbind() |> 
  mutate(tissue="iPSC-Derived Neuron")

### Organoid ----------------
organoid_degs <- c("ASD_15q11_13","ASD_16p11_2_del","ASD_16p11_2_dup") |>
  purrr::map(\(diag) {
    gene_se[, grepl("Organoid",gene_se$tissue)] |>
      (\(se) {
        se <- se[, se$diagnosis %in% c("TD", diag)]   
        se$diagnosis <- factor(se$diagnosis, levels = c("TD", diag))
        if (length(unique(se$study)) > 1) {           
          se <- adjust_abundance(                     
            se,
            .factor_unwanted   = study,
            .factor_of_interest = diagnosis,
            method = "combat"
          )
        }
        se
      })() |>
      
      identify_abundant() |> 
      keep_abundant() |> 
      (\(se){
        assay(se,"counts") <- assay(se,"counts") |>
          as.data.frame() |> 
          mutate_all(as.integer) |> 
          as.matrix()
        res <- se |> 
          test_differential_expression(
            ~ diagnosis,
            method = "DESeq2"
          ) |> 
          (\(se) se@metadata$tidybulk$DESeq2_fit)() |> 
          inner_join(
            tidybulk::pivot_transcript(se),
            by=c("transcript"=".feature")
          )
      })()  |>
      dplyr::mutate(diagnosis = diag)
  }) |>
  purrr::list_rbind() |> 
  mutate(tissue="Organoid")


## Differential Isoform Expression ------------------

### iPSCs ---------------------
ipsc_iso <- c("ASD_16p11_2_del", "ASD_16p11_2_dup") |>
  purrr::map(\(diag) {
    isoform_se[, isoform_se$tissue == "iPSCs"] |>
      (\(se) {
        se <- se[, se$diagnosis %in% c("TD", diag)]   
        se$diagnosis <- factor(se$diagnosis, levels = c("TD", diag))
        if (length(unique(se$study)) > 1) {           
          se <- adjust_abundance(                     
            se,
            .factor_unwanted   = study,
            .factor_of_interest = diagnosis
          )
        }
        se
      })() |>
      identify_abundant() |> 
      keep_abundant() |> 
      (\(se){
        assay(se,"counts") <- assay(se,"counts") |>
          as.data.frame() |> 
          mutate_all(as.integer) |> 
          as.matrix()
        res <- se |> 
          test_differential_expression(
            ~ diagnosis,
            method = "DESeq2"
          ) |> 
          (\(se) se@metadata$tidybulk$DESeq2_fit)() |> 
          inner_join(
            tidybulk::pivot_transcript(se),
            by=c("transcript"=".feature")
          )
      })()  |>
      dplyr::mutate(diagnosis = diag)
  }) |>
  purrr::list_rbind() |> 
  mutate(tissue="iPSCs")


### iPSC NPC ----------------
ipsc_npc_iso <- c("ASD") |>
  purrr::map(\(diag) {
    isoform_se[, isoform_se$tissue == "iPSC-Derived NPC"] |>
      (\(se) {
        se <- se[, se$diagnosis %in% c("TD", diag)]   
        se$diagnosis <- factor(se$diagnosis, levels = c("TD", diag))
        if (length(unique(se$study)) > 1) {           
          se <- adjust_abundance(                     
            se,
            .factor_unwanted   = study,
            .factor_of_interest = diagnosis,
            method = "combat"
          )
        }
        se
      })() |>
      identify_abundant() |> 
      keep_abundant() |> 
      (\(se){
        assay(se,"counts") <- assay(se,"counts") |>
          as.data.frame() |> 
          mutate_all(as.integer) |> 
          as.matrix()
        res <- se |> 
          test_differential_expression(
            ~ diagnosis,
            method = "DESeq2"
          ) |> 
          (\(se) se@metadata$tidybulk$DESeq2_fit)() |> 
          inner_join(
            tidybulk::pivot_transcript(se),
            by=c("transcript"=".feature")
          )
      })()  |>
      dplyr::mutate(diagnosis = diag)
  }) |>
  purrr::list_rbind() |> 
  mutate(tissue="iPSC-Derived NPC")


### iPSC Neuron ----------------
ipsc_neuron_iso <- c("ASD") |>
  purrr::map(\(diag) {
    isoform_se[, isoform_se$tissue == "iPSC-Derived Neuron"] |>
      (\(se) {
        se <- se[, se$diagnosis %in% c("TD", diag)]   
        se$diagnosis <- factor(se$diagnosis, levels = c("TD", diag))
        if (length(unique(se$study)) > 1) {           
          se <- adjust_abundance(                     
            se,
            .factor_unwanted   = study,
            .factor_of_interest = diagnosis,
            method = "combat"
          )
        }
        se
      })() |>
      identify_abundant() |> 
      keep_abundant() |> 
      (\(se){
        assay(se,"counts") <- assay(se,"counts") |>
          as.data.frame() |> 
          mutate_all(as.integer) |> 
          as.matrix()
        res <- se |> 
          test_differential_expression(
            ~ diagnosis,
            method = "DESeq2"
          ) |> 
          (\(se) se@metadata$tidybulk$DESeq2_fit)() |> 
          inner_join(
            tidybulk::pivot_transcript(se),
            by=c("transcript"=".feature")
          )
      })()  |>
      dplyr::mutate(diagnosis = diag)
  }) |>
  purrr::list_rbind() |> 
  mutate(tissue="iPSC-Derived Neuron")

### Organoid ----------------
organoid_iso <- c("ASD_15q11_13","ASD_16p11_2_del","ASD_16p11_2_dup") |>
  purrr::map(\(diag) {
    isoform_se[, grepl("Organoid",isoform_se$tissue)] |>
      (\(se) {
        se <- se[, se$diagnosis %in% c("TD", diag)]   
        se$diagnosis <- factor(se$diagnosis, levels = c("TD", diag))
        if (length(unique(se$study)) > 1) {           
          se <- adjust_abundance(                     
            se,
            .factor_unwanted   = study,
            .factor_of_interest = diagnosis,
            method = "combat"
          )
        }
        se
      })() |>
      
      identify_abundant() |> 
      keep_abundant() |> 
      (\(se){
        assay(se,"counts") <- assay(se,"counts") |>
          as.data.frame() |> 
          mutate_all(as.integer) |> 
          as.matrix()
        res <- se |> 
          test_differential_expression(
            ~ diagnosis,
            method = "DESeq2"
          ) |> 
          (\(se) se@metadata$tidybulk$DESeq2_fit)() |> 
          inner_join(
            tidybulk::pivot_transcript(se),
            by=c("transcript"=".feature")
          )
      })()  |>
      dplyr::mutate(diagnosis = diag)
  }) |>
  purrr::list_rbind() |> 
  mutate(tissue="Organoid")

## Aggregate Df -------------------
# DEG results
deg_df <- list(
  ipsc_degs,
  ipsc_npc_degs,
  ipsc_neuron_degs,
  organoid_degs
) |>
  purrr::list_rbind() 

# DEI results
dei_df <- list(
  ipsc_iso,
  ipsc_npc_iso,
  ipsc_neuron_iso,
  organoid_iso
) |>
  purrr::list_rbind() 

## Enrichment -----------------
go_term_data <- {
  options(GO_ANNOTATION_URL = "https://ftp.ebi.ac.uk/pub/databases/GO/goa/HUMAN")
  fenr::fetch_go(species = "goa_human")
}

### Gene GSEA ------------------
gene_ranks <- deg_df |>
  mutate(rank_stat = sign(log2FoldChange) * -log10(pvalue)) |>
  filter(
    is.finite(rank_stat),
    !is.na(rank_stat)
  ) |>
  (\(df) split(df, 
               interaction(df$diagnosis, 
                           df$tissue, 
                           drop = TRUE)))() |>
  purrr::map(\(grp) {
    grp |>
      slice_max(abs(rank_stat), 
                by = gene_name, 
                n = 1, 
                with_ties = FALSE) |>
      distinct(gene_name, rank_stat) |>
      tibble::deframe()
  }) |>
  (\(lst) lst[lengths(lst) > 10])()

gene_gsea_res <- map(
  gene_ranks,
  \(ranks) run_fgsea(
    ranked_genes = ranks,
    db           = "GO",
    term_data    = go_term_data,
    species      = "goa_human",
    feature_col  = "gene_symbol"
  )
) |>
  dplyr::bind_rows(.id = "group") |>
  mutate(leadingEdge = sapply(leadingEdge, paste, collapse = ", ")) |>
  filter(
    size > 10,
    padj < 0.1
  )
### Isoform GO enrichment ----------
# (DEGs filtered to P.Value < 0.05)
# list(
#   ipsc_iso,
#   ipsc_npc_iso,
#   ipsc_neuron_iso,
#   organoid_iso
# ) |>
#   purrr::list_rbind() |>
isoform_enr <- dei_df |> 
  dplyr::filter(pvalue < 0.05 & abs(log2FoldChange) > log2(1.5)) |>
  (\(df) split(df, interaction(df$diagnosis, df$tissue, drop = TRUE)))() |>
  purrr::map(\(grp) {
    run_fenr(
      selected_genes = grp |> dplyr::pull(gene_name),
      universe_genes = unique(rowData(isoform_se)$gene_name),
      db             = "GO",
      term_data      = go_term_data,
      species        = "goa_human",
      feature_col    = "gene_symbol"
    ) |>
      dplyr::mutate(
        diagnosis = unique(grp$diagnosis),
        tissue    = unique(grp$tissue)
      )
  }) |>
  dplyr::bind_rows(.id = "group") |>
  dplyr::filter(
    p_adjust  < 0.1,
    n_with_sel > 5,
    N_with    < 1000
  )

## No. of DEGs/DEIs -------------------

## Save Data --------------
# DEGs
saveRDS(deg_df,"./results/early_neurodev/deg_df.rds")
saveRDS(dei_df,"./results/early_neurodev/dei_df.rds")

# Enrichment
saveRDS(gene_gsea_res,     "./results/early_neurodev/gene_gsea_res.rds")
saveRDS(isoform_enr,  "./results/early_neurodev/isoform_enr.rds")
# Early Neurodev Analysis ----------------

## Libraries and Scripts Required -----------------
library(tidyverse)
library(tidybulk)
library(SummarizedExperiment)
library(furrr)
library(ggpubr)
library(patchwork)


invisible(lapply(
  list.files(path = "./scripts/bin/",
             pattern="*.R",full.names = TRUE),
  source))

## Import Data -----------------
gene_se       <- readRDS("./results/qc/gene_se.rds")
isoform_se       <- readRDS("./results/qc/isoform_se.rds")
microarray_se       <- readRDS("./results/qc/microarray_se.rds")

msig <- msigdbr::msigdbr(species = "human",collection = "C5")

deg_df <- readRDS("./results/early_neurodev/deg_df.rds")
dei_df <- readRDS("./results/early_neurodev/dei_df.rds")

gene_gsea_res <- readRDS("./results/early_neurodev/gene_gsea_res.rds") |> 
  separate(group,
           into=c("diagnosis","tissue"),
           sep="\\.",remove = F)

isoform_enr <- readRDS("./results/early_neurodev/isoform_enr.rds") |>
  separate(group,
           into=c("diagnosis","tissue"),
           sep="\\.",remove = F)

## Adjusting Data --------------
models <- list(
  list(tissue_filter = \(se) se[, se$tissue == "iPSCs"],
       diagnoses     = c("ASD_16p11_2_del", "ASD_16p11_2_dup"),
       model_label   = "iPSCs"),
  list(tissue_filter = \(se) se[, se$tissue == "iPSC-Derived NPC"],
       diagnoses     = c("ASD"),
       model_label   = "iPSC-Derived NPC"),
  list(tissue_filter = \(se) se[, se$tissue == "iPSC-Derived Neuron"],
       diagnoses     = c("ASD"),
       model_label   = "iPSC-Derived Neuron"),
  list(tissue_filter = \(se) se[, grepl("Organoid", se$tissue)],
       diagnoses     = c("ASD_15q11_13", "ASD_16p11_2_del", "ASD_16p11_2_dup"),
       model_label   = "Organoid")
)


# helper to harmonise assays before cbind — keeps counts_adjusted if available,
# otherwise falls back to counts only
harmonise_assays <- \(a, b) {
  has_adjusted <- \(se) "counts_adjusted" %in% SummarizedExperiment::assayNames(se)
  
  # if one has counts_adjusted and the other doesn't, drop to counts only
  if (xor(has_adjusted(a), has_adjusted(b))) {
    SummarizedExperiment::assays(a) <- SummarizedExperiment::assays(a)["counts"]
    SummarizedExperiment::assays(b) <- SummarizedExperiment::assays(b)["counts"]
  }
  
  SummarizedExperiment::cbind(a, b)
}

adjusted_se <- models |>
  furrr::future_map(\(m) {
    se_sub <- m$tissue_filter(gene_se)
    m$diagnoses |>
      purrr::map(\(diag) {
        se <- se_sub[, se_sub$diagnosis %in% c("TD", diag)]
        se$diagnosis <- factor(se$diagnosis, levels = c("TD", diag))
        
        if (length(unique(se$study)) > 1) {
          se <- adjust_abundance(
            se,
            .factor_unwanted    = study,
            .factor_of_interest = diagnosis,
            method              = "combat"
          )
        }
        se$model_label <- m$model_label
        se
      }) |>
      purrr::reduce(\(a, b) harmonise_assays(a, b[, b$diagnosis != "TD"]))
  }) |>
  purrr::reduce(harmonise_assays)

adjusted_se <- adjusted_se |> 
  (\(se){
    assay(se,"vst") <- assay(adjusted_se,"counts") |> 
      as.data.frame() |> 
      mutate_all(as.integer) |> 
      as.matrix() |> 
      DESeq2::vst()
    se
  })()

adjusted_iso_se <- models |>
  furrr::future_map(\(m) {
    se_sub <- m$tissue_filter(isoform_se)
    m$diagnoses |>
      purrr::map(\(diag) {
        se <- se_sub[, se_sub$diagnosis %in% c("TD", diag)]
        se$diagnosis <- factor(se$diagnosis, levels = c("TD", diag))
        
        if (length(unique(se$study)) > 1) {
          se <- adjust_abundance(
            se,
            .factor_unwanted    = study,
            .factor_of_interest = diagnosis,
            method              = "combat"
          )
        }
        se$model_label <- m$model_label
        se
      }) |>
      purrr::reduce(\(a, b) harmonise_assays(a, b[, b$diagnosis != "TD"]))
  }) |>
  purrr::reduce(harmonise_assays)

adjusted_iso_se <- adjusted_iso_se |> 
  (\(se){
    assay(se,"vst") <- assay(adjusted_iso_se,"counts") |> 
      as.data.frame() |> 
      mutate_all(as.integer) |> 
      as.matrix() |> 
      DESeq2::vst()
    se
  })()

adjusted_se_pca <- adjusted_se |> 
  reduce_dimensions(
    top = 5000,
    method = "pca",
    .abundance = "vst")

## Model PCA -----
adjusted_se_pca |> 
  pivot_sample() |> 
  ggplot(aes(
    x=PC1,
    y=PC2,
    fill=model_label
  ))+
  geom_point(shape=21,color="grey30",size=2.5)+
  theme_custom()+
  scale_fill_manual(
    values=c(
      "iPSCs"="#6890D0FF",
      "iPSC-Derived NPC"="#E8C8A8FF",
      "iPSC-Derived Neuron"="#9898B0FF",
      "Organoid"="#000000FF"
    )
  )+
  labs(
    fill=""
  )

## GSVA  ---------------

gsva_df <- get_gsva_scores(
  se = adjusted_se,
  assay = "vst",
  gene_sets = list(
    g1s= g1s,
    g2m= g2m,
    mitotic= mitotic,
    mitotic_exit= mitotic_exit,
    cell_cycle_general = c(g1s,g2m,mitotic,mitotic_exit),
    dna_damage_tolerance= msig |> 
      filter(gs_name == "GOBP_DNA_DAMAGE_TOLERANCE")     
    |> pull(gene_symbol),
    dna_damage= msig |> 
      filter(gs_name == "GOBP_DNA_DAMAGE_RESPONSE")          
    |> pull(gene_symbol),
    dna_repair= msig |> 
      filter(gs_name == "GOBP_DNA_REPAIR")       
    |> pull(gene_symbol),
    type_i_interferon= msig |> 
      filter(gs_name == "GOBP_TYPE_I_INTERFERON_PRODUCTION")       
    |> pull(gene_symbol),
    type_ii_interferon= msig |> 
      filter(gs_name == "GOBP_TYPE_II_INTERFERON_PRODUCTION")       
    |> pull(gene_symbol),
    
    
    type_i_interferon_response= msig |> 
      filter(gs_name == "GOBP_RESPONSE_TO_TYPE_I_INTERFERON")       
    |> pull(gene_symbol),
    type_ii_interferon_response = msig |> 
      filter(gs_name == "GOBP_RESPONSE_TO_TYPE_II_INTERFERON")       
    |> pull(gene_symbol),
    
    neuron_maturation= msig |> 
      filter(gs_name == "GOBP_NEURON_MATURATION")       
    |> pull(gene_symbol),
    neuronal_apoptosis= msig |> 
      filter(gs_name == "GOBP_NEURON_APOPTOTIC_PROCESS")       
    |> pull(gene_symbol),
    glutamatergic_synapse= msig |> 
      filter(gs_name == "GOCC_GLUTAMATERGIC_SYNAPSE")     
    |> pull(gene_symbol),
    gabaergic_synapse= msig |>
      filter(gs_name == "GOCC_GABA_ERGIC_SYNAPSE")     
    |> pull(gene_symbol),
    glutamatergic_synapse_transmission= msig |> 
      filter(gs_name == "GOBP_SYNAPTIC_TRANSMISSION_GLUTAMATERGIC")  
    |> pull(gene_symbol),
    gabaergic_synapse_transmission= msig |> 
      filter(gs_name == "GOBP_SYNAPTIC_TRANSMISSION_GABAERGIC")  
    |> pull(gene_symbol),
    cytoskeletal_organization= msig |>
      filter(gs_name == "GOBP_CYTOSKELETON_ORGANIZATION")|>
      pull(gene_symbol),
    r_loop_processing= msig |> 
      filter(gs_name == "GOBP_R_LOOP_PROCESSING")|> 
      pull(gene_symbol),
    splicing= msig |> 
      filter(gs_name == "GOBP_RNA_SPLICING")|> 
      pull(gene_symbol),
    chromatin_remodeling= msig |> 
      filter(gs_name == "GOBP_CHROMATIN_REMODELING")|> 
      pull(gene_symbol),
    chromatin_organization= msig |> 
      filter(gs_name == "GOBP_CHROMATIN_ORGANIZATION")|> 
      pull(gene_symbol),
    euchromatin= msig |> 
      filter(gs_name == "GOCC_EUCHROMATIN")|> 
      pull(gene_symbol),
    heterochromatin= msig |> 
      filter(gs_name == "GOCC_HETEROCHROMATIN")|> 
      pull(gene_symbol),
    cilium_organization= msig |> 
      filter(gs_name == "GOBP_CILIUM_ORGANIZATION")|> 
      pull(gene_symbol),
    cilium= msig |> filter(gs_name == "GOCC_CILIUM")                           |> pull(gene_symbol),
    neuroblast_proliferation= msig |> 
      filter(gs_name == "GOBP_NEUROBLAST_PROLIFERATION")|> 
      pull(gene_symbol),
    neuron_migration= msig |> 
      filter(gs_name == "GOBP_NEURON_MIGRATION")|> 
      pull(gene_symbol),
    gabaergic_neuron_differentiation = msig |> 
      filter(gs_name == "GOBP_GABAERGIC_NEURON_DIFFERENTIATION") |> 
      pull(gene_symbol),
    glutamatergic_neuron_differentiation = msig |> 
      filter(gs_name == "GOBP_GLUTAMATERGIC_NEURON_DIFFERENTIATION") |> 
      pull(gene_symbol),
    interneuron_migration = msig |> 
      filter(gs_name == "GOBP_INTERNEURON_MIGRATION") |> 
      pull(gene_symbol),
    shh_pathway = msig |> 
      filter(gs_name == "GOBP_SMOOTHENED_SIGNALING_PATHWAY") |> 
      pull(gene_symbol),
    wnt_pathway = msig |> 
      filter(gs_name == "GOBP_WNT_SIGNALING_PATHWAY") |> 
      pull(gene_symbol),
    notch_pathway = msig |> 
      filter(gs_name == "GOBP_NOTCH_SIGNALING_PATHWAY") |> 
      pull(gene_symbol),
    bmp_pathway = msig |> 
      filter(gs_name == "GOBP_RESPONSE_TO_BMP") |> 
      pull(gene_symbol),
    fgf_pathway = msig |> 
      filter(gs_name == "GOBP_FIBROBLAST_GROWTH_FACTOR_RECEPTOR_SIGNALING_PATHWAY") |> 
      pull(gene_symbol),
    reelin_pathway = msig |> 
      filter(gs_name == "GOBP_REELIN_MEDIATED_SIGNALING_PATHWAY") |> 
      pull(gene_symbol),
    vesicle_transport = msig |> 
      filter(gs_name == "GOBP_VESICLE_MEDIATED_TRANSPORT") |> 
      pull(gene_symbol),
    intraciliary_transport = msig |> 
      filter(gs_name == "GOBP_INTRACILIARY_TRANSPORT") |> 
      pull(gene_symbol),
    golgi_vesicle_transport = msig |> 
      filter(gs_name == "GOBP_GOLGI_VESICLE_TRANSPORT") |> 
      pull(gene_symbol),
    recycling_endosome = msig |> 
      filter(gs_name == "GOCC_RECYCLING_ENDOSOME") |> 
      pull(gene_symbol),
    synaptic_vesicle_recycling = msig |>
      filter(gs_name == "GOBP_SYNAPTIC_VESICLE_RECYCLING") |>
      pull(gene_symbol),
    synaptic_vesicle_transport = msig |>
      filter(gs_name == "GOBP_SYNAPTIC_VESICLE_TRANSPORT") |>
      pull(gene_symbol),
    synaptic_vesicle_maturation = msig |>
      filter(gs_name == "GOBP_SYNAPTIC_VESICLE_MATURATION") |>
      pull(gene_symbol),
    cell_migration = msig |>
      filter(gs_name == "GOBP_CELL_MIGRATION") |>
      pull(gene_symbol),
    
    # Golgi follow up
    er_to_golgi = msig |> 
      filter(gs_name == "GOBP_ENDOPLASMIC_RETICULUM_TO_GOLGI_VESICLE_MEDIATED_TRANSPORT") |> 
      pull(gene_symbol),
    
    copii_er_to_golgi = msig |> 
      filter(gs_name == "GOCC_COPII_COATED_ER_TO_GOLGI_TRANSPORT_VESICLE") |> 
      pull(gene_symbol),
    
    ergic = msig |> 
      filter(gs_name == "GOCC_ENDOPLASMIC_RETICULUM_GOLGI_INTERMEDIATE_COMPARTMENT") |> 
      pull(gene_symbol),
    
    intra_golgi = msig |> 
      filter(gs_name == "GOBP_INTRA_GOLGI_VESICLE_MEDIATED_TRANSPORT") |> 
      pull(gene_symbol),
    
    retrograde_golgi_to_er = msig |> 
      filter(gs_name == "GOBP_RETROGRADE_VESICLE_MEDIATED_TRANSPORT_GOLGI_TO_ENDOPLASMIC_RETICULUM") |> 
      pull(gene_symbol),
    
    post_golgi = msig |> 
      filter(gs_name == "GOBP_POST_GOLGI_VESICLE_MEDIATED_TRANSPORT") |> 
      pull(gene_symbol),
    
    golgi_to_pm = msig |> 
      filter(gs_name == "GOBP_GOLGI_TO_PLASMA_MEMBRANE_TRANSPORT") |> 
      pull(gene_symbol),
    
    golgi_to_pm_protein = msig |> 
      filter(gs_name == "GOBP_GOLGI_TO_PLASMA_MEMBRANE_PROTEIN_TRANSPORT") |> 
      pull(gene_symbol),
    
    golgi_to_endosome = msig |> 
      filter(gs_name == "GOBP_GOLGI_TO_ENDOSOME_TRANSPORT") |> 
      pull(gene_symbol),
    
    golgi_to_lysosome = msig |> 
      filter(gs_name == "GOBP_GOLGI_TO_LYSOSOME_TRANSPORT") |> 
      pull(gene_symbol),
    
    tgn_transport_vesicle = msig |> 
      filter(gs_name == "GOCC_TRANS_GOLGI_NETWORK_TRANSPORT_VESICLE") |> 
      pull(gene_symbol),
    
    retrograde_endosome_to_golgi = msig |> 
      filter(gs_name == "GOBP_RETROGRADE_TRANSPORT_ENDOSOME_TO_GOLGI") |> 
      pull(gene_symbol),
    
    early_endosome_to_golgi = msig |> 
      filter(gs_name == "GOBP_EARLY_ENDOSOME_TO_GOLGI_TRANSPORT") |> 
      pull(gene_symbol),
    
    late_endosome_to_golgi = msig |> 
      filter(gs_name == "GOBP_LATE_ENDOSOME_TO_GOLGI_TRANSPORT") |> 
      pull(gene_symbol),
    
    endosome_to_lysosome = msig |> 
      filter(gs_name == "GOBP_ENDOSOME_TO_LYSOSOME_TRANSPORT") |> 
      pull(gene_symbol),
    
    lysosomal_transport = msig |> 
      filter(gs_name == "GOBP_LYSOSOMAL_TRANSPORT") |> 
      pull(gene_symbol),
    
    lysosomal_lumen_acidification = msig |> 
      filter(gs_name == "GOBP_LYSOSOMAL_LUMEN_ACIDIFICATION") |> 
      pull(gene_symbol),
    synaptic_vesicle_lumen_acidification = msig |> 
      filter(gs_name == "GOBP_SYNAPTIC_VESICLE_LUMEN_ACIDIFICATION") |> 
      pull(gene_symbol),
    apical_basal = msig |> 
      filter(gs_name == "GOBP_ESTABLISHMENT_OF_EPITHELIAL_CELL_APICAL_BASAL_POLARITY") |> 
      pull(gene_symbol),
    synaptic_vesicle_membrane = msig |> 
      filter(gs_name == "GOCC_SYNAPTIC_VESICLE_MEMBRANE") |> 
      pull(gene_symbol),
    cadherin_binding = msig |> 
      filter(gs_name == "GOMF_CADHERIN_BINDING") |> 
      pull(gene_symbol),
    integrin_binding = msig |> 
      filter(gs_name == "GOMF_INTEGRIN_BINDING") |> 
      pull(gene_symbol),
    tight_junction = msig |> 
      filter(gs_name == "GOCC_TIGHT_JUNCTION") |> 
      pull(gene_symbol),
    cell_cell_adhesion = msig |> 
      filter(gs_name == "GOBP_CELL_CELL_ADHESION") |> 
      pull(gene_symbol),
    cell_matrix_adhesion = msig |> 
      filter(gs_name == "GOBP_CELL_MATRIX_ADHESION") |> 
      pull(gene_symbol),
    actin_myosin = msig |> 
      filter(gs_name == "GOBP_ACTIN_MYOSIN_FILAMENT_SLIDING") |> 
      pull(gene_symbol),
    non_motile_cilium_assembly = msig |> 
      filter(gs_name == "GOBP_NON_MOTILE_CILIUM_ASSEMBLY") |> 
      pull(gene_symbol),
    constituitive_heterochromatin_formation = msig |> 
      filter(gs_name == "GOBP_CONSTITUTIVE_HETEROCHROMATIN_FORMATION") |> 
      pull(gene_symbol),
    facultative_heterochromatin_formation = msig |> 
      filter(gs_name == "GOBP_FACULTATIVE_HETEROCHROMATIN_FORMATION") |> 
      pull(gene_symbol),
    mhc_i = msig |> 
      filter(gs_name == "GOCC_MHC_CLASS_I_PROTEIN_COMPLEX") |> 
      pull(gene_symbol),
    mhc_ii = msig |> 
      filter(gs_name == "GOCC_MHC_CLASS_II_PROTEIN_COMPLEX") |> 
      pull(gene_symbol),
    dorsal_ventral = msig |> 
      filter(gs_name == "GOBP_DORSAL_VENTRAL_PATTERN_FORMATION") |> 
      pull(gene_symbol),
    anterior_posterior = msig |> 
      filter(gs_name == "GOBP_ANTERIOR_POSTERIOR_PATTERN_SPECIFICATION") |> 
      pull(gene_symbol),
    gap_junction = msig |> 
      filter(gs_name == "GOCC_GAP_JUNCTION") |> 
      pull(gene_symbol),
    gap_junction_activity = msig |> 
      filter(gs_name == "GOMF_GAP_JUNCTION_CHANNEL_ACTIVITY") |> 
      pull(gene_symbol),
    rtk_binding = msig |> 
      filter(gs_name == "GOMF_RECEPTOR_TYROSINE_KINASE_BINDING") |> 
      pull(gene_symbol),
    
    rho_signal_transduction = msig |> 
      filter(gs_name == "GOBP_RHO_PROTEIN_SIGNAL_TRANSDUCTION") |> 
      pull(gene_symbol),
    
    adherens_junction = msig |> 
      filter(gs_name == "GOCC_ADHERENS_JUNCTION") |> 
      pull(gene_symbol),
    
    swi_snf_complex = msig |> 
      filter(gs_name == "GOCC_SWI_SNF_COMPLEX") |> 
      pull(gene_symbol),
    
    receptor_internalization = msig |> 
      filter(gs_name == "GOBP_RECEPTOR_INTERNALIZATION") |> 
      pull(gene_symbol),
    
    cgas_sting_pathway = msig |> 
      filter(gs_name == "GOBP_CGAS_STING_SIGNALING_PATHWAY") |> 
      pull(gene_symbol),
    
    g_protein_receptor_internalization = msig |> 
      filter(gs_name == "GOBP_G_PROTEIN_COUPLED_RECEPTOR_INTERNALIZATION") |> 
      pull(gene_symbol),
    
    type_i_interferon_binding = msig |> 
      filter(gs_name == "GOMF_TYPE_I_INTERFERON_RECEPTOR_BINDING") |> 
      pull(gene_symbol),
    dna_damage_signal_transduction = msig |> 
      filter(gs_name == "GOBP_SIGNAL_TRANSDUCTION_IN_RESPONSE_TO_DNA_DAMAGE") |> 
      pull(gene_symbol),
    dna_damage_sensor_activity = msig |> 
      filter(gs_name == "GOMF_DNA_DAMAGE_SENSOR_ACTIVITY") |> 
      pull(gene_symbol),
    er_to_golgi_transport_vesicle = msig |> 
      filter(gs_name == "GOCC_COPII_COATED_ER_TO_GOLGI_TRANSPORT_VESICLE") |> 
      pull(gene_symbol),
    stem_cell_proliferation = msig |> 
      filter(gs_name == "GOBP_STEM_CELL_PROLIFERATION") |> 
      pull(gene_symbol),
    neuronal_stem_cell_population_maintenance = msig |> 
      filter(gs_name == "GOBP_NEURONAL_STEM_CELL_POPULATION_MAINTENANCE") |> 
      pull(gene_symbol),
    regulation_of_stem_cell_population_maintenance = msig |> 
      filter(gs_name == "GOBP_REGULATION_OF_STEM_CELL_POPULATION_MAINTENANCE") |> 
      pull(gene_symbol)
  )
) |>
  mutate(model_label = factor(model_label, levels = c(
    "iPSCs",
    "iPSC-Derived NPC",
    "iPSC-Derived Neuron",
    "Organoid"
  )))

## No. of Samples -----------
## No. of Samples --------
adjusted_se_pca |>
  pivot_sample() |>
  group_by(model_label, diagnosis) |>
  reframe(
    n_study = n_distinct(study),
    n = n()
  ) |>
  tidyr::complete(
    model_label,
    diagnosis,
    fill = list(n_study = 0, n = 0)
  ) |>
  ggplot(
    aes(
      x = model_label,
      y = diagnosis,
      fill = n
    )
  ) +
  geom_tile(
    color = "black",
    linewidth = 0.5
  ) +
  geom_text(
    aes(
      label = n,
      color = n > max(n) / 2
    ),
    size = 4
  ) +
  scale_color_manual(
    values = c("TRUE" = "white", "FALSE" = "black"),
    guide = "none"
  ) +
  scale_fill_gradientn(
    colors = palettes$mako |> rev()
  ) +
  scale_y_discrete(
    labels = \(x) {
      list(
        "TD"              = "TD",
        "ASD_16p11_2_del" = expression("ASD 16p11.2"[del])[[1]],
        "ASD_16p11_2_dup" = expression("ASD 16p11.2"[dup])[[1]],
        "ASD"             = expression("ASD")[[1]],
        "ASD_15q11_13"    = expression("ASD 15q11-13"[dup])[[1]]
      )[x] |>
        as.expression()
    }
  ) +
  theme_custom() +
  theme(
    legend.position = "right",
    legend.title.position = "top"
  ) +
  labs(
    x = "",
    y = "",
    fill = "No. of Samples"
  ) +
  coord_flip()

## No. of Samples Bar --------
adjusted_se_pca |>
  pivot_sample() |>
  group_by(model_label, diagnosis) |>
  reframe(
    n_study = n_distinct(study),
    n = n()
  ) |>
  mutate(
    diagnosis = tidytext::reorder_within(
      diagnosis,
      by = n,
      within = model_label
    )
  ) |>
  ggplot(
    aes(
      y = diagnosis,
      x = n,
      fill = n
    )
  ) +
  geom_col() +
  geom_text(
    data = \(d) dplyr::filter(d, n_study > 1),
    aes(label = "\u2605"),
    hjust = -0.3,
    size = 4
  ) +
  theme_custom() +
  facet_wrap(
    ~model_label,
    ncol = 1,
    scales = "free_y",
    space = "free_y"
  ) +
  tidytext::scale_y_reordered(
    labels = \(x) {
      list(
        "TD"              = "TD",
        "ASD_16p11_2_del" = expression("ASD 16p11.2"[del])[[1]],
        "ASD_16p11_2_dup" = expression("ASD 16p11.2"[dup])[[1]],
        "ASD"             = expression("ASD")[[1]],
        "ASD_15q11_13"    = expression("ASD 15q11-13"[dup])[[1]]
      )[sub("___.+$", "", x)] |>
        as.expression()
    }
  ) +
  scale_x_continuous(
    expand = expansion(mult = c(0, 0.08))
  ) +
  scale_fill_gradientn(colors = palettes$mako |> rev()) +
  theme(
    legend.position = "bottom",
    legend.title.position = "top"
  )+
  labs(caption = "\u2605 = more than one study",x="No. of Samples",
       y="",
       fill="No. of Samples")

## No. of DEGs/DEIs ----------------
bind_rows(
  deg_df |> filter(pvalue < 0.05 & abs(log2FoldChange) > log2(1.5)) |> mutate(type = "No. of DEGs"),
  dei_df |> filter(pvalue < 0.05 & abs(log2FoldChange) > log2(1.5)) |> mutate(type = "No. of DEIs")
) |>
  mutate(direction = ifelse(log2FoldChange > 0, "Up", "Down")) |>
  dplyr::count(tissue, diagnosis, type) |>
  group_by(tissue, type) |>
  mutate(total = sum(n)) |>
  ungroup() |>
  mutate(
    tissue = factor(tissue, levels = c(
      "iPSCs",
      "iPSC-Derived NPC",
      "iPSC-Derived Neuron",
      "Organoid"
    )),
    type = factor(type, levels = c("No. of DEGs", "No. of DEIs"))
  ) |>
  ggplot(aes(x = n, y = diagnosis, fill = diagnosis)) +
  geom_col() +
  facet_grid(
    tissue ~ type,
    scales = "free",
    space = "free_y"
  ) +
  
  coord_cartesian(clip = "off") +
  scale_fill_manual(
    values = c(
      "ASD_16p11_2_del" = "#A8CDECFF",
      "ASD_16p11_2_dup" = "#9B6981FF",
      "ASD"             = "#e19894",
      "ASD_15q11_13"    = "#7887A4FF"
    ),
    labels = c(
      "ASD_16p11_2_del" = expression("ASD 16p11.2"[del]),
      "ASD_16p11_2_dup" = expression("ASD 16p11.2"[dup]),
      "ASD"             = expression("ASD"),
      "ASD_15q11_13"    = expression("ASD 15q11-13")
    )
  ) +
  theme_custom() +
  theme(
    legend.position = "bottom",
    #strip.text.y.right = element_text(angle = 0, hjust = 0),
    #strip.background = element_blank(),
    strip.placement = "outside",
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank()
  ) +
  labs(y = "", x = "No. of DEGs/DEIs", fill = "") +
  guides(fill = guide_legend(nrow = 1))

## DEG/DEI Gene Overlap -----
deg_df |> 
  filter(pvalue<0.05 & abs(log2FoldChange) > log2(1.5)) |> 
  mutate(combo=paste(tissue,diagnosis,"Gene",sep= ":")) |> 
  distinct(combo,gene_name) |> 
  (\(df) split(df$gene_name,df$combo))() |> 
  c(
    dei_df |> 
      filter(pvalue<0.05 & abs(log2FoldChange) > log2(1.5)) |> 
      mutate(combo=paste(tissue,diagnosis,"Isoform",sep= ":")) |> 
      distinct(combo,gene_name) |> 
      (\(df) split(df$gene_name,df$combo))()
  ) |> 
  get_pairwise_overlaps() |> 
  separate(source,into=c(
    "source_tissue",
    "source_diagnosis",
    "source_level"
  ),
  sep=":") |> 
  separate(target,into=c(
    "target_tissue",
    "target_diagnosis",
    "target_level"
  ),
  sep=":") |> 
  filter(source_tissue ==  target_tissue) |> 
  filter(source_diagnosis ==  target_diagnosis) |> 
  ggplot(
    aes(
      y = source_diagnosis,
      x = jaccard,
      fill = jaccard
    )
  ) +
  geom_col() +
  theme_custom() +
  facet_wrap(
    ~source_tissue,
    ncol = 1,
    scales = "free_y",
    space = "free_y"
  ) +
  tidytext::scale_y_reordered(
    labels = \(x) {
      list(
        "TD"              = "TD",
        "ASD_16p11_2_del" = expression("ASD 16p11.2"[del])[[1]],
        "ASD_16p11_2_dup" = expression("ASD 16p11.2"[dup])[[1]],
        "ASD"             = expression("ASD")[[1]],
        "ASD_15q11_13"    = expression("ASD 15q11-13"[dup])[[1]]
      )[sub("___.+$", "", x)] |>
        as.expression()
    }
  ) +
  scale_x_continuous(
    expand = expansion(mult = c(0, 0.08))
  ) +
  scale_fill_gradientn(colors = palettes$magma |> rev(),
                       breaks=c(0,.25,0.5),
                       limits=c(0,0.5),
                       oob=scales::squish) +
  theme(
    legend.position = "bottom",
    legend.title.position = "top"
  )+
  labs(y="",
       x = "Jaccard Coef.",
       fill="Jaccard Coef.",
       title="Gene")

## DEG/DEI Gene Overlap -----
gene_gsea_res |> 
  mutate(combo=paste(tissue,diagnosis,"Gene",sep= ":")) |> 
  distinct(combo,term_name) |> 
  (\(df) split(df$term_name,df$combo))() |> 
  c(
    isoform_enr |> 
      mutate(combo=paste(tissue,diagnosis,"Isoform",sep= ":")) |> 
      distinct(combo,term_name) |> 
      (\(df) split(df$term_name,df$combo))()
  ) |> 
  get_pairwise_overlaps() |> 
  separate(source,into=c(
    "source_tissue",
    "source_diagnosis",
    "source_level"
  ),
  sep=":") |> 
  separate(target,into=c(
    "target_tissue",
    "target_diagnosis",
    "target_level"
  ),
  sep=":") |> 
  filter(source_tissue ==  target_tissue) |> 
  filter(source_diagnosis ==  target_diagnosis) |> 
  ggplot(
    aes(
      y = source_diagnosis,
      x = jaccard,
      fill = jaccard
    )
  ) +
  geom_col() +
  theme_custom() +
  facet_wrap(
    ~source_tissue,
    ncol = 1,
    scales = "free_y",
    space = "free_y"
  ) +
  tidytext::scale_y_reordered(
    labels = \(x) {
      list(
        "TD"              = "TD",
        "ASD_16p11_2_del" = expression("ASD 16p11.2"[del])[[1]],
        "ASD_16p11_2_dup" = expression("ASD 16p11.2"[dup])[[1]],
        "ASD"             = expression("ASD")[[1]],
        "ASD_15q11_13"    = expression("ASD 15q11-13"[dup])[[1]]
      )[sub("___.+$", "", x)] |>
        as.expression()
    }
  ) +
  scale_x_continuous(
    expand = expansion(mult = c(0, 0.08))
  ) +
  scale_fill_gradientn(colors = palettes$magma |> rev(),
                       breaks=c(0,.25,0.5),
                       limits=c(0,0.5),
                       oob=scales::squish) +
  theme(
    legend.position = "bottom",
    legend.title.position = "top"
  )+
  labs(y="",
       x = "Jaccard Coef.",
       fill="Jaccard Coef.",
       title="Pathways")

## Gene-level terms ---------

gene_p <- gene_gsea_res |>
  mutate(combo = paste(tissue, diagnosis, sep = ":")) |>
  dplyr::select(combo, term_name, gene_padj = padj)

iso_p <- isoform_enr |>
  mutate(combo = paste(tissue, diagnosis, sep = ":")) |>
  dplyr::select(combo, term_name, iso_padj = p_adjust)

# terms in gene only
x <- gene_p |>
  anti_join(iso_p, by = c("combo", "term_name")) |>
  group_by(term_name) |>
  reframe(
    n = n(),
    median_gene_padj = median(gene_padj)
  )|> 
  filter(n>1)

# terms in isoform only
y <- iso_p |>
  anti_join(gene_p, by = c("combo", "term_name")) |>
  group_by(term_name) |>
  reframe(
    n = n(),
    median_iso_padj = median(iso_padj)
  )|> 
  filter(n>1)

# terms in both
z <- gene_p |>
  inner_join(iso_p, by = c("combo", "term_name")) |>
  group_by(term_name) |>
  reframe(
    n = n(),
    median_gene_padj = median(gene_padj),
    median_iso_padj = median(iso_padj)
  ) |> 
  rowwise() |> 
  mutate(med_across=median(
    c(median_gene_padj,
    median_iso_padj
  ))) |> 
  ungroup() |> 
  filter(n>1)

gene_pathway_overlaps <- gene_gsea_res |> 
  separate_rows(leadingEdge,sep=",") |> 
  (\(df) split(df$leadingEdge,df$term_name))() |> 
  map(~.x |> unique()) |> 
  get_pairwise_overlaps() 


isoform_pathway_overlaps <- isoform_enr |> 
  separate_rows(ids,sep=", ") |> 
  (\(df) split(df$ids,df$term_name))() |> 
  map(~.x |> unique()) |> 
  get_pairwise_overlaps() 

gene_pathway_clusters <- gene_pathway_overlaps |>
  dplyr::filter(jaccard > 0.3) |>
  dplyr::select(source, target, overlap, jaccard, num_shared) |>
  tidygraph::as_tbl_graph(directed = FALSE) |>
  dplyr::mutate(
    degree  = tidygraph::centrality_degree(),
    cluster = tidygraph::group_leiden(
      weights            = jaccard,
      objective_function = "modularity"
    ) |>
      factor()
  ) |> 
  as_data_frame() |> 
  group_by(cluster) |> 
  mutate(n_terms = n()) |> 
  ungroup() |> 
  filter(n_terms>5) |> 
  arrange(cluster,desc(degree)) 
  # group_by(cluster) |> 
  # arrange(cluster,desc(degree)) |> 
  # slice_head(n=3)

gene_pathway_clusters <- gene_pathway_clusters |> 
  mutate(cluster_label = case_when(
    cluster == 1 ~ "Spliceosome",
    cluster == 2 ~ "Proteasome",
    cluster == 3 ~ "Ribosomal function",
    cluster == 4 ~ "ESCRT complex and autophagosome",
    cluster == 5 ~ "RNA polymerase activity",
    cluster == 6 ~ "Glutamatergic signaling",
    cluster == 7 ~ "Vesicle acidification",
    cluster == 8 ~ "Translation initiation",
    cluster == 9 ~ "Anaphase-promoting complex",
    cluster == 10 ~ "Axon Guidance",
    cluster == 11 ~ "Integrator Complex",
    cluster == 12 ~ "DNA repair and chromatin remodelers"
  ))

isoform_pathway_clusters <- isoform_pathway_overlaps |>
  dplyr::filter(jaccard > 0.3) |>
  dplyr::select(source, target, overlap, jaccard, num_shared) |>
  tidygraph::as_tbl_graph(directed = FALSE) |>
  dplyr::mutate(
    degree  = tidygraph::centrality_degree(),
    cluster = tidygraph::group_leiden(
      weights            = jaccard,
      objective_function = "modularity"
    ) |>
      factor()
  ) |> 
  as_data_frame() |> 
  group_by(cluster) |> 
  mutate(n_terms = n()) |> 
  ungroup() |> 
  filter(n_terms>5) |>
  arrange(cluster,desc(degree)) 

isoform_pathway_clusters <- isoform_pathway_clusters |> 
  mutate(cluster_label = case_when(
    cluster == 1 ~ "Spliceosome",
    cluster == 2 ~ "Proteasome",
    cluster == 3 ~ "Ion transport",
    cluster == 4 ~ "DNA repair and chromatin remodelers",
    cluster == 5 ~ "Vesicle acidification",
    cluster == 6 ~ "RNA polymerase activity",
    cluster == 7 ~ "Ribosomal subunits",
    cluster == 8 ~ "cAMP-dependent kinase activity",
    cluster == 9 ~ "Exosomes",
    cluster == 10 ~ "Calcium transport",
    cluster == 11 ~ "Cilia",
    cluster == 12 ~ "Neuronal adhesion",
    cluster == 13 ~ "Amino acid transport",
    cluster == 14 ~ "Transcription initiation",
    cluster == 15 ~ "Translation initiation",
    cluster == 16 ~ "Glutamate signaling",
    cluster == 17 ~ "Semaphorin signaling",
    cluster == 18 ~ "ESCRT complex",
    cluster == 19 ~ "Calcium-dependent vesicle activity",
    cluster == 20 ~ "Cadherin",
    cluster == 21 ~ "Complex I",
    cluster == 22 ~ "Anaphase-promoting complex",
    cluster == 23 ~ "Cul4-RING E3 ubiquitin ligase complex",
    cluster == 24 ~ "Telomere binding",
    cluster == 25 ~ "Histone H3K14 acetyltransferase activity",
    cluster == 26 ~ "miRNA processing",
    cluster == 27 ~ "Pseudouridine synthesis"
  ))
## Save point! ------
saveRDS(adjusted_se,file="./results/early_neurodev/adjusted_se.rds")

saveRDS(gsva_df,file="./results/early_neurodev/gsva_df.rds")

saveRDS(gene_pathway_overlaps,file="./results/early_neurodev/gene_pathway_overlaps.rds")
saveRDS(isoform_pathway_overlaps,file="./results/early_neurodev/isoform_pathway_overlaps.rds")

saveRDS(gene_pathway_clusters,file="./results/early_neurodev/gene_pathway_clusters.rds")
saveRDS(isoform_pathway_clusters,file="./results/early_neurodev/isoform_pathway_clusters.rds")


## Which path is first? ----------------
gene_path_ranked <- gene_gsea_res |> 
  inner_join(gene_pathway_clusters,
             by=c("term_name"="name")) |> 
  mutate(
    tissue      = factor(tissue, levels = c(
      "iPSCs",
      "iPSC-Derived NPC",
      "iPSC-Derived Neuron",
      "Organoid"
    )),
    model_rank = as.numeric(tissue)) |> 
  group_by(cluster_label) |> 
  reframe(
    n_diag=n_distinct(diagnosis),
    n_tissue=n_distinct(tissue),
    n_dir=n_distinct(sign(NES)),
    med_logp=median(-log10(padj)),
    med_rank = mean(model_rank),
    early = weighted.mean(-log10(padj+1e-10),1/model_rank),
    n_terms=n_distinct(term_name))


isoform_path_ranked <- isoform_enr |> 
  inner_join(isoform_pathway_clusters,
             by=c("term_name"="name")) |> 
  mutate(
    tissue      = factor(tissue, levels = c(
      "iPSCs",
      "iPSC-Derived NPC",
      "iPSC-Derived Neuron",
      "Organoid"
    )),
    model_rank = as.numeric(tissue)) |> 
  group_by(cluster_label) |> 
  reframe(
    n_diag=n_distinct(diagnosis),
    n_tissue=n_distinct(tissue),
    med_logp=median(-log10(p_adjust)),
    med_rank = mean(model_rank),
    early = weighted.mean(-log10(p_adjust+1e-10),1/model_rank),
    n_terms=n_distinct(term_name)) 



gene_path_ranked |>
  ggplot(
    aes(
      x = reorder(cluster_label, med_rank),
      y = 1,
      fill = med_rank
    )
  ) +
  geom_tile() +
  scale_fill_gradientn(
    colors = palettes$dream |> rev()
    #colors = palettes$mako |> rev()
  ) +
  theme_custom() +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    plot.margin = margin(
      t = 5,
      r = 5,
      b = 5,
      l = 150
    )
  ) +
  labs(
    x = "",
    y = "",
    fill = "Median rank",
    title="Gene"
  )


isoform_path_ranked |>
  ggplot(
    aes(
      x = reorder(cluster_label, med_rank),
      y = 1,
      fill = med_rank
    )
  ) +
  geom_tile() +
  scale_fill_gradientn(
    colors = palettes$dream |> rev()
    #colors = palettes$mako |> rev()
  ) +
  theme_custom() +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    plot.margin = margin(
      t = 5,
      r = 5,
      b = 5,
      l = 150
    )
  ) +
  labs(
    x = "",
    y = "",
    fill = "Median rank",
    title="Isoform"
  )

## GSVA Plots --------

#### iPSCs Chromatin State -------------
ipsc_chrom_plot <- gsva_df |> 
  mutate(ei = glutamatergic_synapse_transmission - gabaergic_synapse_transmission) |> 
  mutate(eu_het = euchromatin - heterochromatin) |> 
  filter(model_label=="iPSCs") |> 
  ggplot(aes(
    x = diagnosis,
    y = eu_het,
    fill = diagnosis,
    color = diagnosis
  )) +
  geom_jitter(alpha=.1)+
  geom_boxplot(color="black") +
  ggpubr::stat_compare_means(
    ref.group = "TD",
    method = "t.test",
    label = "p.signif",
    hide.ns = F  
  ) +
  scale_y_continuous(expand = c(0,.02))+
  scale_x_discrete(labels = c(
    "TD"              = "TD",
    "ASD_16p11_2_del" = expression("ASD 16p11.2"[del]),
    "ASD_16p11_2_dup" = expression("ASD 16p11.2"[dup]),
    "ASD"             = expression("ASD"),
    "ASD_15q11_13"    = expression("ASD 15q11-13")
  ))+
  facet_wrap(~ model_label, scales = "free_x", nrow = 1)+
  scale_fill_manual(values = c(
    "TD"              = "#5399b0",
    "ASD_16p11_2_del" = "#A8CDECFF",
    "ASD_16p11_2_dup" = "#9B6981FF",
    "ASD"             = "#e19894",
    "ASD_15q11_13"    = "#7887A4FF"
  ),
  labels = c(
    "ASD_16p11_2_del" = expression("ASD 16p11.2"[del]),
    "ASD_16p11_2_dup" = expression("ASD 16p11.2"[dup]),
    "ASD"             = expression("ASD"),
    "ASD_15q11_13"    = expression("ASD 15q11-13")
  )) +
  scale_color_manual(values = c(
    "TD"              = "#5399b0",
    "ASD_16p11_2_del" = "#A8CDECFF",
    "ASD_16p11_2_dup" = "#9B6981FF",
    "ASD"             = "#e19894",
    "ASD_15q11_13"    = "#7887A4FF"
  ),
  labels = c(
    "ASD_16p11_2_del" = expression("ASD 16p11.2"[del]),
    "ASD_16p11_2_dup" = expression("ASD 16p11.2"[dup]),
    "ASD"             = expression("ASD"),
    "ASD_15q11_13"    = expression("ASD 15q11-13")
  )) +
  theme_custom() +
  guides(color="none")+
  labs(x = "", y = "Euchromatin Ratio", fill = "")
ipsc_chrom_plot

#### iPSC master regulator Tfs ----------
master_tfs <- c("PAX6","SOX1","SOX2","SOX3","OXT2","GPX2","ZIC1","ZIC3")


ipsc_tf_plot <- adjusted_se[rowData(adjusted_se)$gene_name %in% master_tfs,] |> 
  pivot_se() |>
  group_by(.sample) |> 
  reframe(goi=median(vst),
          model_label,
          diagnosis) |> 
  filter(model_label=="iPSCs") |> 
  ggplot(aes(
    x = diagnosis,
    y = goi,
    fill = diagnosis,
    color = diagnosis
  )) +
  geom_jitter(alpha=.1)+
  geom_boxplot(color="black") +
  ggpubr::stat_compare_means(
    ref.group = "TD",
    method = "t.test",
    label = "p.signif",
    hide.ns = F  
  ) +
  scale_y_continuous(expand = c(0,1))+
  scale_x_discrete(labels = c(
    "TD"              = "TD",
    "ASD_16p11_2_del" = expression("ASD 16p11.2"[del]),
    "ASD_16p11_2_dup" = expression("ASD 16p11.2"[dup]),
    "ASD"             = expression("ASD"),
    "ASD_15q11_13"    = expression("ASD 15q11-13")
  ))+
  facet_wrap(~ model_label, scales = "free_x", nrow = 1)+
  scale_fill_manual(values = c(
    "TD"              = "#5399b0",
    "ASD_16p11_2_del" = "#A8CDECFF",
    "ASD_16p11_2_dup" = "#9B6981FF",
    "ASD"             = "#e19894",
    "ASD_15q11_13"    = "#7887A4FF"
  ),
  labels = c(
    "ASD_16p11_2_del" = expression("ASD 16p11.2"[del]),
    "ASD_16p11_2_dup" = expression("ASD 16p11.2"[dup]),
    "ASD"             = expression("ASD"),
    "ASD_15q11_13"    = expression("ASD 15q11-13")
  )) +
  scale_color_manual(values = c(
    "TD"              = "#5399b0",
    "ASD_16p11_2_del" = "#A8CDECFF",
    "ASD_16p11_2_dup" = "#9B6981FF",
    "ASD"             = "#e19894",
    "ASD_15q11_13"    = "#7887A4FF"
  ),
  labels = c(
    "ASD_16p11_2_del" = expression("ASD 16p11.2"[del]),
    "ASD_16p11_2_dup" = expression("ASD 16p11.2"[dup]),
    "ASD"             = expression("ASD"),
    "ASD_15q11_13"    = expression("ASD 15q11-13")
  )) +
  theme_custom() +
  guides(color="none")+
  labs(x = "",
       y = expression("Master TFs"),
       fill = "")

ipsc_tf_plot

#### iPSCs Apical/Basal -------------
ipsc_apical_basal_plot <- gsva_df |> 
  mutate(ei = glutamatergic_synapse_transmission - gabaergic_synapse_transmission) |> 
  mutate(eu_het = euchromatin - heterochromatin) |> 
  filter(model_label=="iPSCs") |> 
  ggplot(aes(
    x = diagnosis,
    y = apical_basal,
    fill = diagnosis,
    color = diagnosis
  )) +
  geom_jitter(alpha=.1)+
  geom_boxplot(color="black") +
  ggpubr::stat_compare_means(
    ref.group = "TD",
    method = "t.test",
    label = "p.signif",
    hide.ns = F  
  ) +
  scale_y_continuous(expand = c(0,.1))+
  scale_x_discrete(labels = c(
    "TD"              = "TD",
    "ASD_16p11_2_del" = expression("ASD 16p11.2"[del]),
    "ASD_16p11_2_dup" = expression("ASD 16p11.2"[dup]),
    "ASD"             = expression("ASD"),
    "ASD_15q11_13"    = expression("ASD 15q11-13")
  ))+
  facet_wrap(~ model_label, scales = "free_x", nrow = 1)+
  scale_fill_manual(values = c(
    "TD"              = "#5399b0",
    "ASD_16p11_2_del" = "#A8CDECFF",
    "ASD_16p11_2_dup" = "#9B6981FF",
    "ASD"             = "#e19894",
    "ASD_15q11_13"    = "#7887A4FF"
  ),
  labels = c(
    "ASD_16p11_2_del" = expression("ASD 16p11.2"[del]),
    "ASD_16p11_2_dup" = expression("ASD 16p11.2"[dup]),
    "ASD"             = expression("ASD"),
    "ASD_15q11_13"    = expression("ASD 15q11-13")
  )) +
  scale_color_manual(values = c(
    "TD"              = "#5399b0",
    "ASD_16p11_2_del" = "#A8CDECFF",
    "ASD_16p11_2_dup" = "#9B6981FF",
    "ASD"             = "#e19894",
    "ASD_15q11_13"    = "#7887A4FF"
  ),
  labels = c(
    "ASD_16p11_2_del" = expression("ASD 16p11.2"[del]),
    "ASD_16p11_2_dup" = expression("ASD 16p11.2"[dup]),
    "ASD"             = expression("ASD"),
    "ASD_15q11_13"    = expression("ASD 15q11-13")
  )) +
  theme_custom() +
  guides(color="none")+
  labs(x = "", y = "Apical Basal Polarity", fill = "")

ipsc_apical_basal_plot

#### NPC/Neuron Mitosis -------
pathways <- c(
  # "gabaergic_neuron_differentiation",
  # "glutamatergic_neuron_differentiation",
  #"g1s",
  #"g2m",
  "mitotic"
  #"mitotic_exit"
  #"neuronal_apoptosis"
)

pathway_labels <- c(
  # "gabaergic_neuron_differentiation"    = "bold(GABAergic)",
  # "glutamatergic_neuron_differentiation" = "bold(Glutamatergic)",
  #"g1s"         = "bold(G[1]*S)",
  #"g2m"         = "bold(G[2]*M)",
  "mitotic"     = "bold(Mitotic)"
  #"mitotic_exit" = "bold(Mitotic~Exit)"
  #"neuronal_apoptosis" = "bold(Neu.~Apoptosis)"
)

cell_cycle_plot <- gsva_df |>
  filter(model_label %in% c("iPSC-Derived NPC", "iPSC-Derived Neuron")) |>
  pivot_longer(all_of(pathways), names_to = "pathway", values_to = "score") |>
  mutate(pathway = factor(pathway, levels = pathways)) |>
  mutate(model_label_clean = case_when(
    grepl("NPC",model_label) ~ "NPC",
    grepl("Neuron",model_label) ~ "Neuron",
  )) |> 
  mutate(model_label_clean = factor(
    model_label_clean,
    levels = c(
      "NPC","Neuron"
    )
  )) |> 
  ggplot(aes(
    x = model_label_clean,
    y = score,
    fill = diagnosis,
    color = diagnosis
  )) +
  geom_jitter(alpha=.1)+
  geom_boxplot(color="black") +
  ggpubr::stat_compare_means(
    method = "t.test",
    label = "p.signif",
    hide.ns = T
  ) +
  scale_y_continuous(expand=c(0,.1))+
  scale_fill_manual(values = c(
    "TD"  = "#5399b0",
    "ASD" = "#e19894"
  ) ) +
  scale_color_manual(values = c(
    "TD"  = "#5399b0",
    "ASD" = "#e19894"
  )) +
  guides(color="none")+
  facet_wrap(
    ~ pathway,scales="free_y",
    nrow = 1,
    labeller = as_labeller(pathway_labels,label_parsed)
  ) +
  theme_custom() +
  theme(legend.position = "bottom")+
  labs(x = "", y = "GSVA score", fill = "")

cell_cycle_plot
#### NPC/Neuron Diff. -------
pathways <- c(
  "gabaergic_neuron_differentiation",
  "glutamatergic_neuron_differentiation"
)

pathway_labels <- c(
  "gabaergic_neuron_differentiation"    = "bold(GABA~Diff.)",
  "glutamatergic_neuron_differentiation" = "bold(Glut.~Diff)"
)

neuro_diff_plot <- gsva_df |>
  filter(model_label %in% c("iPSC-Derived NPC", "iPSC-Derived Neuron")) |>
  pivot_longer(all_of(pathways), names_to = "pathway", values_to = "score") |>
  mutate(pathway = factor(pathway, levels = pathways)) |>
  mutate(model_label_clean = case_when(
    grepl("NPC",model_label) ~ "NPC",
    grepl("Neuron",model_label) ~ "Neuron",
  )) |> 
  mutate(model_label_clean = factor(
    model_label_clean,
    levels = c(
      "NPC","Neuron"
    )
  )) |> 
  ggplot(aes(
    x = model_label_clean,
    y = score,
    fill = diagnosis,
    color = diagnosis
  )) +
  geom_jitter(alpha=.1)+
  geom_boxplot(color="black") +
  ggpubr::stat_compare_means(
    method = "t.test",
    label = "p.signif",
    hide.ns = T
  ) +
  scale_y_continuous(expand=c(0,.1))+
  scale_fill_manual(values = c(
    "TD"  = "#5399b0",
    "ASD" = "#e19894"
  ) ) +
  scale_color_manual(values = c(
    "TD"  = "#5399b0",
    "ASD" = "#e19894"
  )) +
  guides(color="none")+
  facet_wrap(
    ~ pathway,
    scales="free_y",
    nrow = 1,
    labeller = as_labeller(pathway_labels,label_parsed)
  ) +
  theme_custom() +
  theme(legend.position = "bottom")+
  labs(x = "", y = "", fill = "")

neuro_diff_plot

#### E/I Data------
excit_markers <- read_tsv("./data/cell_markers/cell_type_category_rna_Excitatory.tsv") |> 
  pull(Gene)

inhib_markers <- read_tsv("./data/cell_markers/cell_type_category_rna_Inhibitory.tsv") |> 
  pull(Gene)

excit_expr <- adjusted_se[rowData(adjusted_se)$gene_name %in% excit_markers, ] |>
  pivot_se() |>
  group_by(.sample, diagnosis, model_label) |>
  summarise(excit = median(vst), .groups = "drop")

inhib_expr <- adjusted_se[rowData(adjusted_se)$gene_name %in% inhib_markers, ] |>
  pivot_se() |>
  group_by(.sample, diagnosis, model_label) |>
  summarise(inhib = median(vst), .groups = "drop")

#### E/I w Markers -----------
glut_gaba_marker_plot <- inner_join(excit_expr, inhib_expr, by = c(".sample", "diagnosis", "model_label")) |>
  mutate(ei_ratio = excit - inhib) |>
  filter(model_label == "Organoid" & !is.na(ei_ratio)) |>
  ggplot(aes(
    x    = diagnosis,
    y    = ei_ratio,
    fill = diagnosis,
    color = diagnosis
  )) +
  geom_jitter(alpha=.1)+
  geom_boxplot(color="black") +
  ggpubr::stat_compare_means(
    ref.group = "TD",
    method    = "t.test",
    label     = "p.signif",
    tip_length       = 0.01
  ) +
  scale_x_discrete(labels = c(
    "TD"              = "TD",
    "ASD_16p11_2_del" = expression("ASD 16p11.2"[del]),
    "ASD_16p11_2_dup" = expression("ASD 16p11.2"[dup]),
    "ASD"             = expression("ASD"),
    "ASD_15q11_13"    = expression("ASD 15q11-13")
  ))+
  scale_y_continuous(expand=c(0,.5))+
  scale_fill_manual(values = c(
    "TD"              = "#5399b0",
    "ASD_16p11_2_del" = "#A8CDECFF",
    "ASD_16p11_2_dup" = "#9B6981FF",
    "ASD"             = "#e19894",
    "ASD_15q11_13"    = "#7887A4FF"
  ),
  labels = c(
    "ASD_16p11_2_del" = expression("ASD 16p11.2"[del]),
    "ASD_16p11_2_dup" = expression("ASD 16p11.2"[dup]),
    "ASD"             = expression("ASD"),
    "ASD_15q11_13"    = expression("ASD 15q11-13")
  )) +
  scale_color_manual(values = c(
    "TD"              = "#5399b0",
    "ASD_16p11_2_del" = "#A8CDECFF",
    "ASD_16p11_2_dup" = "#9B6981FF",
    "ASD"             = "#e19894",
    "ASD_15q11_13"    = "#7887A4FF"
  ),
  labels = c(
    "ASD_16p11_2_del" = expression("ASD 16p11.2"[del]),
    "ASD_16p11_2_dup" = expression("ASD 16p11.2"[dup]),
    "ASD"             = expression("ASD"),
    "ASD_15q11_13"    = expression("ASD 15q11-13")
  )) +
  theme_custom() +
  facet_wrap(~ model_label, scales = "free_x", nrow = 1) +
  theme(
    axis.text.x  = element_text(angle = 60, hjust = 1),
    axis.ticks.x = element_blank()
  ) +
  guides(color = "none")+
  labs(x = "", y = "Glut./GABA Marker Gene Ratio", fill = "")

glut_gaba_marker_plot

#### E/I with Pathways -------------------
glut_gaba_act_plot <- gsva_df |> 
  mutate(ei = glutamatergic_synapse_transmission - gabaergic_synapse_transmission) |> 
  mutate(eu_het = euchromatin - heterochromatin) |> 
  mutate(gaba_glut_diff = glutamatergic_synapse_transmission - gabaergic_synapse_transmission  ) |> 
  filter(model_label=="Organoid") |> 
  ggplot(aes(
    x = diagnosis,
    y = gaba_glut_diff,
    fill = diagnosis,
    color = diagnosis
  )) +
  geom_jitter(alpha=.1)+
  geom_boxplot(color = "black") +
  ggpubr::stat_compare_means(
    ref.group = "TD",
    method = "t.test",
    label = "p.signif",
    hide.ns = F,label.y = 0.14
  ) +
  scale_y_continuous(expand = c(0,.1))+
  scale_x_discrete(labels = c(
    "TD"              = "TD",
    "ASD_16p11_2_del" = expression("ASD 16p11.2"[del]),
    "ASD_16p11_2_dup" = expression("ASD 16p11.2"[dup]),
    "ASD"             = expression("ASD"),
    "ASD_15q11_13"    = expression("ASD 15q11-13")
  ))+
  facet_wrap(~ model_label, scales = "free_x", nrow = 1)+
  scale_fill_manual(values = c(
    "TD"              = "#5399b0",
    "ASD_16p11_2_del" = "#A8CDECFF",
    "ASD_16p11_2_dup" = "#9B6981FF",
    "ASD"             = "#e19894",
    "ASD_15q11_13"    = "#7887A4FF"
  ),
  labels = c(
    "ASD_16p11_2_del" = expression("ASD 16p11.2"[del]),
    "ASD_16p11_2_dup" = expression("ASD 16p11.2"[dup]),
    "ASD"             = expression("ASD"),
    "ASD_15q11_13"    = expression("ASD 15q11-13")
  )) +
  scale_color_manual(values = c(
    "TD"              = "#5399b0",
    "ASD_16p11_2_del" = "#A8CDECFF",
    "ASD_16p11_2_dup" = "#9B6981FF",
    "ASD"             = "#e19894",
    "ASD_15q11_13"    = "#7887A4FF"
  ),
  labels = c(
    "ASD_16p11_2_del" = expression("ASD 16p11.2"[del]),
    "ASD_16p11_2_dup" = expression("ASD 16p11.2"[dup]),
    "ASD"             = expression("ASD"),
    "ASD_15q11_13"    = expression("ASD 15q11-13")
  )) +
  theme_custom() +
  guides(color ="none")+
  labs(x = "", y = "Glut./GABA Activity", fill = "")

glut_gaba_act_plot

#### iPSC Combined Plot ----------------

(ipsc_chrom_plot | ipsc_tf_plot | ipsc_apical_basal_plot)+plot_layout(guides = "collect")&theme(legend.position = "bottom")

#### NPC-Neuro Combined ---------------
(cell_cycle_plot|neuro_diff_plot)+plot_layout(guides = "collect",widths = c(1,2.3))&theme(legend.position = "bottom")


#### Organoid Glut./GABA Combined Plot ----------

(glut_gaba_marker_plot | glut_gaba_act_plot) + plot_layout(guides = "collect")&theme(legend.position = "bottom")
# Blood Analysis -----------

## Libraries ------------------
library(tidyverse)
library(tidybulk)
library(fenr)
library(SummarizedExperiment)
library(sva)
library(ggpubr)

invisible(lapply(
  list.files(path = "./scripts/bin/",
             pattern = "*.R", full.names = TRUE),
  source))

## Load Data ------------
microarray_se <- readRDS("./results/qc/microarray_se.rds")

msig <- msigdbr::msigdbr(species = "human",collection = "C5")

marker_specificity <- function(
    ref,
    logfc_thresh = 1,
    tau_thresh = 0.8){
  ref |>
    tibble::rownames_to_column("gene") |>
    tidyr::pivot_longer(
      cols = -gene,
      names_to = "cell_type",
      values_to = "log_exp"
    ) |>
    dplyr::group_by(gene) |>
    dplyr::arrange(dplyr::desc(log_exp), .by_group = TRUE) |>
    dplyr::mutate(
      top_cell = dplyr::first(cell_type),
      log2fc_vs_second = log_exp[1] - log_exp[2],
      tau = sum(1 - log_exp / max(log_exp)) / (dplyr::n() - 1)
    ) |>
    dplyr::ungroup() |>
    dplyr::filter(
      log2fc_vs_second > logfc_thresh,
      tau > tau_thresh
    ) |>
    dplyr::select(gene, top_cell, cell_type, log_exp, log2fc_vs_second, tau)
  
}


# load scRNA-seq references
mother_ref <- read.csv(
  "./results/blood_dev/signature_celltype_mean_mv.csv") |> 
  pivot_longer(
    cols = B.memory:pDC,
    names_to = "cell_type",
    values_to = "exp"
  ) |> 
  filter(feature_name %in% c(
    assay(microarray_se[
      ,microarray_se$diagnosis %in% c("ASDMO","TDMO")]) |>
      na.omit() |> 
      rownames() 
  )) |> 
  group_by(cell_type,feature_name) |> 
  reframe(
    mean_exp = mean(exp)
  ) |> 
  pivot_wider(
    names_from = "cell_type",
    values_from = "mean_exp") |> 
  column_to_rownames("feature_name") |> 
  mutate_all(~log2(.x+1)) 

child_ref <- read.csv(
  "./results/blood_dev/signature_celltype_mean_mv_child.csv") |> 
  pivot_longer(
    cols = B.memory:pDC,
    names_to = "cell_type",
    values_to = "exp"
  ) |> 
  filter(feature_name %in% c(
    assay(microarray_se[
      ,microarray_se$diagnosis %in% c("ASD","TD")]) |>
      na.omit() |> 
      rownames() 
  )) |> 
  group_by(cell_type,feature_name) |> 
  reframe(
    mean_exp = mean(exp)
  ) |> 
  pivot_wider(
    names_from = "cell_type",
    values_from = "mean_exp") |> 
  column_to_rownames("feature_name") |> 
  mutate_all(~log2(.x+1)) 

## Modify Microarray colData ---------
# Mordaunt et al. 2019 includes EARLI + MARBLES cohorts with big batch effects
microarray_se$study <- ifelse(
  microarray_se$study == "Mordaunt et al. 2019",
  paste(microarray_se$study,microarray_se$sub_batch,sep="_"),
  microarray_se$study)

## Cohort Builder -----------------
build_cohort_se <- function(se,
                            tissues,
                            diagnoses,
                            adjust=TRUE,
                            deconvolute = F,
                            decon_ref) {
  
  cohort_se <- se[,se$tissue %in% tissues &
                    se$diagnosis %in% diagnoses]
  
  cohort_se <- cohort_se[
    cohort_se |> assay() |> na.omit() |> rownames(),
  ]
  
  assay(cohort_se, "exp") <- abs(min(assay(cohort_se, "exp"))) + assay(cohort_se, "exp")
  
  if(adjust){
    message("Working on Study Adjustment")
    # Resolve Study Variation
    counts_corrected <- cohort_se |>
      assay("exp") |>
      as.matrix() |>
      ComBat(batch = cohort_se$study)
    
    assay(cohort_se, "exp") <- abs(min(counts_corrected))+counts_corrected
  }
  
  assay(cohort_se, "log") <- log2(assay(cohort_se, "exp") + 1)
  
  
  if(deconvolute){
    message("Working on Deconvolution")
    cohort_se <- cohort_se |>
      deconvolve_cellularity(
        .abundance = "log",
        method = "cibersort",
        reference = decon_ref)
  }
  
  return(cohort_se)
}

## Build Cohorts -----------------
child_se_adjusted <- microarray_se |>
  build_cohort_se(
    tissues   = c("Blood", "Cord Blood"),
    diagnoses = c("TD", "ASD"),
    decon_ref = child_sig,
    deconvolute = F,
    adjust = TRUE
  )

mother_se_adjusted <- microarray_se |>
  build_cohort_se(
    tissues   = c("Maternal Blood"),
    diagnoses = c("TDMO", "ASDMO"),
    decon_ref = mother_sig,
    adjust = FALSE
  )

## Tune Deconvolution --------------
source("./scripts/bin/CIBERSORT.R")

library(furrr)
plan(multisession)

tuning_decon_mother <- expand.grid(
  lfc = c(0.5,1,1.5,2),
  t = c(0.7,0.8,0.9,0.95)
) |> furrr::future_pmap(\(lfc,t){
  message("LogFC: ",lfc)
  message("Tau: ",t)
  sig <- build_signature_matrix(mother_ref,
                                logfc_thresh = lfc,
                                tau_thresh = t,
                                n_per_pair = 0 # stops from adding genes
  )
  
  res <- CIBERSORT(
    sig_matrix = sig |> 
      (\(Y) (2^Y - 1) |>
         pmax(0))(), 
    mixture_file = assay(mother_se_adjusted,"log") |> 
      (\(Y) (2^Y - 1) |>
         pmax(0))(), 
    perm = 100, 
    QN = TRUE,        # Set to FALSE for RNA-seq, TRUE for microarray
    absolute = TRUE,  # Enable absolute mode
    abs_method = 'sig.score' # Optional: choose method to compute absolute score
  ) |> 
    as.data.frame()
  
  summary <- data.frame(
    logfc = lfc,
    tau = t,
    med_cor = median(res$Correlation),
    med_rmse = median(res$RMSE),
    med_p = median(res$`P-value`)
  )
}) |> 
  bind_rows()

tuning_decon_child <- expand.grid(
  lfc = c(0.5,1,1.5,2),
  t = c(0.7,0.8,0.9,0.95)
) |> furrr::future_pmap(\(lfc,t){
  message("LogFC: ",lfc)
  message("Tau: ",t)
  sig <- build_signature_matrix(child_ref,
                                logfc_thresh = lfc,
                                tau_thresh = t,
                                n_per_pair = 0 # stops from adding genes
  )
  
  res <- CIBERSORT(
    sig_matrix = sig |> 
      (\(Y) (2^Y - 1) |>
         pmax(0))(), 
    mixture_file = assay(child_se_adjusted,"log") |> 
      (\(Y) (2^Y - 1) |>
         pmax(0))(), 
    perm = 100, 
    QN = TRUE,        # Set to FALSE for RNA-seq, TRUE for microarray
    absolute = TRUE,  # Enable absolute mode
    abs_method = 'sig.score' # Optional: choose method to compute absolute score
  ) |> 
    as.data.frame()
  
  summary <- data.frame(
    logfc = lfc,
    tau = t,
    med_cor = median(res$Correlation),
    med_rmse = median(res$RMSE),
    med_p = median(res$`P-value`)
  )
}) |> 
  bind_rows()

## Deconvolute ----------------
mother_sig <- build_signature_matrix(mother_ref,
                              logfc_thresh = tuning_decon_mother |> 
                                arrange(desc(med_cor)) |>
                                slice_head(n = 1) |> 
                                pull(logfc),
                              tau_thresh = tuning_decon_mother |> 
                                arrange(desc(med_cor)) |>
                                slice_head(n = 1) |> 
                                pull(tau),
                              n_per_pair = 0)

mother_decon <- CIBERSORT(
  sig_matrix = mother_sig |> 
    (\(Y) (2^Y - 1) |>
       pmax(0))(), 
  mixture_file = assay(mother_se_adjusted,"log") |> 
    (\(Y) (2^Y - 1) |>
       pmax(0))(), 
  perm = 100, 
  QN = TRUE,        # Set to FALSE for RNA-seq, TRUE for microarray
  absolute = TRUE,  # Enable absolute mode
  abs_method = 'sig.score' # Optional: choose method to compute absolute score
)

child_sig <- build_signature_matrix(child_ref,
                                     logfc_thresh = tuning_decon_child |> 
                                       arrange(desc(med_cor)) |>
                                       slice_head(n = 1) |> 
                                       pull(logfc),
                                     tau_thresh = tuning_decon_child |> 
                                       arrange(desc(med_cor)) |>
                                       slice_head(n = 1) |> 
                                       pull(tau),
                                     n_per_pair = 0)

child_decon <- CIBERSORT(
  sig_matrix = child_sig |> 
    (\(Y) (2^Y - 1) |>
       pmax(0))(), 
  mixture_file = assay(child_se_adjusted,"log") |> 
    (\(Y) (2^Y - 1) |>
       pmax(0))(), 
  perm = 100, 
  QN = TRUE,        # Set to FALSE for RNA-seq, TRUE for microarray
  absolute = TRUE,  # Enable absolute mode
  abs_method = 'sig.score' # Optional: choose method to compute absolute score
)

## Add to SE Objects -----------
child_se_adjusted <- update_coldata(se = child_se_adjusted,
                    df = child_decon |> 
                      as.data.frame() |> 
                      dplyr::select(B.memory:pDC) |> 
                      rownames_to_column(".sample"))

mother_se_adjusted <- update_coldata(se = mother_se_adjusted,
                                    df = mother_decon |> 
                                      as.data.frame() |> 
                                      dplyr::select(B.memory:pDC) |> 
                                      rownames_to_column(".sample"))


cell_types <- child_se_adjusted |>
  pivot_sample() |>
  dplyr::select(B.memory:pDC) |> 
  names()

## ASD Models (children) -----------------
asd_res <- child_se_adjusted |>
  pivot_sample() |> 
  dplyr::filter(!is.na(dev_stage)) |>
      dplyr::mutate(
        diagnosis = factor(
          diagnosis,
          levels = c("TD", "ASD", "NonTD", "TDMO", "NonTDMO", "ASDMO")
        )
      ) |>
      dplyr::select(
        .sample, diagnosis, trimester, dev_stage, sex,
        B.memory:pDC
      ) |>
      tidyr::pivot_longer(
        cols      = B.memory:pDC,
        names_to  = "cell_type",
        values_to = "proportion"
      ) |> 
  dplyr::filter(diagnosis %in% c("TD", "ASD")) |>
  tidyr::nest(.by = c(cell_type, dev_stage)) |>
  dplyr::mutate(
    tidy = purrr::map(data, \(d) {
      formula <- if (dplyr::n_distinct(d$sex) < 2) {
        proportion ~ diagnosis
      } else {
        proportion ~ diagnosis + sex
      }
      lm(formula, data = d) |> broom::tidy()
    })
  ) |>
  tidyr::unnest(tidy) |>
  dplyr::select(-data) |>
  dplyr::filter(grepl("diagnosis", term))

## ASDMO Models (mothers) -----------------
asdmo_res <- mother_se_adjusted |>
  pivot_sample() |> 
  dplyr::filter(!is.na(dev_stage)) |>
  dplyr::mutate(
    diagnosis = factor(
      diagnosis,
      levels = c("TD", "ASD", "NonTD", "TDMO", "NonTDMO", "ASDMO")
    )
  ) |>
  dplyr::select(
    .sample, diagnosis, trimester, dev_stage, sex,
    B.memory:pDC
  ) |>
  tidyr::pivot_longer(
    cols      = B.memory:pDC,
    names_to  = "cell_type",
    values_to = "proportion"
  ) |> 
  dplyr::filter(diagnosis %in% c("TDMO", "ASDMO")) |>
  tidyr::nest(.by = c(cell_type, trimester)) |>
  dplyr::mutate(
    fit  = purrr::map(data, \(d) lm(proportion ~ diagnosis + sex, data = d)),
    tidy = purrr::map(fit, broom::tidy)
  ) |>
  tidyr::unnest(tidy) |>
  dplyr::select(-data, -fit) |>
  dplyr::filter(grepl("diagnosis", term))

## Differential Expression --------------
### Mothers -------------

mother_degs <- c("First Trimester", "Second Trimester", "Third Trimester") |>
  purrr::map(\(trim) {
    mother_se_adjusted |>
      (\(se) {
        se$sex       <- factor(se$sex, levels = c("female", "male"))
        se$diagnosis <- factor(se$diagnosis, levels = c("TDMO", "ASDMO"))
        se[, grepl("Zhu et al. 2021", se$study) & se$trimester == trim]
      })() |>
      (\(se) { se$sex <- droplevels(se$sex); se })() |>
      run_limma(
        formula       = ~ diagnosis + sex,
        method        = "trend",
        levels        = c("TDMO", "ASDMO"),
        abundance_col = "exp",
        log_trans     = TRUE
      ) |>
      dplyr::mutate(trimester = trim)
  }) |>
  purrr::list_rbind()


### ASD Children -------------
child_degs <- c("Neonatal", "Early Childhood", "Late Childhood", "Adolescence") |>
  purrr::map(\(stage) {
    child_se_adjusted |>
      (\(se) {
        se$sex       <- factor(se$sex, levels = c("female", "male"))
        se$diagnosis <- factor(se$diagnosis, levels = c("TD", "ASD"))
        se[, !is.na(se$dev_stage) & se$dev_stage == stage]
      })() |>
      (\(se) { se$sex <- droplevels(se$sex); se })() |>
      run_limma(
        formula       = ~ diagnosis + sex,
        method        = "trend",
        levels        = c("TD", "ASD"),
        abundance_col = "exp",
        log_trans     = TRUE
      ) |>
      dplyr::mutate(dev_stage = stage)
  }) |>
  purrr::list_rbind()

## GSEA --------------
blood_ranks <- mother_degs |>
  mutate(
    rank_stat = sign(logFC) * -log10(P.Value)
  ) |> 
  (\(df) split(df, df$trimester))() |>
  map(~{
    .x |>
      distinct(gene_name, rank_stat) |>
      deframe()
  }) |>
  (\(lst) lst[lengths(lst) > 10])() |> 
  c(
    child_degs |>
      mutate(
        rank_stat = sign(logFC) * -log10(P.Value)
      ) |> 
      (\(df) split(df, df$dev_stage))() |>
      map(~{
        .x |>
          distinct(gene_name, rank_stat) |>
          deframe()
      }) |>
      (\(lst) lst[lengths(lst) > 10])()
  )

# Fetch term data once in main session
go_term_data <- {
  options(GO_ANNOTATION_URL = "https://ftp.ebi.ac.uk/pub/databases/GO/goa/HUMAN")
  fenr::fetch_go(species = "goa_human")
}

blood_gsea_res <- furrr::future_map(
  blood_ranks,
  ~{
    run_fgsea(
      ranked_genes = .x,
      db = "GO",
      term_data = go_term_data,
      species = "goa_human",
      feature_col = "gene_symbol"
    )
  },
  .progress = TRUE) |>
  bind_rows(.id = "group")

blood_gsea_res_sig <- blood_gsea_res |> 
  mutate(leadingEdge = sapply(leadingEdge, paste, collapse = ", ")) |> 
  # filter  significant hits
  filter(
    size > 10,
    padj < 0.1
  )


## Cluster GSEA -----------
blood_pathway_overlaps <- blood_gsea_res_sig |> 
  separate_rows(leadingEdge,sep=",") |> 
  (\(df) split(df$leadingEdge,df$term_name))() |> 
  map(~.x |> unique()) |> 
  get_pairwise_overlaps() 


blood_pathway_clusters <- blood_pathway_overlaps |>
  dplyr::filter(jaccard > 0.3) |>
  dplyr::select(source, target, overlap, jaccard, num_shared) |>
  tidygraph::as_tbl_graph(directed = FALSE) |>
  dplyr::mutate(
    degree  = tidygraph::centrality_degree(),
    cluster = tidygraph::group_leiden(
      weights            = jaccard,
      objective_function = "modularity"
    ) |>
      factor()
  ) |> 
  as.data.frame() |> 
  group_by(cluster) |> 
  mutate(n_terms = n()) |> 
  ungroup() |> 
  filter(n_terms>5) |> 
  arrange(cluster,desc(degree)) 

blood_pathway_clusters <- blood_pathway_clusters |> 
  mutate(cluster_label = case_when(
    cluster == 1 ~ "Proteasome",
    cluster == 2 ~ "Cholinergic signaling",
    cluster == 3 ~ "Ribosomal subunits",
    cluster == 4 ~ "Spliceosome assembly",
    cluster == 5 ~ "RNA exosome and decay",
    cluster == 6 ~ "MHC II antigen presentation",
    cluster == 7 ~ "Catalytic spliceosome",
    cluster == 8 ~ "Translation initiation",
    cluster == 9 ~ "Chromatin remodeling",
    cluster == 10 ~ "Voltage-gated potassium channels",
    cluster == 11 ~ "Chemotaxis",
    cluster == 12 ~ "Calcium-regulated exocytosis",
    cluster == 13 ~ "Glutamatergic signaling"
  ))

## Save Data ---------------
# degs
saveRDS(child_degs,         "./results/blood_dev/child_degs.rds")
saveRDS(mother_degs,        "./results/blood_dev/mother_degs.rds")

# tuning parameters
saveRDS(tuning_decon_child,    "./results/blood_dev/tuning_decon_child.rds")
saveRDS(tuning_decon_mother,    "./results/blood_dev/tuning_decon_mother.rds")

# deconvolution res
saveRDS(asd_res,            "./results/blood_dev/asd_res.rds")
saveRDS(asdmo_res,          "./results/blood_dev/asdmo_res.rds")

# gsea
saveRDS(blood_gsea_res,     "./results/blood_dev/blood_gsea_res.rds")
saveRDS(blood_gsea_res_sig, "./results/blood_dev/blood_gsea_res_sig.rds")

# adjusted objects
saveRDS(child_se_adjusted,  "./results/blood_dev/child_se_adjusted.rds")
saveRDS(mother_se_adjusted, "./results/blood_dev/mother_se_adjusted.rds")


# blood pathway clusters
saveRDS(blood_pathway_overlaps,         "./results/blood_dev/blood_pathway_overlaps.rds")
saveRDS(blood_pathway_clusters,         "./results/blood_dev/blood_pathway_clusters.rds")
# Blood Analysis - Figures -----------

## Libraries ------------------
library(tidyverse)
library(tidybulk)
library(fenr)
library(SummarizedExperiment)
library(patchwork)
library(ggpubr)

invisible(lapply(
  list.files(path = "./scripts/bin/",
             pattern = "*.R", full.names = TRUE),
  source))

## Load Data ------------
# degs
child_degs  <- readRDS("./results/blood_dev/child_degs.rds")
mother_degs <- readRDS("./results/blood_dev/mother_degs.rds")

# deconvolution res
asd_res   <- readRDS("./results/blood_dev/asd_res.rds")
asdmo_res <- readRDS("./results/blood_dev/asdmo_res.rds")

# gsea
blood_gsea_res     <- readRDS("./results/blood_dev/blood_gsea_res.rds")
blood_gsea_res_sig <- readRDS("./results/blood_dev/blood_gsea_res_sig.rds")

# adjusted objects
child_se_adjusted  <- readRDS("./results/blood_dev/child_se_adjusted.rds")
mother_se_adjusted <- readRDS("./results/blood_dev/mother_se_adjusted.rds")

# blood pathway clusters
blood_pathway_overlaps <- readRDS("./results/blood_dev/blood_pathway_overlaps.rds")
blood_pathway_clusters <- readRDS("./results/blood_dev/blood_pathway_clusters.rds")

## No. of Samples ------------
mother_se_adjusted |>
  pivot_sample() |> 
  dplyr::count(diagnosis,trimester) |> 
  dplyr::select(diagnosis, group=trimester, n) |> 
  mutate(cat="Mother") |> 
  bind_rows(
    child_se_adjusted |>
      pivot_sample() |> 
      filter(dev_stage %in% c(
        "Neonatal",
        "Early Childhood",
        "Late Childhood",
        "Adolescence" )) |> 
      dplyr::count(diagnosis,dev_stage) |> 
      dplyr::select(diagnosis, group=dev_stage, n) |> 
      mutate(cat="Child")
  ) |> 
  ggplot(
    aes(
      x = group,
      y = diagnosis,
      fill = n
    )
  ) +
  geom_tile(
    color = "black",
    linewidth = 0.5
  ) +
  geom_text(
    aes(
      label = n,
      color = n > max(n) / 2
    ),
    size = 4
  ) +
    facet_grid(~cat,space="free",scales="free")+
  scale_color_manual(
    values = c("TRUE" = "white", "FALSE" = "black"),
    guide = "none"
  ) +
  scale_fill_gradientn(
    colors = palettes$ember_rose |> rev()
  ) +
  theme_custom() +
  theme(
    legend.position = "right",
    legend.title.position = "top"
  ) +
  labs(
    x = "",
    y = "",
    fill = "No. of Samples"
  ) +
  coord_flip()

## PCA ---------
child_pca <- child_se_adjusted |>
  reduce_dimensions(method = "pca",
                    top=5000,
                    .abundance = log) |>
  pivot_sample()

child_pca |> 
  ggplot(aes(
    x=PC1,
    y=PC2,
    color=diagnosis
  ))+
  geom_point()+
  theme_custom()+
  scale_color_manual(values=blood_diag_cols)

mother_pca <- mother_se_adjusted |>
  reduce_dimensions(method = "pca",
                    top=5000,
                    .abundance = log) |>
  pivot_sample()

## DEG Bar plot ----------
mother_degs |> 
  mutate(group=trimester) |> 
  bind_rows(
    child_degs |> 
      mutate(group=dev_stage)
  ) |> 
  filter(P.Value<0.05) |> 
  mutate(direction=ifelse(sign(logFC)>0,
                          "Up",
                          "Down")) |> 
  dplyr::count(group,direction) |>
  mutate(group = factor(group, levels=c(
    "First Trimester",
    "Second Trimester",
    "Third Trimester",
    "Neonatal",
    "Early Childhood",
    "Late Childhood",
    "Adolescence"
  ) |> rev())) |> 
  group_by(group) |> 
  mutate(total=sum(n)) |> 
  ungroup() |> 
  ggplot(
    aes(
      x=n,
      y=group,
      fill=direction))+
  geom_col()+
  theme_custom()+
  scale_fill_manual(values=c(
    "#101563","#6b0e20") |> scales::alpha(.7))+
  labs(
    x="No. of DEGs",
    y="",
    fill=""
  )

## Blood Deconvolution Tile Plot ----------------------

### not clustered -------------
dplyr::bind_rows(
  asd_res,
  asdmo_res
) |>
  dplyr::filter(
    (term == "diagnosisASDMO") |
      (term == "diagnosisASD" & !dev_stage == "Young Adulthood")
  ) |>
  dplyr::mutate(
    x_var = dplyr::case_when(
      term == "diagnosisASDMO" ~ trimester,
      term == "diagnosisASD"   ~ dev_stage
    ),
    panel = dplyr::case_when(
      term == "diagnosisASDMO" ~ "ASDMO",
      term == "diagnosisASD"   ~ "ASD"
    ) |> factor(levels = c("ASDMO", "ASD")),
    cell_type = gsub("\\.", " ", cell_type),
    cell_type = gsub(" Tregs ", "Tregs", cell_type),
    p_cat     = ifelse(p.value < 0.1, "P < 0.1", NA)
  ) |>
  ggplot(aes(
    x    = x_var,
    y    = cell_type,
    fill = statistic
  )) +
  geom_tile(
    color     = "black",
    linewidth = 0.005
  ) +
  geom_point(
    aes(shape = p_cat),
    size  = 3,
    fill  = "grey90",
    color = "black",
    data  = ~ dplyr::filter(.x, !is.na(p_cat))
  ) +
  scale_shape_manual(
    values = c("P < 0.1" = 22)
  ) +
  facet_grid(
    ~ panel,
    scales = "free", space = "free"
  ) +
  scale_fill_gradient2(
    low      = "#101563",
    mid      = "white",
    high     = "#6b0e20",
    oob      = scales::squish,
    limits   = c(-3.5,3.5),
    midpoint = 0
  ) +
  theme_pubr(legend = "right") +
  rotate_x_text(angle = 45) +
  labs(
    x     = "",
    y     = "",
    fill  = "Statistic",
    shape = "",
    title = "ASD Immune Trends"
  ) +
  theme(
    plot.title       = element_text(face = "bold"),
    strip.text       = element_text(face = "bold"),
    strip.background = element_rect(fill = "white", 
                                    color = "grey30"),
    legend.position = "bottom",
    legend.title.position = "top",
    axis.text.x      = element_text(angle = 90, vjust = 0.3)
  )
### Flipped - not clustered ------------
dplyr::bind_rows(
  asd_res,
  asdmo_res
) |>
  dplyr::filter(
    (term == "diagnosisASDMO") |
      (term == "diagnosisASD" & !dev_stage == "Young Adulthood")
  ) |>
  mutate(x_var = dplyr::case_when(
    term == "diagnosisASDMO" ~ as.character(trimester),
    term == "diagnosisASD"   ~ as.character(dev_stage)
  ) |>
    factor(
      levels = c(
        "Third Trimester", "Second Trimester", "First Trimester",
        "Adolescence","Late Childhood", "Early Childhood","Neonatal"
      )
    )) |> 
  dplyr::mutate(
    panel = dplyr::case_when(
      term == "diagnosisASDMO" ~ "ASDMO",
      term == "diagnosisASD"   ~ "ASD"
    ) |> factor(levels = c("ASDMO", "ASD")),
    cell_type = gsub("\\.", " ", cell_type),
    cell_type = gsub(" Tregs ", "Tregs", cell_type),
    p_cat     = ifelse(p.value < 0.1, "P < 0.1", NA)
  ) |>
  ggplot(aes(
    x    = cell_type,
    y    = x_var,
    fill = statistic
  )) +
  geom_tile(
    color     = "black",
    linewidth = 0.005
  ) +
  geom_point(
    aes(shape = p_cat),
    size  = 3,
    fill  = "grey90",
    color = "black",
    data  = ~ dplyr::filter(.x, !is.na(p_cat))
  ) +
  scale_shape_manual(
    values = c("P < 0.1" = 22)
  ) +
  facet_grid(
    panel~.,
    scales = "free",
    space  = "free"
  ) +
  scale_fill_gradient2(
    low      = "#101563",
    mid      = "white",
    high     = "#6b0e20",
    oob      = scales::squish,
    midpoint = 0
  ) +
  theme_pubr(legend = "right") +
  labs(
    x     = "",
    y     = "",
    fill  = "Statistic",
    shape = "",
    title = "ASD Immune Trends"
  ) +
  theme(
    plot.title       = element_text(face = "bold"),
    strip.text.y     = element_text(face = "bold",angle = 0),
    strip.background = element_rect(fill = "white", color = "grey30"),
    legend.title.position = "top",
    legend.position = "top",
    axis.text.x      = element_text(angle = 45, 
                                    hjust = 1, 
                                    vjust = 1)
  )

### Clustered - Flipped ---------
dplyr::bind_rows(
  asd_res,
  asdmo_res
) |>
  dplyr::filter(
    (term == "diagnosisASDMO") |
      (term == "diagnosisASD" & !dev_stage == "Young Adulthood")
  ) |>
  dplyr::mutate(
    x_var = dplyr::case_when(
      term == "diagnosisASDMO" ~ trimester,
      term == "diagnosisASD"   ~ dev_stage
    ),
    panel = dplyr::case_when(
      term == "diagnosisASDMO" ~ "ASDMO",
      term == "diagnosisASD"   ~ "ASD"
    ) |> factor(levels = c("ASDMO", "ASD")),
    cell_type = gsub("\\.", " ", cell_type),
    cell_type = gsub(" Tregs ", "Tregs", cell_type),
    p_cat     = ifelse(p.value < 0.05, "P < 0.05", NA)
  ) |>
  dplyr::mutate(
    cell_type = factor(
      cell_type,
      levels = dplyr::pick(cell_type, panel, x_var, estimate) |>
        tidyr::pivot_wider(
          names_from  = c(panel, x_var),
          values_from = estimate,
          values_fill = 0
        ) |>
        tibble::column_to_rownames("cell_type") |>
        dist() |>
        hclust(method = "ward.D2") |>
        (\(h) rev(h$labels[h$order]))()
    )
  ) |>
  ggplot(aes(
    x    = x_var,
    y    = cell_type,
    fill = estimate
  )) +
  geom_tile(
    color     = "black",
    linewidth = 0.005
  ) +
  geom_point(
    aes(shape = p_cat),
    size  = 3,
    fill  = "grey90",
    color = "black",
    data  = ~ dplyr::filter(.x, !is.na(p_cat))
  ) +
  scale_shape_manual(
    values = c("P < 0.05" = 22)
  ) +
  facet_grid(
    panel ~ .,
    scales = "free", space = "free"
  ) +
  scale_fill_gradient2(
    low      = "#101563",
    mid      = "white",
    high     = "#6b0e20",
    oob      = scales::squish,
    midpoint = 0
  ) +
  theme_pubr(legend = "right") +
  rotate_x_text(angle = 45) +
  labs(
    x     = "",
    y     = "",
    fill  = "Estimate",
    shape = "",
    title = "ASD Immune Trends"
  ) +
  theme(
    plot.title       = element_text(face = "bold"),
    strip.text       = element_text(face = "bold"),
    strip.background = element_rect(fill = "white", color = "grey30"),
    axis.text.x      = element_text(angle = 45, hjust = 1)
  )+coord_flip()

### Just moms -----------
asdmo_res|>
  filter(term == "diagnosisASDMO") |> 
  mutate(
    cell_type = gsub("\\.", " ", cell_type),
    cell_type = gsub(" Tregs ", "Tregs", cell_type),
    p_cat     = ifelse(p.value < 0.05, "P < 0.05", NA),
    panel = "ASDMO"
  ) |> 
  ggplot(aes(
    x    = trimester,
    y    = reorder(cell_type,estimate),
    fill = estimate
  )) +
  geom_tile(
    color     = "black",
    linewidth = 0.005
  ) +
  geom_point(
    aes(shape = p_cat),
    size  = 3,
    fill  = "grey90",
    color = "black",
    data  = ~ dplyr::filter(.x, !is.na(p_cat))
  ) +
  scale_shape_manual(
    values = c("P < 0.05" = 22)
  ) +
  facet_grid(
    ~panel,
    scales = "free", space = "free"
  ) +
  scale_fill_gradient2(
    low      = "#101563",
    mid      = "white",
    high     = "#6b0e20",
    oob      = scales::squish,
    limits =c(-.7,.7),
    midpoint = 0
  ) +
  theme_pubr(legend = "right") +
  rotate_x_text(angle = 45) +
  labs(
    x     = "",
    y     = "",
    fill  = "Estimate",
    shape = "",
    title = "ASD Immune Trends"
  ) +
  theme(
    plot.title       = element_text(face = "bold"),
    strip.text       = element_text(face = "bold"),
    strip.background = element_rect(fill = "white", color = "grey30"),
    axis.text.x      = element_text(angle = 45, hjust = 1)
  )

### Just Children ------------
asd_res|>
  filter(term == "diagnosisASD") |> 
  filter(dev_stage != "Young Adulthood") |> 
  mutate(
    cell_type = gsub("\\.", " ", cell_type),
    cell_type = gsub(" Tregs ", "Tregs", cell_type),
    p_cat     = ifelse(p.value < 0.05, "P < 0.05", NA),
    panel = "ASD"
  ) |> 
  ggplot(aes(
    x    = dev_stage,
    y    = reorder(cell_type,estimate),
    fill = estimate
  )) +
  geom_tile(
    color     = "black",
    linewidth = 0.005
  ) +
  geom_point(
    aes(shape = p_cat),
    size  = 3,
    fill  = "grey90",
    color = "black",
    data  = ~ dplyr::filter(.x, !is.na(p_cat))
  ) +
  scale_shape_manual(
    values = c("P < 0.05" = 22)
  ) +
  facet_grid(
    ~panel,
    scales = "free", space = "free"
  ) +
  scale_fill_gradient2(
    low      = "#101563",
    mid      = "white",
    high     = "#6b0e20",
    oob      = scales::squish,
    limits =c(-.7,.7),
    midpoint = 0
  ) +
  theme_pubr(legend = "right") +
  rotate_x_text(angle = 45) +
  labs(
    x     = "",
    y     = "",
    fill  = "Estimate",
    shape = "",
    title = "ASD Immune Trends"
  ) +
  theme(
    plot.title       = element_text(face = "bold"),
    strip.text       = element_text(face = "bold"),
    strip.background = element_rect(fill = "white", color = "grey30"),
    axis.text.x      = element_text(angle = 45, hjust = 1)
  )


### Tile Plots -----------
dplyr::bind_rows(
  pivot_sample(mother_se_adjusted) |>
    add_fracs() |>
    dplyr::mutate(
      cohort = "Mother",
      x_var = as.character(trimester)
    ),
  pivot_sample(child_se_adjusted) |>
    dplyr::filter(dev_stage != "Young Adulthood") |>
    add_fracs() |>
    dplyr::mutate(
      cohort = "Child",
      x_var = as.character(dev_stage)
    )
) |>
  dplyr::select(cohort, x_var, diagnosis, dplyr::ends_with("_frac")) |>
  tidyr::pivot_longer(
    cols = dplyr::ends_with("_frac"),
    names_to = "ratio",
    values_to = "value"
  ) |>
  tidyr::drop_na(value, x_var) |>
  dplyr::filter(
    diagnosis %in% c("ASD", "ASDMO", "TD", "TDMO")
  ) |>
  dplyr::mutate(
    diagnosis = factor(
      diagnosis,
      levels = c("ASD", "ASDMO", "TD", "TDMO")
    ),
    value = as.numeric(scale(value)),
    .by = c(cohort, ratio)
  ) |>
  dplyr::group_by(cohort, ratio, x_var) |>
  dplyr::reframe(
    purrr::possibly(
      \(d) broom::tidy(t.test(value ~ diagnosis, data = d)),
      otherwise = dplyr::tibble()
    )(dplyr::pick(value, diagnosis))
  ) |>
  dplyr::mutate(
    cohort = factor(
      cohort,
      levels = c("Mother", "Child")
    ),
    x_var = factor(
      x_var,
      levels = c(
        "First Trimester", "Second Trimester", "Third Trimester",
        "Neonatal", "Early Childhood", "Late Childhood", "Adolescence"
      ) 
    ),
    p_cat = ifelse(p.value < 0.1, "P < 0.1", NA)
  ) |>
  dplyr::mutate(
    ratio = factor(
      ratio,
      levels = dplyr::pick(ratio, cohort, x_var, estimate) |>
        tidyr::pivot_wider(
          names_from = c(cohort, x_var),
          values_from = estimate,
          values_fill = 0
        ) |>
        tibble::column_to_rownames("ratio") |>
        dist() |>
        hclust(method = "ward.D2") |>
        (\(h) rev(h$labels[h$order]))()
    )
  ) |>
  ggplot(aes(
    x = x_var,
    y = ratio,
    fill = estimate
  )) +
  geom_tile(
    color = "black",
    linewidth = 0.005
  ) +
  geom_point(
    aes(shape = p_cat),
    size = 3,
    fill = "grey90",
    color = "black",
    data = ~ dplyr::filter(.x, !is.na(p_cat))
  ) +
  scale_shape_manual(
    values = c("P < 0.1" = 22)
  ) +
  facet_grid(
    ~ cohort,
    scales = "free_x",
    space = "free_x"
  ) +
  scale_fill_gradient2(
    low = "#101563",
    mid = "white",
    high = "#6b0e20",
    oob = scales::squish,
    midpoint = 0
  ) +
  scale_y_discrete(
    labels = c(
      cd4_naive_frac      = "CD4 naive / (naive + memory)",
      cd8_naive_frac      = "CD8 naive / (naive + memory)",
      b_naive_frac        = "B naive / (naive + memory)",
      cd4_t_frac          = "CD4 T / (CD4 + CD8 T)",
      classical_mono_frac = "Classical / all monocytes",
      mono_leuk_frac      = "Monocytes / (monocytes + lymphoid)",
      nk_lymph_frac       = "NK / lymphoid",
      b_lymph_frac        = "B cells / lymphoid",
      treg_cd4_frac = "Treg / CD4 T"
    )
  ) +
  theme_custom() +
  labs(
    x = "",
    y = "",
    fill = "ASD - TD, SD units",
    shape = ""
  )

### Line Plots -----------------
#### mothers --------------
purrr::map(mother_se_adjusted |>
             pivot_sample() |> 
             dplyr::select(B.memory:pDC) |>
             colnames(), ~ {
  immune_ratios |>
    dplyr::filter(
      ratio == .x,
      diagnosis %in% c("ASDMO", "TDMO")
    ) |>
    dplyr::group_by(ratio, diagnosis, x_var) |>
    dplyr::summarise(
      mean_lr = mean(value),
      se      = sd(value) / sqrt(dplyr::n()),
      .groups = "drop"
    ) |>
    mutate(ratio = case_when(
      ratio == "cd4_naive_frac"      ~ "CD4 naive / (naive + memory)",
      ratio == "cd8_naive_frac"      ~ "CD8 naive / (naive + memory)",
      ratio == "b_naive_frac"        ~ "B naive / (naive + memory)",
      ratio == "cd4_t_frac"          ~ "CD4 T / (CD4 + CD8 T)",
      ratio == "classical_mono_frac" ~ "Classical / all monocytes",
      ratio == "mono_leuk_frac"      ~ "Monocytes / (monocytes + lymphoid)",
      ratio == "nk_lymph_frac"       ~ "NK / lymphoid",
      ratio == "b_lymph_frac"        ~ "B cells / lymphoid",
      ratio == "treg_cd4_frac"       ~ "Treg /CD4 T",
      .default = ratio
    )) |>
    mutate(ratio = gsub("\\."," ",ratio),
           ratio = str_wrap(ratio,width = 15)) |> 
    ggplot(aes(
      x      = x_var,
      y      = mean_lr,
      color  = diagnosis,
      group  = diagnosis
    )) +
    # geom_hline(
    #   yintercept = 0,
    #   linetype   = "dashed",
    #   color      = "grey60"
    # ) +
    geom_errorbar(
      aes(
        ymin = mean_lr - se,
        ymax = mean_lr + se
      ),
      width = 0.15
    ) +
    geom_path(linewidth = 1) +
    geom_point(size = 2.5) +
    facet_wrap(
      ~ ratio,
      scales = "free_y"
    ) +
    scale_color_manual(values = blood_diag_cols) +
    theme_custom() +
    labs(
      x     = "",
      y     = "Signature",
      color = ""
    )
}) |>
  patchwork::wrap_plots(nrow = 5) +
  patchwork::plot_layout(guides = "collect")

#### children ----------
purrr::map(child_se_adjusted |>
             pivot_sample() |> 
             dplyr::select(B.memory:pDC) |>
             colnames(), ~ {
               immune_ratios |>
                 dplyr::filter(
                   ratio == .x,
                   diagnosis %in% c("ASD", "TD")
                 ) |>
                 dplyr::group_by(ratio, diagnosis, x_var) |>
                 dplyr::summarise(
                   mean_lr = mean(value),
                   se      = sd(value) / sqrt(dplyr::n()),
                   .groups = "drop"
                 ) |>
                 mutate(ratio = case_when(
                   ratio == "cd4_naive_frac"      ~ "CD4 naive / (naive + memory)",
                   ratio == "cd8_naive_frac"      ~ "CD8 naive / (naive + memory)",
                   ratio == "b_naive_frac"        ~ "B naive / (naive + memory)",
                   ratio == "cd4_t_frac"          ~ "CD4 T / (CD4 + CD8 T)",
                   ratio == "classical_mono_frac" ~ "Classical / all monocytes",
                   ratio == "mono_leuk_frac"      ~ "Monocytes / (monocytes + lymphoid)",
                   ratio == "nk_lymph_frac"       ~ "NK / lymphoid",
                   ratio == "b_lymph_frac"        ~ "B cells / lymphoid",
                   ratio == "treg_cd4_frac"       ~ "Treg /CD4 T",
                   .default = ratio
                 )) |>
                 mutate(ratio = gsub("\\."," ",ratio),
                        ratio = str_wrap(ratio,width = 15)) |> 
                 ggplot(aes(
                   x      = x_var,
                   y      = mean_lr,
                   color  = diagnosis,
                   group  = diagnosis
                 )) +
                 # geom_hline(
                 #   yintercept = 0,
                 #   linetype   = "dashed",
                 #   color      = "grey60"
                 # ) +
                 geom_errorbar(
                   aes(
                     ymin = mean_lr - se,
                     ymax = mean_lr + se
                   ),
                   width = 0.15
                 ) +
                 geom_path(linewidth = 1) +
                 geom_point(size = 2.5) +
                 facet_wrap(
                   ~ ratio,
                   scales = "free_y"
                 ) +
                 scale_color_manual(values = blood_diag_cols) +
                 theme_custom() +
                 labs(
                   x     = "",
                   y     = "Signature",
                   color = ""
                 )
             }) |>
  patchwork::wrap_plots(nrow = 5) +
  patchwork::plot_layout(guides = "collect")
### Monocytes - children ------------
immune_ratios |>
  dplyr::filter(
    ratio == "NK",
    diagnosis %in% c("ASDMO", "TDMO")
  ) |>
  dplyr::group_by(ratio, diagnosis, x_var) |>
  dplyr::reframe(
    mean_lr = mean(value),
    se      = sd(value) / sqrt(dplyr::n())
  ) |>
  dplyr::mutate(
    x_var = factor(
      x_var,
      levels = c(
        "First Trimester",
        "Second Trimester",
        "Third Trimester"
        # "Neonatal",
        # "Early Childhood",
        # "Late Childhood",
        # "Adolescence"
      )
    ),
    ratio = gsub("\\.", " ", ratio) |> stringr::str_wrap(width = 15)
  ) |>
  ggplot(aes(
    x     = x_var,
    y     = mean_lr,
    color = diagnosis,
    group = diagnosis
  )) +
  geom_errorbar(
    aes(
      ymin = mean_lr - se,
      ymax = mean_lr + se
    ),
    width = 0.15
  ) +
  geom_line(linewidth = 1) +
  geom_point(size = 2.5) +
  facet_wrap(
    ~ ratio,
    scales = "free_y"
  ) +
  scale_color_manual(values = blood_diag_cols) +
  theme_custom() +
  labs(
    x     = "",
    y     = "Signature",
    color = ""
  )

### Monocytes - children ------------
immune_ratios |>
  dplyr::filter(
    ratio == "Classical.monocyte",
    diagnosis %in% c("ASD", "TD")
  ) |>
  dplyr::group_by(ratio, diagnosis, x_var) |>
  dplyr::reframe(
    mean_lr = mean(value),
    se      = sd(value) / sqrt(dplyr::n())
  ) |>
  dplyr::mutate(
    x_var = factor(
      x_var,
      levels = c(
        # "First Trimester",
        # "Second Trimester",
        # "Third Trimester",
        "Neonatal",
        "Early Childhood",
        "Late Childhood",
        "Adolescence"
      )
    ),
    ratio = gsub("\\.", " ", ratio) |> stringr::str_wrap(width = 15)
  ) |>
  ggplot(aes(
    x     = x_var,
    y     = mean_lr,
    color = diagnosis,
    group = diagnosis
  )) +
  geom_errorbar(
    aes(
      ymin = mean_lr - se,
      ymax = mean_lr + se
    ),
    width = 0.15
  ) +
  geom_line(linewidth = 1) +
  geom_point(size = 2.5) +
  facet_wrap(
    ~ ratio,
    scales = "free_y"
  ) +
  scale_color_manual(values = blood_diag_cols) +
  theme_custom() +
  labs(
    x     = "",
    y     = "Signature",
    color = ""
  )

## GSEA -----------
### Heatmap ------------
blood_gsea_res |>
  inner_join(
    blood_pathway_clusters,
    by = c("term_name" = "name")
  ) |>
  summarise(
    med_nes = median(NES),
    .by = c(group, cluster_label)
  ) |>
  pivot_wider(
    names_from = cluster_label,
    values_from = med_nes
  ) |>
  column_to_rownames("group") |>
  cor(
    method = "spearman",
    use = "pairwise.complete.obs"
  ) |>
  (\(m) {
    h <- hclust(as.dist(1 - m))
    cl <- cutree(h, k = 2)[h$order]
    mod <- setNames(
      paste("Module", match(cl, unique(cl))),
      names(cl)
    )
    
    m[h$order, h$order] |>
      as.data.frame() |>
      rownames_to_column("x") |>
      pivot_longer(
        cols = -x,
        names_to = "y",
        values_to = "rho"
      ) |>
      mutate(
        module_x = mod[x],
        module_y = mod[y]
      )
  })() |>
  mutate(
    x = factor(x, levels = unique(x)),
    y = factor(y, levels = levels(x))
  ) |>
  ggplot(
    aes(
      x = x,
      y = y,
      fill = rho
    )
  ) +
  geom_tile() +
  facet_grid(
    module_y ~ module_x,
    scales = "free",
    space = "free"
  ) +
  scale_y_discrete(limits = rev) +
  scale_fill_gradient2(
    low = "#1d2671",
    mid = "white",
    high = "#c33764",
    midpoint = 0,
    limits = c(-1, 1)
  ) +
  coord_fixed() +
  theme_custom() +
  labs(
    fill = expression(~rho)
  ) +
  theme(
    axis.text.x = element_text(angle = 90, vjust = .3),
    axis.title = element_blank(),
    panel.spacing = unit(2, "pt"),
    legend.position = "bottom",
    legend.title.position = "top"
  )
### Trend Plot ---------
blood_gsea_res |> 
  inner_join(blood_pathway_clusters,
             by=c("term_name"="name")) |> 
  group_by(group,cluster_label) |> 
  reframe(med_nes = median(NES)) |>
  mutate(group = factor(group, levels=c(
    "First Trimester",
    "Second Trimester",
    "Third Trimester",
    "Neonatal",
    "Early Childhood",
    "Late Childhood",
    "Adolescence"
  ) )) |> 
  ggplot(aes(
    x = group,
    y = med_nes,
    group = 1,
    fill=med_nes,
    color=med_nes
  )) +
  geom_point(shape=21,color="black",size=3) +
  geom_line() +
  theme_custom() +
  scale_fill_gradient2(
    high = "#9B6981FF",
    mid = "white",
    low = "#5399b0",
    midpoint = 0
  ) +
  scale_color_gradient2(
    high = "#9B6981FF",
    mid = "white",
    low = "#5399b0",
    midpoint = 0
  ) +
  geom_hline(yintercept = 0,linetype="dashed")+
  facet_wrap(~cluster_label,nrow=3)+
  guides(color="none")+
  theme(axis.text.x = element_text(angle=90,vjust=.3))+
  labs(
    x="",
    y="Median NES",
    fill="Median NES"
  )

### Focused Trend Plot -----------
blood_gsea_res |> 
  inner_join(blood_pathway_clusters,
             by=c("term_name"="name")) |> 
  group_by(group,cluster_label) |> 
  reframe(med_nes = median(NES)) |>
  mutate(group = factor(group, levels=c(
    "First Trimester",
    "Second Trimester",
    "Third Trimester",
    "Neonatal",
    "Early Childhood",
    "Late Childhood",
    "Adolescence"
  ) )) |> 
  filter(cluster_label %in% c(
    "Voltage-gated potassium channels",
    "Proteasome"
  )) |> 
  ggplot(aes(
    x = group,
    y = med_nes,
    group = 1,
    fill=med_nes,
    color=med_nes
  )) +
  geom_point(shape=21,color="black",size=3) +
  geom_line() +
  theme_custom() +
  scale_fill_gradient2(
    high = "#9B6981FF",
    mid = "white",
    low = "#5399b0",
    midpoint = 0
  ) +
  scale_color_gradient2(
    high = "#9B6981FF",
    mid = "white",
    low = "#5399b0",
    midpoint = 0
  ) +
  geom_hline(yintercept = 0,linetype="dashed")+
  facet_wrap(~cluster_label,nrow=3)+
  guides(color="none")+
  theme(axis.text.x = element_text(angle=50,hjust=1),
        legend.position = "bottom",
        legend.title.position = "top")+
  labs(
    x="",
    y="Median NES",
    fill="Median NES"
  )

## Leading Edge Expression vs Immune Profiles -----------
### Leading edge genes per cluster ------------
ledge_genes <- blood_gsea_res |>
  inner_join(
    blood_pathway_clusters,
    by = c("term_name" = "name")
  ) |>
  separate_rows(leadingEdge,sep=",") |> 
  (\(df) split(df$leadingEdge,df$cluster_label))() |> 
  map(~.x |> unique())
  

### Module lookup ----
cluster_modules <- blood_gsea_res |>
  inner_join(
    blood_pathway_clusters,
    by = c("term_name" = "name")
  ) |>
  summarise(
    med_nes = median(NES),
    .by = c(group, cluster_label)
  ) |>
  pivot_wider(
    names_from = cluster_label,
    values_from = med_nes
  ) |>
  column_to_rownames("group") |>
  cor(
    method = "spearman",
    use = "pairwise.complete.obs"
  ) |>
  (\(m) {
    h <- hclust(as.dist(1 - m))
    cl <- cutree(h, k = 2)[h$order]
    
    tibble(
      pathway = names(cl),
      module = paste("Module", match(cl, unique(cl)))
    )
  })()


### Leading edge * diagnosis int. ------

child_ledge_immune_cor <- map(ledge_genes, ~{
  child_se_adjusted[.x[.x %in% rownames(child_se_adjusted)], ] |>
    assay("log") |>
    as.matrix() |>
    colMedians() |>
    as.data.frame() |>
    setNames("path") |>
    rownames_to_column(".sample") |>
    inner_join(
      pivot_sample(child_se_adjusted) |> 
        dplyr::select(c(
          .sample,dev_stage,diagnosis,B.memory:pDC
        )) |> 
        pivot_longer(
          cols = B.memory:pDC,
          names_to = "cell_type",
          values_to = "proportion"
        ),
      by = ".sample"
    ) |>
    dplyr::reframe(
      broom::tidy(
        lm(
          path ~ proportion * diagnosis,
          data = pick(path, proportion, diagnosis)
        )
      ),
      .by = c(cell_type, dev_stage)
    )
}) |>
  bind_rows(.id = "pathway") |>
  filter(dev_stage != "Young Adulthood") |> 
  filter(grepl(":",term))

mother_ledge_immune_cor <- map(ledge_genes, ~{
  mother_se_adjusted[.x[.x %in% rownames(mother_se_adjusted)], ] |>
    assay("log") |>
    as.matrix() |>
    colMedians() |>
    as.data.frame() |>
    setNames("path") |>
    rownames_to_column(".sample") |>
    inner_join(
      pivot_sample(mother_se_adjusted) |> 
        dplyr::select(c(
          .sample,trimester,diagnosis,B.memory:pDC
        )) |> 
        pivot_longer(
          cols = B.memory:pDC,
          names_to = "cell_type",
          values_to = "proportion"
        ),
      by = ".sample"
    ) |>
    dplyr::reframe(
      broom::tidy(
        lm(
          path ~ proportion * diagnosis,
          data = pick(path, proportion, diagnosis)
        )
      ),
      .by = c(cell_type, trimester)
    )
}) |>
  bind_rows(.id = "pathway") |> 
  filter(grepl(":",term))

### What cell types? ---------
ledge_child_plot <- child_ledge_immune_cor |>
  dplyr::inner_join(
    cluster_modules,
    by = "pathway"
  ) |> 
  dplyr::reframe(
    n_tests  = dplyr::n(),
    n_sig    = sum(p.value < 0.05),
    prop_sig = n_sig / n_tests,
    enrich   = prop_sig / 0.05,
    .by      = cell_type
  ) |>
  mutate(cat="ASD") |> 
  mutate(cell_type=gsub("\\.", " ", cell_type)) |> 
  dplyr::arrange(dplyr::desc(enrich)) |> 
  slice_head(n=10) |>
  ggplot(aes(
    x=n_sig,
    y=reorder(cell_type,n_sig),
    fill=n_sig
  ))+
  geom_col()+
  theme_custom()+
  facet_grid(~cat)+
  scale_fill_gradientn(
    colours = palettes$cosmic_dawn |> rev(),
    limits = c(0,15),
    oob = scales::squish)+
  labs(
    x="No. of Significant\nAssociations",
    y="",
    fill="No. of Significant\nAssociations"
  )+
  theme(
    axis.text.x = element_text(angle=0,hjust =.3)
  )

ledge_mother_plot <- mother_ledge_immune_cor |>
  dplyr::inner_join(
    cluster_modules,
    by = "pathway"
  ) |> 
  dplyr::reframe(
    n_tests  = dplyr::n(),
    n_sig    = sum(p.value < 0.05),
    prop_sig = n_sig / n_tests,
    enrich   = prop_sig / 0.05,
    .by      = cell_type
  ) |>
  mutate(cat="ASDMO") |> 
  filter(!is.na(enrich)) |> 
  mutate(cell_type=gsub("\\.", " ", cell_type)) |> 
  dplyr::arrange(dplyr::desc(enrich)) |> 
  slice_head(n=10) |> 
  ggplot(aes(
    x=n_sig,
    y=reorder(cell_type,n_sig),
    fill=n_sig
  ))+
  geom_col()+
  theme_custom()+
  facet_grid(~cat)+
  scale_fill_gradientn(
    colours = palettes$cosmic_dawn |> rev(),
    limits = c(0,15),
    oob = scales::squish)+
  xlim(c(0,15))+
  labs(
    x="No. of Significant\nAssociations",
    y="",
    fill="No. of Significant\nAssociations"
  )+
  theme(
    axis.text.x = element_text(angle=0,hjust =.3)
  )

(ledge_child_plot/ledge_mother_plot)+plot_layout(guides = "collect")


### END of Used Code ---------------

### Heatmap ----
### Module lookup ----
cluster_modules <- blood_gsea_res |>
  inner_join(
    blood_pathway_clusters,
    by = c("term_name" = "name")
  ) |>
  summarise(
    med_nes = median(NES),
    .by = c(group, cluster_label)
  ) |>
  pivot_wider(
    names_from = cluster_label,
    values_from = med_nes
  ) |>
  column_to_rownames("group") |>
  cor(
    method = "spearman",
    use = "pairwise.complete.obs"
  ) |>
  (\(m) {
    h <- hclust(as.dist(1 - m))
    cl <- cutree(h, k = 2)[h$order]
    
    tibble(
      pathway = names(cl),
      module = paste("Module", match(cl, unique(cl)))
    )
  })()

### Heatmap ----
immune_cor_sum_df <- child_ledge_immune_cor |>
  group_by(pathway, cell_type) |>
  reframe(med_r = median(estimate)) |>
  mutate(cohort = "Child") |>
  bind_rows(
    mother_ledge_immune_cor |>
      group_by(pathway, cell_type) |>
      reframe(med_r = median(estimate)) |>
      mutate(cohort = "Mother")
  ) |>
  inner_join(
    cluster_modules,
    by = "pathway"
  ) |> 
  mutate(cell_type = gsub("\\."," ",cell_type)) |> 
  mutate(cell_type = gsub("  "," ",cell_type)) |> 
  filter(!is.na(med_r)) |> 
  (\(d) {
    hc_order <- \(m) {
      if (nrow(m) < 3) return(rownames(m))
      h <- hclust(dist(m), method = "ward.D2")
      h$labels[h$order]
    }
    
    ct_levels <- d |>
      unite("col", pathway, cohort) |>
      pivot_wider(
        id_cols = cell_type,
        names_from = col,
        values_from = med_r,
        values_fill = 0
      ) |>
      column_to_rownames("cell_type") |>
      as.matrix() |>
      hc_order()
    
    path_levels <- d |>
      unite("col", cohort, cell_type) |>
      pivot_wider(
        id_cols = c(module, pathway),
        names_from = col,
        values_from = med_r,
        values_fill = 0
      ) |>
      split(~module) |>
      map(\(m) {
        m |>
          dplyr::select(-module) |>
          column_to_rownames("pathway") |>
          as.matrix() |>
          hc_order()
      }) |>
      unlist(use.names = FALSE)
    
    d |>
      mutate(
        pathway = factor(pathway, levels = path_levels),
        cell_type = factor(cell_type, levels = rev(ct_levels))
      )
  })() 

# not considering: dendritic cells, Tfh for children
# not considering: denditic, mast, nk, tfh, tgd cells for mothers
immune_cor_sum_df |> 
  filter((cohort == "Mother") & 
           !grepl("Dendritic|Mast|NK|Tfh|gamma",cell_type) |
           (cohort == "Child") & 
           !grepl("Dendritic|Tfh",cell_type)) |> 
  ggplot(
    aes(
      x = pathway,
      y = cell_type,
      fill = med_r
    )
  ) +
  geom_tile(
    color = "black",
    linewidth = 0.005
  ) +
  facet_grid(
    cohort ~ module,
    scales = "free",
    space = "free"
  ) +
  scale_fill_gradient2(
    low = "#1d2671",
    mid = "white",
    high = "#c33764",
    midpoint = 0,
    na.value = "grey90",
    limits = c(-0.3, 0.3),
    oob = scales::squish
  ) +
  theme_custom() +
  theme(
    axis.text.x = element_text(angle = 90, vjust=.3)
  ) +
  labs(
    x = "",
    y = "",
    fill = expression("Spearman " * rho)
  )

### Test ---------

child_ledge_immune_cor |> 
  inner_join(cluster_modules,
             by="pathway") |> 
  filter(!grepl("Dendritic|Tfh",cell_type)) |> 
  filter(module == "Module 1") |> 
  group_by(cell_type) |>
  reframe(med_r = median(estimate),
          max_r = max(estimate)) |>
  arrange(desc(med_r))
  

mother_ledge_immune_cor |> 
  inner_join(cluster_modules,
             by="pathway") |> 
  filter(!grepl("Dendritic|Mast|NK|follicular|gamma",cell_type)) |>
  filter(module == "Module 2") |> 
  group_by(cell_type) |>
  reframe(med_r = median(estimate),
          max_r = max(estimate)) |>
  arrange(desc(med_r))


#### Example Plot --------------
child_ledge_immune_cor |> 
  mutate(
    
    cell_type = gsub("\\.", " ", cell_type),
    cell_type = gsub(" Tregs ", "Tregs", cell_type),
    cell_type = str_wrap(cell_type,width = 20)
  ) |> 
  inner_join(cluster_modules,
             by="pathway") |> 
  filter(!grepl("Dendritic|follicular",cell_type)) |> 
  filter(module == "Module 1") |>
  filter(grepl("reg",cell_type)) |> 
  ggplot(aes(
    x=dev_stage,
    y=estimate,
    group = cell_type,
    color=estimate
  ))+
  geom_path(linewidth = 1)+
  geom_point(size=2)+
  geom_hline(yintercept = 0,
             linetype ="dashed",
             color = "grey30")+
  facet_wrap(~cell_type,nrow=3)+
  scale_color_gradient2(
    low = "#1d2671",
    mid = "grey90",
    high = "#c33764",
    midpoint = 0,
    na.value = "grey90",
    limits = c(-0.3, 0.3),
    oob = scales::squish
  ) +
  theme_custom()+
  labs(
    x="",
    y=expression("Module 1 "*~rho),
    color=expression("Module 1 "*~rho)
  )
  
#### Child Module 1 ---------
child_ledge_immune_cor |> 
  mutate(
    
    cell_type = gsub("\\.", " ", cell_type),
    cell_type = gsub(" Tregs ", "Tregs", cell_type),
    cell_type = str_wrap(cell_type,width = 20)
  ) |> 
  inner_join(cluster_modules,
             by="pathway") |> 
  filter(!grepl("Dendritic|follicular",cell_type)) |> 
  filter(module == "Module 1") |>
  ggplot(aes(
    x=dev_stage,
    y=estimate,
    group = cell_type,
    color=estimate
  ))+
  geom_path(linewidth = 1)+
  geom_point(size=2)+
  geom_hline(yintercept = 0,
             linetype ="dashed",
             color = "grey30")+
  facet_wrap(~cell_type,nrow=3)+
  scale_color_gradient2(
    low = "#1d2671",
    mid = "grey90",
    high = "#c33764",
    midpoint = 0,
    na.value = "grey90",
    limits = c(-0.3, 0.3),
    oob = scales::squish
  ) +
  theme_custom()+
  labs(
    x="",
    y=expression(~rho),
    color=expression(~rho),
    title = "Child Module 1 Pathway Correlations"
  )

#### Child Module 2 -------------
child_ledge_immune_cor |> 
  mutate(
    
    cell_type = gsub("\\.", " ", cell_type),
    cell_type = gsub(" Tregs ", "Tregs", cell_type),
    cell_type = str_wrap(cell_type,width = 20)
  ) |> 
  inner_join(cluster_modules,
             by="pathway") |> 
  filter(!grepl("Dendritic|follicular",cell_type)) |> 
  filter(module == "Module 2") |>
  ggplot(aes(
    x=dev_stage,
    y=estimate,
    group = cell_type,
    color=estimate
  ))+
  geom_path(linewidth = 1)+
  geom_point(size=2)+
  geom_hline(yintercept = 0,
             linetype ="dashed",
             color = "grey30")+
  facet_wrap(~cell_type,nrow=3)+
  scale_color_gradient2(
    low = "#1d2671",
    mid = "grey90",
    high = "#c33764",
    midpoint = 0,
    na.value = "grey90",
    limits = c(-0.3, 0.3),
    oob = scales::squish
  ) +
  theme_custom()+
  labs(
    x="",
    y=expression(~rho),
    color=expression(~rho),
    title = "Child Module 2 Pathway Correlations"
  )
#### Mother Module 1 ---------
mother_ledge_immune_cor |> 
  mutate(
    
    cell_type = gsub("\\.", " ", cell_type),
    cell_type = gsub(" Tregs ", "Tregs", cell_type),
    cell_type = str_wrap(cell_type,width = 20)
  ) |> 
  inner_join(cluster_modules,
             by="pathway") |>  
  filter(
    !grepl("Dendritic|Mast|NK|follicular|gamma",cell_type)) |>
  filter(module == "Module 1") |>
  ggplot(aes(
    x=trimester,
    y=estimate,
    group = cell_type,
    color=estimate
  ))+
  geom_path(linewidth = 1)+
  geom_point(size=2)+
  geom_hline(yintercept = 0,
             linetype ="dashed",
             color = "grey30")+
  facet_wrap(~cell_type,nrow=3)+
  scale_color_gradient2(
    low = "#1d2671",
    mid = "grey90",
    high = "#c33764",
    midpoint = 0,
    na.value = "grey90",
    limits = c(-0.3, 0.3),
    oob = scales::squish
  ) +
  theme_custom()+
  labs(
    x="",
    y=expression(~rho),
    color=expression(~rho),
    title = "Mother Module 1 Pathway Correlations"
  )

#### Mother Module 2 -------------
mother_ledge_immune_cor |> 
  mutate(
    
    cell_type = gsub("\\.", " ", cell_type),
    cell_type = gsub(" Tregs ", "Tregs", cell_type),
    cell_type = str_wrap(cell_type,width = 20)
  ) |> 
  inner_join(cluster_modules,
             by="pathway") |>  
  filter(
    !grepl("Dendritic|Mast|NK|follicular|gamma",cell_type)) |>
  filter(module == "Module 2") |>
  ggplot(aes(
    x=trimester,
    y=estimate,
    group = cell_type,
    color=estimate
  ))+
  geom_path(linewidth = 1)+
  geom_point(size=2)+
  geom_hline(yintercept = 0,
             linetype ="dashed",
             color = "grey30")+
  facet_wrap(~cell_type,nrow=3)+
  scale_color_gradient2(
    low = "#1d2671",
    mid = "grey90",
    high = "#c33764",
    midpoint = 0,
    na.value = "grey90",
    limits = c(-0.3, 0.3),
    oob = scales::squish
  ) +
  theme_custom()+
  labs(
    x="",
    y=expression(~rho),
    color=expression(~rho),
    title = "Mother Module 2 Pathway Correlations"
  )
# Combined PFC DEG Analysis-----------------
## Libraries ------------------
library(tidyverse)
library(tidybulk)
library(fenr)
library(SummarizedExperiment)
library(sva)
library(ggpubr)

invisible(lapply(
  list.files(path = "./scripts/bin/",
             pattern = "*.R", full.names = TRUE),
  source))

## Load Data ----------------

# Postmortem brain SEs
pm_v_2019_se <- readRDS("./results/base_obj/pm_v_2019_se.rds")
pm_w_2024_se <- readRDS("./results/base_obj/pm_w_2024_se.rds")

# Create Combined PFC SE ------------
common_genes <- intersect(rownames(pm_v_2019_se), rownames(pm_w_2024_se))

pm_v_2019_se_filt <- pm_v_2019_se[common_genes, ] |>
  (\(se) {
    assay(se, "counts") <- as.matrix(assay(se, "counts"))
    rowData(se) <- data.frame(gene_name = rownames(se))
    se
  })() 

pm_w_2024_se_filt <- pm_w_2024_se[
  common_genes, pm_w_2024_se$sex != "XYY"]|>
  (\(se) {
    assay(se, "counts") <- as.matrix(assay(se, "counts"))
    rowData(se) <- data.frame(gene_name = rownames(se))
    se
  })() 

pm_w_2024_se_filt$sex <- pm_w_2024_se_filt$sex |>
  recode(M = "XY", F = "XX")

colData(pm_v_2019_se_filt) <- colData(pm_v_2019_se_filt) |>
  as_tibble() |>
  dplyr::select(sample, cell_type, region, patient, diagnosis, age, sex, study,pmi) |> 
  (\(df) {rownames(df) = df$sample;df})()|> 
  DataFrame()

colData(pm_w_2024_se_filt) <- colData(pm_w_2024_se_filt) |>
  as_tibble() |>
  dplyr::select(sample, cell_type, region, patient, diagnosis, age, sex, study,pmi) |> 
  (\(df) {rownames(df) = df$sample;df})()|> 
  DataFrame()

pm_combo_se <- cbind(pm_v_2019_se_filt, pm_w_2024_se_filt)

pm_combo_se <- pm_combo_se[,pm_combo_se$region == "PFC"] |> 
  adjust_abundance(
    .factor_of_interest = diagnosis,
    .factor_unwanted = study)

## Fix up PFC Obj. ---------
pm_combo_se$dev_stage <- case_when(
  pm_combo_se$age <= 12 ~ "Early/Late Childhood",
  pm_combo_se$age > 12 & pm_combo_se$age <= 20 ~ "Adolescence",
  pm_combo_se$age > 20 & pm_combo_se$age <= 60 ~ "Young/Middle Adulthood",
  pm_combo_se$age > 60 & pm_combo_se$age <= 100 ~ "Late Adulthood",
  TRUE ~ NA_character_
)

pm_combo_se$sex <- case_when(
  pm_combo_se$sex == "XY" ~ "M",
  pm_combo_se$sex == "XX" ~ "F",
  .default = pm_combo_se$sex
)

cell_cycle_score <- pm_combo_se |> 
  pivot_se(features = cell_cycle_genes) |> 
  group_by(.sample) |> 
  reframe(cell_cycle_score=median(counts_adjusted))

# adding in VST
assay(pm_combo_se,"vst") <- DESeq2::vst(assay(pm_combo_se,"counts_adjusted"))


pm_combo_se <- pm_combo_se[,!pm_combo_se$cell_type %in% c(
  "Neu-mat","Neu-NRGN-I","Neu-NRGN-II" 
)]

saveRDS(pm_combo_se,
        file = "./results/pfc/pm_combo_se.rds")

#pm_combo_se <- readRDS("./results/pfc/pm_combo_se.rds")

## Differential Expression --------

pm_combo_dev_res <- pivot_sample(pm_combo_se) |>
  distinct(cell_type,dev_stage) |>
  pmap(
    \(cell_type,dev_stage) {
      
      message(cell_type,dev_stage)
      
      se_sub <- pm_combo_se[, pm_combo_se$cell_type == cell_type & pm_combo_se$dev_stage == dev_stage]
      
      lvls <- c("TD", "ASD")
      
      covars <- c()
      if (length(unique(se_sub$sex)) > 1) covars <- c(covars, "sex")
      
      fm <- paste(
        "~ diagnosis + age + pmi",
        if (length(covars) > 0) paste("+", paste(covars, collapse = " + ")) else ""
      ) |>
        as.formula()
      
      
      res <- se_sub |> 
        identify_abundant() |> 
        keep_abundant() |> 
        (\(se){
          res <- se |> 
            test_differential_expression(
              fm,
              .abundance = "counts_adjusted",
              method = "DESeq2"
            ) |> 
            (\(se) se@metadata$tidybulk$DESeq2_fit)() |> 
            inner_join(
              tidybulk::pivot_transcript(se),
              by=c("transcript"=".feature")
            )
        })()  |>
        dplyr::mutate(
          cell_type = cell_type,
          dev_stage = dev_stage,
          n_td = length(se_sub$diagnosis[se_sub$diagnosis == lvls[1]]),
          n_asd = length(se_sub$diagnosis[se_sub$diagnosis == lvls[2]]),
          comparison = paste(lvls, collapse = " vs. "),
          formula = fm |> all.vars() |> paste(collapse = ","),
          study = "combined",
          level = "single_nuclei"
        )
      
      return(res)
    }
  ) |>
  bind_rows()

saveRDS(pm_combo_dev_res,file="./results/pfc/pm_combo_dev_res.rds")

## GSEA ---------------------------------
go_term_data <- {
  options(GO_ANNOTATION_URL = "https://ftp.ebi.ac.uk/pub/databases/GO/goa/HUMAN")
  fenr::fetch_go(species = "goa_human")
}

pfc_ranks <- pm_combo_dev_res |>
  mutate(combo=paste(cell_type,dev_stage,sep="_")) |> 
  mutate(combo=gsub("\\:","_int_",combo)) |> 
  mutate(
    rank_stat = sign(log2FoldChange) * -log10(pvalue)
  ) |> 
  (\(df) split(df, df$combo))() |>
  map(~{
    .x |>
      distinct(gene_name, rank_stat) |>
      deframe()
  }) |>
  (\(lst) lst[lengths(lst) > 10])()

pfc_gsea_res <- furrr::future_map(
  pfc_ranks,
  ~{
    run_fgsea(
      ranked_genes = .x,
      db = "GO",
      term_data =go_term_data,
      species = "goa_human",
      feature_col = "gene_symbol"
    )
  },
  .progress = TRUE) |>
  bind_rows(.id = "group")


pfc_gsea_res_sig <- pfc_gsea_res |>
  filter(
    size > 10,
    padj < 0.1
  ) 

## Save Data --------
saveRDS(pfc_gsea_res_sig,file="./results/pfc/pfc_gsea_res_sig.rds")
# Combined PFC Analysis-----------------
## Libraries ------------------
library(tidyverse)
library(tidybulk)
library(fenr)
library(SummarizedExperiment)
library(sva)
library(ggpubr)

invisible(lapply(
  list.files(path = "./scripts/bin/",
             pattern = "*.R", full.names = TRUE),
  source))

## Load Data ------------
pm_combo_se <- readRDS("./results/pfc/pm_combo_se.rds")
pfc_gsea_res_sig <- readRDS("./results/pfc/pfc_gsea_res_sig.rds")
pm_combo_dev_res <- readRDS("./results/pfc/pm_combo_dev_res.rds")

## No. of Cells/Dev Stage --------
pm_combo_se |>
  colData() |>
  as.data.frame() |> 
  dplyr::count(cell_type,dev_stage) |> 
  mutate(dev_stage = factor(dev_stage,levels=c(
    "Early/Late Childhood","Adolescence", "Young/Middle Adulthood"
  ) |> rev()
  )) |> 
  ggplot(aes(
    y=dev_stage,
    x=reorder(cell_type,n),
    fill=n
  ))+
 geom_tile(
    color = "black",
    linewidth = 0.5
  ) +
  geom_text(
    aes(
      label = n,
      color = n > max(n) / 1.5
    ),
    size = 4
  ) +
  scale_color_manual(
    values = c("TRUE" = "white", "FALSE" = "black"),
    guide = "none"
  ) +
  scale_fill_gradientn(
    colors = c("#F0F2F0","#000C40")
  ) +
  theme_custom() +
  theme(
    legend.position = "right",
    legend.title.position = "top"
  ) +
  labs(
    x = "",
    y = "",
    fill = "No. of Samples"
  )

## No. of DEGs ---------------

pm_combo_dev_res |> 
  filter(abs(log2FoldChange)>log2(1.5),pvalue<0.05) |> 
  dplyr::count(cell_type) |> 
  ggplot(aes(
    x=n,
    y=reorder(cell_type,n),
    fill=n
  ))+
  geom_col()+
  theme_custom() +
  scale_fill_gradientn(
    colors = c("#cce6e3", "#cbced6", "#000C40","#000C40")
  )+
  labs(
    y="",
    x="No. of DEGs",
    fill="No. of DEGs"
  )


## No. of DEGs/Dev Stage ------------
pm_combo_dev_res |>
  filter(abs(log2FoldChange) > log2(1.5), pvalue < 0.05) |>
  dplyr::count(cell_type, dev_stage) |>
  mutate(
    dev_stage = factor(
      dev_stage,
      levels = c(
        "Early/Late Childhood",
        "Adolescence",
        "Young/Middle Adulthood"
      )
    )
  ) |>
  group_by(cell_type) |> 
  mutate(bias=case_when(
    n[dev_stage =="Early/Late Childhood"] > n[dev_stage =="Young/Middle Adulthood"] ~ 1,
    n[dev_stage =="Early/Late Childhood"] < n[dev_stage =="Young/Middle Adulthood"] ~ 2
  )) |> 
  ungroup() |> 
  mutate(cell_type = fct_reorder(cell_type,bias)) |> 
  ggplot(aes(
    x = dev_stage,
    y = n,
    fill = n,
    group = cell_type
  )) +
  geom_line() +
  geom_point(
    shape = 21,
    size = 3
  ) +
  facet_wrap(~cell_type,nrow=2) +
  theme_custom() +
  scale_fill_gradientn(
    colors = palettes$andes_mint
  )+
  # theme(legend.position = "bottom",
  #       legend.title.position = "top")+
  labs(
    x="",
    y="No. of DEGs",
    fill="No. of DEGs"
  )

## Cluster GSEA Terms ----------
pfc_pathway_overlaps <- pfc_gsea_res_sig |> 
  separate_rows(leadingEdge,sep=",") |> 
  (\(df) split(df$leadingEdge,df$term_name))() |> 
  map(~.x |> unique()) |> 
  get_pairwise_overlaps() 


pfc_pathway_clusters <- pfc_pathway_overlaps |>
  dplyr::filter(jaccard > 0.3) |>
  dplyr::select(source, target, overlap, jaccard, num_shared) |>
  tidygraph::as_tbl_graph(directed = FALSE) |>
  dplyr::mutate(
    degree  = tidygraph::centrality_degree(),
    cluster = tidygraph::group_leiden(
      weights            = jaccard,
      objective_function = "modularity"
    ) |>
      factor()
  ) |> 
  as.data.frame() |> 
  group_by(cluster) |> 
  mutate(n_terms = n()) |> 
  ungroup() |> 
  filter(n_terms>2) |> 
  arrange(cluster,desc(degree)) 

pfc_pathway_clusters <- pfc_pathway_clusters |> 
  mutate(cluster_label = case_when(
    cluster == 1 ~ "GABAergic signaling",
    cluster == 2 ~ "Ribosome/translation",
    cluster == 3 ~ "Cadherin/catenin adherens junctions",
    cluster == 4 ~ "Catalytic spliceosome",
    cluster == 5 ~ "Glutamatergic signaling",
    cluster == 6 ~ "Spliceosome assembly",
    cluster == 7 ~ "G-protein signaling",
    cluster == 8 ~ "Calcium-regulated exocytosis",
    cluster == 9 ~ "Vesicle acidification",
    cluster == 10 ~ "Mitochondrial complex I",
    cluster == 11 ~ "ABC/lipid transporters",
    cluster == 12 ~ "Proteosome",
    cluster == 13 ~ "Small ribosomal subunit",
    cluster == 14 ~ "Voltage-gated potassium channels",
    cluster == 15 ~ "Transcription factor activity",
    cluster == 16 ~ "Translation initiation",
    # seems to overlap heavily with 7
    cluster == 17 ~ "G-protein signaling",
    cluster == 18 ~ " Type II interferon response",
    cluster == 19 ~ "Vocal/social behavior",
    cluster == 20 ~ "Cytokine production",
    cluster == 21 ~ "Microtubule complex",
    cluster == 22 ~ "Intraciliary transport",
    cluster == 23 ~ "Sodium transport"
  ))

pfc_gsea_res_sig_clust <- pfc_gsea_res_sig |> 
  inner_join(
    pfc_pathway_clusters,
    by = c("term_name" = "name")
  ) |> 
  separate(group,
           into = c("cell_type","dev_stage"),
           sep = "_",
           remove = F) 

## Top Trends per Cell Type/Dev Stage ---------
pfc_gsea_res_sig_clust |> 
  group_by(cell_type,dev_stage,cluster_label) |> 
  reframe(med_nes = median(NES)) |> 
  mutate(
    dev_stage = factor(
      dev_stage,
      levels = c(
        "Early/Late Childhood",
        "Adolescence",
        "Young/Middle Adulthood"
      )
    )
  ) |>
  ggplot(aes(
    x=reorder(cell_type,med_nes),
    y=reorder(cluster_label,med_nes),
    fill=med_nes
  ))+
  geom_tile()+
  theme_custom()+
  scale_fill_rb()+
  facet_grid(~dev_stage)+
  labs(
    x="",
    y="",
    fill="Median NES"
  )

### Focused Trends -----------
pfc_gsea_res_sig_clust |> 
  group_by(cell_type,dev_stage,cluster_label) |> 
  reframe(med_nes = median(NES)) |> 
  filter(cluster_label %in% c(
    "Spliceosome assembly",
    "Catalytic spliceosome",
    "G-protein signaling",
    "Cadherin/catenin adherens junctions",
    "Transcription factor activity",
    "GABAergic signaling",
    "Glutamatergic signaling",
    "Vesicle acidification"
  )) |> 
  mutate(
    dev_stage = factor(
      dev_stage,
      levels = c(
        "Early/Late Childhood",
        "Adolescence",
        "Young/Middle Adulthood"
      )
    )
  ) |>
  ggplot(aes(
    x=reorder(cell_type,med_nes),
    y=reorder(cluster_label,med_nes),
    fill=med_nes
  ))+
  geom_tile()+
  theme_custom()+
  scale_fill_rb()+
  facet_grid(~dev_stage)+
  theme(strip.text.x = element_text(size = 10))+
  labs(
    x="",
    y="",
    fill="Median NES"
  )
## Transcription factor trend ---------
# TFs appear to be downregulated in early childhood
tfs <- dorothea::dorothea_hs |> 
  filter(confidence %in% c("A","B","C","D")) |> 
  pull(tf) |> 
  unique()

tf_df <- pm_combo_se |> 
  pivot_se(features = tfs) |> 
  group_by(cell_type,patient) |> 
  reframe(med_vst = median(vst),
          dev_stage,
          diagnosis) |> 
  distinct()

tf_df |> 
  mutate(
    dev_stage = factor(
      dev_stage,
      levels = c(
        "Early/Late Childhood",
        "Adolescence",
        "Young/Middle Adulthood"
      )
    )
  ) |>
  ggplot(aes(
    x = dev_stage,
    y = med_vst,
    fill = diagnosis
  )) +
  geom_boxplot() +
  theme_custom() +
  facet_grid(~cell_type)+
  scale_fill_manual(values=blood_diag_cols)+
  theme(legend.position = "bottom",
        legend.title.position = "top")+
  labs(
    x="",
    y="No. of DEGs",
    fill="No. of DEGs"
  )



pfc_gsea_res_sig_clust |> 
  filter(cluster_label=="Transcription factor activity") |>
  separate_rows(leadingEdge,sep = ",") |>
  distinct(leadingEdge,cell_type) |>
  dplyr::count(leadingEdge) |>
  filter(n>3) |> view()
