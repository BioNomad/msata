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

