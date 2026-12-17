##------------------------------------------------------------------------------
##
## Script name: 'rovquantR' dataset preparation.
##
## Purpose of script: This R script loads and cleans data for internal use in 'rovquantR'.
##
## Author: Pierre Dupont
## Email: pierre.dupont@nmbu.no
##
## Date Created: 2024-09-04
## Last Modified: 2025-07-01
##
## Copyright (c) Applied Quantitative Ecology Group (AQEG), 2024
## Faculty of Environmental Sciences and Natural Resource Management (MINA)
## Norwegian University of Life Sciences (NMBU), Ås, Norway 
##
##------------------------------------------------------------------------------
##
## Notes: this script is for internal use only!
##   
##------------------------------------------------------------------------------

rm(list = ls())
gc()

##-- Identify user and set corresponding DropBox directory
if(Sys.info()['user'] == 'pidu') {
  dir.git <- "C:/My_documents/RovQuant"
  dir.dropbox <- "C:/Users/pidu/AQEG Dropbox/AQEG Team Folder/RovQuant"
}
if(Sys.info()['user'] == 'pierredupont') {
  dir.git <- "/Users/pierredupont/Documents/RovQuant"
  dir.dropbox <- "/Users/pierredupont/Dropbox (AQEG)/AQEG Team Folder/RovQuant/"
}
if(Sys.info()['user'] == 'cymi') {
  dir.git <- "C:/My_documents/rovquant/analyses/Rgit/RovQuant/"
  dir.dropbox <- "C:/Users/cymi/AQEG Dropbox/AQEG Team Folder/RovQuant"
}
if(Sys.info()['user'] == 'richbi') {
  dir.git <- "C:/Users/richbi/OneDrive - Norwegian University of Life Sciences/PROJECTS/RovQuant"
  dir.dropbox <- "C:/Users/richbi/AQEG Dropbox/AQEG Team Folder/RovQuant"
}
if(Sys.info()['user'] == 'seasunci') {
  dir.git <- "C:/Users/seasunci/02_RovQuant/RovQuant"
  dir.dropbox <- "C:/Users/seasunci/AQEG Dropbox/AQEG Team Folder/RovQuant"
}

##-- Libraries
library(usethis)
library(stringi)
library(dplyr)
library(sf)
library(raster)
library(rmapshaper)
library(colorspace)
library(nngeo)
library(smoothr)



##------------------------------------------------------------------------------

##-- Create a folder to contain this script, as well as other R scripts used 
##-- during package development ; Only done once when creating the package
#usethis::use_data_raw()

##------------------------------------------------------------------------------

##------ CLEANING OBJECTS ------

##-- Load and prepare translation data 
##-- This is saved in R/sysdata.rda as it is only used inside the 'translateForeignCharacters' function.
load(file.path(dir.git, "Analyses/CharacterTranslation.RData"))
head(fromto)

##-- Load and prepare age label data 
##-- This is saved in R/sysdata.rda as it is only used inside the 'cleanRovBaseData' function.
load(file.path(dir.dropbox,"DATA/MISC DATA/age.lookup.table.RData"))
head(age.lookup.table)


##-- Create list for renaming Rovbase files 
##-- This is saved in R/sysdata.rda as it is for internal use in 'rovquantR' functions.
r.list.internal = c(
  Age_estimated = "Alder, vurdert",
  Age = "Alder, verifisert",
  Age_verif_by = "Alder, verifisert av",
  Age_class = "Alder på dødt individ",
  Age_class_verif = "Aldersklasse verifisert SVA",
  Analyzed_by = "AnalysertAv",
  Analysis_priority = "Analyseprioritet",
  Approved_by = "Godkjent av",
  Approved_date = "Godkjentdato",
  Assessment = "Vurdering",
  Barcode_sample = "Strekkode (Prøve)",
  Barcode = "Strekkode (Analyse)",
  Birth_territory = "Født revir",
  CITES = "CITES-nummer",
  Collected_by = "Hvem samlet inn",
  Collector_name = "Samlet selv - Navn",
  Collector_phone = "Samlet selv - Telefon",
  Collector_email = "Samlet selv - E-post",
  Collector_role = "Samlet selv - Rolle",
  Collector_other_name = "Annen innsamler - Navn" ,
  Collector_other_phone = "Annen innsamler - Telefon",
  Collector_other_email = "Annen innsamler - E-post",
  Collector_other_role = "Annen innsamler - Rolle",
  Comments_sample = "Merknad (Prøve)",
  Comments = "Merknad (Analyse)",
  Control_status = "Kontrollstatus",
  Coordinate_system = "Koordinatsystem",
  Counted_off_against_decision = "Regnes av mot vedtak",
  County_number = "Fylkenummer",
  County = "Fylke",
  Date = "Funnetdato",
  Date = "Dødsdato",
  Death_cause = "Bakgrunn/årsak",
  Death_method = "Bakgrunn/årsak metode",
  Death_purpose = "Bakgrunn/årsak formål",
  DNAID_sample = "DNAID (Prøve)",
  DNAID = "DNAID (Analyse)",
  EventID = "HendelseID",
  East_Original = "Øst (opprinnelig)",
  East_RT90 = "Øst (RT90)",
  East_UTM33 = "Øst (UTM33/SWEREF99 TM)",
  Felling_site_verif = "Kontroll av fellingsted",
  Field_personnel ="Feltpersonell",
  Hunting_date = "Observasjons/Jaktdato",
  Id = "Individ",
  Id = "Individ (Rovbase)",
  IdSimplified = "ROVBASE_IndividID",
  Juvenile = "Yngling",
  Mountain_area = "Fjellområde",
  Method = "Metode",
  Municipality_number = "Kommunenummer",
  Municipality = "Kommune",
  North_original = "Nord (opprinnelig)",
  North_RT90 = "Nord (RT90)",
  North_UTM33 = "Nord (UTM33/SWEREF99 TM)",
  Origin = "Opprinnelse",
  Outcome = "Utfall",
  Last_saved_by_sample = "Sist lagret av (Prøve)",
  Last_saved_sample = "Sist lagret dato (Prøve)",
  Last_saved_by = "Sist lagret av (Analyse)",
  Last_saved = "Sist lagret dato (Analyse)",
  Last_saved_by = "Sist lagret av",
  Last_saved =  "Sist lagret dato",
  Locality = "Lokalitet",
  Location = "Funnsted",
  Lansstyrelsen_number = "Länsstyrelsens nr",
  Quality_checked = "Kvalitetssikret av feltpersonell",
  Quality_check_name = "Kvalitetssikrer - navn",
  Quality_check_orga = "Kvalitetssikrer - Organisasjon",
  Release_Date = "Frigivelsesdato",
  Sample_type = "Prøvetype",
  Sensitivity = "Følsomhet",
  Species_sample = "Art (Prøve)",
  Site_quality = "Stedkvalitet",
  Time_of_death = "Dødstidspunkt",
  Tips_name = "Tipser - Navn",
  Tips_phone = "Tipser - Telefon",
  Tips_email = "Tipser - E-post",
  Tips_role = "Tipser - Rolle",
  Tissue_sample = "Vevsprøve tatt",
  Release_Date = "Frigivelsesdato",
  RovbaseID = "RovbaseID (Analyse)",
  RovbaseID_sample = "RovbaseID (Prøve)",
  Species = "Art (Analyse)",
  Species = "Art",
  Sample_status = "Prøvestatus",
  Sensitivity = "Følsomhet",
  Sex_analysis = "Kjønn (Analyse)",
  Sex = "Kjønn (Individ)",
  Sex = "Kjønn",
  Sex = "Kön",
  Site_quality = "Stedkvalitet",
  SVAID = "SVAID",
  Uncertain_date = "Usikker dødsdato",
  Weight_slaughter = "Slaktevekt",
  Weight_total =  "Helvekt")

# [CM] Switch uses of columns sex for wolf reproducibility
r.list.internalWolf = c(
  Age_estimated = "Alder, vurdert",
  Age = "Alder, verifisert",
  Age_verif_by = "Alder, verifisert av",
  Age_class = "Alder på dødt individ",
  Age_class_verif = "Aldersklasse verifisert SVA",
  Analyzed_by = "AnalysertAv",
  Analysis_priority = "Analyseprioritet",
  Approved_by = "Godkjent av",
  Approved_date = "Godkjentdato",
  Assessment = "Vurdering",
  Barcode = "Strekkode (Prøve)",                  #[PD]
  Barcode_analysis = "Strekkode (Analyse)",       #[PD]
  Birth_territory = "Født revir",
  CITES = "CITES-nummer",
  Collected_by = "Hvem samlet inn",
  Collector_name = "Samlet selv - Navn",
  Collector_phone = "Samlet selv - Telefon",
  Collector_email = "Samlet selv - E-post",
  Collector_role = "Samlet selv - Rolle",
  Collector_other_name = "Annen innsamler - Navn" ,
  Collector_other_phone = "Annen innsamler - Telefon",
  Collector_other_email = "Annen innsamler - E-post",
  Collector_other_role = "Annen innsamler - Rolle",
  Comments_sample = "Merknad (Prøve)",
  Comments = "Merknad (Analyse)",
  Control_status = "Kontrollstatus",
  Coordinate_system = "Koordinatsystem",
  Counted_off_against_decision = "Regnes av mot vedtak",
  County_number = "Fylkenummer",
  County = "Fylke",
  Date = "Funnetdato",
  Date = "Dødsdato",
  Death_cause = "Bakgrunn/årsak",
  Death_method = "Bakgrunn/årsak metode",
  Death_purpose = "Bakgrunn/årsak formål",
  DNAID = "DNAID (Prøve)",                        #[PD]
  DNAID_analysis = "DNAID (Analyse)",             #[PD]
  EventID = "HendelseID",
  East_Original = "Øst (opprinnelig)",
  East_RT90 = "Øst (RT90)",
  East_UTM33 = "Øst (UTM33/SWEREF99 TM)",
  Felling_site_verif = "Kontroll av fellingsted",
  Field_personnel ="Feltpersonell",
  Hunting_date = "Observasjons/Jaktdato",
  Id = "Individ",
  Id = "Individ (Rovbase)",
  IdSimplified = "ROVBASE_IndividID",
  Juvenile = "Yngling",
  Mountain_area = "Fjellområde",
  Method = "Metode",
  Municipality_number = "Kommunenummer",
  Municipality = "Kommune",
  North_original = "Nord (opprinnelig)",
  North_RT90 = "Nord (RT90)",
  North_UTM33 = "Nord (UTM33/SWEREF99 TM)",
  Origin = "Opprinnelse",
  Outcome = "Utfall",
  Last_saved_by_sample = "Sist lagret av (Prøve)",
  Last_saved_sample = "Sist lagret dato (Prøve)",
  Last_saved_by = "Sist lagret av (Analyse)",
  Last_saved = "Sist lagret dato (Analyse)",
  Last_saved_by = "Sist lagret av",
  Last_saved =  "Sist lagret dato",
  Locality = "Lokalitet",
  Location = "Funnsted",
  Lansstyrelsen_number = "Länsstyrelsens nr",
  Quality_checked = "Kvalitetssikret av feltpersonell",
  Quality_check_name = "Kvalitetssikrer - navn",
  Quality_check_orga = "Kvalitetssikrer - Organisasjon",
  Release_Date = "Frigivelsesdato",
  Sample_type = "Prøvetype",
  Sensitivity = "Følsomhet",
  Species_sample = "Art (Prøve)",
  Site_quality = "Stedkvalitet",
  Time_of_death = "Dødstidspunkt",
  Tips_name = "Tipser - Navn",
  Tips_phone = "Tipser - Telefon",
  Tips_email = "Tipser - E-post",
  Tips_role = "Tipser - Rolle",
  Tissue_sample = "Vevsprøve tatt",
  Release_Date = "Frigivelsesdato", 
  RovbaseID = "RovbaseID (Prøve)",              #[PD]
  RovbaseID_analysis = "RovbaseID (Analyse)",   #[PD]    
  Species = "Art (Analyse)",
  Species = "Art",
  Sample_status = "Prøvestatus",
  Sensitivity = "Følsomhet",
  Sex = "Kjønn (Analyse)",         # [CM] Switch uses of columns for wolf/wolverine reproducibility
  Sex_analysis = "Kjønn (Individ)",# [CM]
  Sex = "Kjønn",
  Sex = "Kön",
  Site_quality = "Stedkvalitet",
  SVAID = "SVAID",
  Uncertain_date = "Usikker dødsdato",
  Weight_slaughter = "Slaktevekt",
  Weight_total = "Helvekt")


##------------------------------------------------------------------------------

##------ SPATIAL OBJECTS ------

##-- Load and prepare spatial data (COUNTRIES and COUNTIES maps in our case)
##-- These are saved in ./data 
GLOBALMAP <- st_read(file.path(dir.dropbox,"DATA/GISData/vegetation/Countries_waterHumans25000000m2_multimulti.shp")) %>%
  dplyr::filter(., area > 80000000) %>%
  st_crop(., st_bbox(raster::extent(c(-70000,1200000,5100000,8080000))))

##-- POLYGONS OF SWEDEN & NORWAY without holes
BACKGROUND <- GLOBALMAP %>%
  filter(ISO %in% c("SWE","NOR")) %>%
  mutate(ID = 1) %>%
  group_by(ID) %>%
  summarize() %>%
  fill_holes(., threshold = units::set_units(600, km^2)) ##-- Remove holes to keep only the two big lakes in Sweden
plot(BACKGROUND)

##-- Polygon of NORWAY without holes
NORWAY <- GLOBALMAP %>%
  filter(ISO %in% c("NOR")) %>%
  group_by(ISO) %>%
  summarize() %>%
  fill_holes(., threshold = units::set_units(600, km^2))
plot(NORWAY)

##-- Polygon of BOTH COUNTRIES without holes
COUNTRIES <- BACKGROUND %>%
  st_difference(.,NORWAY) %>%
  mutate( ISO = "SWE",
          ID = NULL) %>%
  rbind(.,NORWAY)
plot(COUNTRIES)



##-- POLYGONS OF CARNIVORE MANAGEMENT REGIONS IN NORWAY 
REGIONS_NOR <- sf::read_sf(file.path(dir.dropbox, "DATA/GISData/scandinavian_border/NOR_adm2_UTM33.shp")) %>%
  mutate( 
    NAME_1 = case_when(
      NAME_2 %in% c("Lunner","Jevnaker") ~ "Akershus",
      TRUE ~ NAME_1)) %>%
  group_by(NAME_1) %>%
  summarise() %>%
  mutate(
    region = case_when(
      NAME_1 %in% c("Troms","Finnmark") ~ "Region 8",
      NAME_1 %in% c("Nordland") ~ "Region 7",
      NAME_1 %in% c("Sør-Trøndelag","Nord-Trøndelag","Møre og Romsdal") ~ "Region 6",
      NAME_1 %in% c("Hedmark") ~ "Region 5",
      NAME_1 %in% c("Akershus","Ãstfold","Oslo") ~ "Region 4",
      NAME_1 %in% c("Oppland") ~ "Region 3",
      NAME_1 %in% c("Vestfold","Telemark","Buskerud","Aust-Agder") ~ "Region 2",
      TRUE ~ "Region 1"),
    county = case_when(
      NAME_1 %in% c("Hedmark","Oppland") ~ "Innlandet",
      NAME_1 %in% c("Aust-Agder","Vest-Agder") ~ "Agder",
      NAME_1 %in% c("Sør-Trøndelag","Nord-Trøndelag") ~ "Trøndelag",
      NAME_1 %in% c("Hordaland","Sogn og Fjordane") ~ "Vestland",
      NAME_1 %in% c("Ãstfold") ~ "Østfold",
      TRUE ~ NAME_1)) %>%
  summarise( ., 
             .by = c(county, region),
             across(geometry, st_union)) %>%
  mutate( country = "NOR",
          area = as.numeric(st_area(.))) %>%
  ms_simplify( .,
               keep = 0.01,
               keep_shapes = FALSE)
REGIONS_NOR <- REGIONS_NOR[ ,c("country","region","county","area")]
plot(REGIONS_NOR)
plot(st_geometry(REGIONS_NOR))
plot(st_geometry(REGIONS_NOR[REGIONS_NOR$county == "Innlandet", ]),
     col = "red", add = T)


# ##-- POLYGONS OF COUNTIES IN NORWAY 
# COUNTIES_NOR <- st_read(file.path(dir.dropbox, "DATA/GISData/new_scandinavian_border/fylker-2024.shp")) %>%
#   st_transform( crs = st_crs(COUNTRIES)) %>%
#   mutate( county = unlist(lapply(strsplit(fylkesnavn, " - "), function(x)x[1])),
#           country = "NOR") %>%
#   sf::st_intersection(., REGIONS_NOR) %>%
#   rename( area = SHAPE_Area,
#           region = Region) %>%
#   group_by(region,county) %>%
#   summarise()


##-- POLYGONS OF COUNTIES AND REGIONS IN SWEDEN 
REGIONS_SWE <- st_read(file.path(dir.dropbox,"DATA/GISData/new_scandinavian_border/alla_lan.shp")) %>%
  mutate( county = unlist(lapply(strsplit(LAN_NAMN," län"), function(x)strsplit(x[1],"s$"))),
          country = "SWE",
          region = case_when( 
            county %in% c("Norrbotten","Västerbotten","Västernorrland","Jämtland") ~ "Norra",
            county %in% c("Gävleborg","Dalarna","Värmland","Uppsala","Västmanland",
                          "Örebro","Västra Götaland") ~ "Mellersta",
            TRUE ~ "Södra")) %>%
  st_transform(., st_crs(COUNTRIES))

REGIONS_SWE.df <- st_drop_geometry(REGIONS_SWE)

REGIONS_SWE <- REGIONS_SWE %>%
  st_intersection(., BACKGROUND) %>%
  group_by(fid) %>%
  summarize() %>%
  left_join(., REGIONS_SWE.df) %>%
  mutate(area = as.numeric(st_area(.)))

REGIONS_SWE <- REGIONS_SWE[ ,c("country","region","county","area")]
plot(REGIONS_SWE)

##-- JOIN POLYGONS
##-- Simplification is needed because of size for the package
REGIONS <- rbind(REGIONS_SWE, REGIONS_NOR) %>% 
  ms_simplify( .,
               keep = 0.1,
               keep_shapes = FALSE)
object.size(REGIONS)/1e6
plot(REGIONS)


##-- HABITAT RASTERS AT DIFFERENT RESOLUTIONS (REFERENCE RASTERS)
load(file.path(dir.dropbox, "DATA/GISData/spatialDomain/Habitat20kmNewNorCounties.RData"))
load(file.path(dir.dropbox, "DATA/GISData/spatialDomain/HabitatAllResolutionsNewNorCounties.RData"))



##------------------------------------------------------------------------------

##------ PREVIOUS ESTIMATES ------

# ##-- Country specific N estimates
# load(file.path(dir.dropbox,"wolverine/CM/2025/54.Cleaned2025/Figure/CICounties.RData"))
# 
# N.quantiles <- array(NA, c(length(quantile50Nor)))
# 
# ##-- Table of year- and region-specific estimates
# 
# ##-- Table of year- and county-specific estimates for Norway
# 
# ##-- Raster of pop density (get them from GitHub directly?) 
# 
# load(file.path(working.dir,"Figure","CICounties.RData"))


#TOTAL
tmp <- colSums(DensityCountriesRegions[[t]]$PosteriorRegions[c("Sweden","Norway"),])
quantile95Tot[[t]] <- quantile(tmp, prob=c(0.0275, 0.975))
quantile50Tot[[t]] <- quantile(tmp, prob=c(0.25, 0.75))




##------------------------------------------------------------------------------

##-- Save necessary data in the right folder (./data)
use_data( fromto,
          age.lookup.table,
          r.list.internal,
          r.list.internalWolf,
          #previous.results,
          internal = TRUE, overwrite = TRUE)
# use_data(COUNTIES, overwrite = TRUE)
use_data(REGIONS, overwrite = TRUE)
use_data(COUNTRIES, overwrite = TRUE)
#use_data(GLOBALMAP, overwrite = TRUE)
use_data(habitatRasterResolution, overwrite = TRUE)
use_data(habitatRasters, overwrite = TRUE)
# use_data(COUNTRIESWaterHumans, overwrite = TRUE)



##------------------------------------------------------------------------------