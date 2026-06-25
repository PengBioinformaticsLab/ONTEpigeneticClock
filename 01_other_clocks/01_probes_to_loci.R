source("00_config.R")
library(methylclockData)
library(dplyr)

# --- Load Manifests (Using Config Paths) ---
HM27_Manifest <- read.table(
  gzfile(FILES_MANIFEST$hm27),
  header = TRUE, sep = ""
) |> 
  dplyr::transmute(Probe_ID = probeID, CpG_chrm, CpG_beg, CpG_end)

HM450_Manifest <- read.table(
  gzfile(FILES_MANIFEST$hm450),
  header = TRUE, sep = ""
) |> 
  dplyr::transmute(Probe_ID, CpG_chrm, CpG_beg, CpG_end)

Epic_Manifest <- read.table(
  gzfile(FILES_MANIFEST$epic), 
  header = TRUE, sep = ""
) |> 
  dplyr::transmute(Probe_ID, CpG_chrm, CpG_beg, CpG_end)

# Create a union manifest for later use
manifest_union <- bind_rows(HM27_Manifest, HM450_Manifest, Epic_Manifest)
illumina_450_27 <- bind_rows(HM27_Manifest, HM450_Manifest)

# --- 1. Hannum ----------------------------------------------------------------
# https://github.com/yiluyucheng/dnaMethyAge/blob/main/data/HannumG2013.rda
tmp <- new.env()
load(file.path(DIR_REF, "HannumG2013.rda"), envir = tmp)
hannum_probes <- tmp[[ls(tmp)[1]]]

hannum_loci <- merge(HM450_Manifest, hannum_probes, by.x = "Probe_ID", by.y = "Probe") |> 
  dplyr::transmute(Probe_ID, CpG_chrm, start = CpG_beg, end = CpG_beg + 1)

saveRDS(hannum_loci, file = get_clock_path("hannum", "loci"))

# --- 2. Shireby ---------------------------------------------------------------
# https://github.com/yiluyucheng/dnaMethyAge/blob/main/data/ShirebyG2020.rda
tmp <- new.env()
load(file.path(DIR_REF, "ShirebyG2020.rda"), envir = tmp)
shireby_probes <- tmp[[ls(tmp)[1]]]

shireby_loci <- merge(HM450_Manifest, shireby_probes, by.x = "Probe_ID", by.y = "Probe") |> 
  dplyr::transmute(Probe_ID, CpG_chrm, start = CpG_beg, end = CpG_beg + 1)

saveRDS(shireby_loci, file = get_clock_path("shireby", "loci"))

# --- 3. Horvath ---------------------------------------------------------------
# https://github.com/yiluyucheng/dnaMethyAge/blob/main/data/HorvathS2013.rda
tmp <- new.env()
load(file.path(DIR_REF, "HorvathS2013.rda"), envir = tmp)
horvath_probes <- tmp[[ls(tmp)[1]]]

horvath_loci <- merge(illumina_450_27, horvath_probes, by.x = "Probe_ID", by.y = "Probe") |> 
  dplyr::transmute(Probe_ID, CpG_chrm, start = CpG_beg, end = CpG_beg + 1) |> 
  distinct()

saveRDS(horvath_loci, file = get_clock_path("horvath", "loci"))

# --- 4. Levine ----------------------------------------------------------------
# https://github.com/yiluyucheng/dnaMethyAge/blob/main/data/LevineM2018.rda
tmp <- new.env()
load(file.path(DIR_REF, "LevineM2018.rda"), envir = tmp)
levine_probes <- tmp[[ls(tmp)[1]]] |>
  dplyr::transmute(Probe_ID = Probe) |> 
  dplyr::filter(Probe_ID != "Intercept")

levine_loci <- merge(levine_probes, manifest_union, by = "Probe_ID") |> 
  transmute(Probe_ID, CpG_chrm, start = CpG_beg, end = CpG_beg + 1) |> 
  distinct()

# Fix known duplicate/issue
levine_loci <- levine_loci |> filter(start != 6110532)

saveRDS(levine_loci, file = get_clock_path("levine", "loci"))