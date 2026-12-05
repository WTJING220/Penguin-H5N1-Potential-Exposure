suppressPackageStartupMessages({
  library(biomod2)
  library(data.table)
  library(dplyr)
  library(stringr)
  library(scales)
  library(terra)
  library(sf)
  library(ggplot2)
  library(Matrix)
  library(multcompView)
  library(grid)
  library(gridExtra)
  library(patchwork)
})

base <- "/root/autodl-tmp/JWT_Data/paper1"
root <- file.path(base, "Manuscript_Analysis")
temp_dir <- file.path(base, "terra_temp")
dir.create(temp_dir, recursive = TRUE, showWarnings = FALSE)
terraOptions(tempdir = temp_dir, progress = 0, memfrac = .5)

model_dir <- "/root/autodl-tmp/JWT_Data/paper1/SDMs"
climPath <- "/root/autodl-tmp/JWT_Data/paper1/Environment/Current"
futureClimPath <- "/root/autodl-tmp/JWT_Data/paper1/Environment/Future"
outputPath <- file.path(model_dir, "Results")
periods <- c("2041-2060", "2061-2080", "2081-2100")
algorithms <- c("MAXNET", "RF", "XGBOOST")

#####1.SDMs Construction##########

run_sdms <- function() {
  dir.create(file.path(outputPath, "Current"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(outputPath, "Future"), recursive = TRUE, showWarnings = FALSE)
  old_wd <- setwd(model_dir)
  on.exit(setwd(old_wd), add = TRUE)

  occurrence_dir <- "/root/autodl-tmp/Occurrence_data"
  thinData <- list.files(occurrence_dir, "_(Warm|Cold)\\.csv$", full.names = TRUE)
  stopifnot(length(thinData) > 0L)
  studyMask <- terra::rast("/root/autodl-tmp/Study_mask.tif")
  crs_ll <- "+proj=longlat +datum=WGS84"
  ssps <- c("ssp126", "ssp245", "ssp370", "ssp585")
  gcms <- c("ACCESS-CM2", "BCC-CSM2-MR", "CMCC-ESM2", "EC-Earth3-Veg",
            "GISS-E2-1-G", "INM-CM5-0", "IPSL-CM6A-LR", "MIROC6",
            "MPI-ESM1-2-HR", "MRI-ESM2-0", "UKESM1-0-LL")
  set.seed(123)

  # Occurrence filtering
  prepare_data <- function(path) {
    spData <- fread(path)
    spName <- tools::file_path_sans_ext(basename(path))
    preClimate <- terra::rast(file.path(climPath, paste0(spName, ".tif")))
    stopifnot(nlyr(preClimate) <= 5L, all(abs(res(preClimate) - .05) < 1e-8),
              compareGeom(preClimate, studyMask))
    preClimate <- terra::mask(preClimate, studyMask, maskvalues = 0)
    spData <- spData[is.finite(lon) & is.finite(lat)]
    if (!nrow(spData)) return(list(data = spData, climate = preClimate))
    spVect <- terra::vect(spData[, .(lon, lat)], geom = c("lon", "lat"), crs = crs_ll)
    spData <- spData[complete.cases(terra::extract(preClimate, spVect, ID = FALSE))]
    gridCell <- cellFromXY(preClimate, as.matrix(spData[, .(lon, lat)]))
    spData <- spData[!is.na(gridCell) & !duplicated(gridCell)]
    list(data = spData, climate = preClimate)
  }

  quiet_model <- function(expr) {
    invisible(capture.output(value <- suppressMessages(force(expr))))
    value
  }

  binary_projection <- function(model, climate, name) {
    projection <- quiet_model(BIOMOD_EnsembleForecasting(
      bm.em = model, new.env = climate, proj.name = name,
      models.chosen = "all", metric.binary = "TSS", output.format = ".tif"))
    binary <- get_predictions(projection, metric.binary = "TSS")
    stopifnot(nlyr(binary) == 1L)
    terra::ifel(binary > 0, 1, 0)
  }

  speciesNames <- unique(str_remove(tools::file_path_sans_ext(basename(thinData)), "_(Warm|Cold)$"))
  for (species in speciesNames) {
    seasonalPaths <- file.path(occurrence_dir, paste0(species, "_", c("Warm", "Cold"), ".csv"))
    if (!all(file.exists(seasonalPaths))) next
    seasonalData <- setNames(lapply(seasonalPaths, prepare_data), c("Warm", "Cold"))
    if (any(vapply(seasonalData, function(x) nrow(x$data) < 10L, logical(1)))) next

    for (season in names(seasonalData)) {
      spName <- paste(species, season, sep = "_")
      spData <- seasonalData[[season]]$data
      preClimate <- seasonalData[[season]]$climate
      spVect <- terra::vect(spData[, .(lon, lat)], geom = c("lon", "lat"), crs = crs_ll)
      spVect$class <- 1

      #1.Construct data: three 1:1 pseudo-absence datasets
      BiomodData <- quiet_model(BIOMOD_FormatingData(
        resp.var = spVect$class, resp.xy = crds(spVect), expl.var = preClimate,
        resp.name = spName, PA.strategy = "random", PA.nb.rep = 3,
        PA.nb.absences = nrow(spData), filter.raster = TRUE, na.rm = TRUE))

      #2.Build models: 70% training and 30% validation
      myBiomodModelOut <- quiet_model(BIOMOD_Modeling(
        bm.format = BiomodData, models = algorithms, CV.strategy = "random",
        CV.nb.rep = 1, CV.perc = .7, CV.do.full.models = FALSE,
        scale.models = TRUE, prevalence = .5, seed.val = 123, metric.eval = "TSS"))
      stopifnot(length(get_built_models(myBiomodModelOut)) == 9L)

      #3.Equal-weighted ensemble models
      myBiomodEM <- quiet_model(BIOMOD_EnsembleModeling(
        bm.mod = myBiomodModelOut, models.chosen = "all", em.by = "all", em.algo = "EMmean",
        metric.select = "TSS", metric.select.thresh = NULL,
        metric.select.dataset = "validation", metric.eval = "TSS"))

      #4.Current binary distribution
      currentBinary <- binary_projection(myBiomodEM, preClimate, paste0(spName, "_Current"))
      writeRaster(currentBinary, file.path(outputPath, "Current", paste0(spName, ".tif")),
                  datatype = "INT1U", overwrite = TRUE)

      #5.Future binary distributions and majority voting across 11 GCMs
      for (period in periods) {
        for (ssp in ssps) {
          gcmResults <- lapply(gcms, function(gcm) {
            futureClimate <- terra::rast(file.path(futureClimPath, period, ssp, gcm, paste0(spName, ".tif")))
            futureClimate <- futureClimate[[names(preClimate)]]
            stopifnot(compareGeom(futureClimate, preClimate))
            futureClimate <- terra::mask(futureClimate, studyMask, maskvalues = 0)
            binary_projection(myBiomodEM, futureClimate, paste(period, ssp, gcm, sep = "_"))
          })
          gcmStack <- terra::rast(unname(gcmResults))
          stopifnot(nlyr(gcmStack) == 11L)
          futureEnsemble <- terra::ifel(sum(gcmStack, na.rm = FALSE) >= 6, 1, 0)
          futureOutput <- file.path(outputPath, "Future", period, ssp)
          dir.create(futureOutput, recursive = TRUE, showWarnings = FALSE)
          writeRaster(futureEnsemble, file.path(futureOutput, paste0(spName, ".tif")),
                      datatype = "INT1U", overwrite = TRUE)
          rm(gcmResults, gcmStack, futureEnsemble)
          invisible(gc())
        }
      }
      invisible(gc())
    }
  }
}

invisible(run_sdms())

#####2.SDMs Validation##########

local({
  old_wd <- getwd()
  setwd(model_dir)
  tryCatch({
    model_files <- list.files(model_dir, "\\.models\\.out$", full.names = TRUE, recursive = TRUE)
    model_files <- model_files[!grepl("ensemble", basename(model_files), ignore.case = TRUE)]
    stopifnot(length(model_files) > 0L)

    # Seasonal validation TSS
    validation_list <- lapply(model_files, function(file) {
      model_env <- new.env()
      objects <- load(file, envir = model_env)
      model_obj <- objects[vapply(objects, function(x) {
        inherits(get(x, envir = model_env), "BIOMOD.models.out")
      }, logical(1))]
      if (!length(model_obj)) return(NULL)
      model <- get(model_obj[1], envir = model_env)
      spName <- model@sp.name
      season <- str_extract(spName, "(Warm|Cold)$")
      species <- str_replace_all(str_remove(spName, "[_.](Warm|Cold)$"), "[_.]", " ")
      stopifnot(!is.na(season))
      eval_data <- as.data.table(get_evaluations(model, metric.eval = "TSS"))
      eval_data <- eval_data[algo %in% algorithms & run != "allRun" & is.finite(validation)]
      stopifnot(nrow(eval_data) == 9L, length(unique(eval_data$algo)) == 3L,
                length(unique(eval_data$PA)) == 3L, all(table(eval_data$algo, eval_data$PA) == 1L))
      data.table(Scenario = "Current", Species = species, Season = paste(season, "Season"),
                 Mean_TSS = mean(eval_data$validation))
    })
    TSS_data <- rbindlist(validation_list)
    stopifnot(nrow(TSS_data) > 0L, !anyDuplicated(TSS_data[, .(Species, Season)]))
    TSS_data[, Season := factor(Season, levels = c("Warm Season", "Cold Season"))]
    setorder(TSS_data, Species, Season)
    fwrite(TSS_data, file.path(outputPath, "216species_TSS.csv"))
  }, finally = setwd(old_wd))
})

#####3.Statistical Framework for Core Figures##########

# Preprocessed binary distributions and Antarctic species-change rasters
# are required inputs from the range/dispersal preprocessing workflow.
data_dir <- file.path(root, "Host_Penguin_IUCN_clipped")
continent_shp_dir <- file.path(base, "continent_shp")
zone_dir <- file.path(base, "paper_data", "Antarctica_zone")
fig1_dir <- file.path(root, "Fig1")
seasons <- c("Warm Season", "Cold Season")
season_tags <- setNames(c("Warm", "Cold"), seasons)
ssps <- c("ssp126", "ssp245", "ssp370")
scenarios <- setNames(c("SSP1-2.6", "SSP2-4.5", "SSP3-7.0"), ssps)
crs_aeqd <- "+proj=aeqd +lat_0=-90 +lon_0=0 +datum=WGS84 +units=m +no_defs"
crs_laea <- "+proj=laea +lat_0=-90 +lon_0=0 +datum=WGS84 +units=m +no_defs"
invisible(suppressMessages(sf::sf_use_s2(FALSE)))

# Species richness and PERI
species_richness <- function(folder, template, n_species = NULL) {
  files <- list.files(folder, "\\.tif(f)?$", full.names = TRUE, ignore.case = TRUE)
  stopifnot(length(files) > 0L)
  if (!is.null(n_species)) stopifnot(length(files) == n_species)
  species_stack <- terra::rast(lapply(files, function(f) {
    terra::project(terra::rast(f), template, method = "near")
  }))
  richness <- sum(species_stack, na.rm = TRUE)
  valid <- terra::app(species_stack, "max", na.rm = TRUE)
  terra::ifel(is.na(valid) | !is.finite(valid), NA, richness)
}

write_peri <- function(non_penguin_host_folder, penguin_folder, template, non_penguin_host_file,
                       penguin_file, peri_file, check_species = FALSE) {
  h <- species_richness(non_penguin_host_folder, template, if (check_species) 198L else NULL)
  p <- species_richness(penguin_folder, template, if (check_species) 18L else NULL)
  domain <- !is.na(h) | !is.na(p)
  h <- terra::ifel(domain, terra::ifel(is.na(h), 0, h), NA)
  p <- terra::ifel(domain, terra::ifel(is.na(p), 0, p), NA)
  names(h) <- "Non_penguin_host_richness"
  names(p) <- "Penguin_richness"
  # PERI = non-penguin host species richness × penguin species richness
  peri <- h * p
  names(peri) <- "PERI"
  if (!is.null(non_penguin_host_file))
    writeRaster(h, non_penguin_host_file, overwrite = TRUE, datatype = "INT2U", gdal = "COMPRESS=LZW")
  if (!is.null(penguin_file))
    writeRaster(p, penguin_file, overwrite = TRUE, datatype = "INT2U", gdal = "COMPRESS=LZW")
  writeRaster(peri, peri_file, overwrite = TRUE, datatype = "INT2U", gdal = "COMPRESS=LZW")
  invisible(NULL)
}

# Continental shapefiles
shp_files <- function(folder) sort(list.files(folder, "\\.shp$", full.names = TRUE,
                                              recursive = TRUE, ignore.case = TRUE))
stem <- function(f) tools::file_path_sans_ext(basename(f))
key <- function(x) gsub("[^a-z0-9]", "", tolower(x))
find_continent_files <- function(folder) {
  shps <- shp_files(folder)
  stems <- key(stem(shps))
  oceania_files <- list(shps[grepl("^(continent)?(oceania|australiaandoceania)$", stems)],
                        shps[grepl("^(continent)?australasia$", stems)],
                        shps[grepl("^(continent)?(australia|newzealand)$", stems)])
  stopifnot(any(lengths(oceania_files) > 0L))
  out <- list("Antarctica" = shps[grepl("^(continent)?antarctic(a)?$", stems)],
              "South America" = shps[grepl("^(continent)?southamerica(n)?$", stems)],
              "Oceania" = oceania_files[[which(lengths(oceania_files) > 0)[1]]],
              "Africa" = shps[grepl("^(continent)?africa$", stems)])
  stopifnot(all(lengths(out) > 0L))
  out
}

# Polar coordinates and geographical area weights
polar_xy <- function(lon, lat, id) {
  pts <- st_as_sf(data.frame(lon = lon, lat = lat), coords = c("lon", "lat"), crs = 4326)
  xy <- st_coordinates(st_transform(pts, crs_aeqd))
  data.frame(x = xy[, 1], y = xy[, 2], id = id)
}
geo_weight <- function(lat) {
  phi <- lat * pi / 180
  e2 <- 0.00669437999014
  pmax(.Machine$double.eps, (1-e2)*cos(phi)/(1-e2*sin(phi)^2)^2)
}
lon_labels <- c("0°", "45°E", "90°E", "135°E", "180°W", "135°W", "90°W", "45°W")
lon_angles <- c(0, -45, -90, 45, 0, -45, 90, 45)

######(1) Current seasonal patterns of penguin potential exposure##########

local({
  non_penguin_host_dir <- file.path(data_dir, "Current_host_final")
  penguin_dir <- file.path(data_dir, "Current_penguin_final")
  output_dir <- fig1_dir
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  non_penguin_host_files <- setNames(file.path(output_dir, paste0("non_penguin_host_richness_current_", season_tags, ".tif")), seasons)
  penguin_files <- setNames(file.path(output_dir, paste0("penguin_richness_current_", season_tags, ".tif")), seasons)
  peri_files <- setNames(file.path(output_dir, paste0("PERI_current_", season_tags, ".tif")), seasons)

  template <- rast(xmin = -180, xmax = 180, ymin = -90, ymax = 0,
                   resolution = 0.05, crs = "EPSG:4326")

  for (season in seasons) {
    write_peri(file.path(non_penguin_host_dir, season), file.path(penguin_dir, season), template,
               non_penguin_host_files[[season]], penguin_files[[season]], peri_files[[season]])
  }

  ###### Fig. 1a-b ######
  R <- 10001966
  reference <- rast(nrows = 1900, ncols = 1900,
                    xmin = -R, xmax = R, ymin = -R, ymax = R, crs = crs_aeqd)

  meridians <- do.call(rbind, lapply(seq(-180, 135, 45), function(lo) {
    polar_xy(rep(lo, 250), seq(-89.9, 0, length.out = 250), paste0("mer_", lo))
  }))
  parallels <- do.call(rbind, lapply(c(-60, -30), function(la) {
    polar_xy(seq(-180, 180, length.out = 720), rep(la, 720), paste0("lat_", la))
  }))
  make_parallel <- function(lat) polar_xy(seq(-180, 180, length.out = 1000), rep(lat, 1000), "line")
  equator <- make_parallel(0)
  ant_circle <- make_parallel(-66.5)
  ant_boundary <- make_parallel(-60)
  label_xy <- polar_xy(c(0,45,90,135,180,-135,-90,-45), rep(6,8), "label")
  label_xy$label <- lon_labels
  label_xy$angle <- lon_angles
  polar_data <- function(path) {
    z <- project(rast(path), reference, method = "near")
    z <- terra::ifel(z > 0, z, NA)
    df <- as.data.frame(z, xy = TRUE, na.rm = TRUE)
    names(df) <- c("x", "y", "value")
    df[df$x^2 + df$y^2 <= R^2, , drop = FALSE]
  }

  make_polar <- function(df, max_value, breaks, legend_title) {
    ggplot() +
      geom_path(data = meridians, aes(x, y, group = id), colour = "grey65",
                linewidth = .35, linetype = "dashed") +
      geom_path(data = parallels, aes(x, y, group = id), colour = "grey65",
                linewidth = .35, linetype = "dashed") +
      geom_raster(data = df, aes(x, y, fill = value), interpolate = FALSE) +
      geom_path(data = ant_circle, aes(x, y), colour = "#45A77A", linetype = "dashed", linewidth = .5) +
      geom_path(data = ant_boundary, aes(x, y), colour = "#E65A60", linetype = "dashed", linewidth = .5) +
      geom_path(data = equator, aes(x, y), colour = "black", linewidth = .65) +
      scale_fill_gradientn(colours = c("#BFBFBF", "#0700F4", "#40B9FF", "#F4D75D", "#FF9700", "#F51800"),
                           values = scales::rescale(c(0, 1, 1 + (max_value-1)*c(.25,.5,.75,1)), from = c(0,max_value)),
                           limits = c(0,max_value), breaks = breaks, oob = scales::squish, name = legend_title,
                           na.value = NA, guide = guide_colourbar(ticks = FALSE, frame.colour = "black")) +
      theme_void(base_size = 13) + theme(legend.position = "right",
                                         plot.background = element_rect(fill = "white", colour = NA)) +
      geom_text(data = label_xy, aes(x, y, label = label, angle = angle), size = 3.3) +
      coord_fixed(xlim = c(-R*1.115, R*1.115), ylim = c(-R*1.115, R*1.115), expand = FALSE, clip = "off")
  }

  fig1_maps <- lapply(seasons, function(season) {
    list(
      non_penguin_host = make_polar(polar_data(non_penguin_host_files[[season]]), 50, seq(0, 50, 10), "Species richness"),
      penguin = make_polar(polar_data(penguin_files[[season]]), 7, 0:7, "Species richness"),
      PERI = make_polar(polar_data(peri_files[[season]]), 150, seq(0, 150, 50), "PERI")
    )
  })
  names(fig1_maps) <- seasons
  for (season in seasons) {
    for (nm in names(fig1_maps[[season]])) {
      ggsave(file.path(output_dir, paste0("Fig1_", season_tags[[season]], "_", nm, ".png")),
             plot = fig1_maps[[season]][[nm]], width = 7, height = 6, dpi = 600)
    }
  }

  ###### Fig. 1c ######

  region_levels <- c("South America", "Oceania", "Africa", "Antarctica")
  group_ids <- c("SA_W", "SA_C", "OC_W", "OC_C", "AF_W", "AF_C", "AN_W", "AN_C")
  block_size <- 200000
  n_boot <- 4999L
  alpha <- 0.05

  peris <- rast(unname(peri_files))
  names(peris) <- c("Warm", "Cold")

  block_crs <- setNames(sprintf(
    "+proj=aeqd +lat_0=%s +lon_0=%s +datum=WGS84 +units=m +no_defs",
    c(-35,-35,-30,-90), c(-65,165,22,0)), region_levels)

  # Continental boundaries
  region_files <- find_continent_files(continent_shp_dir)

  # Positive PERI and area-weighted means
  positive_data <- function(r) {
    as.data.frame(terra::ifel(r > 0, r, NA), xy = TRUE, na.rm = NA)
  }

  stats_one <- function(x, w, region, season, id) {
    q <- unname(quantile(x, c(.25,.5,.75)))
    whisk <- x[x >= q[1]-1.5*(q[3]-q[1]) & x <= q[3]+1.5*(q[3]-q[1])]
    data.frame(Group = id, Region = region, Season = season,
               Mean = weighted.mean(x, w), Weight_sum = sum(w), Max = max(x),
               ymin = min(whisk), lower = q[1], middle = q[2], upper = q[3], ymax = max(whisk))
  }

  block_totals <- function(dat, ids) {
    w <- geo_weight(dat$y)
    warm <- replace(dat$Warm, is.na(dat$Warm), 0)
    cold <- replace(dat$Cold, is.na(dat$Cold), 0)
    rowsum(cbind(W_sum = warm*w, W_area = w*(warm > 0),
                 C_sum = cold*w, C_area = w*(cold > 0),
                 Lat_sum = dat$y*w, Lat_area = w), ids)
  }

  set.seed(20261108L)
  regional_data <- lapply(seq_along(region_levels), function(i) {
    region <- region_levels[i]
    polygons <- lapply(region_files[[region]], function(f) {
      z <- st_make_valid(st_read(f, quiet = TRUE))
      z <- suppressWarnings(st_collection_extract(z, "POLYGON"))
      st_geometry(st_transform(z[!st_is_empty(z), ], crs(peris)))
    })
    boundary <- vect(st_sf(geometry = do.call(c, polygons)))
    dat <- positive_data(crop(peris, boundary, mask = TRUE, touches = FALSE))
    w <- geo_weight(dat$y)
    xy <- terra::project(as.matrix(dat[, c("x", "y")]), from = crs(peris), to = block_crs[[region]])
    ids <- paste(floor(xy[,1]/block_size), floor(xy[,2]/block_size), sep = "_")
    stats <- plots <- list()

    for (j in 1:2) {
      v <- dat[[c("Warm", "Cold")[j]]]
      ok <- is.finite(v) & v > 0
      id <- group_ids[2*i-2+j]
      stats[[j]] <- stats_one(v[ok], w[ok], region, seasons[j], id)
      x <- v[ok]
      x <- x[sample.int(length(x), min(length(x), 50000L))]
      plots[[j]] <- data.frame(Region = region, Season = seasons[j], Region_Season = id, PERI = x)
    }
    list(stats = do.call(rbind, stats), violin = do.call(rbind, plots),
         blocks = block_totals(dat, ids))
  })

  group_stats <- do.call(rbind, lapply(regional_data, `[[`, "stats"))
  violin_df <- do.call(rbind, lapply(regional_data, `[[`, "violin"))

  # Spatial block bootstrap and Holm correction
  set.seed(20261111L)
  bootstrap_means <- t(replicate(n_boot, unlist(lapply(regional_data, function(d) {
    tab <- d$blocks
    totals <- colSums(tab[sample.int(nrow(tab), nrow(tab), replace = TRUE), , drop = FALSE])
    totals[c("W_sum", "C_sum")] / totals[c("W_area", "C_area")]
  }), use.names = FALSE)))

  pairs <- combn(8L, 2L)
  pairwise <- do.call(rbind, lapply(seq_len(ncol(pairs)), function(k) {
    i <- pairs[1,k]
    j <- pairs[2,k]
    delta <- group_stats$Mean[i] - group_stats$Mean[j]
    boot <- bootstrap_means[,i] - bootstrap_means[,j]
    boot <- boot[is.finite(boot)]
    ci <- unname(quantile(boot, c(.025,.975)))
    data.frame(Group_1 = group_stats$Group[i], Group_2 = group_stats$Group[j],
               Mean_diff = delta, CI_low = ci[1], CI_high = ci[2],
               p_boot = (1+sum(abs(boot-delta) >= abs(delta)))/(length(boot)+1))
  }))
  pairwise$p_Holm <- p.adjust(pairwise$p_boot, "holm")
  codes <- group_stats$Group[order(-group_stats$Mean, group_stats$Group)]
  pm <- matrix(1, 8L, 8L, dimnames = list(codes,codes))
  pm[cbind(match(pairwise$Group_1, codes), match(pairwise$Group_2, codes))] <- pairwise$p_Holm
  pm[cbind(match(pairwise$Group_2, codes), match(pairwise$Group_1, codes))] <- pairwise$p_Holm
  group_stats$Letters <- unname(multcompLetters(pm, threshold = alpha)$Letters[group_stats$Group])

  group_stats$Region <- factor(group_stats$Region, levels = region_levels)
  violin_df$Region <- factor(violin_df$Region, levels = region_levels)
  group_stats$Season <- factor(group_stats$Season, levels = seasons)
  violin_df$Season <- factor(violin_df$Season, levels = seasons)
  group_stats$Region_Season <- factor(group_stats$Group, levels = group_ids)
  violin_df$Region_Season <- factor(violin_df$Region_Season, levels = group_ids)
  overall <- vapply(seasons, function(s) {
    d <- group_stats[group_stats$Season == s, ]
    weighted.mean(d$Mean, d$Weight_sum)
  }, numeric(1))
  group_stats$label_y <- group_stats$Max + .035*max(group_stats$Max, 1)
  dodge <- position_dodge(.8)

  p_c <- ggplot(violin_df, aes(Region, PERI, fill = Season, group = Region_Season)) +
    geom_violin(alpha = .58, position = dodge, width = .74, scale = "width",
                colour = "gray35", linewidth = .35, trim = TRUE) +
    geom_boxplot(data = group_stats, aes(x = Region, ymin = ymin, lower = lower,
                                         middle = middle, upper = upper, ymax = ymax, fill = Season, group = Region_Season),
                 inherit.aes = FALSE, stat = "identity", position = dodge, width = .14, alpha = .42, linewidth = .55) +
    geom_point(data = group_stats, aes(Region, Mean, group = Region_Season),
               inherit.aes = FALSE, position = dodge, shape = 21, size = 2.3, stroke = .6,
               colour = "#D73027", fill = "white") +
    geom_text(data = group_stats, aes(Region, label_y, label = Letters, group = Region_Season),
              inherit.aes = FALSE, position = dodge, fontface = "bold", size = 4) +
    geom_hline(yintercept = overall[1], colour = "#EC838C", linetype = "dashed", linewidth = .75) +
    geom_hline(yintercept = overall[2], colour = "#55B7E8", linetype = "dashed", linewidth = .75) +
    scale_fill_manual(values = c("Warm Season" = "#EC838C", "Cold Season" = "#55B7E8")) +
    coord_cartesian(ylim = c(0, 1.06*max(group_stats$label_y)), expand = FALSE) +
    labs(x = NULL, y = "PERI") + theme_classic() +
    theme(legend.position = "none", axis.line = element_blank(),
          panel.border = element_rect(colour = "black", fill = NA, linewidth = .8),
          axis.text.x = element_text(size = 14, colour = "black"),
          axis.text.y = element_text(size = 13, colour = "black"),
          axis.title.y = element_text(size = 18, colour = "black"),
          axis.ticks = element_line(colour = "black", linewidth = .7))

  ggsave(file.path(output_dir, "Fig1c.png"), plot = p_c, width = 9, height = 5, dpi = 600)

  ###### Fig. 1d ######

  hemisphere_data <- positive_data(peris)
  lat_df <- do.call(rbind, lapply(seq_along(seasons), function(j) {
    d <- data.frame(lat = hemisphere_data$y, PERI = hemisphere_data[[c("Warm", "Cold")[j]]])
    d <- stats::aggregate(PERI ~ lat, data = d, FUN = mean)
    names(d)[2] <- "mean_peri"
    d$Season <- seasons[j]
    d$fitted <- predict(loess(mean_peri ~ lat, data = d, span = .06, degree = 2), newdata = d)
    d
  }))

  fronts <- data.frame(xmin = c(-57, -63.5), xmax = c(-53.75, -60.25),
                       label = c("Primary contact front (53.75°S–57°S)", "Secondary contact front (60.25°S–63.5°S)"))
  vlines <- data.frame(lat = c(-66.5,-60), type = c("Antarctic Circle (66.5°S)","Antarctic region boundary (60°S)"))
  p_d <- ggplot() +
    geom_rect(data = fronts, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = label), alpha = .2) +
    geom_vline(data = vlines, aes(xintercept = lat, colour = type, linetype = type), linewidth = .65) +
    geom_line(data = lat_df, aes(lat, fitted, colour = Season, linetype = Season), linewidth = .8, na.rm = TRUE) +
    scale_colour_manual(name = NULL, values = c("Warm Season" = "#EC838C", "Cold Season" = "#55B7E8",
                                                "Antarctic Circle (66.5°S)" = "#45A77A", "Antarctic region boundary (60°S)" = "#E65A60")) +
    scale_linetype_manual(name = NULL, values = c("Warm Season" = "solid", "Cold Season" = "solid",
                                                  "Antarctic Circle (66.5°S)" = "dashed", "Antarctic region boundary (60°S)" = "dashed")) +
    scale_fill_manual(name = NULL, values = setNames(c("#EC838C", "#F2C66D"), fronts$label)) +
    scale_x_continuous(limits = c(-90,0), breaks = c(-66.5,-60,-30,0),
                       labels = c("66.5°S","60°S","30°S","0°"), expand = expansion(mult = c(0,.01))) +
    labs(x = "Latitude (°)", y = "Mean PERI by latitude") +
    theme_classic(base_size = 12) + theme(axis.line = element_blank(),
                                          panel.border = element_rect(colour = "grey40", fill = NA, linewidth = .8),
                                          legend.position = "top", legend.text = element_text(size = 8)) +
    guides(colour = guide_legend(nrow = 2), fill = guide_legend(nrow = 2))

  ggsave(file.path(output_dir, "Fig1d.png"), plot = p_d, width = 8, height = 5, dpi = 600)

  ###### Fig. 1e ######

  block_crs_sh <- crs_laea
  xy <- terra::project(as.matrix(hemisphere_data[,c("x","y")]), from = crs(peris), to = block_crs_sh)
  ids <- paste(floor(xy[,1]/block_size), floor(xy[,2]/block_size), sep = ":")
  block_table <- block_totals(hemisphere_data, ids)
  mean_w <- sum(block_table[,"W_sum"]) / sum(block_table[,"W_area"])
  mean_c <- sum(block_table[,"C_sum"]) / sum(block_table[,"C_area"])
  observed_diff <- mean_w - mean_c

  # Latitude-stratified spatial block bootstrap
  block_lat <- block_table[,"Lat_sum"] / block_table[,"Lat_area"]
  stratum <- floor((pmin(-1e-8, pmax(-90, block_lat)) + 90)/15)
  strata_indices <- split(seq_len(nrow(block_table)), stratum)
  set.seed(20261111L)
  boots <- replicate(n_boot, {
    ix <- unlist(lapply(strata_indices, function(z) z[sample.int(length(z), length(z), replace = TRUE)]), use.names = FALSE)
    totals <- colSums(block_table[ix, , drop = FALSE])
    totals["W_sum"]/totals["W_area"] - totals["C_sum"]/totals["C_area"]
  })
  boots <- boots[is.finite(boots)]
  p_boot <- (1 + sum(abs(boots-mean(boots)) >= abs(observed_diff))) / (length(boots)+1)
  ci_basic <- 2*observed_diff - unname(quantile(boots, c(.975,.025)))

  set.seed(20261008L)
  plot_df <- do.call(rbind, lapply(seq_along(seasons), function(j) {
    x <- na.omit(hemisphere_data[[c("Warm", "Cold")[j]]])
    x <- x[sample.int(length(x), min(length(x), 200000L))]
    data.frame(Season = seasons[j], PERI = x)
  }))
  plot_df$Season <- factor(plot_df$Season, levels = seasons)
  mean_df <- data.frame(Season = factor(seasons, levels = seasons), PERI = c(mean_w, mean_c))
  p_label <- c("italic(p) < 0.001", "italic(p) < 0.05", sprintf("italic(p) == %.3f", p_boot))[1L + (p_boot >= .001) + (p_boot >= .05)]
  y_upper <- max(160, max(hemisphere_data$Warm, hemisphere_data$Cold, na.rm = TRUE)*1.30)
  bracket_y <- .85*y_upper
  bracket_h <- .042*y_upper
  sig_text_y <- bracket_y + .037*y_upper
  mean_legend_y <- .945*y_upper

  p_e <- ggplot(plot_df, aes(x=Season, y=PERI, fill=Season)) +
    geom_violin(width=0.88, trim=TRUE, scale='width',
                alpha=0.65, color=NA) +
    geom_boxplot(width=0.15, outlier.shape=NA,
                 alpha=0.85, color='#333333', linewidth=0.55) +
    geom_point(data=mean_df, aes(x=Season, y=PERI),
               inherit.aes=FALSE, shape=21, size=3,
               stroke=1, color='#F44336', fill='white') +
    annotate('segment', x=1,xend=1,y=bracket_y-bracket_h,yend=bracket_y,
             linewidth=0.8) +
    annotate('segment', x=1,xend=2,y=bracket_y,yend=bracket_y,
             linewidth=0.8) +
    annotate('segment', x=2,xend=2,y=bracket_y,yend=bracket_y-bracket_h,
             linewidth=0.8) +
    annotate('text', x=1.5,y=sig_text_y,label=p_label,parse=TRUE,size=4.5) +
    annotate('point', x=1.60,y=mean_legend_y,
             shape=21,size=3.5,stroke=0.9,
             fill='white',color='#F44336') +
    annotate('text', x=1.72,y=mean_legend_y,
             label='Mean',hjust=0,size=4.5) +
    scale_fill_manual(values=c('Warm Season'='#EC838C',
                               'Cold Season'='#55B7E8')) +
    scale_y_continuous(breaks=pretty(c(0,y_upper), n=4),
                       expand=expansion(mult=c(0,0))) +
    scale_x_discrete(expand=expansion(add=c(0.4,0.4))) +
    coord_cartesian(ylim=c(0,y_upper), clip='off') +
    labs(x=NULL, y='PERI') +
    theme_classic(base_size=12) +
    theme(
      legend.position='none',
      panel.border=element_rect(color='#777777', fill=NA, linewidth=0.55),
      axis.line=element_blank(),
      axis.ticks.x=element_blank(),
      axis.ticks.y=element_line(color='#777777', linewidth=0.5),
      axis.text.x=element_text(size=14,color='black'),
      axis.text.y=element_text(size=14,color='black'),
      axis.title.y=element_text(size=17,color='black',
                                margin=margin(r=8)),
      plot.margin=margin(6,6,6,6)
    )

  ggsave(file.path(output_dir, "Fig1e.png"), plot = p_e, width = 5, height = 5, dpi = 600)
})

######(2) Spatial patterns of penguin exposure-risk zones and potential sources of spillover##########

local({
  country_shp_dir <- file.path(root, "11_countries")
  risk_box_dir <- file.path(base, "paper_data", "Fig3_ΔCHEI", "Risk_box")
  output_dir <- file.path(root, "Fig2")
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  season <- "Warm Season"
  non_penguin_host_dir <- file.path(data_dir, "Current_host_final", season)
  penguin_dir <- file.path(data_dir, "Current_penguin_final", season)
  peri <- rast(file.path(fig1_dir, "PERI_current_Warm.tif"))
  penguin <- rast(file.path(fig1_dir, "penguin_richness_current_Warm.tif"))
  stopifnot(compareGeom(peri, penguin, stopOnError = FALSE))

  class_order <- c("High risk", "Low risk", "No risk")
  class_colors <- setNames(c("#D73027", "#4575B4", "#ABD9E9"), class_order)
  map_colors <- c("Outside (0)" = "gray", class_colors)
  read_boundary <- function(f, target_crs) {
    z <- st_make_valid(st_read(f, quiet = TRUE))
    st_transform(z, target_crs)
  }
  box_files <- shp_files(risk_box_dir)
  stopifnot(length(box_files) == 5L)
  boxes <- setNames(lapply(box_files, read_boundary, target_crs = crs_aeqd), stem(box_files))
  stopifnot(!anyDuplicated(names(boxes)))

  ###### Fig. 2a: Current warm-season exposure-risk zones ######

  # PERI risk classification
  positive <- terra::ifel(penguin > 0 & peri > 0, peri, NA)
  f <- terra::freq(positive)
  f <- f[order(f$value), ]
  stopifnot(nrow(f) > 0, sum(f$count) > 0)
  n <- sum(f$count)
  cumulative <- cumsum(f$count)
  threshold <- mean(vapply(c(floor((n+1)/2), ceiling((n+1)/2)),
                           function(k) f$value[which(cumulative >= k)[1]], numeric(1)))
  risk <- terra::ifel(penguin > 0 & !is.na(peri),
                      terra::ifel(peri == 0, 3, terra::ifel(peri > threshold, 1, 2)), NA)
  names(risk) <- "Risk_class"
  risk <- writeRaster(risk, file.path(output_dir, "PERI_risk_class_current_Warm.tif"),
                      overwrite = TRUE, datatype = "INT1U", NAflag = 255, gdal = "COMPRESS=LZW")

  risk_plot <- terra::ifel(!is.na(risk), risk,
                           terra::ifel(!is.na(penguin) & penguin == 0 & peri == 0, 0, NA))
  R <- 10001966
  meridians <- do.call(rbind, lapply(seq(-180, 135, 45), function(lo) {
    polar_xy(rep(lo, 250), seq(-89.9, 0, length.out = 250), paste0("mer_", lo))
  }))
  parallels <- do.call(rbind, lapply(c(-60, -30), function(la) {
    polar_xy(seq(-180, 180, length.out = 720), rep(la, 720), paste0("lat_", la))
  }))
  equator <- polar_xy(seq(-180, 180, length.out = 1000), rep(0, 1000), "equator")
  label_xy <- polar_xy(c(0,45,90,135,180,-135,-90,-45), rep(0,8), "label")
  label_xy$x <- label_xy$x * 1.07
  label_xy$y <- label_xy$y * 1.07
  label_xy$label <- lon_labels
  label_xy$angle <- lon_angles
  box_geometry <- do.call(c, lapply(boxes, st_geometry))
  box_lines <- st_cast(st_boundary(box_geometry), "LINESTRING")
  box_df <- do.call(rbind, lapply(seq_along(box_lines), function(i) {
    xy <- st_coordinates(box_lines[[i]])
    data.frame(x = xy[,1], y = xy[,2], id = i)
  }))

  risk_data <- function(r) {
    d <- as.data.frame(r, xy = TRUE, na.rm = TRUE)
    names(d) <- c("x", "y", "class")
    d$Risk <- factor(d$class, levels = 0:3, labels = names(map_colors))
    d
  }
  map_reference <- rast(xmin = -R, xmax = R, ymin = -R, ymax = R,
                        nrows = 1334, ncols = 1334, crs = crs_aeqd)
  map_df <- risk_data(project(risk_plot, map_reference, method = "near"))
  map_df <- map_df[map_df$x^2 + map_df$y^2 <= R^2, ]
  p_a <- ggplot(map_df, aes(x, y)) +
    geom_raster(aes(fill = Risk)) +
    geom_path(data = meridians, aes(group = id), colour = "grey50", linetype = "dashed", linewidth = .6) +
    geom_path(data = parallels, aes(group = id), colour = "grey50", linetype = "dashed", linewidth = .6) +
    geom_path(data = equator, colour = "black", linewidth = 1) +
    geom_path(data = box_df, aes(group = id), colour = "black", linewidth = .8) +
    geom_text(data = label_xy, aes(label = label, angle = angle), size = 5) +
    scale_fill_manual(values = map_colors, drop = FALSE, name = NULL) +
    coord_fixed(xlim = c(-R*1.15,R*1.15), ylim = c(-R*1.15,R*1.15),
                expand = FALSE, clip = "off") +
    theme_void() + theme(legend.position = "bottom", legend.text = element_text(size = 12))
  ggsave(file.path(output_dir, "Fig2a.png"), p_a, width = 8, height = 8, dpi = 600, bg = "white")

  # Local risk maps
  zoom_reference <- rast(xmin = -R, xmax = R, ymin = -R, ymax = R,
                         nrows = 2500, ncols = 2500, crs = crs_aeqd)
  risk_zoom <- project(risk_plot, zoom_reference, method = "near")
  zoom_plots <- lapply(boxes, function(z) {
    b <- st_bbox(z)
    dx <- .01 * (b$xmax-b$xmin)
    dy <- .01 * (b$ymax-b$ymin)
    e <- ext(b$xmin-dx, b$xmax+dx, b$ymin-dy, b$ymax+dy)
    d <- risk_data(crop(risk_zoom, e))
    ggplot(d, aes(x, y, fill = Risk)) + geom_raster() +
      scale_fill_manual(values = map_colors, guide = "none") +
      coord_equal(xlim = c(e[1],e[2]), ylim = c(e[3],e[4]), expand = FALSE) +
      theme_void() + theme(panel.border = element_rect(colour = "grey35", fill = NA, linewidth = 1.1),
                           plot.margin = margin(1.5, 3, 1.5, 3, unit = "mm"))
  })
  p_zoom <- arrangeGrob(grobs = zoom_plots, nrow = 1)
  ggsave(file.path(output_dir, "Fig2a_zoom.png"), p_zoom,
         width = 16, height = 4, dpi = 600, bg = "white")

  ###### Fig. 2b: Seabird host–penguin spatial overlap ######

  # Seabird host selection
  species_files <- function(folder) {
    f <- sort(list.files(folder, "\\.tif(f)?$", full.names = TRUE, ignore.case = TRUE))
    setNames(f, gsub("_", " ", stem(f)))
  }
  non_penguin_host_files <- species_files(non_penguin_host_dir)
  penguin_files <- species_files(penguin_dir)
  seabird_list <- fread(file.path(base, "paper_data", "Non_penguin_seabird_hosts_51.csv"),
                        encoding = "UTF-8")
  stopifnot("species" %in% names(seabird_list))
  clean_species <- function(x) trimws(gsub("[[:space:]_]+", " ", as.character(x)))
  species_key <- function(x) tolower(clean_species(x))
  seabird_species <- clean_species(seabird_list$species)
  seabird_keys <- species_key(seabird_species)
  host_keys <- species_key(names(non_penguin_host_files))
  penguin_keys <- species_key(names(penguin_files))
  stopifnot(length(host_keys) == 198L, length(penguin_keys) == 18L,
            length(seabird_keys) == 51L, !anyNA(seabird_keys), all(nzchar(seabird_keys)),
            !anyDuplicated(seabird_keys), !anyDuplicated(host_keys), !anyDuplicated(penguin_keys),
            !any(seabird_keys %in% penguin_keys))
  host_index <- match(seabird_keys, host_keys)
  if (anyNA(host_index)) stop("Missing host rasters: ", paste(seabird_species[is.na(host_index)], collapse = ", "))
  seabird_host_files <- setNames(non_penguin_host_files[host_index], seabird_species)

  # Area-weighted pairwise overlap
  phi <- -60*pi/180
  e2 <- 6.6943799901413165e-3
  res_m <- res(peri)[2]*pi/180 * 6378137*(1-e2)/(1-e2*sin(phi)^2)^(3/2)

  pairwise_overlap <- function(region) {
    v <- vect(boxes[[region]])
    b <- as.vector(ext(v))
    template <- rast(xmin = floor(b[1]/res_m)*res_m-res_m, xmax = ceiling(b[2]/res_m)*res_m+res_m,
                     ymin = floor(b[3]/res_m)*res_m-res_m, ymax = ceiling(b[4]/res_m)*res_m+res_m,
                     resolution = res_m, crs = crs_aeqd)
    v$inside <- 1L
    coverage <- rasterize(v, template, field = "inside", background = 0, touches = FALSE)
    active <- which(values(coverage, mat = FALSE) == 1)
    stopifnot(length(active) > 0)
    area <- values(cellSize(template, unit = "km", transform = TRUE,
                            rcx = max(nrow(template), ncol(template))), mat = FALSE)[active]
    presence <- function(f) {
      x <- values(project(rast(f), template, method = "near", threads = TRUE), mat = FALSE)[active]
      !is.na(x) & x == 1
    }

    hits <- lapply(penguin_files, function(f) which(presence(f)))
    P <- Matrix::sparseMatrix(i = as.integer(unlist(hits)),
                      j = rep(seq_along(hits), lengths(hits)),
                      x = as.numeric(area[unlist(hits)]),
                      dims = c(length(active), length(penguin_files)))
    result <- t(vapply(seabird_host_files, function(f) {
      as.numeric(crossprod(P, as.numeric(presence(f))))
    }, numeric(length(penguin_files))))
    tab <- expand.grid(Penguin = names(penguin_files), Seabird_host = names(seabird_host_files),
                       KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
    data.frame(Season = season, Region = region, Seabird_host = tab$Seabird_host,
               Penguin = tab$Penguin, Area_km2 = as.vector(t(result)))
  }
  overlap_df <- do.call(rbind, lapply(names(boxes), pairwise_overlap))
  overlap_csv <- file.path(output_dir, "seabird_penguin_pairwise_overlap.csv")
  stopifnot(nrow(overlap_df) == 51L*18L*5L,
            !anyDuplicated(overlap_df[, c("Region", "Seabird_host", "Penguin")]),
            all(is.finite(overlap_df$Area_km2)), all(overlap_df$Area_km2 >= 0))
  fwrite(overlap_df, overlap_csv)

  ###### Fig. 2b: Seabird host–penguin spatial overlap networks ######

  sankey_df <- fread(overlap_csv, data.table = FALSE)

  rank_colors <- function(n, first, rest) {
    if (n <= 5L) return(colorRampPalette(c(first[1],first[5],tail(rest,1)), space = "Lab")(n))
    c(first, colorRampPalette(rest, space = "Lab")(n-5L))
  }
  node_positions <- function(total, gaps, scale) {
    h <- total*scale
    upper <- .5 + (sum(h)+sum(gaps))/2 - c(0, head(cumsum(h+c(gaps,0)), -1))
    data.frame(upper = upper, lower = upper-h, center = upper-h/2)
  }
  limit_gaps <- function(x) x/max(1,sum(x)/.65)
  rank_totals <- function(x, group) {
    z <- stats::aggregate(x$Area_km2, list(Species = x[[group]]), sum)
    total <- setNames(z$x, z$Species)
    total[order(-total, names(total))]
  }
  plot_sankey <- function(d) {
    d <- d[d$Area_km2 > 0, ]
    par(mar = c(0,0,0,0), bg = "white", family = "serif", xpd = NA)
    plot.new()
    plot.window(xlim = c(-.20,1.25), ylim = c(-.12,1.12), xaxs = "i", yaxs = "i")
    if (!nrow(d)) return(invisible(NULL))
    h <- rank_totals(d, "Seabird_host")
    p <- rank_totals(d, "Penguin")
    nh <- length(h); np <- length(p); nt <- min(5L,nh)
    hgap <- limit_gaps(c(rep(.055,max(0L,nt-1L)), rep(.060,as.integer(nh>nt)), rep(.004,max(0L,nh-nt-1L))))
    pgap <- limit_gaps(rep(.075,max(0L,np-1L)))
    s <- (.96-max(sum(hgap),sum(pgap)))/sum(d$Area_km2)
    left <- node_positions(h,hgap,s)
    right <- node_positions(p,pgap,s)
    d$hi <- match(d$Seabird_host,names(h)); d$pi <- match(d$Penguin,names(p))
    d <- d[order(d$hi,d$pi), ]
    d$red <- d$Area_km2 == ave(d$Area_km2,d$Penguin,FUN=max)
    d$thickness <- d$Area_km2*s
    d$lt <- left$upper[d$hi] - ave(d$thickness,d$hi,FUN=cumsum) + d$thickness
    d$rt <- right$upper[d$pi] - ave(d$thickness,d$pi,FUN=cumsum) + d$thickness
    tt <- seq(0,1,length.out=100); smooth <- (1-cos(pi*tt))/2
    xx <- .444+(.720-.444)*tt
    for (i in order(d$red)) {
      top <- d$lt[i]+(d$rt[i]-d$lt[i])*smooth
      polygon(c(xx,rev(xx)), c(top,rev(top-d$thickness[i])),
              col = c("#D9D9D9","#F04444")[1L+d$red[i]], border = NA)
    }
    hc <- rank_colors(nh,c("#640019","#921329","#BF302D","#DF5630","#F28343"),
                      c("#F39850","#F5B879","#F6D4A4","#FFF2DB"))
    pc <- rank_colors(np,c("#071C48","#123D72","#1B6194","#2788AF","#41ADC3"),
                      c("#58BFCB","#83CCD2","#B9DEDA","#E6F2E8"))
    rect(.430,left$lower,.444,left$upper,col=hc,border=NA)
    rect(.720,right$lower,.735,right$upper,col=pc,border=NA)
    text(.422,left$center[seq_len(nt)],names(h)[seq_len(nt)],adj=c(1,.5),cex=.81,font=4,col="#202020")
    if (nh>nt) {
      top <- left$upper[nt+1L]; bottom <- left$lower[nh]
      segments(.412,bottom,.412,top,col="#777777",lwd=.85)
      segments(.412,c(bottom,top),.425,c(bottom,top),col="#777777",lwd=.85)
      text(.403,(top+bottom)/2,paste0("Other seabird hosts\n(n=",nh-nt,")"),adj=c(1,.5),cex=.81,font=2)
    }
    text(.743,right$center,names(p),adj=c(0,.5),cex=c(.78,.65,.55)[1L+(np>=10)+(np>=15)],font=4,col="#202020")
    invisible(NULL)
  }

  if (interactive() || grDevices::dev.cur() > 1L) {
    for (region in names(boxes)) {
      plot_sankey(sankey_df[sankey_df$Region == region, ])
    }
  }

  ###### Fig. 2c-e: Exposure-risk area statistics ######

  continent_order <- c("Antarctica", "South America", "Oceania", "Africa")
  country_names <- c("Angola", "Mozambique", "Uruguay", "Peru", "Namibia", "Brazil",
                     "South Africa", "Australia", "New Zealand", "Argentina", "Chile")
  zone_order <- c("Antarctic Peninsula", "East Antarctica", "West Antarctica")

  # Continental boundaries
  continent_files <- find_continent_files(continent_shp_dir)
  match_shps <- function(folder, units, patterns = paste0("^",key(units),"$")) {
    f <- shp_files(folder)
    setNames(lapply(patterns, function(p) f[grepl(p,key(stem(f)))]), units)
  }
  country_files <- match_shps(country_shp_dir, country_names)
  zone_files <- match_shps(zone_dir, zone_order,
                           c("peninsula|^ap$|^antpen$", "eastantar|^ea$|^eantarctica$", "westantar|^wa$|^wantarctica$"))
  stopifnot(all(lengths(continent_files)>0), all(lengths(country_files)==1), all(lengths(zone_files)==1))

  # Regional boundaries
  read_unit <- function(files, target_crs) {
    g <- do.call(c, lapply(files, function(f) st_geometry(read_boundary(f,target_crs))))
    vect(st_sf(geometry = st_union(g)))
  }
  area_cols <- c("No_risk_km2", "Low_risk_km2", "High_risk_km2")
  area_layers <- function(r) {
    a <- cellSize(r, unit = "km", transform = TRUE, rcx = 500)
    z <- rast(lapply(c(3,2,1), function(k) terra::ifel(r == k, a, NA)))
    names(z) <- area_cols
    z
  }
  area_row <- function(scale, unit, a) {
    a <- replace(as.numeric(a), !is.finite(a), 0)
    total <- sum(a)
    pct <- 100*a/replace(total,total == 0,NA_real_)
    data.frame(Season = season, Scale = scale, Unit = unit,
               No_risk_km2 = a[1], Low_risk_km2 = a[2], High_risk_km2 = a[3],
               Total_area_km2 = total, No_risk_pct = pct[1], Low_risk_pct = pct[2],
               High_risk_pct = pct[3], Median_positive_PERI = threshold)
  }
  extract_areas <- function(a, files, target_crs) {
    v <- read_unit(files, target_crs)
    part <- crop(a, v, snap = "out")
    tab <- terra::extract(part, v, fun = sum, na.rm = TRUE, touches = FALSE, small = TRUE)
    colSums(tab[,area_cols,drop=FALSE], na.rm = TRUE)
  }
  unit_summary <- function(files, scale, a, target_crs) {
    do.call(rbind, lapply(names(files), function(nm) {
      area_row(scale,nm,extract_areas(a,files[[nm]],target_crs))
    }))
  }

  # Area-weighted regional statistics
  area_ll <- area_layers(risk)
  hemisphere_df <- area_row("Hemisphere", "Southern Hemisphere", global(area_ll,"sum",na.rm=TRUE)[,1])
  country_df <- unit_summary(country_files,"Country",area_ll,crs(risk))
  risk_aeqd <- project(risk,crs_aeqd,method="near",threads=TRUE)
  area_aeqd <- area_layers(risk_aeqd)
  continent_df <- unit_summary(continent_files,"Continent",area_aeqd,crs_aeqd)
  zone_df <- unit_summary(zone_files,"Antarctic zone",area_aeqd,crs_aeqd)
  regional_df <- rbind(hemisphere_df,continent_df,country_df,zone_df)
  write.csv(regional_df,file.path(output_dir,"exposure_regional_summary.csv"),row.names=FALSE)

  ###### Fig. 2c-e: Hemisphere, continent and country-level plots ######

  area_long <- function(d) {
    z <- do.call(rbind,lapply(seq_along(area_cols),function(i) {
      data.frame(Unit = d$Unit, Risk_class = c("No risk","Low risk","High risk")[i],
                 Area_1e4_km2 = d[[area_cols[i]]]/1e4)
    }))
    z$Risk_class <- factor(z$Risk_class, levels = class_order)
    z
  }
  common_theme <- theme_classic(base_size=14,base_family="sans") +
    theme(axis.title.y=element_text(size=19,colour="black"),
          axis.text.x=element_text(size=16,colour="black"),
          axis.text.y=element_text(size=16,colour="black"),
          axis.line=element_line(linewidth=.65,colour="black"),
          axis.ticks=element_line(linewidth=.55,colour="black"),
          legend.position="none",plot.margin=margin(12,18,16,16))
  bar_scale <- scale_fill_manual(values=class_colors,breaks=class_order)
  area_label <- labs(x=NULL,y=expression(Area~(10^4~km^2)))
  d_c <- area_long(regional_df[regional_df$Scale=="Hemisphere", ])
  p_c <- ggplot(d_c,aes(Risk_class,Area_1e4_km2,fill=Risk_class)) +
    geom_col(width=.67) + bar_scale + scale_y_continuous(expand=expansion(mult=c(0,.045))) +
    area_label + common_theme

  d_d <- area_long(regional_df[regional_df$Scale=="Continent", ])
  d_d$Unit <- factor(d_d$Unit,levels=continent_order)
  p_d <- ggplot(d_d,aes(Unit,Area_1e4_km2,fill=Risk_class)) +
    geom_col(width=.70) + bar_scale + scale_y_continuous(expand=expansion(mult=c(0,.045))) +
    area_label + common_theme + theme(axis.text.x=element_text(angle=40,hjust=1,vjust=1))

  plot_countries <- c("Uruguay","Peru","Namibia","Brazil","South Africa","Australia","New Zealand","Argentina","Chile")
  d_e <- regional_df[regional_df$Unit %in% c(plot_countries,zone_order), ]
  d_e <- d_e[order(-d_e$Total_area_km2,d_e$Unit), ]
  unit_order <- d_e$Unit
  d_e <- area_long(d_e)
  d_e$Unit <- factor(d_e$Unit,levels=unit_order)
  p_e <- ggplot(d_e,aes(Unit,Area_1e4_km2,fill=Risk_class)) +
    geom_col(width=.72) + bar_scale + scale_x_discrete(drop=FALSE) +
    scale_y_continuous(expand=expansion(mult=c(0,.065))) + area_label + common_theme +
    theme(axis.text.x=element_text(size=14,angle=52,hjust=1,vjust=1))

  ggsave(file.path(output_dir,"Fig2c.png"),p_c,width=6.8,height=5.7,dpi=600,bg="white")
  ggsave(file.path(output_dir,"Fig2d.png"),p_d,width=8,height=6,dpi=600,bg="white")
  ggsave(file.path(output_dir,"Fig2e.png"),p_e,width=16,height=7,dpi=600,bg="white")
})

######(3) Projected changes in penguin potential exposure under climate change##########

local({
  output_dir <- file.path(root, "Fig3")

  season <- "Warm Season"
  dispersal <- "no dispersal"

  non_penguin_host_dir <- file.path(root, "Host_future", dispersal, season)
  penguin_dir <- file.path(root, "Penguin_future", dispersal, season)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  current_file <- file.path(fig1_dir, "PERI_current_Warm.tif")
  current <- rast(current_file)
  template <- rast(current)
  stopifnot(nlyr(current) == 1L, is.lonlat(current), all(abs(res(current) - .05) < 1e-7))

  # Future richness and PERI
  for (ssp in ssps) {
    for (period in periods) {
      id <- paste(ssp, period, sep = "_")
      suffix <- paste(period, ssp, sep = "_")
      write_peri(file.path(non_penguin_host_dir, id), file.path(penguin_dir, id), template,
                 NULL, NULL,
                 file.path(output_dir, paste0("PERI_future_", suffix, ".tif")), check_species = TRUE)
    }
  }

  # Mann–Kendall directional change
  mk_direction <- function(a, b, c, d) {
    n <- is.finite(a) + is.finite(b) + is.finite(c) + is.finite(d)
    S <- sign(b-a) + sign(c-a) + sign(d-a) + sign(c-b) + sign(d-b) + sign(d-c)
    as.integer(ifelse(n == 0L, NA, ifelse(n == 4L, sign(S), 0)))
  }

  trend_files <- setNames(file.path(output_dir, paste0("PERI_directional_change_", ssps, ".tif")), ssps)
  for (ssp in ssps) {
    x <- rast(c(current_file, file.path(output_dir, paste0("PERI_future_", periods, "_", ssp, ".tif"))))
    names(x) <- c("Current", periods)
    result <- lapp(x, mk_direction, filename = trend_files[[ssp]], overwrite = TRUE,
                   wopt = list(datatype = "INT2S", gdal = "COMPRESS=LZW"))
  }

  ###### Fig. 3a-c ######

  R <- 10001966
  reference <- rast(nrows = 2501, ncols = 2501,
                    xmin = -R, xmax = R, ymin = -R, ymax = R, crs = crs_aeqd)

  meridians <- do.call(rbind, lapply(seq(-180,135,45), function(lo) {
    polar_xy(rep(lo,250), seq(-90,0,length.out = 250), paste0("mer_",lo))
  }))
  parallels <- do.call(rbind, lapply(c(-60,-30), function(la) {
    polar_xy(seq(-180,180,length.out = 720), rep(la,720), paste0("lat_",la))
  }))
  equator <- polar_xy(seq(-180,180,length.out = 1000), rep(0,1000), "equator")
  label_xy <- polar_xy(c(0,45,90,135,180,-135,-90,-45), rep(0,8), "label")
  label_xy$x <- label_xy$x * 1.072
  label_xy$y <- label_xy$y * 1.072
  label_xy$label <- lon_labels
  label_xy$angle <- lon_angles
  trend_colors <- c("Negative" = "#0000FF", "Positive" = "#FF0000")

  # Categorical trend maps
  plot_trend <- function(path) {
    x <- rast(path)
    coded <- terra::ifel(x == -1, 11, terra::ifel(x == 1, 33, NA))
    z <- project(coded, reference, method = "near")
    df <- as.data.frame(z, xy = TRUE, na.rm = TRUE)
    names(df) <- c("x", "y", "code")
    df <- df[df$code %in% c(11,33) & df$x^2 + df$y^2 <= R^2, ]
    df$Trend <- factor(df$code, levels = c(11,33), labels = names(trend_colors))
    ggplot() +
      geom_raster(data = df, aes(x, y, fill = Trend), interpolate = FALSE) +
      geom_path(data = meridians, aes(x, y, group = id), colour = "#999999",
                linetype = "dashed", linewidth = .48) +
      geom_path(data = parallels, aes(x, y, group = id), colour = "#999999",
                linetype = "dashed", linewidth = .48) +
      geom_path(data = equator, aes(x, y), colour = "black", linewidth = .85) +
      geom_text(data = label_xy, aes(x, y, label = label, angle = angle), size = 5) +
      scale_fill_manual(values = trend_colors, drop = FALSE, guide = "none", na.value = "white") +
      coord_fixed(xlim = c(-R*1.135,R*1.135), ylim = c(-R*1.135,R*1.135),
                  expand = FALSE, clip = "off") +
      theme_void() + theme(plot.background = element_rect(fill = "white", colour = NA),
                           plot.margin = margin(4,4,4,4,unit = "mm"))
  }

  for (i in seq_along(ssps)) {
    p <- plot_trend(trend_files[[ssps[i]]])
    ggsave(file.path(output_dir, paste0("Fig3", letters[i], "_", ssps[i], ".png")),
           p, width = 7, height = 7, dpi = 600, bg = "white")
  }

  ###### Fig. 3d-e ######

  continent_names <- c("Africa", "South America", "Oceania", "Antarctica")
  latitude_names <- c("Low latitude", "Mid latitude", "High latitude")

  # Continental boundaries
  normalize_continent <- function(x) {
    k <- gsub("[^a-z]", "", tolower(as.character(x)))
    ifelse(grepl("southamerica",k), "South America",
           ifelse(grepl("oceania|australia|australasia|newzealand",k), "Oceania",
                  ifelse(grepl("africa",k), "Africa",
                         ifelse(grepl("antarctic",k), "Antarctica", NA_character_))))
  }

  read_continent <- function(f) {
    v <- vect(f)
    if (!grepl("polygon", geomtype(v), ignore.case = TRUE)) return(NULL)
    region <- rep(NA_character_, nrow(v))
    fields <- as.data.frame(v)
    for (nm in names(fields)) {
      candidate <- normalize_continent(fields[[nm]])
      idx <- is.na(region) & !is.na(candidate)
      region[idx] <- candidate[idx]
    }
    region[is.na(region)] <- normalize_continent(paste(basename(f), basename(dirname(f))))
    v$region_id <- match(region, continent_names)
    v <- v[!is.na(v$region_id), "region_id"]
    if (nrow(v) == 0L) return(NULL)
    project(v, crs(template))
  }

  shps <- list.files(continent_shp_dir, "\\.shp$", full.names = TRUE,
                     recursive = TRUE, ignore.case = TRUE)
  continent_list <- lapply(shps, read_continent)
  continent_list <- Filter(Negate(is.null), continent_list)
  continents <- makeValid(do.call(rbind, continent_list))
  stopifnot(all(seq_along(continent_names) %in% continents$region_id))
  continents <- terra::aggregate(continents, by = "region_id", dissolve = TRUE)

  lat <- init(template, "y")
  latitude_zones <- terra::ifel(lat >= -30 & lat < 0, 1,
                                terra::ifel(lat >= -60 & lat < -30, 2,
                                            terra::ifel(lat >= -90 & lat < -60, 3, NA)))
  continent_zones <- rasterize(continents, template, field = "region_id", background = NA,
                               touches = FALSE)
  cell_area <- cellSize(template, unit = "km", mask = FALSE)
  names(cell_area) <- "Area_km2"

  # Area-weighted directional proportions
  calculate_proportion <- function(trend, zones, region_names, scenario, region_type) {
    cls <- terra::ifel(trend > 0, 1, terra::ifel(trend < 0, 2, 3))
    tab <- zonal(cell_area, zones * 10 + cls, fun = "sum", na.rm = TRUE)
    names(tab) <- c("Zone", "Area_km2")
    out <- expand.grid(Region_ID = seq_along(region_names), Trend_ID = 1:3)
    out$Zone <- out$Region_ID * 10 + out$Trend_ID
    out <- merge(out, tab, by = "Zone", all.x = TRUE, sort = FALSE)
    out$Area_km2[is.na(out$Area_km2)] <- 0
    total <- ave(out$Area_km2, out$Region_ID, FUN = sum)
    directional <- ave(ifelse(out$Trend_ID == 3, 0, out$Area_km2), out$Region_ID, FUN = sum)
    out$Area_pct <- ifelse(total > 0, 100*out$Area_km2/total, NA_real_)
    out$Directional_pct <- ifelse(out$Trend_ID != 3 & directional > 0,
                                  100*out$Area_km2/directional, NA_real_)
    out$Scenario <- scenario
    out$Region_type <- region_type
    out$Region <- region_names[out$Region_ID]
    out$Trend <- c("Positive", "Negative", "No trend")[out$Trend_ID]
    out <- out[order(out$Region_ID, out$Trend_ID), ]
    out[, c("Scenario", "Region_type", "Region", "Trend", "Area_km2", "Area_pct", "Directional_pct")]
  }

  latitude_summary <- do.call(rbind, lapply(ssps, function(ssp) {
    calculate_proportion(rast(trend_files[[ssp]]), latitude_zones, latitude_names,
                         scenarios[[ssp]], "Latitude")
  }))
  continent_summary <- do.call(rbind, lapply(ssps, function(ssp) {
    calculate_proportion(rast(trend_files[[ssp]]), continent_zones, continent_names,
                         scenarios[[ssp]], "Continent")
  }))
  write.csv(latitude_summary, file.path(output_dir, "PERI_directional_change_latitude.csv"), row.names = FALSE)
  write.csv(continent_summary, file.path(output_dir, "PERI_directional_change_continent.csv"), row.names = FALSE)

  plot_proportion <- function(dat, region_order) {
    dat <- dat[dat$Trend %in% c("Positive","Negative"), ]
    dat$Scenario <- factor(dat$Scenario, levels = unname(scenarios))
    dat$Region <- factor(dat$Region, levels = rev(region_order))
    dat$Signed_pct <- ifelse(dat$Trend == "Negative", -dat$Directional_pct, dat$Directional_pct)
    ggplot(dat, aes(Region, Signed_pct, fill = Trend)) +
      geom_hline(yintercept = 0, colour = "grey55", linewidth = .7) +
      geom_col(width = .66, na.rm = TRUE) +
      scale_fill_manual(values = trend_colors[c("Negative","Positive")]) +
      scale_x_discrete(drop = FALSE, expand = expansion(add = .5)) +
      scale_y_continuous(limits = c(-100,100), breaks = c(-100,-50,0,50,100),
                         labels = function(x) paste0(abs(x),"%"), expand = c(0,0)) +
      facet_wrap(~ Scenario, nrow = 1) + coord_flip() +
      labs(x = NULL, y = "Proportion (%)") + theme_bw(base_size = 15, base_family = "Arial") +
      theme(legend.position = "none",
            strip.background = element_rect(fill = "grey88", colour = "grey80", linewidth = .7),
            strip.text = element_text(size = 17, face = "plain", colour = "grey20"),
            axis.text.x = element_text(size = 13, colour = "grey20"),
            axis.text.y = element_text(size = 15, colour = "grey20"),
            axis.title.x = element_text(size = 17, margin = margin(t = 10)),
            axis.ticks.y = element_blank(),
            axis.ticks.x = element_line(colour = "grey60", linewidth = .4),
            panel.grid.major = element_line(colour = "grey94", linewidth = .6),
            panel.grid.minor = element_blank(),
            panel.border = element_rect(colour = "grey80", fill = NA, linewidth = .7),
            panel.spacing.x = unit(10,"mm"), plot.margin = margin(5,8,5,5))
  }

  p_d <- plot_proportion(latitude_summary, latitude_names)
  p_e <- plot_proportion(continent_summary, continent_names)
  ggsave(file.path(output_dir, "Fig3d.png"), p_d, width = 12, height = 4, dpi = 600, bg = "white")
  ggsave(file.path(output_dir, "Fig3e.png"), p_e, width = 12, height = 5, dpi = 600, bg = "white")

  ###### Fig. 3f ######

  future_labels <- paste0(unname(scenarios), " (2081-2100)")
  comparison_files <- setNames(c(current_file, file.path(output_dir, paste0("PERI_future_2081-2100_", ssps, ".tif"))),
                               c("Current", future_labels))
  comparison_levels <- names(comparison_files)

  # Mean PERI by latitude
  calculate_latitude_mean <- function(path, period) {
    r <- rast(path)
    latitudes <- yFromRow(r, seq_len(nrow(r)))
    means <- rep(NA_real_, nrow(r))
    readStart(r)
    on.exit(readStop(r))
    for (i in seq(1L, nrow(r), by = 128L)) {
      nr <- min(128L, nrow(r)-i+1L)
      v <- matrix(readValues(r, row = i, nrows = nr, mat = FALSE), nrow = nr, byrow = TRUE)
      valid <- is.finite(v) & v > 0
      v[!valid] <- 0
      means[i:(i+nr-1L)] <- rowSums(v)/rowSums(valid)
    }
    d <- data.frame(Latitude = latitudes, mean_PERI = means, Period = period)
    d <- d[is.finite(d$mean_PERI), ]
    d <- d[order(d$Latitude), ]
    d$fitted_PERI <- predict(loess(mean_PERI ~ Latitude, data = d, span = .06, degree = 2), newdata = d)
    d
  }

  lat_df <- do.call(rbind, lapply(comparison_levels, function(z) calculate_latitude_mean(comparison_files[[z]], z)))
  lat_df$Period <- factor(lat_df$Period, levels = comparison_levels)

  fronts <- data.frame(xmin = c(-57,-63.5), xmax = c(-53.75,-60.25),
                       Item = c("Primary contact front (53.75°S–57°S)", "Secondary contact front (60.25°S–63.5°S)"))
  boundaries <- data.frame(Latitude = c(-66.5,-60),
                           Item = c("Antarctic Circle (66.5°S)", "Antarctic region boundary (60°S)"))
  period_colors <- setNames(c("#707070", "#003B70", "#FF8C00", "#DF0000"), comparison_levels)
  boundary_colors <- setNames(c("#008C35", "#FF0000"), boundaries$Item)
  front_colors <- setNames(c("#F5D7DD", "#FAE5C3"), fronts$Item)
  legend_colors <- c(period_colors, boundary_colors, front_colors)
  legend_data <- data.frame(Latitude = NA_real_, PERI = NA_real_, Item = names(legend_colors))

  # Unified legend
  key_unified <- function(data, params, size) {
    col <- as.character(data$colour[1])
    if (col %in% front_colors) {
      rectGrob(width = unit(.68,"npc"), height = unit(.72,"npc"), gp = gpar(fill = col, col = NA))
    } else {
      dashed <- col %in% boundary_colors
      segmentsGrob(x0 = unit(.02,"npc"), x1 = unit(.98,"npc"), y0 = unit(.5,"npc"), y1 = unit(.5,"npc"),
                   gp = gpar(col = col, lty = ifelse(dashed,"dashed","solid"),
                             lwd = ifelse(dashed,.65,1.15)*2.845, lineend = "round"))
    }
  }

  p_f <- ggplot() +
    geom_rect(data = fronts, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = Item),
              colour = NA, show.legend = FALSE) +
    geom_vline(data = boundaries, aes(xintercept = Latitude, colour = Item),
               linetype = "dashed", linewidth = .65, show.legend = FALSE) +
    geom_line(data = lat_df, aes(Latitude, fitted_PERI, colour = Period, group = Period),
              linewidth = 1.15, lineend = "round", show.legend = FALSE, na.rm = TRUE) +
    geom_point(data = legend_data, aes(Latitude, PERI, colour = Item),
               key_glyph = key_unified, show.legend = TRUE, na.rm = TRUE) +
    scale_colour_manual(values = legend_colors, limits = names(legend_colors),
                        breaks = names(legend_colors), name = NULL, drop = FALSE) +
    scale_fill_manual(values = front_colors, guide = "none") +
    scale_x_continuous(breaks = c(-66.5,-60,-30,0), labels = c("66.5°S","60°S","30°S","0°"),
                       expand = expansion(mult = c(.02,.02))) +
    scale_y_continuous(breaks = seq(0,200,20), expand = expansion(mult = c(.035,.02))) +
    coord_cartesian(xlim = c(-90,0), ylim = c(0,max(80,lat_df$fitted_PERI,na.rm = TRUE))) +
    labs(x = "Latitude (°)", y = "Mean PERI by latitude") +
    guides(colour = guide_legend(ncol = 1, byrow = TRUE)) +
    theme_classic(base_family = "Arial") +
    theme(axis.title = element_text(size = 18, colour = "black"),
          axis.text = element_text(size = 12, colour = "black"), axis.line = element_blank(),
          axis.ticks = element_line(colour = "black", linewidth = .5), axis.ticks.length = unit(.12,"cm"),
          panel.border = element_rect(colour = "#585858", fill = NA, linewidth = .6),
          legend.position = "inside", legend.position.inside = c(.985,.995),
          legend.justification = c(1,1), legend.text = element_text(size = 11, colour = "black"),
          legend.key = element_blank(), legend.background = element_blank(),
          legend.key.width = unit(1.15,"cm"), legend.key.height = unit(.4,"cm"),
          legend.key.spacing.y = unit(0,"cm"), legend.margin = margin(0,0,0,0))
  ggsave(file.path(output_dir, "Fig3f.png"), p_f, width = 9, height = 5, dpi = 600, bg = "white")

  ###### Fig. 3g ######

  # Antarctic positive-PERI union
  ant <- continents[continents$region_id == match("Antarctica", continent_names), ]
  peris <- terra::rast(unname(comparison_files))
  comparison_names <- c("Current", unname(scenarios))
  names(peris) <- comparison_names
  ant_peris <- terra::crop(peris, terra::ext(-180,180,-90,-60))
  ant_peris <- terra::mask(ant_peris, ant, touches = FALSE)
  positive_union <- terra::ifel(terra::app(ant_peris, "max", na.rm = TRUE) > 0, 1, NA)
  ant_data <- as.data.frame(terra::mask(ant_peris, positive_union), xy = TRUE, na.rm = NA)
  names(ant_data) <- c("x", "y", comparison_names)
  v <- as.matrix(ant_data[, comparison_names])
  ok <- is.finite(v)
  stopifnot(nrow(v) > 0L, all(v[ok] >= 0))

  # Area-weighted 200-km spatial blocks
  phi <- ant_data$y*pi/180
  e2 <- 0.00669437999014
  w <- (1-e2)*cos(phi)/(1-e2*sin(phi)^2)^2
  block_crs <- crs_laea
  xy <- terra::project(as.matrix(ant_data[, c("x","y")]), from = crs(template), to = block_crs)
  ids <- paste(floor(xy[,1]/200000), floor(xy[,2]/200000), sep = ":")
  values0 <- v
  values0[!ok] <- 0
  blocks <- rowsum(cbind(sweep(values0,1,w,"*"), sweep(ok*1,1,w,"*"),
                         Lat_sum = ant_data$y*w, Lat_area = w), ids)
  colnames(blocks) <- c(paste0("S",1:4), paste0("A",1:4), "Lat_sum", "Lat_area")
  stopifnot(all(colSums(blocks[,5:8,drop = FALSE] > 0) >= 10L))
  block_means <- function(b) {
    totals <- colSums(b)
    unname(totals[1:4]/totals[5:8])
  }
  means <- block_means(blocks)
  observed <- means[-1]-means[1]

  # Latitude-stratified joint block bootstrap and Holm correction
  stratum <- floor((pmin(-1e-8,pmax(-90,blocks[,"Lat_sum"]/blocks[,"Lat_area"]))+90)/10)
  strata <- split(seq_len(nrow(blocks)), stratum)
  n_boot <- 4999L
  set.seed(20261111L)
  boots <- t(replicate(n_boot, {
    take <- unlist(lapply(strata, function(i) i[sample.int(length(i),length(i),replace = TRUE)]), use.names = FALSE)
    m <- block_means(blocks[take,,drop = FALSE])
    m[-1]-m[1]
  }))
  stopifnot(all(is.finite(boots)))
  p_raw <- vapply(1:3, function(j) {
    (1+sum(abs(boots[,j]-mean(boots[,j])) >= abs(observed[j])))/(n_boot+1)
  }, numeric(1))
  p_holm <- p.adjust(p_raw, "holm")

  # Positive-cell distributions and union-based means
  set.seed(20261109L)
  plot_df <- do.call(rbind, lapply(seq_along(comparison_names), function(j) {
    x <- v[ok[,j] & v[,j] > 0,j]
    stopifnot(length(x) >= 3L)
    data.frame(Period = comparison_names[j], PERI = x[sample.int(length(x),min(length(x),200000L))])
  }))
  plot_df$Period <- factor(plot_df$Period, levels = comparison_names)
  mean_df <- data.frame(Period = factor(comparison_names, levels = comparison_names), Mean_PERI = means)
  max_peri <- max(v[ok])
  step <- max(14,max_peri*.12)
  brackets <- data.frame(x_start = 1, x_end = 2:4, y = max_peri+max(8,max_peri*.075)+step*(0:2),
                         tip = step*.13, label = ifelse(p_holm < .05,"italic(p) < 0.05",'"ns"'))
  brackets$label_x <- (brackets$x_start+brackets$x_end)/2
  brackets$label_y <- brackets$y+step*.30
  y_upper <- ceiling((max(brackets$label_y)+step*.85)/10)*10
  ant_colors <- setNames(c("#6E6E6E","#0072B2","#009E73","#C62F45"), comparison_names)

  p_g <- ggplot(plot_df, aes(Period, PERI, fill = Period)) +
    geom_violin(scale = "width", trim = FALSE, width = .55, colour = "black", linewidth = .35) +
    geom_boxplot(width = .12, linewidth = .45, colour = "black", outlier.shape = NA) +
    geom_point(data = mean_df, aes(Period, Mean_PERI), inherit.aes = FALSE,
               shape = 21, size = 1.5, fill = "white", colour = "#E31A1C", stroke = .9) +
    geom_segment(data = brackets, aes(x = x_start, xend = x_end, y = y, yend = y),
                 inherit.aes = FALSE, linewidth = .55) +
    geom_segment(data = brackets, aes(x = x_start, xend = x_start, y = y-tip, yend = y),
                 inherit.aes = FALSE, linewidth = .55) +
    geom_segment(data = brackets, aes(x = x_end, xend = x_end, y = y-tip, yend = y),
                 inherit.aes = FALSE, linewidth = .55) +
    geom_text(data = brackets, aes(label_x, label_y, label = label),
              inherit.aes = FALSE, parse = TRUE, size = 4.5) +
    scale_fill_manual(values = ant_colors, drop = FALSE) +
    scale_x_discrete(limits = comparison_names, expand = expansion(add = .4)) +
    scale_y_continuous(breaks = pretty(c(0,y_upper),n = 5), expand = c(0,0)) +
    coord_cartesian(ylim = c(0,y_upper)) + labs(x = NULL, y = "PERI in Antarctica") +
    theme_classic(base_size = 12) +
    theme(legend.position = "none", axis.title.y = element_text(size = 16, colour = "black"),
          axis.text = element_text(size = 12, colour = "black"), axis.line = element_blank(),
          axis.ticks = element_line(colour = "black", linewidth = .7),
          axis.ticks.length = unit(.18,"cm"),
          panel.border = element_rect(colour = "black", fill = NA, linewidth = .8),
          plot.margin = margin(10,15,10,15))
  ggsave(file.path(output_dir, "Fig3g.png"), p_g, width = 6, height = 5, dpi = 600, bg = "white")
})

######(4) Spatial heterogeneity of projected exposure changes across Antarctica##########

local({
  future_dir <- file.path(root, "Fig3")
  species_dir <- file.path(root, "Fig4_b", "Warm Season", "no dispersal")
  output_dir <- file.path(root, "Fig4")
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  scenario_order <- unname(scenarios)
  region_order <- c("Antarctic Peninsula", "East Antarctica", "West Antarctica")
  zone_files <- setNames(file.path(zone_dir, paste0(gsub(" ", "_", region_order), ".shp")), region_order)
  future_files <- setNames(file.path(future_dir, paste0("PERI_future_2081-2100_", ssps, ".tif")), ssps)
  current_file <- file.path(fig1_dir, "PERI_current_Warm.tif")
  delta_files <- setNames(file.path(output_dir, paste0("Delta_PERI_Antarctica_", ssps, ".tif")), ssps)

  ant_extent <- terra::ext(-180,180,-90,-60)
  current <- terra::crop(terra::rast(current_file), ant_extent, snap = "out")
  stopifnot(nlyr(current) == 1L, is.lonlat(current), all(abs(res(current)-.05) < 1e-7))
  zones <- lapply(zone_files, function(f) {
    terra::project(terra::makeValid(terra::vect(f)), crs(current))
  })

  # Future minus current PERI
  for (ssp in ssps) {
    future <- terra::rast(future_files[[ssp]])
    stopifnot(nlyr(future) == 1L)
    if (terra::same.crs(future, current)) {
      future <- terra::crop(future, ext(current), snap = "out")
      if (!terra::compareGeom(future, current, stopOnError = FALSE))
        future <- terra::resample(future, current, method = "near")
    } else {
      future <- terra::project(future, current, method = "near")
    }
    delta <- terra::ifel(terra::init(current, "y") < -60, future-current, NA)
    names(delta) <- "Delta_PERI"
    writeRaster(delta, delta_files[[ssp]], overwrite = TRUE,
                datatype = "INT2S", gdal = "COMPRESS=LZW")
  }

  ###### Delta PERI maps ######

  meridians <- do.call(rbind, lapply(seq(-180,135,45), function(lo) {
    polar_xy(rep(lo,200), seq(-89.999,-60,length.out = 200), paste0("mer_",lo))
  }))
  ant_circle <- polar_xy(seq(-180,180,length.out = 721), rep(-66.5,721), "circle")
  ant_boundary <- polar_xy(seq(-180,180,length.out = 721), rep(-60,721), "boundary")
  R <- max(sqrt(ant_boundary$x^2 + ant_boundary$y^2))
  H <- ceiling(R/5000)*5000
  reference <- rast(xmin = -H, xmax = H, ymin = -H, ymax = H,
                    resolution = 5000, crs = crs_aeqd)
  label_xy <- polar_xy(c(0,45,90,135,180,-135,-90,-45), rep(-60,8), "label")
  label_xy$x <- label_xy$x*1.07
  label_xy$y <- label_xy$y*1.07
  label_xy$label <- lon_labels
  label_xy$angle <- lon_angles
  delta_colors <- c("#08306b","#2171b5","#4292c6","#6baed6","#c6dbef","gray80",
                    "#fee0d2","#fcae91","#fc9272","#de2d26","#a50f15")
  delta_breaks <- c(-50,-35,-25,-15,-5,0,5,15,25,35,50)

  plot_delta <- function(path) {
    z <- terra::project(terra::rast(path), reference, method = "near")
    df <- as.data.frame(z, xy = TRUE, na.rm = TRUE)
    names(df) <- c("x","y","value")
    df <- df[is.finite(df$value) & df$x^2+df$y^2 <= R^2, ]
    ggplot() +
      geom_raster(data = df, aes(x,y,fill = value), interpolate = FALSE) +
      geom_path(data = meridians, aes(x,y,group = id), colour = "gray50",
                linetype = "dashed", linewidth = .6) +
      geom_path(data = ant_circle, aes(x,y), colour = "gray50", linetype = "dashed", linewidth = .5) +
      geom_path(data = ant_boundary, aes(x,y), colour = "black", linewidth = 1) +
      geom_text(data = label_xy, aes(x,y,label = label,angle = angle), size = 6, family = "sans") +
      scale_fill_gradientn(colours = delta_colors,
                           values = scales::rescale(delta_breaks, from = c(-50,50)),
                           limits = c(-50,50), oob = scales::squish, guide = "none", na.value = "white") +
      coord_fixed(xlim = c(-R*1.15,R*1.15), ylim = c(-R*1.15,R*1.15), expand = FALSE, clip = "off") +
      theme_void() + theme(plot.background = element_rect(fill = "white", colour = NA),
                           plot.margin = margin(2,2,2,2,unit = "mm"))
  }
  for (ssp in ssps) {
    p <- plot_delta(delta_files[[ssp]])
    ggsave(file.path(output_dir, paste0("Fig4a_",ssp,".png")), p, width = 7, height = 7, dpi = 600, bg = "white")
  }

  ###### Regional contribution ######

  # Area-weighted regional change
  region_data <- setNames(lapply(ssps, function(ssp) {
    delta <- terra::rast(delta_files[[ssp]])
    area <- terra::cellSize(delta, unit = "km", mask = FALSE)
    names(area) <- "Area_km2"
    z <- terra::rast(list(delta, area))
    names(z) <- c("Delta_PERI", "Area_km2")
    setNames(lapply(region_order, function(region) {
      d <- as.data.frame(terra::mask(terra::crop(z, zones[[region]]), zones[[region]], touches = FALSE),
                         xy = TRUE, na.rm = TRUE)
      d <- d[is.finite(d$Delta_PERI) & is.finite(d$Area_km2) & d$Area_km2 > 0, ]
      stopifnot(nrow(d) > 0L)
      d
    }), region_order)
  }), ssps)

  contribution <- do.call(rbind, lapply(ssps, function(ssp) {
    out <- do.call(rbind, lapply(region_order, function(region) {
      d <- region_data[[ssp]][[region]]
      v <- d$Delta_PERI
      a <- d$Area_km2
      data.frame(Scenario = scenarios[[ssp]], Zone = region, N_pixels = length(v),
                 Valid_area_km2 = sum(a),
                 Positive_change_weighted = sum(v[v>0]*a[v>0]),
                 Negative_change_weighted = sum(v[v<0]*a[v<0]),
                 Net_change_weighted = sum(v*a))
    }))
    total <- sum(out$Net_change_weighted)
    out$Contribution_percent <- if (abs(total) > 1e-10) 100*out$Net_change_weighted/total else NA_real_
    out
  }))
  write.csv(contribution, file.path(output_dir,"Antarctica_regional_contribution.csv"), row.names = FALSE)

  # Regional contribution rings
  zone_colors <- setNames(c("#C95D4D","#4B79A6","#7BAE9A"), region_order)
  plot_ring <- function(d) {
    d <- d[match(region_order,d$Zone), ]
    fraction <- d$Contribution_percent/100
    start <- pi/2-2*pi*c(0,head(cumsum(fraction),-1))
    end <- pi/2-2*pi*cumsum(fraction)
    mid <- (start+end)/2
    ring <- do.call(rbind, lapply(seq_len(nrow(d)), function(i) {
      a <- seq(start[i],end[i],length.out = 300)
      data.frame(Zone = d$Zone[i], x = c(cos(a),.4*cos(rev(a))),
                 y = c(sin(a),.4*sin(rev(a))))
    }))
    labels <- data.frame(x = .7*cos(mid), y = .7*sin(mid),
                         label = paste0(round(d$Contribution_percent),"%"),
                         angle = ((mid*180/pi+180) %% 180)-90)
    labels <- labels[fraction > 0, ]
    ggplot() + geom_polygon(data = ring, aes(x,y,group = Zone,fill = Zone), colour = "white", linewidth = 1) +
      geom_text(data = labels, aes(x,y,label = label,angle = angle), size = 6.2, colour = "black") +
      scale_fill_manual(values = zone_colors) +
      coord_fixed(xlim = c(-1.04,1.04), ylim = c(-1.04,1.04), expand = FALSE, clip = "off") +
      theme_void() + theme(legend.position = "none", plot.background = element_rect(fill = "white", colour = NA),
                           plot.margin = margin(5,5,5,5))
  }
  for (ssp in ssps) {
    d <- contribution[contribution$Scenario == scenarios[[ssp]], ]
    if (sum(d$Net_change_weighted) > 1e-10 && all(d$Net_change_weighted >= 0)) {
      ggsave(file.path(output_dir,paste0("Fig4_contribution_",ssp,".png")), plot_ring(d),
             width = 4, height = 4, dpi = 600, bg = "white")
    }
  }

  ###### Regional comparison ######

  block_crs <- crs_laea
  block_size <- 200000
  n_boot <- 4999L
  region_colors <- setNames(c("#E9A08F","#9BB7C8","#8DB79A"), region_order)

  # Area-weighted positive Delta PERI and spatial blocks
  regional_positive <- function(d, scenario, region) {
    d <- d[d$Delta_PERI > 0, ]
    stopifnot(nrow(d) >= 3L)
    xy <- terra::project(as.matrix(d[,c("x","y")]), from = crs(current), to = block_crs)
    ids <- paste(floor(xy[,1]/block_size),floor(xy[,2]/block_size),sep = ":")
    b <- rowsum(cbind(WeightedSum = d$Delta_PERI*d$Area_km2, Area = d$Area_km2), ids)
    stopifnot(nrow(b) >= 2L)
    list(blocks = b, positive = d$Delta_PERI, Scenario = scenario, Region = region)
  }
  regional <- lapply(ssps, function(ssp) {
    setNames(lapply(region_order, function(region) {
      regional_positive(region_data[[ssp]][[region]], scenarios[[ssp]], region)
    }), region_order)
  })
  names(regional) <- ssps

  # Area-weighted spatial block bootstrap and Holm correction
  block_mean <- function(b) sum(b[,"WeightedSum"])/sum(b[,"Area"])

  bootstrap_region <- function(b) {
    replicate(n_boot, {
      i <- sample.int(nrow(b),nrow(b),replace = TRUE)
      block_mean(b[i,,drop = FALSE])
    })
  }
  set.seed(20261111L)
  mean_df <- do.call(rbind, lapply(regional, function(reg) {
    do.call(rbind, lapply(reg, function(z) {
      data.frame(Scenario = z$Scenario, Region = z$Region,
                 Mean = block_mean(z$blocks), N_blocks = nrow(z$blocks))
    }))
  }))
  pair_table <- do.call(rbind, lapply(ssps, function(ssp) {
    reg <- regional[[ssp]]
    obs <- vapply(reg, function(z) block_mean(z$blocks), numeric(1))
    boot <- vapply(reg, function(z) bootstrap_region(z$blocks), numeric(n_boot))
    do.call(rbind, lapply(2:3, function(j) {
      observed <- obs[1]-obs[j]
      b <- boot[,1]-boot[,j]
      ci <- 2*observed-unname(quantile(b,c(.975,.025)))
      data.frame(Scenario = scenarios[[ssp]], Group1 = region_order[1], Group2 = region_order[j],
                 x1 = 1, x2 = j, level = j-1, Mean_difference_AP_minus_other = unname(observed),
                 CI_low = ci[1], CI_high = ci[2],
                 P_raw = (1+sum(abs(b-mean(b)) >= abs(observed)))/(n_boot+1))
    }))
  }))
  pair_table$P_Holm <- p.adjust(pair_table$P_raw,"holm")
  pair_table$P_label <- ifelse(pair_table$P_Holm < .05,"italic(p) < 0.05",'"ns"')

  set.seed(20261111L)
  plot_dat <- do.call(rbind, lapply(regional, function(reg) {
    do.call(rbind, lapply(reg, function(z) {
      x <- z$positive
      data.frame(Scenario = z$Scenario, Region = z$Region,
                 Delta_PERI = x[sample.int(length(x),min(length(x),200000L))])
    }))
  }))
  plot_dat$Scenario <- factor(plot_dat$Scenario, levels = scenario_order)
  plot_dat$Region <- factor(plot_dat$Region, levels = region_order)
  mean_df$Scenario <- factor(mean_df$Scenario, levels = scenario_order)
  mean_df$Region <- factor(mean_df$Region, levels = region_order)
  global_max <- max(vapply(regional, function(reg) max(vapply(reg,function(z) max(z$positive),numeric(1))),numeric(1)))
  anno <- pair_table
  anno$Scenario <- factor(anno$Scenario, levels = scenario_order)
  anno$y <- global_max+c(.11,.25)[anno$level]*global_max
  anno$y_bottom <- anno$y-.028*global_max
  anno$text_y <- anno$y+.014*global_max
  plot_y_max <- max(anno$y)+.12*global_max

  p_c <- ggplot(plot_dat,aes(Region,Delta_PERI,fill = Region)) +
    geom_violin(width = .75, scale = "width", trim = TRUE, colour = "black", linewidth = .45, alpha = .65) +
    geom_boxplot(width = .11, outlier.shape = NA, colour = "black", linewidth = .45, alpha = .45) +
    geom_point(data = mean_df, aes(Region,Mean,shape = "Area-weighted mean"), inherit.aes = FALSE,
               size = 2.4, colour = "red", fill = "white", stroke = .9) +
    geom_segment(data = anno,aes(x = x1,xend = x2,y = y,yend = y),inherit.aes = FALSE,linewidth = .38) +
    geom_segment(data = anno,aes(x = x1,xend = x1,y = y_bottom,yend = y),inherit.aes = FALSE,linewidth = .38) +
    geom_segment(data = anno,aes(x = x2,xend = x2,y = y_bottom,yend = y),inherit.aes = FALSE,linewidth = .38) +
    geom_text(data = anno,aes((x1+x2)/2,text_y,label = P_label),inherit.aes = FALSE,parse = TRUE,vjust = 0,size = 3.7) +
    facet_wrap(~Scenario,nrow = 1,drop = FALSE) +
    scale_fill_manual(values = region_colors,guide = "none",drop = FALSE) +
    scale_shape_manual(name = NULL,values = c("Area-weighted mean" = 21)) +
    guides(shape = guide_legend(override.aes = list(size = 3,fill = "white",colour = "red",stroke = 1))) +
    scale_x_discrete(limits = region_order,labels = c("Antarctic\nPeninsula","East\nAntarctica","West\nAntarctica"),
                     drop = FALSE,expand = expansion(add = .47)) +
    scale_y_continuous(breaks = function(x) pretty(x,n = 5),expand = c(0,0)) +
    coord_cartesian(ylim = c(0,plot_y_max),expand = FALSE,clip = "off") +
    labs(x = NULL,y = expression(Delta*"PERI (> 0)")) + theme_bw(base_size = 12) +
    theme(panel.grid = element_blank(), panel.border = element_rect(colour = "black",fill = NA,linewidth = .38),
          axis.line = element_blank(),axis.ticks = element_line(colour = "black",linewidth = .4),
          axis.ticks.length = unit(.13,"cm"),axis.text.x = element_text(size = 12,colour = "black",margin = margin(t = 6)),
          axis.text.y = element_text(size = 12.5,colour = "black"),axis.title.y = element_text(size = 16,margin = margin(r = 9)),
          strip.background = element_rect(fill = "#F2F2F2",colour = "grey45",linewidth = .32),
          strip.text = element_text(size = 14,face = "bold",colour = "black",margin = margin(5,2,5,2)),
          panel.spacing.x = unit(.38,"cm"),legend.position = "top",legend.justification = "right",
          legend.text = element_text(size = 12),legend.background = element_blank(),legend.key = element_blank(),
          plot.margin = margin(9,8,8,8))
  ggsave(file.path(output_dir,"Fig4_regional_comparison.png"),p_c,width = 16,height = 5.9,dpi = 600,bg = "white")

  ###### Species-specific changes in non-penguin host species richness ######

  species_order <- c("Aptenodytes forsteri","Pygoscelis adeliae","Pygoscelis antarcticus",
                     "Pygoscelis papua","Eudyptes chrysolophus","Aptenodytes patagonicus","Eudyptes chrysocome")
  class_codes <- -6:6
  class_levels <- c("< -5",as.character(-5:5),"> 5")
  color_levels <- setNames(c("#051e3e","#08306b","#2171b5","#4292c6","#6baed6","#c6dbef","gray80",
                             "#fee0d2","#fcae91","#fc9272","#de2d26","#a50f15","#67000d"),class_levels)

  # Antarctic boundary
  ant_files <- find_continent_files(continent_shp_dir)[["Antarctica"]]
  ant_vectors <- lapply(ant_files,function(f) terra::project(terra::makeValid(terra::vect(f)),crs(current)))
  antarctica <- Reduce(function(a,b) rbind(a,b), lapply(ant_vectors,function(z) { z$region_id <- 1L; z["region_id"] }))
  antarctica <- terra::aggregate(antarctica,dissolve = TRUE)

  # Species-level change rasters
  species_files <- setNames(lapply(ssps,function(ssp) {
    files <- list.files(file.path(species_dir,paste0(ssp,"_2081-2100")),"\\.tif(f)?$",
                        full.names = TRUE,recursive = TRUE,ignore.case = TRUE)
    setNames(vapply(species_order,function(sp) {
      hit <- files[grepl(key(sp),key(tools::file_path_sans_ext(basename(files))),fixed = TRUE)]
      stopifnot(length(hit) == 1L)
      hit
    },character(1)),species_order)
  }),ssps)

  # Area by richness-change class
  species_area <- function(path,ssp,sp) {
    r <- terra::rast(path)
    stopifnot(nlyr(r) == 1L,is.lonlat(r),all(abs(res(r)-.05) < 1e-7))
    if (xmin(r) >= 0 && xmax(r) > 180) r <- terra::rotate(r)
    a <- numeric(length(class_codes))
    if (ymin(r) < -60 && ymax(r) > -90) {
      r <- terra::crop(r,ant_extent,snap = "out")
      v <- terra::project(antarctica,crs(r))
      r <- terra::mask(r,v,touches = FALSE)
      r <- terra::ifel(terra::init(r,"y") < -60,r,NA)
      if (terra::global(!is.na(r),"sum",na.rm = TRUE)[1,1] > 0) {
        codes <- terra::clamp(round(r),lower = -6,upper = 6,values = TRUE)
        names(codes) <- "Code"
        area <- terra::cellSize(r,unit = "km",mask = FALSE)
        names(area) <- "Area_km2"
        tab <- terra::zonal(area,codes,fun = "sum",na.rm = TRUE)
        a[match(tab[[1]],class_codes)] <- tab[[2]]
      }
    }
    data.frame(Scenario = scenarios[[ssp]],Species = sp,Code = class_codes,
               Class = class_levels,Area_km2 = a,Area_1e4_km2 = a/1e4)
  }
  area_stats <- do.call(rbind,lapply(ssps,function(ssp) {
    do.call(rbind,lapply(species_order,function(sp) species_area(species_files[[ssp]][[sp]],ssp,sp)))
  }))
  write.csv(area_stats,file.path(output_dir,"Non_penguin_host_species_richness_change_within_Antarctic_penguin_ranges.csv"),row.names = FALSE)

  # Diverging stacked bars
  summary_stats <- do.call(rbind,lapply(split(area_stats,interaction(area_stats$Scenario,area_stats$Species)),function(d) {
    data.frame(Scenario = d$Scenario[1],Species = d$Species[1],
               Decrease_km2 = sum(d$Area_km2[d$Code<0]),No_change_km2 = sum(d$Area_km2[d$Code==0]),
               Increase_km2 = sum(d$Area_km2[d$Code>0]))
  }))
  plot_df <- area_stats[area_stats$Code != 0 & area_stats$Area_km2 > 0, ]
  plot_df <- plot_df[order(plot_df$Scenario,plot_df$Species,abs(plot_df$Code)), ]
  groups <- interaction(plot_df$Scenario,plot_df$Species,sign(plot_df$Code),drop = TRUE)
  cum <- ave(plot_df$Area_1e4_km2,groups,FUN = cumsum)
  prev <- cum-plot_df$Area_1e4_km2
  plot_df$xmin <- ifelse(plot_df$Code<0,-cum,prev)
  plot_df$xmax <- ifelse(plot_df$Code<0,-prev,cum)
  plot_df$Scenario <- factor(plot_df$Scenario,levels = scenario_order)
  plot_df$Class <- factor(plot_df$Class,levels = class_levels)
  plot_df$y_center <- match(plot_df$Species,rev(species_order))
  plot_df$ymin <- plot_df$y_center-.35
  plot_df$ymax <- plot_df$y_center+.35

  positive_max <- max(summary_stats$Increase_km2)/1e4
  negative_max <- max(summary_stats$Decrease_km2)/1e4
  negative_limit <- max(negative_max*1.4,positive_max*.06,.001)
  positive_limit <- max(positive_max*1.08,negative_max*.06,.001)
  x_breaks <- sort(unique(c(0,pretty(c(-negative_limit,0),n = 3),pretty(c(0,positive_limit),n = 4))))
  x_breaks <- x_breaks[x_breaks >= -negative_limit & x_breaks <= positive_limit]
  axis_accuracy <- if (max(negative_limit,positive_limit) >= 10) 1 else if (max(negative_limit,positive_limit) >= 1) .1 else if (max(negative_limit,positive_limit) >= .1) .01 else .001
  italic_species <- function(x) parse(text = paste0("italic(",gsub(" ","~",x,fixed = TRUE),")"))

  facet_data <- data.frame(Scenario = factor(scenario_order,levels = scenario_order))
  p_species <- ggplot() +
    geom_blank(data = facet_data,aes(x = 0,y = 1)) +
    geom_rect(data = plot_df,aes(xmin = xmin,xmax = xmax,ymin = ymin,ymax = ymax,fill = Class),colour = NA) +
    geom_vline(xintercept = 0,colour = "black",linewidth = .4) +
    facet_grid(.~Scenario,drop = FALSE) +
    scale_fill_manual(values = color_levels,limits = class_levels,drop = FALSE,guide = "none") +
    scale_x_continuous(breaks = x_breaks,labels = function(x) scales::label_number(accuracy = axis_accuracy,big.mark = ",")(abs(x)),expand = c(0,0)) +
    scale_y_continuous(breaks = seq_along(species_order),labels = italic_species(rev(species_order)),expand = expansion(add = .5)) +
    coord_cartesian(xlim = c(-negative_limit,positive_limit),ylim = c(.4,length(species_order)+.6),expand = FALSE,clip = "off") +
    labs(x = expression("Area ("*"×"*10^4*" km"^2*")"),y = NULL) + theme_bw() +
    theme(legend.position = "none",strip.background = element_rect(fill = "grey96",colour = "black",linewidth = .3),
          strip.text = element_text(size = 13,face = "bold",colour = "black"),
          axis.text.y = element_text(size = 12,colour = "black",hjust = 1),axis.text.x = element_text(size = 11,colour = "black"),
          axis.title.x = element_text(size = 14,colour = "black",margin = margin(t = 9)),
          panel.grid.major.x = element_line(colour = "grey88",linewidth = .35),panel.grid.major.y = element_blank(),
          panel.grid.minor = element_blank(),panel.border = element_rect(colour = "black",fill = NA,linewidth = .3),
          axis.line = element_blank(),axis.ticks = element_line(colour = "black",linewidth = .35),
          axis.ticks.length = unit(.15,"cm"),panel.spacing.x = unit(.7,"cm"),plot.margin = margin(10,14,10,10))
  ggsave(file.path(output_dir,"Fig4_non_penguin_host_species_richness_change.png"),p_species,width = 18,height = 6.8,dpi = 600,bg = "white")
})

######(5) Identification of priority penguin species for H5N1 surveillance##########

local({
  output_dir <- file.path(root, "Fig5")
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  season <- "Warm Season"
  dispersal <- "no dispersal"
  period <- "2081-2100"
  expected_penguins <- 18L
  expected_non_penguin_hosts <- 198L

  input_dirs <- list(current = list(
    penguin = file.path(root, "Host_Penguin_IUCN_clipped", "Current_penguin_final", season),
    non_penguin_host = file.path(root, "Host_Penguin_IUCN_clipped", "Current_host_final", season)
  ))
  for (ssp in names(scenarios)) {
    input_dirs[[ssp]] <- list(
      penguin = file.path(root, "Penguin_future", dispersal, season, paste0(ssp, "_", period)),
      non_penguin_host = file.path(root, "Host_future", dispersal, season, paste0(ssp, "_", period))
    )
  }

  # Species distribution files
  find_tifs <- function(path) {
    f <- list.files(path, "\\.tif(f)?$", full.names = TRUE, ignore.case = TRUE)
    names(f) <- tools::file_path_sans_ext(basename(f))
    stopifnot(length(f) > 0L, !anyDuplicated(names(f)))
    f[order(names(f))]
  }
  input_files <- lapply(input_dirs, function(d) lapply(d, find_tifs))
  ref <- terra::rast(unname(input_files$current$penguin[1]))
  stopifnot(is.lonlat(ref), all(abs(res(ref) - .05) < 1e-8))
  for (d in input_files) {
    stopifnot(length(d$penguin) == expected_penguins, length(d$non_penguin_host) == expected_non_penguin_hosts,
              setequal(names(d$penguin), names(input_files$current$penguin)),
              setequal(names(d$non_penguin_host), names(input_files$current$non_penguin_host)))
    for (f in c(d$penguin, d$non_penguin_host)) {
      r <- terra::rast(f)
      stopifnot(nlyr(r) == 1L, same.crs(r, ref),
                all(abs(res(r) - res(ref)) < 1e-8),
                all(abs(origin(r) - origin(ref)) < 1e-8))
    }
  }

  # Alignment on the original 0.05-degree grid
  make_template <- function(files) {
    rr <- lapply(unname(files), terra::rast)
    e <- terra::ext(min(vapply(rr, xmin, numeric(1))), max(vapply(rr, xmax, numeric(1))),
                    min(vapply(rr, ymin, numeric(1))), max(vapply(rr, ymax, numeric(1))))
    terra::extend(terra::rast(rr[[1]]), e, snap = "out")
  }

  align_to_template <- function(r, template) {
    if (xmax(r) <= xmin(template) || xmin(r) >= xmax(template) ||
        ymax(r) <= ymin(template) || ymin(r) >= ymax(template)) return(NULL)
    if (compareGeom(r, template, stopOnError = FALSE)) return(r)
    r <- terra::crop(r, terra::ext(template), snap = "near")
    r <- terra::extend(r, terra::ext(template), snap = "near")
    r <- terra::crop(r, terra::ext(template), snap = "near")
    stopifnot(compareGeom(r, template, stopOnError = FALSE))
    r
  }

  # Encode penguin species combinations
  make_penguin_codes <- function(files) {
    template <- make_template(files)
    bits <- as.integer(2^(seq_along(files) - 1L))
    code <- NULL
    for (j in seq_along(files)) {
      r <- align_to_template(terra::rast(unname(files[j])), template)
      presence_bit <- terra::ifel(is.na(r), 0, terra::ifel(r == 1, bits[j], 0))
      code <- if (is.null(code)) presence_bit else code + presence_bit
    }
    code <- terra::ifel(code > 0, code, NA)
    max_code <- terra::global(code, "max", na.rm = TRUE)[1, 1]
    stopifnot(is.finite(max_code), max_code > 0)
    code <- terra::trim(code)
    names(code) <- "Penguin_combination"
    list(code = code, bits = bits, species = names(files))
  }

  # Area-weighted spatial overlap
  zonal_area <- function(area, zones) {
    z <- terra::zonal(area, zones, fun = "sum", na.rm = TRUE)
    if (is.null(z) || nrow(z) == 0L)
      return(data.frame(Code = integer(0), Area = numeric(0)))
    code <- as.integer(z[[1]])
    value <- as.numeric(z[[2]])
    keep <- is.finite(code) & code > 0 & is.finite(value) & value > 0
    data.frame(Code = code[keep], Area = value[keep])
  }

  memberships <- function(codes, bits) {
    matrix(vapply(bits, function(b) bitwAnd(as.integer(codes), b) != 0L,
                  logical(length(codes))), nrow = length(codes), ncol = length(bits))
  }

  # Area-adjusted non-penguin host species richness and species-level mean exposure risk
  compute_metrics <- function(ssp, penguin_files, non_penguin_host_files) {
    info <- make_penguin_codes(penguin_files)
    code <- info$code
    bits <- info$bits
    species <- info$species
    n <- length(species)
    area <- terra::cellSize(code, unit = "km", mask = TRUE)
    names(area) <- "Cell_area_km2"

    # Penguin distribution area (km2)
    z <- zonal_area(area, code)
    A <- as.numeric(crossprod(memberships(z$Code, bits), z$Area))
    H <- integer(n)
    total_O <- numeric(n)

    # Distinct overlapping non-penguin hosts and cumulative overlap area (km2)
    for (f in non_penguin_host_files) {
      non_penguin_host_r <- align_to_template(terra::rast(f), code)
      if (is.null(non_penguin_host_r)) next
      overlap_zone <- terra::ifel(non_penguin_host_r == 1, code, NA)
      z <- zonal_area(area, overlap_zone)
      if (nrow(z) == 0L) next
      O_i <- as.numeric(crossprod(memberships(z$Code, bits), z$Area))
      H <- H + as.integer(O_i > 0)
      total_O <- total_O + O_i
    }

    # Exposure metrics: H / ln(A) and sum(O_i) / A
    AHSR <- rep(NA_real_, n)
    SMER <- rep(NA_real_, n)
    AHSR[A > 1] <- H[A > 1] / log(A[A > 1])
    SMER[A > 0] <- total_O[A > 0] / A[A > 0]
    stopifnot(all(A >= 0), all(H >= 0 & H <= expected_non_penguin_hosts), all(total_O >= 0),
              all(SMER >= 0 & SMER <= H + 1e-6, na.rm = TRUE))

    data.frame(season = season,
               time = if (ssp == "current") "Current" else period,
               dispersal_scenario = if (ssp == "current") "Current" else dispersal,
               climate_scenario = if (ssp == "current") "Current" else ssp,
               penguin_species = gsub("_", " ", species, fixed = TRUE),
               `area_adjusted_non-penguin_host_species_richness` = AHSR,
               species_level_mean_exposure_risk = SMER,
               stringsAsFactors = FALSE, check.names = FALSE)
  }

  results <- do.call(rbind, lapply(names(input_files), function(ssp) {
    compute_metrics(ssp, input_files[[ssp]]$penguin, input_files[[ssp]]$non_penguin_host)
  }))
  rownames(results) <- NULL
  stopifnot(nrow(results) == 72L, ncol(results) == 7L)
  metrics_csv <- file.path(output_dir, "Penguin_species_exposure_metrics.csv")
  write.csv(results, metrics_csv, row.names = FALSE, fileEncoding = "UTF-8", na = "")

  ###### Fig. 5a-d ######

  # Plot data
  climate_levels <- unname(scenarios)
  warm_df <- results %>%
    transmute(Period = time, Dispersal = dispersal_scenario,
              Climate = dplyr::recode(climate_scenario, !!!as.list(scenarios)),
              Penguin_species = str_squish(penguin_species),
              AHSR = `area_adjusted_non-penguin_host_species_richness`,
              SMER = species_level_mean_exposure_risk)
  stopifnot(all(is.finite(warm_df$AHSR)), all(is.finite(warm_df$SMER)),
            !anyDuplicated(warm_df[c("Climate", "Penguin_species")]))

  axis_padding <- 0.08
  panel_aspect_ratio <- 0.85
  threshold_probability <- 0.50

  small_plot_margin <- margin(t = 6, r = 8, b = 6, l = 8)

  quadrant_heading_text <- "High-exposure quadrant"
  quadrant_heading_size_mm <- 4.4
  quadrant_heading_x_norm <- 0.98
  quadrant_heading_y_norm <- 0.97

  # Species information and H5N1 records
  iucn_df <- data.frame(
    Penguin_species = c(
      "Aptenodytes forsteri",
      "Aptenodytes patagonicus",
      "Pygoscelis adeliae",
      "Pygoscelis papua",
      "Pygoscelis antarcticus",
      "Eudyptes chrysocome",
      "Eudyptes chrysolophus",
      "Eudyptes pachyrhynchus",
      "Eudyptes robustus",
      "Eudyptes schlegeli",
      "Eudyptes sclateri",
      "Eudyptula minor",
      "Megadyptes antipodes",
      "Spheniscus demersus",
      "Spheniscus humboldti",
      "Spheniscus magellanicus",
      "Spheniscus mendiculus",
      "Eudyptes moseleyi"
    ),
    IUCN = c(
      "EN", "LC", "LC", "LC", "LC",
      "VU", "VU", "VU", "VU",
      "NT", "EN", "LC",
      "EN", "CR", "VU", "LC",
      "EN", "EN"
    ),
    stringsAsFactors = FALSE
  )

  confirmed_h5n1_species <- c(
    "Aptenodytes patagonicus",
    "Pygoscelis adeliae",
    "Pygoscelis papua",
    "Eudyptes chrysocome",
    "Spheniscus demersus",
    "Spheniscus humboldti",
    "Spheniscus magellanicus",
    "Eudyptula minor"
  )

  mortality_df <- data.frame(
    Penguin_species = c(
      "Aptenodytes patagonicus",
      "Pygoscelis adeliae",
      "Pygoscelis papua",
      "Eudyptes chrysocome",
      "Spheniscus demersus",
      "Spheniscus humboldti",
      "Spheniscus magellanicus",
      "Eudyptula minor"
    ),
    H5N1_deaths_reference_count = c(
      150,
      25,
      2300,
      5,
      310,
      2712,
      1,
      1
    ),
    stringsAsFactors = FALSE
  )

  # Exposure quadrants and point aesthetics
  prepare_data <- function(df, x_threshold, y_threshold) {
    df %>%
      left_join(iucn_df, by = "Penguin_species") %>%
      left_join(mortality_df, by = "Penguin_species") %>%
      mutate(
        IUCN = factor(IUCN, levels = c("CR", "EN", "VU", "NT", "LC")),
        H5N1_status = if_else(
          Penguin_species %in% confirmed_h5n1_species,
          "Confirmed H5N1 infection",
          "No evidence available"
        ),
        H5N1_status = factor(
          H5N1_status,
          levels = c("Confirmed H5N1 infection", "No evidence available")
        ),
        Death_class = case_when(
          is.na(H5N1_deaths_reference_count) ~ "No evidence available",
          H5N1_deaths_reference_count <= 9 ~ "1–9",
          H5N1_deaths_reference_count <= 99 ~ "10–99",
          H5N1_deaths_reference_count <= 999 ~ "100–999",
          TRUE ~ "≥1,000"
        ),
        Death_class = factor(
          Death_class,
          levels = c(
            "No evidence available",
            "1–9",
            "10–99",
            "100–999",
            "≥1,000"
          )
        ),
        Exposure_quadrant = if_else(
          AHSR >= x_threshold & SMER >= y_threshold,
          "High-exposure quadrant",
          "Other"
        ),
        Symbol_size_mm = unname(mortality_sizes[as.character(Death_class)]) *
          if_else(H5N1_status == "Confirmed H5N1 infection",
                  triangle_size_factor, 1.0),
        Point_outline = if_else(
          Exposure_quadrant == "High-exposure quadrant",
          "#A32621", "#343434"
        )
      )
  }

  make_axis_config <- function(df, padding = axis_padding) {
    x_max <- max(df$AHSR, na.rm = TRUE)
    y_max <- max(df$SMER, na.rm = TRUE)

    x_step <- if (x_max <= 8) 1 else if (x_max <= 20) 2 else 5
    y_upper <- 45
    y_step <- 10
    if (y_max > y_upper) {
      warning(sprintf("SMER maximum %.2f exceeds the fixed y-axis limit %.0f; values above it will be clipped.",
                      y_max, y_upper), call. = FALSE)
    }
    x_upper <- ceiling(x_max * (1 + padding) / x_step) * x_step

    list(
      x_limits = c(0, x_upper),
      y_limits = c(0, y_upper),
      x_breaks = seq(0, x_upper, by = x_step),
      y_breaks = seq(0, y_upper, by = y_step)
    )
  }

  iucn_colors <- c(
    "CR" = "#A50026",
    "EN" = "#F03B20",
    "VU" = "#FD8D3C",
    "NT" = "#F6D66E",
    "LC" = "#6BAED6"
  )

  h5n1_shapes <- c(
    "Confirmed H5N1 infection" = 24,
    "No evidence available" = 21
  )

  mortality_sizes <- c(
    "No evidence available" = 3.7,
    "1–9" = 4.3,
    "10–99" = 5.0,
    "100–999" = 5.9,
    "≥1,000" = 6.8
  )
  triangle_size_factor <- 0.83

  # Quadrant scatter plots
  make_scatter_panel <- function(plot_df, x_threshold, y_threshold, axis_cfg) {
    quadrant_label_x <- axis_cfg$x_limits[1] +
      quadrant_heading_x_norm * diff(axis_cfg$x_limits)
    quadrant_label_y <- axis_cfg$y_limits[1] +
      quadrant_heading_y_norm * diff(axis_cfg$y_limits)

    ggplot(plot_df, aes(x = AHSR, y = SMER)) +
      annotate(
        "rect",
        xmin = x_threshold,
        xmax = axis_cfg$x_limits[2],
        ymin = y_threshold,
        ymax = axis_cfg$y_limits[2],
        fill = "#F6CACA",
        alpha = 0.28
      ) +
      geom_vline(
        xintercept = x_threshold,
        color = "#C03A2B",
        linewidth = 0.55,
        linetype = "22"
      ) +
      geom_hline(
        yintercept = y_threshold,
        color = "#C03A2B",
        linewidth = 0.55,
        linetype = "22"
      ) +
      geom_point(
        aes(fill = IUCN, shape = H5N1_status,
            size = Symbol_size_mm, color = Point_outline),
        stroke = 0.85,
        alpha = 0.97,
        show.legend = FALSE
      ) +
      annotate(
        "text",
        x = quadrant_label_x,
        y = quadrant_label_y,
        label = quadrant_heading_text,
        hjust = 1,
        vjust = 1,
        size = quadrant_heading_size_mm,
        fontface = "bold",
        color = "#A32621"
      ) +
      scale_color_identity(guide = "none") +
      scale_fill_manual(values = iucn_colors, guide = "none") +
      scale_shape_manual(values = h5n1_shapes, guide = "none") +
      scale_size_identity(guide = "none") +
      scale_x_continuous(
        name = "Area-adjusted non-penguin host species richness",
        breaks = axis_cfg$x_breaks,
        labels = label_number(accuracy = 1, trim = TRUE),
        expand = expansion(mult = c(0, 0))
      ) +
      scale_y_continuous(
        name = "Species-level mean exposure risk",
        breaks = axis_cfg$y_breaks,
        labels = label_number(accuracy = 1, trim = TRUE),
        expand = expansion(mult = c(0, 0))
      ) +
      coord_cartesian(
        xlim = axis_cfg$x_limits,
        ylim = axis_cfg$y_limits,
        expand = FALSE,
        clip = "off"
      ) +
      theme_classic(base_size = 12) +
      theme(
        aspect.ratio = panel_aspect_ratio,
        plot.title = element_blank(),
        axis.title.x = element_text(size = 12, face = "bold", margin = margin(t = 2, b = 0)),
        axis.title.y = element_text(size = 12, face = "bold", margin = margin(r = 3)),
        axis.text = element_text(size = 11, color = "black"),
        axis.ticks = element_line(color = "black", linewidth = 0.45),
        axis.line = element_blank(),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.75),
        plot.margin = small_plot_margin
      )
  }

  current_df <- warm_df %>% dplyr::filter(Period == "Current")
  future_df <- warm_df %>% dplyr::filter(Period == "2081-2100", Dispersal == "no dispersal", Climate %in% climate_levels)
  stopifnot(nrow(current_df) == expected_penguins,
            all(table(factor(future_df$Climate, levels = climate_levels)) == expected_penguins),
            setequal(current_df$Penguin_species, iucn_df$Penguin_species))
  x_threshold <- as.numeric(quantile(current_df$AHSR, threshold_probability, na.rm = TRUE))
  y_threshold <- as.numeric(quantile(current_df$SMER, threshold_probability, na.rm = TRUE))
  axis_cfg <- make_axis_config(bind_rows(current_df, future_df))

  period_dfs <- c(list(Current = current_df),
                  setNames(lapply(climate_levels, function(z) dplyr::filter(future_df, Climate == z)), climate_levels))
  plots <- lapply(period_dfs, function(d) {
    make_scatter_panel(prepare_data(d, x_threshold, y_threshold),
                       x_threshold, y_threshold, axis_cfg)
  })
  for (p in plots) print(p)

  ###### Fig. 5e ######

  ssp_colors <- c("SSP1-2.6" = "#0072B2", "SSP2-4.5" = "#009E73", "SSP3-7.0" = "#C7253E")
  panel_gap <- 18

  # Future minus current exposure metrics
  baseline <- warm_df %>%
    dplyr::filter(Period == "Current") %>%
    transmute(Species = Penguin_species, AHSR_current = AHSR, SMER_current = SMER)

  delta <- warm_df %>%
    dplyr::filter(Period == "2081-2100", Dispersal == "no dispersal", Climate %in% climate_levels) %>%
    transmute(Species = Penguin_species, Climate, AHSR, SMER) %>%
    left_join(baseline, by = "Species") %>%
    mutate(Delta_SMER = SMER - SMER_current, Delta_AHSR = AHSR - AHSR_current)

  stopifnot(nrow(baseline) == expected_penguins, !anyDuplicated(baseline$Species),
            nrow(delta) == expected_penguins * length(climate_levels),
            all(table(delta$Species, delta$Climate) == 1L),
            all(is.finite(delta$Delta_SMER)), all(is.finite(delta$Delta_AHSR)))

  species_order <- delta %>%
    group_by(Species) %>%
    summarise(mean_delta = mean(Delta_SMER), .groups = "drop") %>%
    arrange(desc(mean_delta), Species) %>% pull(Species)

  delta <- delta %>% mutate(Species = factor(Species, levels = species_order),
                            Climate = factor(Climate, levels = climate_levels))

  base_theme <- theme_classic(base_size = 12) +
    theme(axis.title.x = element_blank(),
          axis.title.y = element_text(size = 12, face = "bold", colour = "black", margin = margin(r = 8)),
          axis.text.y = element_text(size = 11, colour = "black"),
          axis.text.x = element_text(size = 12, face = "italic", angle = 55, hjust = 1, vjust = 1, colour = "black"),
          axis.line = element_line(colour = "#444444", linewidth = .65),
          axis.ticks = element_line(colour = "#444444", linewidth = .55),
          panel.grid.major.y = element_line(colour = "#E8EBEF", linewidth = .55),
          panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
          legend.position = "none", plot.margin = margin(5, 5, 5, 5, unit = "pt"))

  p_smer <- ggplot(delta, aes(Species, Delta_SMER, fill = Climate)) +
    geom_col(position = position_dodge(width = .8), width = .8) +
    geom_hline(yintercept = 0, colour = "#444444", linewidth = .8) +
    scale_fill_manual(values = ssp_colors, drop = FALSE) +
    scale_y_continuous(breaks = function(x) seq(floor(x[1]/5)*5, ceiling(x[2]/5)*5, by = 5),
                       expand = expansion(mult = c(.06, .08))) +
    labs(y = "Δ Species-level mean exposure risk") + base_theme +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          plot.margin = margin(5, 5, panel_gap, 5, unit = "pt"))

  p_ahsr <- ggplot(delta, aes(Species, Delta_AHSR, fill = Climate)) +
    geom_col(position = position_dodge(width = .8), width = .8) +
    geom_hline(yintercept = 0, colour = "#444444", linewidth = .8) +
    scale_fill_manual(values = ssp_colors, drop = FALSE) +
    scale_y_continuous(breaks = function(x) seq(floor(x[1]/.5)*.5, ceiling(x[2]/.5)*.5, by = .5),
                       labels = scales::label_number(accuracy = .1),
                       expand = expansion(mult = c(.04, .08))) +
    labs(y = "Δ Area-adjusted non-penguin host species richness") + base_theme +
    theme(plot.margin = margin(panel_gap, 5, 5, 5, unit = "pt"))

  p_e <- (p_smer / p_ahsr) + plot_layout(heights = c(1, 1))
  print(p_e)
})
