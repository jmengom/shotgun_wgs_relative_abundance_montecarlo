library(Rsamtools)
library(GenomicRanges)
library(IRanges)
library(parallel)


#' Extraer longitudes de lecturas para un contig específico
#' El tamaño del contig se obtiene automáticamente del header del BAM
extraer_longitudes_contig <- function(bam_file, contig) {
  if (!file.exists(bam_file)) stop("Archivo BAM no encontrado: ", bam_file)
  if (!file.exists(paste0(bam_file, ".bai"))) stop("Archivo BAM no indexado: ", bam_file)
  
  # Obtener tamaños de los contigs desde el header del BAM
  header <- scanBamHeader(bam_file)
  contig_lengths <- header[[1]]$targets
  
  # Verificar que el contig existe en la referencia
  if (!contig %in% names(contig_lengths)) {
    stop("Contig '", contig, "' no encontrado en el BAM. Contigs disponibles: ", 
         paste(head(names(contig_lengths), 20), collapse = ", "), "...")
  }
  
  chr_size <- contig_lengths[contig]
  
  # Definir la región cubriendo todo el contig
  region <- GRanges(seqnames = contig, 
                    ranges = IRanges(start = 1, end = unname(chr_size)))
  
  params <- ScanBamParam(what = c("qname", "qwidth", "mapq"),
                         flag = scanBamFlag(isUnmappedQuery = FALSE),
                         which = region)
  
  result <- scanBam(bam_file, param = params)[[1]]
  longitudes <- result$qwidth
  
  if (length(longitudes) == 0) {
    warning("No se encontraron lecturas en ", contig)
    return(numeric(0))
  }
  
  return(longitudes)
}

#' Extraer longitudes de lecturas cromosómicas (todos los cromosomas autosómicos + X)
extraer_longitudes_cromosomicas <- function(bam_file) {
  header <- scanBamHeader(bam_file)
  contig_lengths <- header[[1]]$targets
  
  # Identificar cromosomas nucleares (chr1-chr22, chrX)
  # Ajustar según la nomenclatura de tu referencia (T2T usa "chr1", hg38 también)
  patrones_cromosomas <- paste0("^chr(", 
                                paste(c(1:22, "X"), collapse = "|"), 
                                ")$")
  cromosomas <- grep(patrones_cromosomas, names(contig_lengths), value = TRUE)
  
  if (length(cromosomas) == 0) {
    # Intentar sin prefijo "chr"
    patrones_cromosomas <- paste0("^(", paste(c(1:22, "X"), collapse = "|"), ")$")
    cromosomas <- grep(patrones_cromosomas, names(contig_lengths), value = TRUE)
  }
  
  if (length(cromosomas) == 0) {
    stop("No se encontraron cromosomas nucleares en el BAM")
  }
  
  cat("Extrayendo longitudes de", length(cromosomas), "cromosomas nucleares...\n")
  
  todas_longitudes <- c()
  for (crom in cromosomas) {
    longitudes <- extraer_longitudes_contig(bam_file, crom)
    todas_longitudes <- c(todas_longitudes, longitudes)
  }
  
  ## # Para no saturar memoria, muestrear si hay demasiadas lecturas
  ## if (length(todas_longitudes) > 100000) {
  ##   set.seed(123)
  ##   todas_longitudes <- sample(todas_longitudes, 100000)
  ##   cat("  (Muestreadas 100,000 lecturas para eficiencia)\n")
  ## }
  
  return(todas_longitudes)
}


#' Montecarlo Paramétrica log-normal con corrección por longitud cromosómica (PARALELIZADO)
#'
#' @param longitudes_target vector numérico con longitudes de lecturas del target (mtDNA o HPV)
#' @param genome_size_target tamaño del genoma target en pb
#' @param longitudes_crom vector numérico con longitudes de lecturas cromosómicas
#' @param genome_size_crom tamaño del genoma cromosómico diploide en pb
#' @param n_montecarlo_parametrica número de iteraciones montecarlo_parametrica
#' @param seed semilla para reproducibilidad
#' @param n_cores número de núcleos a usar (por defecto: todos los disponibles)
#'
#' @return vector numérico con n_montecarlo_parametrica estimaciones de copias/célula
montecarlo_parametrica_lognormal_corregido <- function(longitudes_target, genome_size_target,
                                          longitudes_crom, genome_size_crom, 
                                          n_montecarlo_parametrica = 100000, seed = 123,
                                          n_cores = parallel::detectCores()) {
  n_target <- length(longitudes_target)
  n_crom <- length(longitudes_crom)
  
  if (n_target < 2) {
    warning("Se necesitan al menos 2 lecturas del target para montecarlo_parametrica")
    return(rep(NA, n_montecarlo_parametrica))
  }
  if (n_crom < 2) {
    warning("Se necesitan al menos 2 lecturas cromosómicas para montecarlo_parametrica")
    return(rep(NA, n_montecarlo_parametrica))
  }
  
  # Ajustar distribución log-normal
  log_target <- log(longitudes_target)
  mu_target <- mean(log_target)
  sigma_target <- sd(log_target)
  
  log_crom <- log(longitudes_crom)
  mu_crom <- mean(log_crom)
  sigma_crom <- sd(log_crom)
  
  # Límites de truncamiento
  q_limits_target <- quantile(longitudes_target, c(0.001, 0.999))
  q_limits_crom <- quantile(longitudes_crom, c(0.001, 0.999))
  
  cat(sprintf("  Ejecutando %d iteraciones en %d núcleos...\n", n_montecarlo_parametrica, n_cores))
  
  # Crear cluster
  cl <- parallel::makeCluster(n_cores)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  ## Exportar todas las variables necesarias a los workers
  parallel::clusterExport(cl, c("n_target", "mu_target", "sigma_target", 
                                "q_limits_target", "n_crom", "mu_crom", 
                                "sigma_crom", "q_limits_crom",
                                "genome_size_target", "genome_size_crom"),
                          envir = environment())
  # Fijar semilla para reproducibilidad
  parallel::clusterSetRNGStream(cl, seed)
  
  # Ejecutar en paralelo
  copias_sim <- parallel::parSapply(cl, 1:n_montecarlo_parametrica, function(i) {
    long_target_sim <- rlnorm(n_target, meanlog = mu_target, sdlog = sigma_target)
    long_target_sim <- pmax(q_limits_target[1], pmin(q_limits_target[2], long_target_sim))
    
    long_crom_sim <- rlnorm(n_crom, meanlog = mu_crom, sdlog = sigma_crom)
    long_crom_sim <- pmax(q_limits_crom[1], pmin(q_limits_crom[2], long_crom_sim))
    
    depth_target_sim <- sum(long_target_sim) / genome_size_target
    depth_crom_sim <- sum(long_crom_sim) / genome_size_crom
    
    (depth_target_sim / depth_crom_sim) * 2
  })
  
  return(copias_sim)
}

## ============================================================
# CONTINUACIÓN: DIAGNÓSTICO COMPLETO DE DIFERENCIAS DE LONGITUDES
# ============================================================

# Test estadístico para diferencias de longitudes entre genomas
cat("\n--- TESTS ESTADÍSTICOS DE DIFERENCIAS DE LONGITUD ---\n\n")

# Función para comparar dos distribuciones de longitudes
comparar_longitudes <- function(long_a, long_b, nombre_a, nombre_b, muestra) {
  if (length(long_a) < 2 || length(long_b) < 2) {
    stop(sprintf("  %s vs %s (%s): Datos insuficientes\n", nombre_a, nombre_b, muestra))
  }
  
  # Test de Kolmogorov-Smirnov
  ks_test <- suppressWarnings(ks.test(long_a, long_b))
  
  # Test de Wilcoxon (Mann-Whitney)
  wilcox_test <- suppressWarnings(wilcox.test(long_a, long_b))
  
  # Diferencia relativa de medias
  dif_rel <- (mean(long_a) - mean(long_b)) / mean(long_b) * 100
  
  message(sprintf("  %s vs %s (%s):\n", nombre_a, nombre_b, muestra))
  message(sprintf("    Diferencia relativa de medias: %+.1f%%\n", dif_rel))
  message(sprintf("    KS test: D = %.3f, p = %s\n", 
              ks_test$statistic, format(ks_test$p.value, digits = 3)))
  message(sprintf("    Wilcoxon test: W = %.0f, p = %s\n", 
              wilcox_test$statistic, format(wilcox_test$p.value, digits = 3)))
  
  if (ks_test$p.value < 0.05) {
    message("Las distribuciones son significativamente diferentes (KS p < 0.05)\n")
  } else {
    message("Las distribuciones no son significativamente diferentes (KS p ≥ 0.05)\n")
  }
  
  return(list(dif_rel = dif_rel, ks_p = ks_test$p.value, wilcox_p = wilcox_test$p.value))
}




#' Calcular intervalos de confianza montecarlo_parametrica
calcular_ic <- function(x, alpha = 0.05) {
  x_validos <- x[is.finite(x) & !is.na(x)]
  if (length(x_validos) < 100) return(c(NA, NA))
  quantile(x_validos, probs = c(alpha/2, 1 - alpha/2))
}

#' Calcular probabilidad empírica de que el efecto supere un umbral
prob_umbral <- function(boot_dist, umbral) {
  mean(boot_dist > umbral, na.rm = TRUE)
}

# Archivos BAM
bam_antes <- "/media/bio/home2/u1/toma_1_haploanalysis/unfiltered_vs_t2t+hpv.sorted.bam"
bam_durante <- "/media/bio/home2/u1/toma_2_haploanalysis/unfiltered_vs_t2t+hpv.sorted.bam"
# ============================================================
# CÁLCULOS CORREGIDOS: MONTECARLO_PARAMETRICA LOG-NORMAL CON
# MODELADO COMPLETO DE LONGITUDES CROMOSÓMICAS
# ============================================================

cat(paste(rep("=", 70), collapse = ""), "\n")
cat("ANÁLISIS COMPLETO CON CORRECCIÓN POR LONGITUD DE LECTURAS\n")
cat("Montecarlo_Parametrica log-normal para los tres genomas: nuclear, mitocondrial y viral\n")
cat(paste(rep("=", 70), collapse = ""), "\n\n")

# ============================================================
# 1. EXTRACCIÓN DE LONGITUDES DE LECTURAS DE LOS TRES GENOMAS
# ============================================================

cat("1. EXTRACCIÓN DE LONGITUDES DE LECTURAS\n")
cat("   (mtDNA, HPV56 y cromosomas nucleares desde archivos BAM)\n\n")

# mtDNA
long_mtdna_1 <- extraer_longitudes_contig(bam_antes, "chrM")
long_mtdna_2 <- extraer_longitudes_contig(bam_durante, "chrM")

cat(sprintf("  mtDNA - Antes:   %d lecturas, media %.0f pb, mediana %.0f pb\n",
            length(long_mtdna_1), mean(long_mtdna_1), median(long_mtdna_1)))
cat(sprintf("  mtDNA - Durante: %d lecturas, media %.0f pb, mediana %.0f pb\n\n",
            length(long_mtdna_2), mean(long_mtdna_2), median(long_mtdna_2)))

# HPV56
long_hpv_1 <- extraer_longitudes_contig(bam_antes, "HPV56REF|lcl|Human")
long_hpv_2 <- extraer_longitudes_contig(bam_durante, "HPV56REF|lcl|Human")

cat(sprintf("  HPV56 - Antes:   %d lecturas, media %.0f pb, mediana %.0f pb",
            length(long_hpv_1), 
            if(length(long_hpv_1)>0) mean(long_hpv_1) else NA,
            if(length(long_hpv_1)>0) median(long_hpv_1) else NA))

cat("\n")
cat(sprintf("  HPV56 - Durante: %d lecturas, media %.0f pb, mediana %.0f pb\n\n",
            length(long_hpv_2), mean(long_hpv_2), median(long_hpv_2)))

# Cromosomas nucleares
long_crom_1 <- extraer_longitudes_cromosomicas(bam_antes)
long_crom_2 <- extraer_longitudes_cromosomicas(bam_durante)

cat(sprintf("  Nuclear - Antes:   %d lecturas, media %.0f pb, mediana %.0f pb\n",
            length(long_crom_1), mean(long_crom_1), median(long_crom_1)))
cat(sprintf("  Nuclear - Durante: %d lecturas, media %.0f pb, mediana %.0f pb\n\n",
            length(long_crom_2), mean(long_crom_2), median(long_crom_2)))


# Tamaños de genomas desde headers BAM
header <- scanBamHeader(bam_antes)
contig_lengths <- header[[1]]$targets

MITO_SIZE <- unname(contig_lengths["chrM"])
HPV56_SIZE <- unname(contig_lengths["HPV56REF|lcl|Human"])

patrones_crom <- paste0("^chr(", paste(c(1:22, "X"), collapse = "|"), ")$")
cromosomas <- grep(patrones_crom, names(contig_lengths), value = TRUE)
GENOMA_HAPLOIDE <- sum(contig_lengths[cromosomas])
GENOMA_DIPLOIDE <- 2 * GENOMA_HAPLOIDE

cat(sprintf("  Tamaño mtDNA:  %d pb\n", MITO_SIZE))
cat(sprintf("  Tamaño HPV56:  %d pb\n", HPV56_SIZE))
cat(sprintf("  Genoma haploide: %.1f Gb\n", GENOMA_HAPLOIDE / 1e9))
cat(sprintf("  Genoma diploide: %.1f Gb\n\n", GENOMA_DIPLOIDE / 1e9))

# ============================================================
# 2. MONTECARLO PARAMÉTRICA. LOG-NORMAL PARA LOS TRES GENOMAS
# ============================================================
n_montecarlo_parametrica=10000
cat("2. Montecarlo paramétrica")
set.seed(123)

# --- mtDNA ---
cat("  Montecarlo_Parametrica mtDNA - Antes...\n")
boot_mtdna_1 <- montecarlo_parametrica_lognormal_corregido(
  longitudes_target = long_mtdna_1, genome_size_target = MITO_SIZE,
  longitudes_crom = long_crom_1, genome_size_crom = GENOMA_DIPLOIDE,
  n_montecarlo_parametrica = n_montecarlo_parametrica
)
cat("    Válidos:", sum(!is.na(boot_mtdna_1)), "\n")

cat("  Montecarlo_Parametrica mtDNA - Durante...\n")
boot_mtdna_2 <- montecarlo_parametrica_lognormal_corregido(
  longitudes_target = long_mtdna_2, genome_size_target = MITO_SIZE,
  longitudes_crom = long_crom_2, genome_size_crom = GENOMA_DIPLOIDE,
  n_montecarlo_parametrica = n_montecarlo_parametrica
)
cat("    Válidos:", sum(!is.na(boot_mtdna_2)), "\n\n")

# --- HPV56 ---
cat("  Montecarlo_Parametrica HPV56 - Antes...\n")
if (length(long_hpv_1) >= 2) {
  boot_hpv_1 <- montecarlo_parametrica_lognormal_corregido(
    longitudes_target = long_hpv_1, genome_size_target = HPV56_SIZE,
    longitudes_crom = long_crom_1, genome_size_crom = GENOMA_DIPLOIDE,
    n_montecarlo_parametrica = n_montecarlo_parametrica
  )
  cat("    Válidos:", sum(!is.na(boot_hpv_1)))
} else {
  boot_hpv_1 <- rep(NA, n_montecarlo_parametrica)
  cat("    Datos insuficientes\n")
}

cat("  Montecarlo_Parametrica HPV56 - Durante...\n")
if (length(long_hpv_2) >= 2) {
  boot_hpv_2 <- montecarlo_parametrica_lognormal_corregido(
    longitudes_target = long_hpv_2, genome_size_target = HPV56_SIZE,
    longitudes_crom = long_crom_2, genome_size_crom = GENOMA_DIPLOIDE,
    n_montecarlo_parametrica = n_montecarlo_parametrica
  )
  cat("    Válidos:", sum(!is.na(boot_hpv_2)), "\n\n")
} else {
  boot_hpv_2 <- rep(NA, n_montecarlo_parametrica)
  cat("    Datos insuficientes\n\n")
}

# ============================================================
# 3. ESTIMACIONES PUNTUALES E INTERVALOS DE CONFIANZA
# ============================================================

cat("3. ESTIMACIONES PUNTUALES E INTERVALOS DE CONFIANZA 95%\n")
cat("   (Todas las estimaciones corregidas por longitud de lectura)\n\n")

# Función para resumir una distribución montecarlo_parametrica
resumir_montecarlo_parametrica <- function(boot_dist, nombre, unidades = "") {
  x <- boot_dist[is.finite(boot_dist) & !is.na(boot_dist)]
  if (length(x) < 100) return(NULL)
  
  estimacion <- mean(x)
  ic <- quantile(x, c(0.025, 0.975))
  cv <- sd(x) / mean(x)
  
  cat(sprintf("  %-30s %10.2f [%10.2f, %10.2f] %s (CV: %.2f)\n",
              nombre, estimacion, ic[1], ic[2], unidades, cv))
  
  return(list(media = estimacion, ic = ic, cv = cv))
}

# mtDNA
cat("--- mtDNA (copias/célula diploide) ---\n")
res_mtdna_1 <- resumir_montecarlo_parametrica(boot_mtdna_1, "Antes")
res_mtdna_2 <- resumir_montecarlo_parametrica(boot_mtdna_2, "Durante")

# HPV56
cat("\n--- HPV56 (copias/célula diploide) ---\n")
res_hpv_1 <- resumir_montecarlo_parametrica(boot_hpv_1, "Antes")
res_hpv_2 <- resumir_montecarlo_parametrica(boot_hpv_2, "Durante")

# ============================================================
# 4. REDUCCIÓN DE CARGA VIRAL
# ============================================================

cat("\n4. REDUCCIÓN DE LA CARGA VIRAL DE HPV56\n")

## 4a. Reducción de HPV solo (copias/célula)
set.seed(456)
n_ok <- min(sum(!is.na(boot_hpv_1)), sum(!is.na(boot_hpv_2)), n_montecarlo_parametrica)
idx1 <- sample(which(!is.na(boot_hpv_1)), n_ok, replace = TRUE)
idx2 <- sample(which(!is.na(boot_hpv_2)), n_ok, replace = TRUE)

red_hpv_boot <- 100 * (1 - boot_hpv_2[idx2] / boot_hpv_1[idx1])
red_hpv_boot <- red_hpv_boot[is.finite(red_hpv_boot) & red_hpv_boot > -200 & red_hpv_boot < 100]

ic_red_hpv <- quantile(red_hpv_boot, c(0.025, 0.975))

cat("--- Reducción de HPV56 ---\n")
cat(sprintf("  Observada:  %.1f%%\n", red_hpv_obs))
cat(sprintf("  IC 95%%:     [%.1f%%, %.1f%%]\n", ic_red_hpv[1], ic_red_hpv[2]))
cat(sprintf("  p unilateral (H₁: reducción > 0):  %.4f\n", p_hpv_uni))
cat(sprintf("  p bilateral  (H₁: reducción != 0):  %.4f\n", p_hpv_bi))
cat(sprintf("  P(reducción > 50%): %.1f%%\n", prob_umbral(red_hpv_boot, 50) * 100))
cat(sprintf("  P(reducción > 80%): %.1f%%\n", prob_umbral(red_hpv_boot, 80) * 100))
cat(sprintf("  P(reducción > 90%): %.1f%%\n\n", prob_umbral(red_hpv_boot, 90) * 100))
