


######FUNCTIONS
convert_to_agl <- function(df, time_col = "TIMESTAMP", alt_col = "ALT_M", window_sec = 60) {
  
  # Ensure dplyr namespace
  df <- df %>%
    dplyr::arrange(.data[[time_col]]) %>%
    dplyr::mutate(
      time = as.numeric(as.POSIXct(.data[[time_col]])),
      alt  = as.numeric(.data[[alt_col]])
    )
  
  # Remove bad rows
  df <- df %>% dplyr::filter(!is.na(time), !is.na(alt))
  
  t_start <- min(df$time)
  t_end   <- max(df$time)
  
  if (t_end == t_start) {
    stop("Timestamps are not varying — check TIMESTAMP format")
  }
  
  # Calculate window means
  start_window <- df %>% dplyr::filter(time <= t_start + window_sec)
  end_window   <- df %>% dplyr::filter(time >= t_end - window_sec)
  
  alt_start_mean <- mean(start_window$alt, na.rm = TRUE)
  alt_end_mean   <- mean(end_window$alt, na.rm = TRUE)
  
  # Logic: Check if drift is unrealistic (> 10m)
  drift_magnitude <- abs(alt_end_mean - alt_start_mean)
  
  if (drift_magnitude > 15) {
    cat("⚠️ Drift detected (", drift_magnitude, "m). Using rolling minimum reference.\n")
    
    # 6 minutes = 360 seconds. 
    # We use a 360-row window to ensure we always capture a 'bottom' of the cycle.
    cycle_window <- 360 
    
    df <- df %>%
      dplyr::mutate(
        # Find the minimum altitude within a 6-minute sliding window
        ground_ref = zoo::rollapply(alt, width = cycle_window, 
                                    FUN = min, fill = "extend", align = "center"),
        
        # Calculate AGL with the 2m floor offset
        ALT_AGL = (alt - ground_ref) + 2
      )
    
    slope <- NA
    agl_zero <- "6-min Rolling Min"
    
  } else {
    cat("✅ Stable profile. Using linear detrending.\n")
    
    # Original linear detrending logic
    slope <- (alt_end_mean - alt_start_mean) / (t_end - t_start)
    
    df <- df %>%
      dplyr::mutate(
        alt_detrended = alt - (alt_start_mean + slope * (time - t_start))
      )
    
    start_det_mean <- mean(df$alt_detrended[df$time <= t_start + window_sec], na.rm = TRUE)
    end_det_mean   <- mean(df$alt_detrended[df$time >= t_end - window_sec], na.rm = TRUE)
    
    agl_zero <- mean(c(start_det_mean, end_det_mean), na.rm = TRUE)
    
    df <- df %>%
      dplyr::mutate(ALT_AGL = alt_detrended - agl_zero)
  }
  
  # 🔍 Debug output
  cat("Start mean:", alt_start_mean, "\n")
  cat("End mean:", alt_end_mean, "\n")
  cat("Resulting Method:", ifelse(is.na(slope), "Rolling Min", "Linear Slope"), "\n")
  
  return(df)
}


filter_height <- function(df, min_h = -Inf, max_h = Inf, col = "ALT_AGL") {
  df %>%
    dplyr::filter(
      !is.na(.data[[col]]) &
        .data[[col]] >= min_h &
        .data[[col]] <= max_h
    )
}



############################FLUX_PROFILE METHOD############################

######Below is accounting for stability###

# -----------------------------------------------------------------------
# Constants
# -----------------------------------------------------------------------
kappa    <- 0.4
g        <- 9.81
max_iter <- 50
tol      <- 0.001
relax    <- 0.5
# -----------------------------------------------------------------------
# Single profile processor (Updated with zm, psi_m, and psi_h)
# -----------------------------------------------------------------------
process_profile <- function(df_profile) {
  
  d <- df_profile %>%
    filter(!is.na(WIND_MEAN), !is.na(TEMP_MEAN), ALT_BIN > 0) %>%
    arrange(ALT_BIN)
  
  if (nrow(d) < 4) return(NULL)
  if (sd(d$WIND_MEAN) == 0 || sd(d$TEMP_MEAN) == 0) return(NULL)
  
  z        <- d$ALT_BIN
  u        <- d$WIND_MEAN
  T_prof   <- d$TEMP_MEAN
  ln_z     <- log(z)
  T_mean_K <- mean(T_prof, na.rm = TRUE) + 273.15
  
  # Calculate geometric mean height (zm)
  zm_val <- exp(mean(ln_z, na.rm = TRUE))
  
  # Step 1: Initial neutral guess
  reg_u   <- extract_regression(u, ln_z)
  slope_T <- safe_slope(T_prof, ln_z)
  
  if (is.na(reg_u$slope) || is.na(slope_T)) return(NULL)
  
  u_star <- abs(reg_u$slope * kappa)
  T_star <- slope_T * kappa
  z0     <- exp(-reg_u$intercept / reg_u$slope)
  
  if (u_star == 0 || T_star == 0) {
    return(data.frame(
      ustar = u_star, T_star = 0, L = NA_real_, z0 = z0, zm = zm_val,
      psi_m = 0, psi_h = 0, # Neutral case
      H_kinematic = 0, H_wm2 = 0, converged = TRUE, n_iter = 0
    ))
  }
  
  L      <- (u_star^2 * T_mean_K) / (kappa * g * T_star)
  L_prev <- Inf
  converged <- FALSE
  n_iter    <- 0
  
  # Step 2: Iterate with stability corrections
  for (iter in 1:max_iter) {
    n_iter <- iter
    if (!is.finite(L)) break
    
    zeta <- pmax(pmin(z / L, 5), -5)
    ln_z_psi_m <- ln_z - psi_m(zeta)
    ln_z_psi_h <- ln_z - psi_h(zeta)
    
    reg_u_new   <- extract_regression(u, ln_z_psi_m)
    slope_T_new <- safe_slope(T_prof, ln_z_psi_h)
    
    if (is.na(reg_u_new$slope) || is.na(slope_T_new)) break
    
    u_star_new <- abs(reg_u_new$slope * kappa)
    T_star_new <- slope_T_new * kappa
    z0_new     <- exp(-reg_u_new$intercept / reg_u_new$slope)
    
    L_new <- (u_star_new^2 * T_mean_K) / (kappa * g * T_star_new)
    
    if (is.finite(L) && is.finite(L_new)) {
      L <- L + relax * (L_new - L)
    } else {
      L <- L_new
    }
    
    u_star <- u_star_new
    T_star <- T_star_new
    z0     <- z0_new
    
    if (is.finite(L) && is.finite(L_prev)) {
      if (abs((L - L_prev) / L_prev) < tol) {
        converged <- TRUE
        break
      }
    }
    L_prev <- L
  }
  
  # Step 3: Calculate representative stability corrections at zm
  zeta_m     <- pmax(pmin(zm_val / L, 5), -5)
  psi_m_val  <- psi_m(zeta_m)
  psi_h_val  <- psi_h(zeta_m)
  
  H_kinematic <- -u_star * T_star
  H_wm2       <- H_kinematic * 1.2 * 1005
  
  return(data.frame(
    ustar       = u_star,
    T_star      = T_star,
    L           = L,
    z0          = z0,
    zm          = zm_val,
    psi_m       = psi_m_val, # <--- Added stability metric
    psi_h       = psi_h_val, # <--- Added stability metric
    H_kinematic = H_kinematic,
    H_wm2       = H_wm2,
    converged   = converged,
    n_iter      = n_iter
  ))
}

filter_height <- function(df, min_h = -Inf, max_h = Inf, col = "ALT_AGL") {
  df %>%
    dplyr::filter(
      !is.na(.data[[col]]) &
        .data[[col]] >= min_h &
        .data[[col]] <= max_h
    )
}



# -----------------------------------------------------------------------
# Helper: Extract Slope and Intercept from Linear Model
# -----------------------------------------------------------------------
extract_regression <- function(dependent_var, independent_var) {
  # Perform linear regression
  fit <- lm(dependent_var ~ independent_var)
  
  # Check if model failed (rare) or has NA coefficients
  if (any(is.na(coef(fit)))) {
    return(list(slope = NA_real_, intercept = NA_real_))
  }
  
  # Return as a list for easy access via $ notation
  return(list(
    slope = as.numeric(coef(fit)[2]),
    intercept = as.numeric(coef(fit)[1])
  ))
}

# -----------------------------------------------------------------------
# Helper: Safe Slope (for T_star calculation)
# -----------------------------------------------------------------------
safe_slope <- function(y, x) {
  if (length(y) < 2 || sd(y, na.rm = TRUE) == 0) return(NA_real_)
  fit <- lm(y ~ x)
  return(as.numeric(coef(fit)[2]))
}


# -----------------------------------------------------------------------
# Businger-Dyer Stability Correction Functions
# -----------------------------------------------------------------------

# Momentum Correction
psi_m <- function(zeta) {
  # Unstable (zeta < 0)
  # x is an intermediate variable for Businger-Dyer
  # Most sources use x = (1 - 16*zeta)^(1/4)
  if (all(zeta <= 0, na.rm = TRUE)) {
    x <- (1 - 16 * zeta)^0.25
    return(2 * log((1 + x) / 2) + log((1 + x^2) / 2) - 2 * atan(x) + pi / 2)
  } 
  # Stable (zeta > 0)
  # Standard constant is 5.0
  else {
    return(-5 * zeta)
  }
}

# Heat/Scalar Correction
psi_h <- function(zeta) {
  # Unstable (zeta < 0)
  # y = (1 - 16*zeta)^(1/2)
  if (all(zeta <= 0, na.rm = TRUE)) {
    y <- (1 - 16 * zeta)^0.5
    return(2 * log((1 + y) / 2))
  } 
  # Stable (zeta > 0)
  # Standard constant is 5.0
  else {
    return(-5 * zeta)
  }
}
###########################################################################

library(readr)
library(tidyr)
library(dplyr)
library(lubridate)
library(mgcv)
library(zoo)
library(splines)
library(viridis)
library(gganimate)
library(patchwork)
library(plotly)
library(signal) # For Savitzky-Golay filtering


#df <- read_csv("Downloads/DATA_14753.csv") #Not a very good outing 

df <- read_csv("Downloads/04_05_26_grassy.csv") 

#df <- read_csv("Downloads/DATA_23410.csv") #Not a very good outing

df <- read_csv("Downloads/04_11_26_shrubby.csv") #April Shrubby 11th sensor froze halfway through, otherwise ok

df <- read_csv("Downloads/04_12_26_grassy.csv")

df <- read_csv("Downloads/04_12_26_shrubby.csv")

df <- read_csv("Downloads/04_13_26_shrubby.csv")

df <- read_csv("Downloads/04_14_26_grassy.csv") #Landed early, only 20min in flight

df <- read_csv("Downloads/04_16_26_grassy.csv") # only around 30min in flight

df <- read_csv("Downloads/04_19_26_playa_test.csv") # only around 45min in flight

df <- read_csv("Downloads/04_22_26_grassy_merged.csv") # using kestrel for wind

df <- read_csv("Downloads/04_23_26_shrubby_merged.csv") # using kestrel for wind

df <- read_csv("Downloads/04_24_26_grassy_merged.csv") # using kestrel for wind

df <- read_csv("Downloads/04_25_26_shrubby_merged.csv") # using kestrel for wind

df <- read_csv("Downloads/04_26_26_grassy_merged.csv") # Not really usable but interesting


filter <- dplyr::filter
####IMPROVEMENTS####


#'spike conclusion, some spikes are not real, but filtered out using binned IQR function
#' Perhaps add a sigma z based filter, too thin is not real?
#' Need to make this filter more aggressive and perhaps target sudden changes,
#' What if I use the derivative, with respect to space, or time?

#' Would need to find tune GAM to properly combine two plumes into one big plume


#'add to plume function a temperature profile to see if temps correlate with plumes

#'Perhaps utilize a high pass filter on the altitude to remove the barometric trend

#'start cacluating plume origins and instant flux




# A. Remove NA
df_clean <- na.omit(df)


nrow(df_clean)

df_clean <- df_clean %>%
  mutate(
    # 1. Ensure it's character first to handle "NO_FIX" safely
    TIMESTAMP_TMP = as.character(TIMESTAMP),
    
    # 2. Replace the "NO_FIX" string
    TIMESTAMP_TMP = if_else(TIMESTAMP_TMP == "NO_FIX", NA_character_, TIMESTAMP_TMP),
    
    # 3. Convert to POSIXct using the specific format you have
    TIMESTAMP_NEW = as.POSIXct(TIMESTAMP_TMP, format = "%Y-%m-%d %H:%M:%S")
  )

# 4. The In-fill logic (preserves the POSIXct class)
for (i in 2:nrow(df_clean)) {
  if (is.na(df_clean$TIMESTAMP_NEW[i])) {
    # This will work regardless of whether row i-1 was originally POSIX or character
    df_clean$TIMESTAMP_NEW[i] <- df_clean$TIMESTAMP_NEW[i - 1] + 1
  }
}

# 5. Cleanup
df_clean <- df_clean %>%
  mutate(TIMESTAMP = TIMESTAMP_NEW) %>%
  select(-TIMESTAMP_TMP, -TIMESTAMP_NEW)


df_final <- df_clean %>%
  mutate(
    TIMESTAMP = parse_date_time(TIMESTAMP, 
                                orders = c("Ymd HMS",   # 2026-04-24 21:14:54 (already has seconds)
                                           "mdy HM",    # 4/19/26 17:27 (missing seconds)
                                           "ymd HM")),  # 26-04-19 17:27 (fallback)
    across(-TIMESTAMP, ~as.numeric(as.character(.)))
  ) %>%
  dplyr::filter(!is.na(TIMESTAMP))


df_final <- df_final %>%
  mutate(
    time_num = as.numeric(TIMESTAMP),
    med_time = median(time_num)
  ) %>%
  dplyr::filter(abs(time_num - med_time) < 12 * 3600) %>%
  dplyr::select(-time_num, -med_time)


#Convert to AGL height
df_final <- convert_to_agl(df_final, 
                           time_col = "TIMESTAMP", 
                           alt_col = "ALT_M",
                           window_sec = 60)




df_final <- filter_height(df_final, min_h = 1, max_h = 70)


# Using the pracma package
library(pracma)

# x = your PM10_smooth data
# k = 10 (looks at 10 points on either side)
# t0 = 3 (the 3-sigma threshold)
clean_data <- hampel(df_final$PM10, k = 10, t0 = 3)

# The output is a list: $y is the cleaned data, $ind is the indices of outliers found
df_final$PM10 <- clean_data$y



######## LOW PASS FILTER TO REMOVE SENSOR NOISE caused by wind and jostling
# ================================================================
# SMOOTHING — clamp negatives to zero after filtering
# ================================================================
filter_window <- 11

df_smoothed <- df_final %>%
  mutate(across(
    .cols = c(BARO_TEMP, ALT_AGL, WIND, starts_with("PM")),
    .fns = function(x) {
      filtered <- if (any(is.na(x))) {
        x_filled <- zoo::na.approx(x, na.rm = FALSE)
        signal::sgolayfilt(x_filled, p = 2, n = filter_window)
      } else {
        signal::sgolayfilt(x, p = 2, n = filter_window)
      }
      # Clamp: PM and most physical values cannot be negative
      pmax(filtered, 0)
    },
    .names = "{.col}_smooth"
  ))



# 1. Identify the first and last time the sensor is at 'launch height' (4m)
mission_times <- df_smoothed %>%
  dplyr::filter(ALT_AGL >= 10) %>%
  dplyr::summarise(
    start_loft = min(TIMESTAMP, na.rm = TRUE),
    end_loft   = max(TIMESTAMP, na.rm = TRUE)
  )

# 2. Extract these as variables
t_start <- mission_times$start_loft
t_end   <- mission_times$end_loft

# 3. Apply the filter to the dataframe
df_smoothed <- df_smoothed %>%
  dplyr::filter(TIMESTAMP >= t_start & TIMESTAMP <= t_end)

# 🔍 Debug Output: Check how much was trimmed
cat("Mission Start:", as.character(t_start), "\n")
cat("Mission End:  ", as.character(t_end), "\n")






########################CREATING GAM PROFILES##################

# 1. Fit the GAM
# We use a large number of knots (k) to allow flexibility, 
# but let the penalty (REML) prevent overfitting the 'wobble'.
# Using TIMESTAMP as the predictor.


# Increase k to 100 or 150 (depending on how many 'waves' are in your data)
# 'sp = 0' forces the model to be less 'stiff', allowing it to reach the extrema
gam_mod <- gam(ALT_AGL ~ s(as.numeric(TIMESTAMP), k = 150), 
               data = df_smoothed, 
               method = "REML", 
               sp = 0.001) # Try lowering this if it's still too smooth

df_smoothed$alt_smooth <- predict(gam_mod, df_smoothed)

# 3. Identify Peaks and Valleys
# We look for where the smoothed altitude is higher/lower than its neighbors
# A simple local extrema check works well on the smoothed line
find_extrema <- function(x) {
  # Logic: A peak is > both neighbors; a valley is < both neighbors
  peaks <- which(diff(sign(diff(x))) == -2) + 1
  valleys <- which(diff(sign(diff(x))) == 2) + 1
  return(list(peaks = peaks, valleys = valleys))
}

extrema <- find_extrema(df_smoothed$alt_smooth)
extrema_indices <- sort(c(1, extrema$peaks, extrema$valleys, nrow(df_smoothed)))

# 4. Slice the data into individual Profiles
# We create a Profile_ID that increments at every peak and valley
df_smoothed$PROFILE_ID <- NA
for (i in 1:(length(extrema_indices) - 1)) {
  start_idx <- extrema_indices[i]
  end_idx <- extrema_indices[i+1]
  df_smoothed$PROFILE_ID[start_idx:end_idx] <- i
}

# 5. Determine if a profile is 'Up' or 'Down'
df_smoothed <- df_smoothed %>%
  group_by(PROFILE_ID) %>%
  mutate(
    DIRECTION = if(first(alt_smooth) < last(alt_smooth)) "UP" else "DOWN"
  ) %>%
  ungroup()



# 1. Extract the extrema data for highlighting
# extrema_indices was calculated in the previous step
df_extrema <- df_smoothed[extrema_indices, ]

# 2. Build the ggplot object
p <- ggplot(df_smoothed, aes(x = TIMESTAMP, y = ALT_AGL)) +
  # Raw data points in the background
  geom_point(alpha = 0.2, color = "grey", size = 0.5) +
  # The smoothed line colored by profile
  geom_line(aes(y = alt_smooth, color = as.factor(PROFILE_ID)), size = 1) +
  # Red diamonds to mark the peaks and valleys (turn points)
  geom_point(data = df_extrema, aes(y = alt_smooth), 
             color = "red", shape = 18, size = 3) +
  theme_minimal() +
  labs(
    title = "GAM-based Profile Slicing (April 19th)",
    x = "Time",
    y = "Altitude (m AGL)",
    color = "Profile ID"
  )

# 3. Convert to interactive plotly
ggplotly(p)



extrema_times <- df_extrema$TIMESTAMP



# ================================================================
# JOSTLE SPIKE FILTER — with zero floor

#####JOSTLE DESPIKER
#When jostling, the kite moved in an N or V pattern
#at the ssame height at near the same time, we have low PM readings and then 
#high PM readings before immediately falling again, this replaces the 
#high spikes with the lower readings, which are correct
#Here we look at two profiles at a time, divide them into 20m heights,
#and remove IQR outliers

# Tunable parameters
#JOSTLE_BIN_SIZE_LARGE <- 70   # 20m height bins
#IQR_MULTIPLIER        <- 1.5  # Standard Tukey outlier threshold

# ================================================================
#filter_jostle_outliers <- function(df,
#                                   alt_col   = "ALT_AGL",
#                                   pm_col    = "PM10_smooth",
#                                   bin_size  = JOSTLE_BIN_SIZE_LARGE,
#                                   iqr_mult  = IQR_MULTIPLIER) {
#  df %>%
#    mutate(
# 1. Group by pairs of profiles (1&2, 3&4, 5&6)
# This assumes your PROFILE_ID is numeric (1, 2, 3...)
#      PROFILE_PAIR = ceiling(PROFILE_ID / 2),

# 2. Create the 20m height bins
#      ALT_BIN_JOSTLE = floor(.data[[alt_col]] / bin_size) * bin_size
#    ) %>%
# Grouping by both ensures the 'normal' baseline is specific to that flight window
#    group_by(PROFILE_PAIR, ALT_BIN_JOSTLE) %>%
#    mutate(
#      Q1 = quantile(.data[[pm_col]], 0.25, na.rm = TRUE),
#      Q3 = quantile(.data[[pm_col]], 0.75, na.rm = TRUE),
#      IQR_VAL = Q3 - Q1,

# Tukey's Outlier Fence
#      UPPER_FENCE = Q3 + (iqr_mult * IQR_VAL),
#      PM_MEDIAN   = median(.data[[pm_col]], na.rm = TRUE),

# Replacement Logic
#      !!pm_col := pmax(
#        if_else(.data[[pm_col]] > UPPER_FENCE, PM_MEDIAN, .data[[pm_col]]),
#        0
#      )
#    ) %>%
#    ungroup() %>%
#    dplyr::select(-PROFILE_PAIR, -ALT_BIN_JOSTLE, -Q1, -Q3, -IQR_VAL, -UPPER_FENCE, -PM_MEDIAN)
#}

# Apply to the different PM columns
#df_smoothed <- df_smoothed %>%
#  filter_jostle_outliers(pm_col = "PM10_smooth") %>%
#  filter_jostle_outliers(pm_col = "PM4_smooth") %>%
#  filter_jostle_outliers(pm_col = "PM2.5_smooth") %>%
#  filter_jostle_outliers(pm_col = "PM1_smooth")





# 1. Generate the color scale (using the Viridis fix from earlier)

viridis_scale <- viridis(30)

# 2. Create the plot with a fixed 0-85 scale
fig <- plot_ly(df_smoothed, 
               x = ~TIMESTAMP, 
               y = ~ALT_AGL_smooth, 
               # Map the variable
               color = ~PM10_smooth, 
               colors = viridis_scale,
               type = 'scatter', 
               mode = 'markers',
               marker = list(
                 size = 5,
                 # THIS IS THE KEY: Manual range mapping
                 cmin = 0,
                 cmax = 6,
                 # Ensure the colorbar reflects this
                 colorbar = list(title = "PM10 (μg/m³)")
               ),
               text = ~paste("PM10:", round(PM10_smooth, 2)),
               hoverinfo = 'text+x+y') %>%
  layout(title = 'Vertical Profile: Altitude vs Time (Fixed PM10 Scale 0-85)',
         xaxis = list(title = 'Time'),
         yaxis = list(title = 'Altitude (m)'))

fig



#without smoothing filter comparison

viridis_scale <- viridis(30)

# 2. Create the plot with a fixed 0-85 scale
fig <- plot_ly(df_final, 
               x = ~TIMESTAMP, 
               y = ~ALT_AGL, 
               # Map the variable
               color = ~PM10, 
               colors = viridis_scale,
               type = 'scatter', 
               mode = 'markers',
               marker = list(
                 size = 5,
                 # THIS IS THE KEY: Manual range mapping
                 cmin = 0,
                 cmax = 6,
                 # Ensure the colorbar reflects this
                 colorbar = list(title = "PM10 (μg/m³)")
               ),
               text = ~paste("PM10:", round(PM10, 2)),
               hoverinfo = 'text+x+y') %>%
  layout(title = 'Vertical Profile: Altitude vs Time (Fixed PM10 Scale 0-85)',
         xaxis = list(title = 'Time'),
         yaxis = list(title = 'Altitude (m)'))

fig







##############################APPLY CALIBRATION############################
#This is 1 min calibration to 1sec data

#Add sourcing code here later



# 1. Update PM values in place
pm_sizes <- c("PM1", "PM2.5", "PM4", "PM10")

for(pm in pm_sizes) {
  # Create temp df with the name the PM models expect (e.g., PM10_DS)
  temp_df <- df_smoothed %>% 
    rename(!!paste0(pm, "_DS") := !!pm)
  
  # Predict and round to tenths
  df_smoothed[[pm]] <- round(predict(calibration_models[[pm]], newdata = temp_df), 1)
}

# 2. Update Wind Speed in place
# The wind model expects 'WIND' based on your previous workflow
# We pass df_smoothed directly since it already contains the 'WIND' column
df_smoothed$WIND <- round(predict(wind_model, newdata = df_smoothed), 1)



###############CREATE PROFILES
# 1. Calculate global median coordinates (robust to outliers)
med_lat <- median(df_smoothed$LAT, na.rm = TRUE)
med_lon <- median(df_smoothed$LON, na.rm = TRUE)

# 2. Define a spatial threshold (0.1 degrees is ~11km, adjust if you move more)
spatial_threshold <- 0.1

# 3. Capture start time for block calculations
start_time <- min(df_smoothed$TIMESTAMP, na.rm = TRUE)




df_profile <- df_smoothed %>%
  # --- ROBUST SPATIAL FILTERING ---
  # Remove points that deviate significantly from the median center
  dplyr::filter(
    abs(LAT - med_lat) < spatial_threshold,
    abs(LON - med_lon) < spatial_threshold
  ) %>%
  
  # --- DATA PROCESSING ---
  dplyr::mutate(
    # Calculate seconds elapsed since the very first data point
    seconds_elapsed = as.numeric(difftime(TIMESTAMP, start_time, units = "secs")),
    
    # Create blocks based on 15-minute (900s) intervals
    BLOCK_ID = floor(seconds_elapsed / 900),
    
    # Human-readable start time for the block
    TIME_BLOCK = start_time + lubridate::seconds(BLOCK_ID * 900),
    
    # Define the vertical window floor (5m bins)
    ALT_GROUP = floor(ALT_AGL / 5) * 5
  ) %>%
  dplyr::group_by(TIME_BLOCK, ALT_GROUP) %>%
  dplyr::summarise(
    # --- REPRESENTATIVE HEIGHT ---
    ALT_BIN = mean(ALT_AGL, na.rm = TRUE),
    
    # --- SPATIAL COORDINATES ---
    LAT_MEAN = mean(LAT, na.rm = TRUE),
    LON_MEAN = mean(LON, na.rm = TRUE),
    
    # Wind Speed Stats
    WIND_MEAN = mean(WIND_smooth, na.rm = TRUE),
    WIND_SD   = sd(WIND_smooth, na.rm = TRUE),
    # Temp Stats
    TEMP_MEAN = mean(BARO_TEMP_smooth, na.rm = TRUE),
    TEMP_SD   = sd(BARO_TEMP_smooth, na.rm = TRUE),
    # PM2.5 Stats
    PM25_MEAN = mean(PM2.5_smooth, na.rm = TRUE),
    PM25_SD   = sd(PM2.5_smooth, na.rm = TRUE),
    #PM10 Stats
    PM10_MEAN = mean(PM10_smooth, na.rm = TRUE),
    PM10_SD   = sd(PM10_smooth, na.rm = TRUE),
    # Sample count
    N = n(),
    .groups = "drop"
  ) %>%
  # Filter for bins with significant data density
  dplyr::filter(N > 30) %>%
  dplyr::mutate(
    # Calculate Standard Error
    WIND_ERR = WIND_SD / sqrt(N),
    TEMP_ERR = TEMP_SD / sqrt(N),
    PM25_ERR = PM25_SD / sqrt(N),
    PM10_ERR = PM10_SD / sqrt(N)
  )





# 🔍 Debug: Check how many points were dropped
cat("Points dropped by spatial filter:", nrow(df_smoothed) - (df_profile %>% summarize(total_n = sum(N)) %>% pull(total_n)), "\n")



##############HOW TO ADDRESS UNVERSAMPLED HEIGHTS? FOR NOW WE REMOVE THEM####



# Step 1: total samples per height
height_counts <- df_profile %>%
  group_by(ALT_BIN) %>%
  summarise(N_total = sum(N, na.rm = TRUE)) %>%
  ungroup()

# Step 2: compute expected and actual contribution
H <- n_distinct(height_counts$ALT_BIN)
M <- 1 / H

height_counts <- height_counts %>%
  mutate(
    p = N_total / sum(N_total)
  )

# Step 3: define tolerance (example: keep bins with ≥50% of expected coverage)
threshold <- 0.5 * M

valid_heights <- height_counts %>%
  dplyr::filter(p >= threshold) %>%
  pull(ALT_BIN)

# Step 4: filter original dataset
df_profile <- df_profile %>%
  dplyr::filter(ALT_BIN %in% valid_heights)


# 1. Identify which blocks have at least 4 vertical bins
valid_blocks <- df_profile %>%
  dplyr::group_by(TIME_BLOCK) %>%
  dplyr::summarise(bins_per_block = n(), .groups = "drop") %>%
  dplyr::filter(bins_per_block >= 4)

# 2. Filter df_profile to keep only those robust blocks
df_profile <- df_profile %>%
  dplyr::filter(TIME_BLOCK %in% valid_blocks$TIME_BLOCK)




# 2. Function to create the vertical profile plot
create_profile <- function(data, var_mean, var_err, title, xtitle, color) {
  plot_ly(data, 
          y = ~ALT_BIN, 
          x = ~get(var_mean), 
          color = ~as.character(TIME_BLOCK), # Separate line for each 15min interval
          type = 'scatter', 
          mode = 'lines+markers',
          error_x = list(array = ~get(var_err), color = '#B3B3B3', thickness = 1),
          marker = list(size = 4)) %>%
    layout(title = title,
           yaxis = list(title = "Altitude (5m Bins)"),
           xaxis = list(title = xtitle),
           legend = list(title = list(text = 'Time Interval')))
}


# 3. Generate the three plots
p1 <- create_profile(df_profile, "WIND_MEAN", "WIND_ERR", "Wind Speed Profile", "m/s", "blue")
p2 <- create_profile(df_profile, "TEMP_MEAN", "TEMP_ERR", "Temperature Profile", "°C", "red")
p3 <- create_profile(df_profile, "PM10_MEAN", "PM10_ERR", "PM10 Profile", "μg/m³", "green")

# Display PM2.5 Profile (for example)
p3
p1
p2





# Aggregating across all time blocks into a single master profile
df_summary <- df_profile %>%
  # We group by the floor-based bin to ensure 5m intervals stay aligned 
  # across different 15-minute blocks
  group_by(ALT_GROUP = floor(ALT_BIN / 5) * 5) %>% 
  summarise(
    n_total = sum(N, na.rm = TRUE),
    # The y-axis: The average of the mean heights for this specific 5m bucket
    mean_alt_binned = mean(ALT_BIN, na.rm = TRUE),
    # The x-axis: The weighted average PM2.5 for this bucket across all profiles
    mean_pm10 = weighted.mean(PM10_MEAN, N, na.rm = TRUE),
    # Standard Error across the entire binned population
    se_pm10 = sqrt(weighted.mean((PM10_MEAN - mean_pm10)^2, N, na.rm = TRUE) / n_total)
  ) %>%
  ungroup()

# Plotting the global binned profile
fig <- plot_ly(
  df_summary,
  x = ~mean_pm10,
  y = ~mean_alt_binned,
  type = 'scatter',
  mode = 'markers+lines',
  marker = list(color = '#17BECF', size = 10, line = list(color = 'white', width = 1)),
  line = list(color = '#17BECF', width = 2),
  error_x = list(
    type = "data",
    array = ~se_pm10,
    visible = TRUE,
    color = '#17BECF'
  )
) %>%
  layout(
    title = 'Aggregated Vertical PM10 Profile (5m Binned Means)',
    xaxis = list(title = 'Mean PM10 (µg/m³)', showgrid = TRUE),
    yaxis = list(title = 'Mean Height AGL (m)', showgrid = TRUE),
    hovermode = 'closest'
  )

fig



# -----------------------------------------------------------------------
# Apply across all timestamps
# -----------------------------------------------------------------------
results_final <- df_profile %>%
  group_by(TIME_BLOCK) %>%
  group_modify(~ {
    res <- process_profile(.x)
    if (is.null(res)) {
      data.frame(
        ustar = NA_real_, T_star = NA_real_, L = NA_real_, 
        z0 = NA_real_, zm = NA_real_,
        H_kinematic = NA_real_, H_wm2 = NA_real_, 
        converged = NA, n_iter = NA_integer_
      )
    } else {
      res
    }
  }) %>%
  ungroup()


# 1. Map raw 1-sec data to the profile TIME_BLOCKs
block_starts <- sort(unique(results_final$TIME_BLOCK))

df_smoothed <- df_smoothed %>%
  mutate(
    block_idx = findInterval(TIMESTAMP, block_starts),
    TIME_BLOCK = if_else(block_idx > 0, block_starts[block_idx], as.POSIXct(NA))
  )

# 2. Calculate the high-frequency summary stats independently
hf_summary <- df_smoothed %>%
  filter(!is.na(TIME_BLOCK)) %>%
  group_by(TIME_BLOCK) %>%
  summarise(
    mean_wind  = mean(WIND, na.rm = TRUE),
    mean_temp  = mean(BARO_TEMP, na.rm = TRUE),
    mean_pm2.5 = mean(PM2.5, na.rm = TRUE),
    mean_pm10  = mean(PM10, na.rm = TRUE),
    mean_rh    = mean(BARO_RH, na.rm = TRUE),
    wind_gust  = if(n() >= 3) {
      max(rollmean(WIND, k = 3, fill = NA, align = "right"), na.rm = TRUE)
    } else {
      max(WIND, na.rm = TRUE)
    }
  )

# 3. Merge these stats into your existing results_final
# This preserves all the stability columns (ustar, L, etc.) you already calculated
results_final <- results_final %>%
  left_join(hf_summary, by = "TIME_BLOCK")

# -----------------------------------------------------------------------
# Quick diagnostics
# -----------------------------------------------------------------------
cat(sprintf("Total timestamps:       %d\n",   nrow(results_final)))
cat(sprintf("Successful estimates:   %d\n",   sum(!is.na(results_final$H_wm2))))
cat(sprintf("Converged:              %d\n",   sum(results_final$converged, na.rm=TRUE)))
cat(sprintf("Mean iterations:        %.1f\n", mean(results_final$n_iter,   na.rm=TRUE)))
cat(sprintf("Mean u*:                %.3f m/s\n",  mean(results_final$ustar,  na.rm=TRUE)))
cat(sprintf("Mean H:                 %.1f W/m2\n", mean(results_final$H_wm2,  na.rm=TRUE)))

#Calculate eddy diffusivity currently NEUTRAL ONLY, when incorporating stability,
#USE PHI_h not PSI_h
#Assume K is linearly decreasing near the ground and use an effective K that 
#was acting on the floor plume, so divide by two since it experienced every value from the ground up.


results_final$Kdiff <- .4*results_final$ustar*results_final$zm
results_final$Kdiff_eff <- results_final$Kdiff/2



###########Create a footprint ####

#Add geometric mean height of each profile to the workflow
#Figure out GNSS velocity and height uncertainty
#add sigma_v = Standard deviation of lateral velocity fluctuations after rotation [ms-1]
#estimating sigma_v as 2.2* ustar for now Panofsky & Dutton (1984) a

library(jpeg)
library(fields)
library(zoom)
library(EBImage)


####ESTIMATE SIGMA V
results_final$sigma_v <- results_final$ustar*2.2


#####

# Calculate the mean location for each 15-minute block from the binned data
# -----------------------------------------------------------------------
# Add high-precision Spatial Metadata to Results
# -----------------------------------------------------------------------

# 1. Create a clean lookup table from your profile data
# We take the mean of the means to get one coordinate pair per 15-min block
df_spatial_lookup <- df_profile %>%
  dplyr::group_by(TIME_BLOCK) %>%
  dplyr::summarise(
    LAT_PROFILE = mean(LAT_MEAN, na.rm = TRUE),
    LON_PROFILE = mean(LON_MEAN, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  # Force TIME_BLOCK to character for a stable join
  dplyr::mutate(TIME_BLOCK = trimws(as.character(TIME_BLOCK)))

# 2. Prepare results_final for the join
results_final <- results_final %>%
  # Remove any old version of these columns if they exist from failed runs
  dplyr::select(-any_of(c("LAT_PROFILE", "LON_PROFILE"))) %>%
  # Force TIME_BLOCK to character
  dplyr::mutate(TIME_BLOCK = trimws(as.character(TIME_BLOCK)))

# 3. Perform the Join
results_final <- results_final %>%
  dplyr::left_join(df_spatial_lookup, by = "TIME_BLOCK")

# 4. Final Cleanup: Relocate and remove NAs
# This ensures that if the join failed, we don't keep empty rows
results_final <- results_final %>%
  dplyr::relocate(any_of(c("LAT_PROFILE", "LON_PROFILE")), .after = TIME_BLOCK) %>%
  dplyr::filter(!is.na(LAT_PROFILE))


#################################################################################
# Manually add in the starting coordinates
#################################################################################

#for Grassy 4-5
#results_final$LAT_start <- 32.59695556
#results_final$LON_start <- -106.73867500

#for shrubby 4-12
results_final$LAT_start<- 32.59476389
results_final$LON_start<- -106.74542500


#for grassy 4-12
#results_final$LAT_start<- 32.59476389
#results_final$LON_start<- -106.74542500


#For Playa
#results_final$LAT_start<- 32.264739
#results_final$LON_start<- -108.913636

#for grassy 4-22
#results_final$LAT_start<- 
#results_final$LON_start<- 

##################################################################################

# -----------------------------------------------------------------------
# Calculate Wind-Wise Bearing (Kite to Start)
# -----------------------------------------------------------------------

results_final <- results_final %>%
  mutate(
    # 1. Calculate the offsets (Vector: Profile -> Start)
    dLon = LON_start - LON_PROFILE,
    dLat = LAT_start - LAT_PROFILE,
    
    # 2. Calculate Angle in Radians (atan2(y, x))
    angle_rad = atan2(dLon * cos(LAT_PROFILE * pi / 180), dLat),
    
    # 3. Convert to Degrees and normalize to 0-360
    KITE_BEARING = (angle_rad * 180 / pi + 360) %% 360
  ) %>%
  # Use explicit namespaces to bypass the raster library
  dplyr::select(-dLon, -dLat, -angle_rad) %>%
  dplyr::relocate(KITE_BEARING, .after = LON_PROFILE)


#####remove NA rows

results_final <- results_final %>%
  dplyr::filter(complete.cases(.))


# 1. Get the number of rows
h_data <- rep(1000, times = nrow(results_final))


FFP <- calc_footprint_FFP_climatology(zm=results_final$zm, z0=results_final$z0, umean=-999, h=h_data,
                                      ol=results_final$L, sigmav=results_final$sigma_v,
                                      ustar=results_final$ustar, wind_dir=results_final$KITE_BEARING,
                                      domain=c(-1000,1000,-1000,1000), nx=1100,
                                      r=seq(10,90,10), smooth_data=1)



#image.plot(FFP$x_2d[1,], FFP$y_2d[,1], FFP$fclim_2d)
#for (i in 1:8) lines(FFP$xr[[i]], FFP$yr[[i]], type="l", col="red")
# White dashed circle at origin, radius 125m
#theta <- seq(0, 2*pi, length.out = 500)
#lines(125 * cos(theta), 125 * sin(theta), col="white", lty=2, lwd=1.5)





#################Export to Google Earth############

library(dplyr)
library(lubridate)
library(leaflet)
library(raster)
library(fields) # For image.plot

# 1. Define the specific profile index you are mapping
idx <- 1
ref_lat <- results_final$LAT_PROFILE[idx]
ref_lon <- results_final$LON_PROFILE[idx]

# 2. RE-BUILD RASTER (Ensures shading matches image.plot)
# image.plot(FFP$x_2d[1,], FFP$y_2d[,1], t(FFP$fclim_2d)) 
# To match that exact plot, we must use the same matrix:
r_matrix <- t(FFP$fclim_2d)

# Flip the matrix vertically because Raster starts from the top (North)
# but the FFP grid starts from the bottom (South)
r_matrix <- r_matrix[nrow(r_matrix):1, ] 

footprint_raster <- raster(
  r_matrix, 
  xmn = min(FFP$x_2d), xmx = max(FFP$x_2d), 
  ymn = min(FFP$y_2d), ymx = max(FFP$y_2d),
  crs = "+proj=longlat +datum=WGS84" # Temporary placeholder
)

# 3. SET TRANSPARENCY (Apply to the raw values)
# Using a threshold that matches your flux density magnitude
footprint_raster[footprint_raster <= 0.000001] <- NA

# 4. GEOGRAPHIC TRANSLATION (Local meters -> Global Lat/Lon)
# We use a Transverse Mercator centered on your specific kite location
proj_string <- paste0("+proj=tmerc +lat_0=", ref_lat, " +lon_0=", ref_lon, 
                      " +k=1 +x_0=0 +y_0=0 +datum=WGS84 +units=m")
projection(footprint_raster) <- proj_string

# 5. PROJECT FOR LEAFLET
footprint_latlon <- projectRaster(footprint_raster, crs="+proj=longlat +datum=WGS84")

# 6. BUILD THE MAP
pal <- colorNumeric(palette = "YlOrRd", domain = values(footprint_latlon), na.color = "transparent")

map <- leaflet() %>%
  addProviderTiles(providers$Esri.WorldImagery) %>%
  # Add Shading
  addRasterImage(footprint_latlon, colors = pal, opacity = 0.6, group = "Shading") %>%
  # Add Reference 125m Circle
  addCircles(lng = ref_lon, lat = ref_lat, radius = 125, color = "white", dashArray = "5, 10", weight = 2)

# 7. ADD CONTOURS (Using identical logic to the raster shift)
for (i in seq_along(FFP$xr)) {
  if(length(FFP$xr[[i]]) == 0) next
  
  # Conversion: meters to degrees (Same math used in step 4/5 implicitly)
  lon_pts <- ref_lon + (FFP$xr[[i]] / (111319.9 * cos(ref_lat * pi / 180)))
  lat_pts <- ref_lat + (FFP$yr[[i]] / 111132.95)
  
  map <- addPolylines(map, lng = lon_pts, lat = lat_pts, color = "red", weight = 2, group = "Contours")
}

map %>% addLayersControl(overlayGroups = c("Shading", "Contours"), options = layersControlOptions(collapsed = FALSE))

######################IMPROVEMENTS############################

###FILTER TO-DO
#Alter profiles to create a certain number of bins per profile dependent on max sampling height, not set bins
#Strengthen profile filters, or figure out what to do with the undersampled areas
#Double check filters to ensure that the edge cases of start / end profiles and their lowest points are taken care of

###Calculations TO-DO
#create dust fluxes

###ANALYSIS TO-DO

##Spatial
#Where are all of the footprints, what surfaces were seen? What vegetation was present?

#what is the vertical information density?

#What do the profiles look like? How can they inform plume information (instant plume flux)/ plume dispersion

#Plume max and min identified via GAM, back tracked to origin, iuse gaussian plume to estimate determine flux

#What are the fluxes? Are they impacted by stability?





##Vertical
#Thermal heating of the soil surface can create kinky profiles




#Time animation of each profile (up and down is 2) concentrations by height
#Animation of PM conc and dot moving up and down
# ---- 1. Data Prep — Raw, No Binning ----
df_profiles_raw <- df_smoothed %>%
  dplyr::filter(TIMESTAMP >= min(extrema_times) & TIMESTAMP <= max(extrema_times)) %>%
  arrange(TIMESTAMP) %>%
  mutate(
    PROFILE_NUM = findInterval(TIMESTAMP, extrema_times)
  ) %>%
  group_by(PROFILE_NUM) %>%
  mutate(
    DIRECTION   = if_else(last(ALT_AGL) > first(ALT_AGL), "ASCENT", "DESCENT"),
    PROFILE_ROW = row_number()
  ) %>%
  ungroup() %>%
  tidyr::pivot_longer(
    cols      = c(PM10_smooth, WIND_smooth, BARO_TEMP),
    names_to  = "VARIABLE",
    values_to = "VALUE"
  ) %>%
  mutate(
    VARIABLE = recode(VARIABLE,
                      "PM10_smooth" = "PM10 (μg/m³)",
                      "WIND_smooth" = "Wind Speed (m/s)",
                      "BARO_TEMP"   = "Temperature (°C)"
    )
  )

# ---- 2. Compute approximate frames per profile for shadow fading ----
avg_profile_duration <- df_profiles_raw %>%
  group_by(PROFILE_NUM) %>%
  summarise(duration = as.numeric(difftime(max(TIMESTAMP), min(TIMESTAMP), units = "secs"))) %>%
  pull(duration) %>%
  mean()

total_duration <- as.numeric(difftime(
  max(df_profiles_raw$TIMESTAMP),
  min(df_profiles_raw$TIMESTAMP),
  units = "secs"
))

total_frames       <- 300
frames_per_profile <- round(total_frames * (avg_profile_duration / total_duration))

# ---- 3. Smooth the path within each profile using spline ----
df_profiles_smooth <- df_profiles_raw %>%
  group_by(PROFILE_NUM, DIRECTION, VARIABLE) %>%
  arrange(ALT_AGL) %>%
  mutate(
    VALUE = tryCatch(
      predict(smooth.spline(ALT_AGL, VALUE, spar = 0.5), ALT_AGL)$y,
      error = function(e) VALUE
    )
  ) %>%
  ungroup()

# ---- 4. Build explicit frame-by-frame data ----
profiles           <- sort(unique(df_profiles_smooth$PROFILE_NUM))
frames_per_profile <- 40
fade_frames        <- 20

build_frame_data <- function(df, profiles, frames_per_profile, fade_frames) {
  all_frames <- list()
  for (i in seq_along(profiles)) {
    prof      <- profiles[i]
    prof_data <- df %>% filter(PROFILE_NUM == prof)
    prof_times <- sort(unique(prof_data$TIMESTAMP))
    n_times    <- length(prof_times)
    for (f in seq_len(frames_per_profile)) {
      frame_num    <- (i - 1) * frames_per_profile + f
      n_reveal     <- max(1, round((f / frames_per_profile) * n_times))
      reveal_times <- prof_times[seq_len(n_reveal)]
      current <- prof_data %>%
        filter(TIMESTAMP %in% reveal_times) %>%
        mutate(FRAME = frame_num, ALPHA = 1.0)
      all_frames[[length(all_frames) + 1]] <- current
      if (i > 1 && f <= fade_frames) {
        prev_data <- df %>%
          filter(PROFILE_NUM == profiles[i - 1]) %>%
          mutate(FRAME = frame_num, ALPHA = 1 - (f / fade_frames))
        all_frames[[length(all_frames) + 1]] <- prev_data
      }
    }
  }
  dplyr::bind_rows(all_frames)
}

df_frames <- build_frame_data(df_profiles_smooth, profiles, frames_per_profile, fade_frames)

df_tip <- df_frames %>%
  filter(ALPHA == 1.0) %>%
  group_by(FRAME, PROFILE_NUM, VARIABLE) %>%
  filter(TIMESTAMP == max(TIMESTAMP)) %>%
  ungroup()

p <- ggplot(df_frames,
            aes(x = VALUE, y = ALT_AGL,
                group = interaction(PROFILE_NUM, VARIABLE),
                color = DIRECTION, alpha = ALPHA)) +
  geom_path(linewidth = 0.9, lineend = "round", linejoin = "round") +
  geom_point(data = df_tip, aes(alpha = 1), size = 3.5) +
  facet_wrap(~VARIABLE, scales = "free_x") +
  scale_color_manual(values = c("ASCENT" = "#E07B3F", "DESCENT" = "#3F7BE0")) +
  scale_alpha_identity() +
  labs(title = "Profile {current_frame} of {nframes}",
       x = NULL, y = "Altitude AGL (m)", color = NULL) +
  theme_minimal(base_size = 13) +
  theme(strip.text = element_text(face = "bold"),
        panel.spacing = unit(2, "lines"),
        legend.position = "top") +
  transition_manual(FRAME)

animate(p, nframes = max(df_frames$FRAME), fps = 15,
        width = 1200, height = 550,
        renderer = gifski_renderer("kite_profiles.gif"),
        end_pause = 20)











# ================================================================
# FIX signal PACKAGE MASKING dplyr
# ================================================================

select <- dplyr::select

# ================================================================
# TOGGLEABLE THRESHOLDS
# ================================================================
PLUME_THRESHOLD <- 1.0    # μg/m³ above profile mean
TEMP_THRESHOLD  <- 0.25   # °C above profile mean for thermal plumes

# ================================================================
# DUST ANOMALY PROFILES
# ================================================================
df_anomaly <- df_smoothed %>%
  dplyr::filter(TIMESTAMP >= min(df_extrema$TIMESTAMP) &
                  TIMESTAMP <= max(df_extrema$TIMESTAMP)) %>%
  arrange(TIMESTAMP) %>%
  mutate(PROFILE_NUM = findInterval(TIMESTAMP, df_extrema$TIMESTAMP)) %>%
  group_by(PROFILE_NUM) %>%
  mutate(
    DIRECTION         = if_else(last(ALT_AGL) > first(ALT_AGL), "ASCENT", "DESCENT"),
    PM10_MEAN_PROFILE = mean(PM10_smooth, na.rm = TRUE),
    PM10_ANOM         = PM10_smooth - PM10_MEAN_PROFILE
  ) %>%
  ungroup()

# ================================================================
# WIND ANOMALY PROFILES
# ================================================================
df_anomaly_wind <- df_smoothed %>%
  dplyr::filter(TIMESTAMP >= min(df_extrema$TIMESTAMP) &
                  TIMESTAMP <= max(df_extrema$TIMESTAMP)) %>%
  arrange(TIMESTAMP) %>%
  mutate(PROFILE_NUM = findInterval(TIMESTAMP, df_extrema$TIMESTAMP)) %>%
  group_by(PROFILE_NUM) %>%
  mutate(
    DIRECTION         = if_else(last(ALT_AGL) > first(ALT_AGL), "ASCENT", "DESCENT"),
    WIND_MEAN_PROFILE = mean(WIND_smooth, na.rm = TRUE),
    WIND_ANOM         = WIND_smooth - WIND_MEAN_PROFILE
  ) %>%
  ungroup()

# ================================================================
# TEMPERATURE ANOMALY PROFILES
# ================================================================
df_anomaly_temp <- df_smoothed %>%
  dplyr::filter(TIMESTAMP >= min(df_extrema$TIMESTAMP) &
                  TIMESTAMP <= max(df_extrema$TIMESTAMP)) %>%
  arrange(TIMESTAMP) %>%
  mutate(PROFILE_NUM = findInterval(TIMESTAMP, df_extrema$TIMESTAMP)) %>%
  group_by(PROFILE_NUM) %>%
  mutate(
    DIRECTION         = if_else(last(ALT_AGL) > first(ALT_AGL), "ASCENT", "DESCENT"),
    TEMP_MEAN_PROFILE = mean(BARO_TEMP, na.rm = TRUE),
    TEMP_ANOM         = BARO_TEMP - TEMP_MEAN_PROFILE
  ) %>%
  ungroup()

# ================================================================
# SHARED GAM CURVE HELPER
# ================================================================
get_gam_curve <- function(df_profile, response_var, sp_val = 1.0) {
  prof_num  <- unique(df_profile$PROFILE_NUM)
  direction <- unique(df_profile$DIRECTION)
  if (nrow(df_profile) < 10) return(NULL)
  df_summary <- df_profile %>%
    arrange(ALT_AGL) %>%
    group_by(ALT_AGL = round(ALT_AGL, 1)) %>%
    summarise(VALUE = mean(.data[[response_var]], na.rm = TRUE), .groups = "drop") %>%
    arrange(ALT_AGL)
  if (nrow(df_summary) < 5) return(NULL)
  gam_fit <- tryCatch(
    gam(VALUE ~ s(ALT_AGL, k = min(8, nrow(df_summary) - 1), bs = "cr"),
        data = df_summary, method = "REML", sp = sp_val),
    error = function(e) NULL
  )
  if (is.null(gam_fit)) return(NULL)
  height_grid <- data.frame(
    ALT_AGL = seq(min(df_summary$ALT_AGL), max(df_summary$ALT_AGL), length.out = 300)
  )
  height_grid$GAM_VALUE   <- predict(gam_fit, newdata = height_grid)
  height_grid$PROFILE_NUM <- prof_num
  height_grid$DIRECTION   <- direction
  height_grid$VARIABLE    <- response_var
  return(height_grid)
}

# ================================================================
# DUST PLUME DETECTION
# ================================================================
detect_plumes <- function(df_profile, threshold = PLUME_THRESHOLD) {
  prof_num <- unique(df_profile$PROFILE_NUM)
  if (nrow(df_profile) < 10) return(NULL)
  df_summary <- df_profile %>%
    arrange(ALT_AGL) %>%
    group_by(ALT_AGL = round(ALT_AGL, 1)) %>%
    summarise(
      PM10_ANOM = mean(PM10_ANOM,   na.rm = TRUE),
      PM10      = mean(PM10_smooth, na.rm = TRUE),
      LAT       = mean(LAT,         na.rm = TRUE),
      LON       = mean(LON,         na.rm = TRUE),
      TIMESTAMP = min(TIMESTAMP),
      .groups   = "drop"
    ) %>%
    arrange(ALT_AGL)
  gam_anom <- tryCatch(
    gam(PM10_ANOM ~ s(ALT_AGL, k = min(12, nrow(df_summary) - 1), bs = "cr"),
        data = df_summary, method = "REML", sp = 0.1),
    error = function(e) NULL
  )
  if (is.null(gam_anom)) return(NULL)
  height_grid <- data.frame(
    ALT_AGL = seq(min(df_summary$ALT_AGL), max(df_summary$ALT_AGL), length.out = 500)
  )
  height_grid$GAM_ANOM <- predict(gam_anom, newdata = height_grid)
  diff_sign     <- sign(diff(height_grid$GAM_ANOM))
  local_max_idx <- which(diff(diff_sign) == -2) + 1
  local_min_idx <- which(diff(diff_sign) == +2) + 1
  pos_max_idx   <- local_max_idx[height_grid$GAM_ANOM[local_max_idx] > threshold]
  if (length(pos_max_idx) == 0) return(NULL)
  purrr::map_dfr(pos_max_idx, function(peak_idx) {
    peak_height   <- height_grid$ALT_AGL[peak_idx]
    peak_anom     <- height_grid$GAM_ANOM[peak_idx]
    match_idx     <- which.min(abs(df_summary$ALT_AGL - peak_height))
    peak_time     <- df_summary$TIMESTAMP[match_idx]
    peak_lat      <- df_summary$LAT[match_idx]
    peak_lon      <- df_summary$LON[match_idx]
    peak_pm10     <- df_summary$PM10[match_idx]
    min_below_idx <- local_min_idx[local_min_idx < peak_idx]
    min_above_idx <- local_min_idx[local_min_idx > peak_idx]
    bottom_idx    <- if (length(min_below_idx) > 0) max(min_below_idx) else 1
    top_idx       <- if (length(min_above_idx) > 0) min(min_above_idx) else nrow(height_grid)
    calc_sigma    <- (height_grid$ALT_AGL[top_idx] - height_grid$ALT_AGL[bottom_idx]) / 4
    if (calc_sigma >= 1.0) {
      data.frame(
        PROFILE_NUM = prof_num, TIMESTAMP = peak_time,
        LAT = peak_lat, LON = peak_lon,
        PLUME_CENTER_Z = peak_height, PLUME_PEAK_ANOM = peak_anom,
        PLUME_PEAK_PM10 = peak_pm10,
        PLUME_BOTTOM_Z = height_grid$ALT_AGL[bottom_idx],
        PLUME_TOP_Z    = height_grid$ALT_AGL[top_idx],
        PLUME_SIGMA_Z  = calc_sigma
      )
    } else { NULL }
  })
}

df_plumes <- df_anomaly %>%
  group_by(PROFILE_NUM) %>% group_split() %>%
  purrr::map_dfr(detect_plumes)

# ================================================================
# WIND JET DETECTION
# ================================================================
detect_jets <- function(df_profile, threshold = PLUME_THRESHOLD) {
  prof_num <- unique(df_profile$PROFILE_NUM)
  if (nrow(df_profile) < 10) return(NULL)
  df_summary <- df_profile %>%
    arrange(ALT_AGL) %>%
    group_by(ALT_AGL = round(ALT_AGL, 1)) %>%
    summarise(
      WIND_ANOM = mean(WIND_ANOM,   na.rm = TRUE),
      WIND      = mean(WIND_smooth, na.rm = TRUE),
      LAT       = mean(LAT,         na.rm = TRUE),
      LON       = mean(LON,         na.rm = TRUE),
      TIMESTAMP = min(TIMESTAMP),
      .groups   = "drop"
    ) %>%
    arrange(ALT_AGL)
  gam_fit <- tryCatch(
    gam(WIND_ANOM ~ s(ALT_AGL, k = min(12, nrow(df_summary) - 1), bs = "cr"),
        data = df_summary, method = "REML", sp = 0.1),
    error = function(e) NULL
  )
  if (is.null(gam_fit)) return(NULL)
  height_grid <- data.frame(
    ALT_AGL = seq(min(df_summary$ALT_AGL), max(df_summary$ALT_AGL), length.out = 500)
  )
  height_grid$GAM_ANOM <- predict(gam_fit, newdata = height_grid)
  diff_sign     <- sign(diff(height_grid$GAM_ANOM))
  local_max_idx <- which(diff(diff_sign) == -2) + 1
  local_min_idx <- which(diff(diff_sign) == +2) + 1
  pos_max_idx   <- local_max_idx[height_grid$GAM_ANOM[local_max_idx] > threshold]
  if (length(pos_max_idx) == 0) return(NULL)
  purrr::map_dfr(pos_max_idx, function(peak_idx) {
    peak_height   <- height_grid$ALT_AGL[peak_idx]
    peak_anom     <- height_grid$GAM_ANOM[peak_idx]
    match_idx     <- which.min(abs(df_summary$ALT_AGL - peak_height))
    peak_time     <- df_summary$TIMESTAMP[match_idx]
    peak_lat      <- df_summary$LAT[match_idx]
    peak_lon      <- df_summary$LON[match_idx]
    min_below_idx <- local_min_idx[local_min_idx < peak_idx]
    min_above_idx <- local_min_idx[local_min_idx > peak_idx]
    bottom_idx    <- if (length(min_below_idx) > 0) max(min_below_idx) else 1
    top_idx       <- if (length(min_above_idx) > 0) min(min_above_idx) else nrow(height_grid)
    calc_sigma    <- (height_grid$ALT_AGL[top_idx] - height_grid$ALT_AGL[bottom_idx]) / 4
    if (calc_sigma >= 1.0) {
      data.frame(
        PROFILE_NUM = prof_num, TIMESTAMP = peak_time,
        LAT = peak_lat, LON = peak_lon,
        JET_CENTER_Z = peak_height, JET_PEAK = peak_anom,
        JET_BOTTOM_Z = height_grid$ALT_AGL[bottom_idx],
        JET_TOP_Z    = height_grid$ALT_AGL[top_idx],
        JET_SIGMA_Z  = calc_sigma
      )
    } else { NULL }
  })
}

df_jets <- df_anomaly_wind %>%
  group_by(PROFILE_NUM) %>% group_split() %>%
  purrr::map_dfr(detect_jets)

# ================================================================
# THERMAL PLUME DETECTION — same structure, BARO_TEMP anomaly
# ================================================================
detect_thermals <- function(df_profile, threshold = TEMP_THRESHOLD) {
  prof_num <- unique(df_profile$PROFILE_NUM)
  if (nrow(df_profile) < 10) return(NULL)
  df_summary <- df_profile %>%
    arrange(ALT_AGL) %>%
    group_by(ALT_AGL = round(ALT_AGL, 1)) %>%
    summarise(
      TEMP_ANOM = mean(TEMP_ANOM, na.rm = TRUE),
      TEMP      = mean(BARO_TEMP, na.rm = TRUE),
      LAT       = mean(LAT,       na.rm = TRUE),
      LON       = mean(LON,       na.rm = TRUE),
      TIMESTAMP = min(TIMESTAMP),
      .groups   = "drop"
    ) %>%
    arrange(ALT_AGL)
  gam_anom <- tryCatch(
    gam(TEMP_ANOM ~ s(ALT_AGL, k = min(12, nrow(df_summary) - 1), bs = "cr"),
        data = df_summary, method = "REML", sp = 0.1),
    error = function(e) NULL
  )
  if (is.null(gam_anom)) return(NULL)
  height_grid <- data.frame(
    ALT_AGL = seq(min(df_summary$ALT_AGL), max(df_summary$ALT_AGL), length.out = 500)
  )
  height_grid$GAM_ANOM <- predict(gam_anom, newdata = height_grid)
  diff_sign     <- sign(diff(height_grid$GAM_ANOM))
  local_max_idx <- which(diff(diff_sign) == -2) + 1
  local_min_idx <- which(diff(diff_sign) == +2) + 1
  pos_max_idx   <- local_max_idx[height_grid$GAM_ANOM[local_max_idx] > threshold]
  if (length(pos_max_idx) == 0) return(NULL)
  purrr::map_dfr(pos_max_idx, function(peak_idx) {
    peak_height   <- height_grid$ALT_AGL[peak_idx]
    peak_anom     <- height_grid$GAM_ANOM[peak_idx]
    match_idx     <- which.min(abs(df_summary$ALT_AGL - peak_height))
    peak_time     <- df_summary$TIMESTAMP[match_idx]
    peak_lat      <- df_summary$LAT[match_idx]
    peak_lon      <- df_summary$LON[match_idx]
    peak_temp     <- df_summary$TEMP[match_idx]
    min_below_idx <- local_min_idx[local_min_idx < peak_idx]
    min_above_idx <- local_min_idx[local_min_idx > peak_idx]
    bottom_idx    <- if (length(min_below_idx) > 0) max(min_below_idx) else 1
    top_idx       <- if (length(min_above_idx) > 0) min(min_above_idx) else nrow(height_grid)
    calc_sigma    <- (height_grid$ALT_AGL[top_idx] - height_grid$ALT_AGL[bottom_idx]) / 4
    if (calc_sigma >= 1.0) {
      data.frame(
        PROFILE_NUM      = prof_num, TIMESTAMP = peak_time,
        LAT = peak_lat, LON = peak_lon,
        THERM_CENTER_Z   = peak_height,
        THERM_PEAK_ANOM  = peak_anom,
        THERM_PEAK_TEMP  = peak_temp,
        THERM_BOTTOM_Z   = height_grid$ALT_AGL[bottom_idx],
        THERM_TOP_Z      = height_grid$ALT_AGL[top_idx],
        THERM_SIGMA_Z    = calc_sigma
      )
    } else { NULL }
  })
}

df_thermals <- df_anomaly_temp %>%
  group_by(PROFILE_NUM) %>% group_split() %>%
  purrr::map_dfr(detect_thermals)

# ================================================================
# GAM CURVES ON HEIGHT GRID
# ================================================================
df_gam_pm_curves <- df_anomaly %>%
  group_by(PROFILE_NUM) %>% group_split() %>%
  purrr::map_dfr(~get_gam_curve(.x, response_var = "PM10_smooth", sp_val = 1.0))

df_gam_wind_curves <- df_anomaly_wind %>%
  group_by(PROFILE_NUM) %>% group_split() %>%
  purrr::map_dfr(~get_gam_curve(.x, response_var = "WIND_ANOM", sp_val = 1.0))

# Temperature GAM on actual values for display, not anomaly
df_gam_temp_curves <- df_anomaly_temp %>%
  group_by(PROFILE_NUM) %>% group_split() %>%
  purrr::map_dfr(~get_gam_curve(.x, response_var = "BARO_TEMP", sp_val = 1.0))

# ================================================================
# GLOBAL RANGES for consistent axes
# ================================================================
pm_range   <- c(min(df_anomaly$PM10_smooth,       na.rm = TRUE),
                max(df_anomaly$PM10_smooth,        na.rm = TRUE) * 1.05)

temp_range <- c(min(df_anomaly_temp$BARO_TEMP,    na.rm = TRUE) - 0.1,
                max(df_anomaly_temp$BARO_TEMP,    na.rm = TRUE) + 0.1)

# ================================================================
# COMBINED PLOT — three panels
# ================================================================
plot_combined_profiles <- function(prof_num) {
  
  # ---- Raw scatter data ----
  df_pm_raw <- df_anomaly %>%
    dplyr::filter(PROFILE_NUM == prof_num) %>%
    arrange(ALT_AGL) %>%
    group_by(ALT_AGL = round(ALT_AGL, 1)) %>%
    summarise(
      PM10_smooth = mean(PM10_smooth, na.rm = TRUE),
      PM10_ANOM   = mean(PM10_ANOM,   na.rm = TRUE),
      .groups = "drop"
    )
  
  df_wind_raw <- df_anomaly_wind %>%
    dplyr::filter(PROFILE_NUM == prof_num) %>%
    arrange(ALT_AGL) %>%
    group_by(ALT_AGL = round(ALT_AGL, 1)) %>%
    summarise(WIND_ANOM = mean(WIND_ANOM, na.rm = TRUE), .groups = "drop")
  
  df_temp_raw <- df_anomaly_temp %>%
    dplyr::filter(PROFILE_NUM == prof_num) %>%
    arrange(ALT_AGL) %>%
    group_by(ALT_AGL = round(ALT_AGL, 1)) %>%
    summarise(
      BARO_TEMP = mean(BARO_TEMP, na.rm = TRUE),
      TEMP_ANOM = mean(TEMP_ANOM, na.rm = TRUE),
      .groups = "drop"
    )
  
  # ---- GAM curves ----
  gam_pm   <- df_gam_pm_curves   %>% dplyr::filter(PROFILE_NUM == prof_num)
  gam_wind <- df_gam_wind_curves %>% dplyr::filter(PROFILE_NUM == prof_num)
  gam_temp <- df_gam_temp_curves %>% dplyr::filter(PROFILE_NUM == prof_num)
  
  # ---- Detected features ----
  pl_pm   <- df_plumes   %>% dplyr::filter(PROFILE_NUM == prof_num)
  pl_wind <- df_jets     %>% dplyr::filter(PROFILE_NUM == prof_num)
  pl_temp <- df_thermals %>% dplyr::filter(PROFILE_NUM == prof_num)
  
  direction <- unique(df_anomaly$DIRECTION[df_anomaly$PROFILE_NUM == prof_num])
  
  # ---- PM10 Panel ----
  p_pm <- ggplot() +
    geom_path(data  = df_pm_raw,
              aes(x = PM10_smooth, y = ALT_AGL),
              color = "grey70", linewidth = 0.4) +
    geom_point(data = df_pm_raw,
               aes(x = PM10_smooth, y = ALT_AGL),
               color = "grey70", size = 0.8) +
    geom_path(data  = gam_pm,
              aes(x = GAM_VALUE, y = ALT_AGL),
              color = "#E07B3F", linewidth = 1.2) +
    {if (nrow(pl_pm) > 0) list(
      geom_rect(data = pl_pm,
                aes(xmin = -Inf, xmax = Inf,
                    ymin = PLUME_BOTTOM_Z, ymax = PLUME_TOP_Z),
                fill = "#E07B3F", alpha = 0.15, inherit.aes = FALSE),
      geom_hline(data = pl_pm,
                 aes(yintercept = PLUME_CENTER_Z),
                 color = "#E07B3F", linetype = "dotted", linewidth = 0.8),
      geom_label(data = pl_pm,
                 aes(x = -Inf, y = PLUME_CENTER_Z,
                     label = paste0("σ=", round(PLUME_SIGMA_Z, 1),
                                    "m  +", round(PLUME_PEAK_ANOM, 1), "μg/m³")),
                 hjust = -0.1, size = 3, color = "#E07B3F",
                 fill = "white", linewidth = 0, inherit.aes = FALSE)
    )} +
    coord_cartesian(xlim = pm_range) +
    labs(title    = paste0("Profile ", prof_num, " — ", direction),
         subtitle = paste0(nrow(pl_pm), " dust plume(s)  [threshold: +",
                           PLUME_THRESHOLD, " μg/m³]"),
         x = "PM10 Concentration (μg/m³)", y = "Altitude AGL (m)") +
    theme_minimal(base_size = 11) +
    theme(plot.title    = element_text(face = "bold"),
          plot.subtitle = element_text(color = "#E07B3F"))
  
  # ---- Wind Panel ----
  p_wind <- ggplot() +
    geom_path(data  = df_wind_raw,
              aes(x = WIND_ANOM, y = ALT_AGL),
              color = "grey70", linewidth = 0.4) +
    geom_point(data = df_wind_raw,
               aes(x = WIND_ANOM, y = ALT_AGL),
               color = "grey70", size = 0.8) +
    geom_path(data  = gam_wind,
              aes(x = GAM_VALUE, y = ALT_AGL),
              color = "#3F7BE0", linewidth = 1.2) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
    {if (nrow(pl_wind) > 0) list(
      geom_rect(data = pl_wind,
                aes(xmin = -Inf, xmax = Inf,
                    ymin = JET_BOTTOM_Z, ymax = JET_TOP_Z),
                fill = "#3F7BE0", alpha = 0.15, inherit.aes = FALSE),
      geom_hline(data = pl_wind,
                 aes(yintercept = JET_CENTER_Z),
                 color = "#3F7BE0", linetype = "dotted", linewidth = 0.8),
      geom_label(data = pl_wind,
                 aes(x = -Inf, y = JET_CENTER_Z,
                     label = paste0("σ=", round(JET_SIGMA_Z, 1), "m")),
                 hjust = -0.1, size = 3, color = "#3F7BE0",
                 fill = "white", linewidth = 0, inherit.aes = FALSE)
    )} +
    labs(subtitle = paste0(nrow(pl_wind), " wind jet(s)  [threshold: +",
                           PLUME_THRESHOLD, " m/s]"),
         x = "Wind Anomaly (m/s)", y = NULL) +
    theme_minimal(base_size = 11) +
    theme(plot.subtitle = element_text(color = "#3F7BE0"),
          axis.text.y = element_blank(), axis.ticks.y = element_blank())
  
  # ---- Temperature Panel ----
  p_temp <- ggplot() +
    geom_path(data  = df_temp_raw,
              aes(x = BARO_TEMP, y = ALT_AGL),
              color = "grey70", linewidth = 0.4) +
    geom_point(data = df_temp_raw,
               aes(x = BARO_TEMP, y = ALT_AGL),
               color = "grey70", size = 0.8) +
    geom_path(data  = gam_temp,
              aes(x = GAM_VALUE, y = ALT_AGL),
              color = "#9B59B6", linewidth = 1.2) +
    {if (nrow(pl_temp) > 0) list(
      geom_rect(data = pl_temp,
                aes(xmin = -Inf, xmax = Inf,
                    ymin = THERM_BOTTOM_Z, ymax = THERM_TOP_Z),
                fill = "#9B59B6", alpha = 0.15, inherit.aes = FALSE),
      geom_hline(data = pl_temp,
                 aes(yintercept = THERM_CENTER_Z),
                 color = "#9B59B6", linetype = "dotted", linewidth = 0.8),
      geom_label(data = pl_temp,
                 aes(x = -Inf, y = THERM_CENTER_Z,
                     label = paste0("σ=", round(THERM_SIGMA_Z, 1),
                                    "m  +", round(THERM_PEAK_ANOM, 2), "°C")),
                 hjust = -0.1, size = 3, color = "#9B59B6",
                 fill = "white", linewidth = 0, inherit.aes = FALSE)
    )} +
    coord_cartesian(xlim = temp_range) +
    labs(subtitle = paste0(nrow(pl_temp), " thermal(s)  [threshold: +",
                           TEMP_THRESHOLD, " °C]"),
         x = "Temperature (°C)", y = NULL) +
    theme_minimal(base_size = 11) +
    theme(plot.subtitle = element_text(color = "#9B59B6"),
          axis.text.y = element_blank(), axis.ticks.y = element_blank())
  
  print(p_pm + p_wind + p_temp +
          plot_layout(ncol = 3, widths = c(1, 1, 1)) +
          plot_annotation(
            caption = paste("Direction:", direction),
            theme   = theme(plot.caption = element_text(hjust = 0.5, color = "grey50"))
          ))
}

# ---- Plot All Profiles ----

walk(unique(df_anomaly$PROFILE_NUM), plot_combined_profiles)

print(plot_combined_profiles(1))
# ---- Summary Tables ----
cat("\n=== Dust Plumes ===\n");  print(df_plumes)
cat("\n=== Wind Jets ===\n");    print(df_jets)
cat("\n=== Thermals ===\n");     print(df_thermals)



















###########################Calculate plume Flux#################################

#it must also take the wind speed at that height* 
#*closest associated plume, maximum wind speed bulge 


#use the timestamp window to assign a Kdiff_eff, and L, Temp, from results_df

#calculate y

plume_y <- function(u,sigma_z, Kdiff){
  num <- u*(sigma_z)**2 
  denom <- 2*Kdiff
  y <- num/denom
  
  return(y)
}


