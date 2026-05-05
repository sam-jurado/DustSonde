library(readr)
library(lubridate)
library(plotly)
library(ggplot2)
library(splines)
library(dplyr)
library(zoo)



#####IMPROVEMENTS####

#make a calibration log based, calibrate 1-10, 10-100,



####DUSTSONDE CALIBRATION 1 4-10-26

DS_df<- read_csv("/Users/jurado/Downloads/DATA_DustSonde_Calibration.csv")




# A. Remove NA
DS_df <- na.omit(DS_df)

# B. Remove bad timestamps
DS_df<- DS_df %>%
  filter(TIMESTAMP != "NO_FIX")

# C. Convert types FIRST 
DS_df <- DS_df %>%
  mutate(
    TIMESTAMP = as_datetime(TIMESTAMP),
    across(-TIMESTAMP, ~as.numeric(as.character(.)))
  ) %>%
  filter(!is.na(TIMESTAMP))   # remove failed parses

# D. Remove time outliers (use df_final, NOT df)
DS_df <- DS_df %>%
  mutate(
    time_num = as.numeric(TIMESTAMP),
    med_time = median(time_num)
  ) %>%
  filter(abs(time_num - med_time) < 12 * 3600) %>%
  dplyr::select(-time_num, -med_time) # Explicitly call dplyr

# E. Smooth AFTER cleaning
window_size <- 11

DS_df <- DS_df %>%
  mutate(across(where(is.numeric),
                ~rollmedian(., k = window_size, fill = "extend")))

#Convert Timestamp to local time


# "America/Denver" covers Mountain Time (including Daylight Savings)
DS_df$TIMESTAMP <- with_tz(DS_df$TIMESTAMP, tzone = "America/Denver")



####Kestrel Data

KS_df<- read_csv("/Users/jurado/Downloads/dustsonde_wind_calibration.csv",skip=9)

#Remove the current 2nd row (which was the 11th row in the original file)
KS_df <- KS_df[-1, ]

#remove last column
KS_df <- KS_df[, -ncol(KS_df)]






###########CHECK TO MAKE SURE THE DAY IS CORRECT
#calibration 1 4-10
#calibration2 4-17

#Convert Column types FIRST (this is critical)
KS_df <- KS_df %>%
  mutate(
    # 1. Parse the original Time column
    TIMESTAMP = as_datetime(Time),
    
    # 2. Force the date to April 10, 2026 while keeping existing H:M:S
    TIMESTAMP = make_datetime(year = 2026, month = 4, day = 10, 
                              hour = hour(TIMESTAMP), 
                              min = minute(TIMESTAMP), 
                              sec = second(TIMESTAMP)),
    
    # 3. Shift the time back by 2 hours ONLT CALIBRATION 1
    TIMESTAMP = TIMESTAMP - hours(2),
    
    # 4. Convert all other columns to numeric
    across(-c(TIMESTAMP, Time), ~as.numeric(as.character(.)))
  ) %>%
  filter(!is.na(TIMESTAMP)) %>%
  select(TIMESTAMP, everything(), -Time)

####DustTrack Data

DT_df<- read_csv("/Users/jurado/Downloads/kitesonde_calibration.txt",skip=27)


#Remove the current 2nd row
DT_df <- DT_df[-1, ]


#remove other metadata, only for calibration 1!
DT_df <- DT_df[-(13956:13979), ]


#TIMESTAMP
DT_df <- DT_df %>%
  mutate(
    # Use mdy_hms because your date is Month/Day/Year
    TIMESTAMP = mdy_hms(paste(Date, Time)),
    
    # Convert other columns to numeric (excluding the keys)
    across(-c(TIMESTAMP, Date, Time), ~as.numeric(as.character(.)))
  ) %>%
  filter(!is.na(TIMESTAMP)) %>%
  # Move TIMESTAMP to the front and drop old columns
  select(TIMESTAMP, everything(), -Date, -Time)

window_size <- 11

DT_df <- DT_df %>%
  mutate(across(where(is.numeric),
                ~rollmedian(., k = window_size, fill = "extend")))




# Overwrite the existing column
DT_df <- DT_df %>%
  dplyr::mutate(TIMESTAMP = TIMESTAMP - seconds(1))










###############################################################################
#TIME ALIGNMENT
###############################################################################



# Function to aggregate to 1-min means
get_1min_mean <- function(df) {
  df %>%
    mutate(TIMESTAMP = floor_date(TIMESTAMP, "1 minute")) %>%
    group_by(TIMESTAMP) %>%
    summarise(across(everything(), \(x) mean(x, na.rm = TRUE)), .groups = "drop")
}

# Apply to all three dataframes
DT_1min <- get_1min_mean(DT_df)
KS_1min <- get_1min_mean(KS_df)
DS_1min <- get_1min_mean(DS_df)


# Filter using character strings instead of POSIXct objects
DT_aligned <- DT_1min %>% 
  filter(as.character(TIMESTAMP) %in% as.character(DS_1min$TIMESTAMP))

KS_aligned <- KS_1min %>% 
  filter(as.character(TIMESTAMP) %in% as.character(DS_1min$TIMESTAMP))


DT_aligned <- DT_aligned[-1, ]

DS_1min <- DS_1min[-1, ]


DT_aligned <- DT_aligned %>%
  rename(PM4 = RESP)

# 1. Multiply DT PM columns by 1000 for unit conversion
DT_aligned <- DT_aligned %>%
  mutate(across(c(PM1, PM2.5, PM4, PM10), ~ . * 1000))

#PM
plot(DS_1min$PM10,DT_aligned$PM10)

#Wind
plot(DS_1min$WIND,KS_aligned$`Wind Speed`)


###############################Calibration Model################################



# 1. Define the PM sizes
pm_sizes <- c("PM1", "PM2.5", "PM4", "PM10")
calibration_models <- list()

# 2. Re-create the joined calibration dataframe with updated units
cal_df <- inner_join(
  DT_aligned %>% mutate(time_key = as.character(TIMESTAMP)), 
  DS_1min %>% mutate(time_key = as.character(TIMESTAMP)), 
  by = "time_key", suffix = c("_DT", "_DS")
) %>%
  select(-time_key) %>%
  rename(TIMESTAMP = TIMESTAMP_DT)


# 3. Loop through: DT is TRUTH, DS is SENSOR
for(pm in pm_sizes) {
  dt_truth <- paste0(pm, "_DT")
  ds_sensor <- paste0(pm, "_DS")
  
  # Using a Natural Spline with 3 degrees of freedom (df). 
  # This allows for a gentle curve but prevents overfitting.
  form <- as.formula(paste(dt_truth, "~ ns(", ds_sensor, ", df = 3)"))
  
  calibration_models[[pm]] <- lm(form, data = cal_df)
}

# 3. Predict the calibrated values
for(pm in pm_sizes) {
  ds_sensor <- paste0(pm, "_DS")
  cal_df[[paste0(pm, "_Calibrated")]] <- predict(calibration_models[[pm]], newdata = cal_df)
}




# 1. Original Metrics (Raw DS vs DT Truth)
r2_orig   <- cor(cal_df$PM10_DS, cal_df$PM10_DT, use = "complete.obs")^2
rmse_orig <- sqrt(mean((cal_df$PM10_DT - cal_df$PM10_DS)^2, na.rm = TRUE))
bias_orig <- mean(cal_df$PM10_DS - cal_df$PM10_DT, na.rm = TRUE)

# 2. Calibrated Metrics (Calibrated DS vs DT Truth)
r2_cal   <- cor(cal_df$PM10_Calibrated, cal_df$PM10_DT, use = "complete.obs")^2
rmse_cal <- sqrt(mean((cal_df$PM10_DT - cal_df$PM10_Calibrated)^2, na.rm = TRUE))
bias_cal <- mean(cal_df$PM10_Calibrated - cal_df$PM10_DT, na.rm = TRUE)

# Create the expanded label string
metrics_lab <- paste0(
  "Original: R² = ", round(r2_orig, 3), 
  ", RMSE = ", round(rmse_orig, 1), 
  ", Bias = ", round(bias_orig, 1), "\n",
  "Calibrated: R² = ", round(r2_cal, 3), 
  ", RMSE = ", round(rmse_cal, 1), 
  ", Bias = ", round(bias_cal, 1)
)



ggplot(cal_df) +
  # 1. The Old Comparison
  geom_point(aes(x = PM10_DS, y = PM10_DT, color = "Original (Raw DS)"), 
             alpha = 0.3) +
  
  # 2. The New Comparison
  geom_point(aes(x = PM10_Calibrated, y = PM10_DT, color = "Calibrated (New DS)"), 
             alpha = 0.5) +
  
  # 3. The 1:1 Reference Line
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "red", size = 0.8) +
  
  # 4. Add the Metrics Box (positioning it in the bottom right)
  annotate("label", x = Inf, y = -Inf, label = metrics_lab, 
           hjust = 1.1, vjust = -0.5, size = 3.5, 
           fill = "white", alpha = 0.8) +
  
  # Styling and Labels
  scale_color_manual(values = c("Original (Raw DS)" = "lightgrey", 
                                "Calibrated (New DS)" = "blue")) +
  labs(
    title = "PM10 Calibration Check: DS Sensor vs. DT Truth",
    subtitle = "Including Net Bias, RMSE, and R² for unit-corrected data",
    x = "DS Sensor Reading (µg/m³)",
    y = "DT Reference Truth (µg/m³)",
    color = "Data Status"
  ) +
  theme_minimal()


#########Check time series for spikes, 1 sec######

DT_df<- DT_df %>%
  rename(PM4 = RESP)
# Ensure DT truth is in the correct units (x1000)
DT_1sec <- DT_df %>%
  mutate(
    TIMESTAMP = floor_date(TIMESTAMP, "1 second"),
    across(c(PM1, PM2.5, PM4, PM10), ~ . * 1000)
  )




# Ensure DS sensor is snapped to the second
DS_1sec <- DS_df %>%
  mutate(TIMESTAMP = floor_date(TIMESTAMP, "1 second"))

# Join on the character string to avoid the invisible POSIXct matching errors
df_1sec_joined <- inner_join(
  DT_1sec %>% mutate(time_key = as.character(TIMESTAMP)),
  DS_1sec %>% mutate(time_key = as.character(TIMESTAMP)),
  by = "time_key", suffix = c("_DT", "_DS")
) %>%
  select(-time_key) %>%
  rename(TIMESTAMP = TIMESTAMP_DT)


p <- plot_ly(data = df_1sec_joined, x = ~TIMESTAMP) %>%
  # DT Truth (Black Line)
  add_lines(y = ~PM10_DT, 
            name = 'DT PM10 (Truth x1000)', 
            line = list(color = 'black', width = 1.5)) %>%
  # DS Raw Sensor (Red Dotted Line)
  add_lines(y = ~PM10_DS, 
            name = 'DS PM10 (Raw Sensor)', 
            line = list(color = 'red', width = 1, dash = 'dot')) %>%
  layout(
    title = "High-Resolution (1-sec) PM10: DT Truth vs. DS Sensor",
    xaxis = list(title = "Time"),
    yaxis = list(title = "PM10 (µg/m³)"),
    hovermode = "x unified",
    legend = list(orientation = 'h', y = -0.2),
    # Added a rangeslider so you can navigate the high-res data easily
    xaxis = list(rangeslider = list(visible = TRUE))
  )

p


#######Time series 1min Raw


# 1. Create the interactive plot
p <- plot_ly(data = cal_df, x = ~TIMESTAMP) %>%
  # Add the DT (Truth) line
  add_lines(y = ~PM10_DT, 
            name = 'DT PM10 (Truth)', 
            line = list(color = 'black', width = 2)) %>%
  # Add the DS (Sensor) line
  add_lines(y = ~PM10_DS, 
            name = 'DS PM10 (Raw Sensor)', 
            line = list(color = 'red', width = 1, dash = 'dot')) %>%
  # Layout and Axis Labels
  layout(
    title = "PM10 Timeseries Comparison: DT Truth vs. DS Sensor",
    xaxis = list(title = "Time"),
    yaxis = list(title = "PM10 (µg/m³)"),
    hovermode = "x unified", # Shows both values when you hover
    legend = list(orientation = 'h', y = -0.2)
  )

# 2. Display the plot
p


#####Time series 1 min calibrated


# 1. Create the interactive plot
p <- plot_ly(data = cal_df, x = ~TIMESTAMP) %>%
  # Add the DT (Truth) line
  add_lines(y = ~PM10_DT, 
            name = 'DT PM10 (Truth)', 
            line = list(color = 'black', width = 2)) %>%
  # Add the DS (Sensor) line
  add_lines(y = ~PM10_Calibrated, 
            name = 'DS PM10 (Raw Sensor)', 
            line = list(color = 'red', width = 1, dash = 'dot')) %>%
  # Layout and Axis Labels
  layout(
    title = "PM10 Timeseries Comparison: DT Truth vs. DS Sensor",
    xaxis = list(title = "Time"),
    yaxis = list(title = "PM10 (µg/m³)"),
    hovermode = "x unified", # Shows both values when you hover
    legend = list(orientation = 'h', y = -0.2)
  )

# 2. Display the plot
p




################################################################################
#WIND SPEED CALIBRATION
################################################################################



# 1. Ensure the data is joined for the wind variables
# We use the same 'time_key' bridge to ensure they match perfectly
wind_cal_df <- inner_join(
  KS_aligned %>% mutate(time_key = as.character(TIMESTAMP)),
  DS_1min %>% mutate(time_key = as.character(TIMESTAMP)),
  by = "time_key", suffix = c("_KS", "_DS")
) %>%
  select(-time_key) %>%
  rename(TIMESTAMP = TIMESTAMP_KS)

# 2. Fit the Parametric Spline (KS is Truth, DS is Sensor)
# We use 'Wind Speed' from KS and 'WIND' from DS
wind_model <- lm(`Wind Speed` ~ ns(WIND, df = 3), data = wind_cal_df)

# 3. Predict the calibrated values
wind_cal_df$WIND_Calibrated <- predict(wind_model, newdata = wind_cal_df)


# Original Metrics (Raw DS vs KS Truth)
r2_wind_orig   <- cor(wind_cal_df$WIND, wind_cal_df$`Wind Speed`, use = "complete.obs")^2
rmse_wind_orig <- sqrt(mean((wind_cal_df$`Wind Speed` - wind_cal_df$WIND)^2, na.rm = TRUE))
bias_wind_orig <- mean(wind_cal_df$WIND - wind_cal_df$`Wind Speed`, na.rm = TRUE)

# Calibrated Metrics (Calibrated DS vs KS Truth)
r2_wind_cal   <- cor(wind_cal_df$WIND_Calibrated, wind_cal_df$`Wind Speed`, use = "complete.obs")^2
rmse_wind_cal <- sqrt(mean((wind_cal_df$`Wind Speed` - wind_cal_df$WIND_Calibrated)^2, na.rm = TRUE))
bias_wind_cal <- mean(wind_cal_df$WIND_Calibrated - wind_cal_df$`Wind Speed`, na.rm = TRUE)

wind_metrics_lab <- paste0(
  "Original: R² = ", round(r2_wind_orig, 3), 
  ", RMSE = ", round(rmse_wind_orig, 2), 
  ", Bias = ", round(bias_wind_orig, 2), "\n",
  "Calibrated: R² = ", round(r2_wind_cal, 3), 
  ", RMSE = ", round(rmse_wind_cal, 2), 
  ", Bias = ", round(bias_wind_cal, 2)
)


##Plot wind calibration

ggplot(wind_cal_df) +
  geom_point(aes(x = WIND, y = `Wind Speed`, color = "Original (Raw DS)"), alpha = 0.3) +
  geom_point(aes(x = WIND_Calibrated, y = `Wind Speed`, color = "Calibrated (New DS)"), alpha = 0.5) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "red") +
  annotate("label", x = Inf, y = -Inf, label = wind_metrics_lab, 
           hjust = 1.1, vjust = -0.5, size = 3.5, fill = "white", alpha = 0.8) +
  scale_color_manual(values = c("Original (Raw DS)" = "lightgrey", 
                                "Calibrated (New DS)" = "blue")) +
  labs(
    title = "Wind Speed Calibration: DS Sensor vs. KS Reference",
    x = "DS Wind Speed (Raw)",
    y = "KS Wind Speed (Reference Truth)",
    color = "Data Status"
  ) +
  theme_minimal()




####DustSonde Data CALIBRATION 2 04-17-26

DS_df<- read_csv("/Users/jurado/Downloads/DATA_DustSonde_Calibration2.csv")




# A. Remove NA
DS_df <- na.omit(DS_df)

# B. Remove bad timestamps
DS_df<- DS_df %>%
  filter(TIMESTAMP != "NO_FIX")

# C. Convert types FIRST (this is critical)
DS_df <- DS_df %>%
  mutate(
    TIMESTAMP = as_datetime(TIMESTAMP),
    across(-TIMESTAMP, ~as.numeric(as.character(.)))
  ) %>%
  filter(!is.na(TIMESTAMP))   # remove failed parses

# D. Remove time outliers (use df_final, NOT df)
DS_df <- DS_df %>%
  mutate(
    time_num = as.numeric(TIMESTAMP),
    med_time = median(time_num)
  ) %>%
  filter(abs(time_num - med_time) < 12 * 3600) %>%
  dplyr::select(-time_num, -med_time) # Explicitly call dplyr

# E. Smooth AFTER cleaning
window_size <- 11

DS_df <- DS_df %>%
  mutate(across(where(is.numeric),
                ~rollmedian(., k = window_size, fill = "extend")))

#Convert Timestamp to local time


# "America/Denver" covers Mountain Time (including Daylight Savings)
DS_df$TIMESTAMP <- with_tz(DS_df$TIMESTAMP, tzone = "America/Denver")



####Kestrel Data

KS_df<- read_csv("/Users/jurado/Downloads/dustsonde_wind_calibration2.csv",skip=9)

#Remove the current 2nd row (which was the 11th row in the original file)
KS_df <- KS_df[-1, ]

#remove last column
KS_df <- KS_df[, -ncol(KS_df)]






###########CHECK TO MAKE SURE THE DAY IS CORRECT
#calibration 1 4-10
#calibration2 4-17

#Convert Column types FIRST (this is critical)
KS_df <- KS_df %>%
  mutate(
    # 1. Parse the original Time column
    TIMESTAMP = as_datetime(Time),
    
    # 2. Force the date to April 10, 2026 while keeping existing H:M:S
    TIMESTAMP = make_datetime(year = 2026, month = 4, day = 17, 
                              hour = hour(TIMESTAMP), 
                              min = minute(TIMESTAMP), 
                              sec = second(TIMESTAMP)),
    
    # 4. Convert all other columns to numeric
    across(-c(TIMESTAMP, Time), ~as.numeric(as.character(.)))
  ) %>%
  filter(!is.na(TIMESTAMP)) %>%
  select(TIMESTAMP, everything(), -Time)

####DustTrack Data

DT_df<- read_csv("/Users/jurado/Downloads/kitesonde_calibration_2.txt",skip=27)


#Remove the current 2nd row
DT_df <- DT_df[-1, ]


#TIMESTAMP
DT_df <- DT_df %>%
  mutate(
    # Use mdy_hms because your date is Month/Day/Year
    TIMESTAMP = mdy_hms(paste(Date, Time)),
    
    # Convert other columns to numeric (excluding the keys)
    across(-c(TIMESTAMP, Date, Time), ~as.numeric(as.character(.)))
  ) %>%
  filter(!is.na(TIMESTAMP)) %>%
  # Move TIMESTAMP to the front and drop old columns
  select(TIMESTAMP, everything(), -Date, -Time)

window_size <- 11

DT_df <- DT_df %>%
  mutate(across(where(is.numeric),
                ~rollmedian(., k = window_size, fill = "extend")))


#######For calibration 2, DT_df is 1 second ahead
# Overwrite the existing column
DT_df <- DT_df %>%
  dplyr::mutate(TIMESTAMP = TIMESTAMP - seconds(1))


###############################################################################
#TIME ALIGNMENT
###############################################################################

# Function to aggregate to 1-min means
get_1min_mean <- function(df) {
  df %>%
    mutate(TIMESTAMP = floor_date(TIMESTAMP, "1 minute")) %>%
    group_by(TIMESTAMP) %>%
    summarise(across(everything(), \(x) mean(x, na.rm = TRUE)), .groups = "drop")
}

# Apply to all three dataframes
DT_1min <- get_1min_mean(DT_df)
KS_1min <- get_1min_mean(KS_df)
DS_1min <- get_1min_mean(DS_df)


# Filter using character strings instead of POSIXct objects
DT_aligned <- DT_1min %>% 
  filter(as.character(TIMESTAMP) %in% as.character(DS_1min$TIMESTAMP))

KS_aligned <- KS_1min %>% 
  filter(as.character(TIMESTAMP) %in% as.character(DS_1min$TIMESTAMP))



DT_aligned <- DT_aligned %>%
  rename(PM4 = RESP)

# 1. Multiply DT PM columns by 1000 for unit conversion
DT_aligned <- DT_aligned %>%
  mutate(across(c(PM1, PM2.5, PM4, PM10), ~ . * 1000))

#PM
plot(DS_1min$PM10,DT_aligned$PM10)

#Wind
plot(DS_1min$WIND,KS_aligned$`Wind Speed`)


###############################Calibration Model################################



# 1. Define the PM sizes
pm_sizes <- c("PM1", "PM2.5", "PM4", "PM10")
calibration_models <- list()

# 2. Re-create the joined calibration dataframe with updated units
cal_df <- inner_join(
  DT_aligned %>% mutate(time_key = as.character(TIMESTAMP)), 
  DS_1min %>% mutate(time_key = as.character(TIMESTAMP)), 
  by = "time_key", suffix = c("_DT", "_DS")
) %>%
  select(-time_key) %>%
  rename(TIMESTAMP = TIMESTAMP_DT)


# 3. Loop through: DT is TRUTH, DS is SENSOR
for(pm in pm_sizes) {
  dt_truth <- paste0(pm, "_DT")
  ds_sensor <- paste0(pm, "_DS")
  
  # Using a Natural Spline with 3 degrees of freedom (df). 
  # This allows for a gentle curve but prevents overfitting.
  form <- as.formula(paste(dt_truth, "~ ns(", ds_sensor, ", df = 3)"))
  
  calibration_models[[pm]] <- lm(form, data = cal_df)
}

# 3. Predict the calibrated values
for(pm in pm_sizes) {
  ds_sensor <- paste0(pm, "_DS")
  cal_df[[paste0(pm, "_Calibrated")]] <- predict(calibration_models[[pm]], newdata = cal_df)
}




# 1. Original Metrics (Raw DS vs DT Truth)
r2_orig   <- cor(cal_df$PM10_DS, cal_df$PM10_DT, use = "complete.obs")^2
rmse_orig <- sqrt(mean((cal_df$PM10_DT - cal_df$PM10_DS)^2, na.rm = TRUE))
bias_orig <- mean(cal_df$PM10_DS - cal_df$PM10_DT, na.rm = TRUE)

# 2. Calibrated Metrics (Calibrated DS vs DT Truth)
r2_cal   <- cor(cal_df$PM10_Calibrated, cal_df$PM10_DT, use = "complete.obs")^2
rmse_cal <- sqrt(mean((cal_df$PM10_DT - cal_df$PM10_Calibrated)^2, na.rm = TRUE))
bias_cal <- mean(cal_df$PM10_Calibrated - cal_df$PM10_DT, na.rm = TRUE)

# Create the expanded label string
metrics_lab <- paste0(
  "Original: R² = ", round(r2_orig, 3), 
  ", RMSE = ", round(rmse_orig, 1), 
  ", Bias = ", round(bias_orig, 1), "\n",
  "Calibrated: R² = ", round(r2_cal, 3), 
  ", RMSE = ", round(rmse_cal, 1), 
  ", Bias = ", round(bias_cal, 1)
)


ggplot(cal_df) +
  # 1. The Old Comparison
  geom_point(aes(x = PM10_DS, y = PM10_DT, color = "Original (Raw DS)"), 
             alpha = 0.3) +
  
  # 2. The New Comparison
  geom_point(aes(x = PM10_Calibrated, y = PM10_DT, color = "Calibrated (New DS)"), 
             alpha = 0.5) +
  
  # 3. The 1:1 Reference Line
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "red", size = 0.8) +
  
  # 4. Add the Metrics Box (positioning it in the bottom right)
  annotate("label", x = Inf, y = -Inf, label = metrics_lab, 
           hjust = 1.1, vjust = -0.5, size = 3.5, 
           fill = "white", alpha = 0.8) +
  
  # Styling and Labels
  scale_color_manual(values = c("Original (Raw DS)" = "lightgrey", 
                                "Calibrated (New DS)" = "blue")) +
  labs(
    title = "PM10 Calibration Check: DS Sensor vs. DT Truth",
    subtitle = "Including Net Bias, RMSE, and R² for unit-corrected data",
    x = "DS Sensor Reading (µg/m³)",
    y = "DT Reference Truth (µg/m³)",
    color = "Data Status"
  ) +
  theme_minimal()


#########Check time series for spikes, 1 sec######

DT_df<- DT_df %>%
  rename(PM4 = RESP)
# Ensure DT truth is in the correct units (x1000)
DT_1sec <- DT_df %>%
  mutate(
    TIMESTAMP = floor_date(TIMESTAMP, "1 second"),
    across(c(PM1, PM2.5, PM4, PM10), ~ . * 1000)
  )




# Ensure DS sensor is snapped to the second
DS_1sec <- DS_df %>%
  mutate(TIMESTAMP = floor_date(TIMESTAMP, "1 second"))

# Join on the character string to avoid the invisible POSIXct matching errors
df_1sec_joined <- inner_join(
  DT_1sec %>% mutate(time_key = as.character(TIMESTAMP)),
  DS_1sec %>% mutate(time_key = as.character(TIMESTAMP)),
  by = "time_key", suffix = c("_DT", "_DS")
) %>%
  select(-time_key) %>%
  rename(TIMESTAMP = TIMESTAMP_DT)


p <- plot_ly(data = df_1sec_joined, x = ~TIMESTAMP) %>%
  # DT Truth (Black Line)
  add_lines(y = ~PM10_DT, 
            name = 'DT PM10 (Truth x1000)', 
            line = list(color = 'black', width = 1.5)) %>%
  # DS Raw Sensor (Red Dotted Line)
  add_lines(y = ~PM10_DS, 
            name = 'DS PM10 (Raw Sensor)', 
            line = list(color = 'red', width = 1, dash = 'dot')) %>%
  layout(
    title = "High-Resolution (1-sec) PM10: DT Truth vs. DS Sensor",
    xaxis = list(title = "Time"),
    yaxis = list(title = "PM10 (µg/m³)"),
    hovermode = "x unified",
    legend = list(orientation = 'h', y = -0.2),
    # Added a rangeslider so you can navigate the high-res data easily
    xaxis = list(rangeslider = list(visible = TRUE))
  )

p


#######Time series 1min Raw


# 1. Create the interactive plot
p <- plot_ly(data = cal_df, x = ~TIMESTAMP) %>%
  # Add the DT (Truth) line
  add_lines(y = ~PM10_DT, 
            name = 'DT PM10 (Truth)', 
            line = list(color = 'black', width = 2)) %>%
  # Add the DS (Sensor) line
  add_lines(y = ~PM10_DS, 
            name = 'DS PM10 (Raw Sensor)', 
            line = list(color = 'red', width = 1, dash = 'dot')) %>%
  # Layout and Axis Labels
  layout(
    title = "PM10 Timeseries Comparison: DT Truth vs. DS Sensor",
    xaxis = list(title = "Time"),
    yaxis = list(title = "PM10 (µg/m³)"),
    hovermode = "x unified", # Shows both values when you hover
    legend = list(orientation = 'h', y = -0.2)
  )

# 2. Display the plot
p


#####Time series 1 min calibrated


# 1. Create the interactive plot
p <- plot_ly(data = cal_df, x = ~TIMESTAMP) %>%
  # Add the DT (Truth) line
  add_lines(y = ~PM10_DT, 
            name = 'DT PM10 (Truth)', 
            line = list(color = 'black', width = 2)) %>%
  # Add the DS (Sensor) line
  add_lines(y = ~PM10_Calibrated, 
            name = 'DS PM10 (Raw Sensor)', 
            line = list(color = 'red', width = 1, dash = 'dot')) %>%
  # Layout and Axis Labels
  layout(
    title = "PM10 Timeseries Comparison: DT Truth vs. DS Sensor",
    xaxis = list(title = "Time"),
    yaxis = list(title = "PM10 (µg/m³)"),
    hovermode = "x unified", # Shows both values when you hover
    legend = list(orientation = 'h', y = -0.2)
  )

# 2. Display the plot
p




################################################################################
#WIND SPEED CALIBRATION
################################################################################



# 1. Ensure the data is joined for the wind variables
# We use the same 'time_key' bridge to ensure they match perfectly
wind_cal_df <- inner_join(
  KS_aligned %>% mutate(time_key = as.character(TIMESTAMP)),
  DS_1min %>% mutate(time_key = as.character(TIMESTAMP)),
  by = "time_key", suffix = c("_KS", "_DS")
) %>%
  select(-time_key) %>%
  rename(TIMESTAMP = TIMESTAMP_KS)

# 2. Fit the Parametric Spline (KS is Truth, DS is Sensor)
# We use 'Wind Speed' from KS and 'WIND' from DS
wind_model <- lm(`Wind Speed` ~ ns(WIND, df = 3), data = wind_cal_df)

# 3. Predict the calibrated values
wind_cal_df$WIND_Calibrated <- predict(wind_model, newdata = wind_cal_df)


# Original Metrics (Raw DS vs KS Truth)
r2_wind_orig   <- cor(wind_cal_df$WIND, wind_cal_df$`Wind Speed`, use = "complete.obs")^2
rmse_wind_orig <- sqrt(mean((wind_cal_df$`Wind Speed` - wind_cal_df$WIND)^2, na.rm = TRUE))
bias_wind_orig <- mean(wind_cal_df$WIND - wind_cal_df$`Wind Speed`, na.rm = TRUE)

# Calibrated Metrics (Calibrated DS vs KS Truth)
r2_wind_cal   <- cor(wind_cal_df$WIND_Calibrated, wind_cal_df$`Wind Speed`, use = "complete.obs")^2
rmse_wind_cal <- sqrt(mean((wind_cal_df$`Wind Speed` - wind_cal_df$WIND_Calibrated)^2, na.rm = TRUE))
bias_wind_cal <- mean(wind_cal_df$WIND_Calibrated - wind_cal_df$`Wind Speed`, na.rm = TRUE)

wind_metrics_lab <- paste0(
  "Original: R² = ", round(r2_wind_orig, 3), 
  ", RMSE = ", round(rmse_wind_orig, 2), 
  ", Bias = ", round(bias_wind_orig, 2), "\n",
  "Calibrated: R² = ", round(r2_wind_cal, 3), 
  ", RMSE = ", round(rmse_wind_cal, 2), 
  ", Bias = ", round(bias_wind_cal, 2)
)


##Plot wind calibration

ggplot(wind_cal_df) +
  geom_point(aes(x = WIND, y = `Wind Speed`, color = "Original (Raw DS)"), alpha = 0.3) +
  geom_point(aes(x = WIND_Calibrated, y = `Wind Speed`, color = "Calibrated (New DS)"), alpha = 0.5) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "red") +
  annotate("label", x = Inf, y = -Inf, label = wind_metrics_lab, 
           hjust = 1.1, vjust = -0.5, size = 3.5, fill = "white", alpha = 0.8) +
  scale_color_manual(values = c("Original (Raw DS)" = "lightgrey", 
                                "Calibrated (New DS)" = "blue")) +
  labs(
    title = "Wind Speed Calibration: DS Sensor vs. KS Reference",
    x = "DS Wind Speed (Raw)",
    y = "KS Wind Speed (Reference Truth)",
    color = "Data Status"
  ) +
  theme_minimal()




####DustSonde Data CALIBRATION 2 04-26-26
#No wind data here, using kestrel infield for wind already

DS_df<- read_csv("/Users/jurado/Downloads/DATA_DustSonde_Calibration3.csv")




# A. Remove NA
DS_df <- na.omit(DS_df)

# B. Remove bad timestamps
DS_df<- DS_df %>%
  filter(TIMESTAMP != "NO_FIX")

# C. Convert types FIRST (this is critical)
DS_df <- DS_df %>%
  mutate(
    TIMESTAMP = as_datetime(TIMESTAMP),
    across(-TIMESTAMP, ~as.numeric(as.character(.)))
  ) %>%
  filter(!is.na(TIMESTAMP))   # remove failed parses

# D. Remove time outliers (use df_final, NOT df)
DS_df <- DS_df %>%
  mutate(
    time_num = as.numeric(TIMESTAMP),
    med_time = median(time_num)
  ) %>%
  filter(abs(time_num - med_time) < 12 * 3600) %>%
  dplyr::select(-time_num, -med_time) # Explicitly call dplyr

# E. Smooth AFTER cleaning
window_size <- 11

DS_df <- DS_df %>%
  mutate(across(where(is.numeric),
                ~rollmedian(., k = window_size, fill = "extend")))

#Convert Timestamp to local time


# "America/Denver" covers Mountain Time (including Daylight Savings)
DS_df$TIMESTAMP <- with_tz(DS_df$TIMESTAMP, tzone = "America/Denver")



####DustTrack Data

DT_df<- read_csv("/Users/jurado/Downloads/kitesonde_calibration_DSTRK_3.txt",skip=27)


#Remove the current 2nd row
DT_df <- DT_df[-1, ]


#TIMESTAMP
DT_df <- DT_df %>%
  mutate(
    # Use mdy_hms because your date is Month/Day/Year
    TIMESTAMP = mdy_hms(paste(Date, Time)),
    
    # Convert other columns to numeric (excluding the keys)
    across(-c(TIMESTAMP, Date, Time), ~as.numeric(as.character(.)))
  ) %>%
  filter(!is.na(TIMESTAMP)) %>%
  # Move TIMESTAMP to the front and drop old columns
  select(TIMESTAMP, everything(), -Date, -Time)

window_size <- 11

DT_df <- DT_df %>%
  mutate(across(where(is.numeric),
                ~rollmedian(., k = window_size, fill = "extend")))


#######For calibration 2, DT_df is 1 second ahead
# Overwrite the existing column
#DT_df <- DT_df %>%
#  dplyr::mutate(TIMESTAMP = TIMESTAMP - seconds(1))


###############################################################################
#TIME ALIGNMENT
###############################################################################

# Function to aggregate to 1-min means
get_1min_mean <- function(df) {
  df %>%
    mutate(TIMESTAMP = floor_date(TIMESTAMP, "1 minute")) %>%
    group_by(TIMESTAMP) %>%
    summarise(across(everything(), \(x) mean(x, na.rm = TRUE)), .groups = "drop")
}

# Apply to all three dataframes
DT_1min <- get_1min_mean(DT_df)
KS_1min <- get_1min_mean(KS_df)
DS_1min <- get_1min_mean(DS_df)


# Filter using character strings instead of POSIXct objects
DT_aligned <- DT_1min %>% 
  filter(as.character(TIMESTAMP) %in% as.character(DS_1min$TIMESTAMP))

KS_aligned <- KS_1min %>% 
  filter(as.character(TIMESTAMP) %in% as.character(DS_1min$TIMESTAMP))



DT_aligned <- DT_aligned %>%
  rename(PM4 = RESP)

# 1. Multiply DT PM columns by 1000 for unit conversion
DT_aligned <- DT_aligned %>%
  mutate(across(c(PM1, PM2.5, PM4, PM10), ~ . * 1000))

#PM
plot(DS_1min$PM10,DT_aligned$PM10)


###############################Calibration Model################################



# 1. Define the PM sizes
pm_sizes <- c("PM1", "PM2.5", "PM4", "PM10")
calibration_models <- list()

# 2. Re-create the joined calibration dataframe with updated units
cal_df <- inner_join(
  DT_aligned %>% mutate(time_key = as.character(TIMESTAMP)), 
  DS_1min %>% mutate(time_key = as.character(TIMESTAMP)), 
  by = "time_key", suffix = c("_DT", "_DS")
) %>%
  select(-time_key) %>%
  rename(TIMESTAMP = TIMESTAMP_DT)


# 3. Loop through: DT is TRUTH, DS is SENSOR
for(pm in pm_sizes) {
  dt_truth <- paste0(pm, "_DT")
  ds_sensor <- paste0(pm, "_DS")
  
  # Using a Natural Spline with 3 degrees of freedom (df). 
  # This allows for a gentle curve but prevents overfitting.
  form <- as.formula(paste(dt_truth, "~ ns(", ds_sensor, ", df = 3)"))
  
  calibration_models[[pm]] <- lm(form, data = cal_df)
}

# 3. Predict the calibrated values
for(pm in pm_sizes) {
  ds_sensor <- paste0(pm, "_DS")
  cal_df[[paste0(pm, "_Calibrated")]] <- predict(calibration_models[[pm]], newdata = cal_df)
}




# 1. Original Metrics (Raw DS vs DT Truth)
r2_orig   <- cor(cal_df$PM10_DS, cal_df$PM10_DT, use = "complete.obs")^2
rmse_orig <- sqrt(mean((cal_df$PM10_DT - cal_df$PM10_DS)^2, na.rm = TRUE))
bias_orig <- mean(cal_df$PM10_DS - cal_df$PM10_DT, na.rm = TRUE)

# 2. Calibrated Metrics (Calibrated DS vs DT Truth)
r2_cal   <- cor(cal_df$PM10_Calibrated, cal_df$PM10_DT, use = "complete.obs")^2
rmse_cal <- sqrt(mean((cal_df$PM10_DT - cal_df$PM10_Calibrated)^2, na.rm = TRUE))
bias_cal <- mean(cal_df$PM10_Calibrated - cal_df$PM10_DT, na.rm = TRUE)

# Create the expanded label string
metrics_lab <- paste0(
  "Original: R² = ", round(r2_orig, 3), 
  ", RMSE = ", round(rmse_orig, 1), 
  ", Bias = ", round(bias_orig, 1), "\n",
  "Calibrated: R² = ", round(r2_cal, 3), 
  ", RMSE = ", round(rmse_cal, 1), 
  ", Bias = ", round(bias_cal, 1)
)


ggplot(cal_df) +
  # 1. The Old Comparison
  geom_point(aes(x = PM10_DS, y = PM10_DT, color = "Original (Raw DS)"), 
             alpha = 0.3) +
  
  # 2. The New Comparison
  geom_point(aes(x = PM10_Calibrated, y = PM10_DT, color = "Calibrated (New DS)"), 
             alpha = 0.5) +
  
  # 3. The 1:1 Reference Line
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "red", size = 0.8) +
  
  # 4. Add the Metrics Box (positioning it in the bottom right)
  annotate("label", x = Inf, y = -Inf, label = metrics_lab, 
           hjust = 1.1, vjust = -0.5, size = 3.5, 
           fill = "white", alpha = 0.8) +
  
  # Styling and Labels
  scale_color_manual(values = c("Original (Raw DS)" = "lightgrey", 
                                "Calibrated (New DS)" = "blue")) +
  labs(
    title = "PM10 Calibration Check: DS Sensor vs. DT Truth",
    subtitle = "Including Net Bias, RMSE, and R² for unit-corrected data",
    x = "DS Sensor Reading (µg/m³)",
    y = "DT Reference Truth (µg/m³)",
    color = "Data Status"
  ) +
  theme_minimal()


#########Check time series for spikes, 1 sec######

DT_df<- DT_df %>%
  rename(PM4 = RESP)
# Ensure DT truth is in the correct units (x1000)
DT_1sec <- DT_df %>%
  mutate(
    TIMESTAMP = floor_date(TIMESTAMP, "1 second"),
    across(c(PM1, PM2.5, PM4, PM10), ~ . * 1000)
  )




# Ensure DS sensor is snapped to the second
DS_1sec <- DS_df %>%
  mutate(TIMESTAMP = floor_date(TIMESTAMP, "1 second"))

# Join on the character string to avoid the invisible POSIXct matching errors
df_1sec_joined <- inner_join(
  DT_1sec %>% mutate(time_key = as.character(TIMESTAMP)),
  DS_1sec %>% mutate(time_key = as.character(TIMESTAMP)),
  by = "time_key", suffix = c("_DT", "_DS")
) %>%
  select(-time_key) %>%
  rename(TIMESTAMP = TIMESTAMP_DT)


p <- plot_ly(data = df_1sec_joined, x = ~TIMESTAMP) %>%
  # DT Truth (Black Line)
  add_lines(y = ~PM10_DT, 
            name = 'DT PM10 (Truth x1000)', 
            line = list(color = 'black', width = 1.5)) %>%
  # DS Raw Sensor (Red Dotted Line)
  add_lines(y = ~PM10_DS, 
            name = 'DS PM10 (Raw Sensor)', 
            line = list(color = 'red', width = 1, dash = 'dot')) %>%
  layout(
    title = "High-Resolution (1-sec) PM10: DT Truth vs. DS Sensor",
    xaxis = list(title = "Time"),
    yaxis = list(title = "PM10 (µg/m³)"),
    hovermode = "x unified",
    legend = list(orientation = 'h', y = -0.2),
    # Added a rangeslider so you can navigate the high-res data easily
    xaxis = list(rangeslider = list(visible = TRUE))
  )

p


#######Time series 1min Raw


# 1. Create the interactive plot
p <- plot_ly(data = cal_df, x = ~TIMESTAMP) %>%
  # Add the DT (Truth) line
  add_lines(y = ~PM10_DT, 
            name = 'DT PM10 (Truth)', 
            line = list(color = 'black', width = 2)) %>%
  # Add the DS (Sensor) line
  add_lines(y = ~PM10_DS, 
            name = 'DS PM10 (Raw Sensor)', 
            line = list(color = 'red', width = 1, dash = 'dot')) %>%
  # Layout and Axis Labels
  layout(
    title = "PM10 Timeseries Comparison: DT Truth vs. DS Sensor",
    xaxis = list(title = "Time"),
    yaxis = list(title = "PM10 (µg/m³)"),
    hovermode = "x unified", # Shows both values when you hover
    legend = list(orientation = 'h', y = -0.2)
  )

# 2. Display the plot
p


#####Time series 1 min calibrated


# 1. Create the interactive plot
p <- plot_ly(data = cal_df, x = ~TIMESTAMP) %>%
  # Add the DT (Truth) line
  add_lines(y = ~PM10_DT, 
            name = 'DT PM10 (Truth)', 
            line = list(color = 'black', width = 2)) %>%
  # Add the DS (Sensor) line
  add_lines(y = ~PM10_Calibrated, 
            name = 'DS PM10 (Raw Sensor)', 
            line = list(color = 'red', width = 1, dash = 'dot')) %>%
  # Layout and Axis Labels
  layout(
    title = "PM10 Timeseries Comparison: DT Truth vs. DS Sensor",
    xaxis = list(title = "Time"),
    yaxis = list(title = "PM10 (µg/m³)"),
    hovermode = "x unified", # Shows both values when you hover
    legend = list(orientation = 'h', y = -0.2)
  )

# 2. Display the plot
p

