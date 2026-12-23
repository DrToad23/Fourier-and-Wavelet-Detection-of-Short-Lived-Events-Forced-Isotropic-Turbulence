# Fourier-and-Wavelet-Detection-of-Short-Lived-Events-Forced-Isotropic-Turbulence
The goal of this study was to utilize Fourier analysis theory to analyze signals containing abrupt changes, isolated spikes, or short transient events. Through the comparison of both Fourier and wavelet representations, the representation that better identified both the time and scale of an event
The goal of this study was to utilize Fourier analysis theory to analyze signals containing 
abrupt changes, isolated spikes, or short transient events. Through the comparison of both 
Fourier and wavelet representations, the representation that better identified both the time and 
scale of an event was determined. R programming was used to assist with this project. 
The JHTDB Forced Isotropic Turbulence dataset that was used for this study was obtained 
through public access via John Hopkins University. “Direct numerical simulation (DNS) using 
1,0243 nodes. Navier-Stokes is solved using a pseudo-spectral method. Energy is injected by 
keeping constant the total energy in shells such that |k| is less or equal to 2. After the simulation 
has reached a statistical stationary state, 5,028 frames of data with 3 velocity components and 
pressure are stored in the database. Extra time frames at the beginning and at the end have been 
added to be used for temporary interpolations. The Taylor-scale Reynolds number fluctuates 
around Rλ ~ 433. There is one dataset ("coarse") with 5028 timesteps available, for time t 
between 0 and 10.056 (the frames are stored at every 10 time-steps of the DNS). Intermediate 
times can be queried using temporal interpolation. There is another dataset ("fine") that stores 
every single time-step of the DNS, for testing purposes. Times available are for t between 0.0002 
and 0.0198)” (Johns). 
``
The first step was to read in the frames of data to be analyzed. 4096 samples were 
imputed into R (John Hopkins University limits the number of frames that can be downloaded, 
on a public access basis at 4,096). Original data can be seen in Figure 1 (Johns). Mathematical 
Deviations for the uniform Sampling/change of time calculations can be seen in Figure 2.Since we were dealing with Turbulence Analysis, we were more interested in the fluctuating component, which is known as the Reynolds‘ decomposition (Turbulence). The next step was the Fourier Analysis (transforms) for both the forward and reversed signals (velocity values were not changed, just the temporal ordering). Next, the Fourier Power spectrums were calculated to obtain a Fourier baseline. Mathematical Deviations for the Fourier Power Spectrum can be seen in Figure 3. A comparison of said Fourier Power spectrums can be visualized via Figure 4. the Fourier Power spectrums were not able to distinguish the original temporal ordering from its time reversal, therefore providing a Fourier baseline (Lecture). Where we looked at every Fourier frequency (K) and obtained the largest absolute difference and the mean absolute difference between the forward and reversed power spectra, thus showing that the forward and reversed power spectra were numerically identical. Next, we analyzed the signals via Wavelets Transform where a strong localized transient event was detected as can be seen in Figure 5 (A). 

Discussion: 
The Wavelet transform representation was better at identifying both the time and scale of a 
transient event, compared to the Fourier representation (Power spectrum). The Wavelet 
transform was able to provide frequency information, scale information, and time of the event, 
whereas the Fourier representation was not able to provide scale information or time of the event. 

Work Cited:
Johns Hopkins Turbulence Databases (JHTDB). [cited 2026 Oct 3]. Available from: 
https://turbulence.pha.jhu.edu/forced_isotropic_turbulence.aspx.
Turbulence is a ubiquitous phenomenon in environmental fluid mechanics that. [cited 2026 
Oct 3]. Available from: https://ocw.mit.edu/courses/1-061-transport-processes-in-theenvironment-fall-2008/d63b88158634db61d2715480d7b7da4d_turbulent.pdf.
Lecture 9: DFT Data Analysis, power spectrum c⃝christopher S. bretherton. [cited 2026 Oct 
3]. Available from: https://atmos.uw.edu/~breth/classes/AS552/lect/lect09.pdf.
A practical guide to wavelet analysis in: Bulletin of the American Meteorological Society 
Volume 79 issue 1 (1998). [cited 2026 Oct 3]. Available from: 
https://journals.ametsoc.org/view/journals/bams/79/1/1520-
0477_1998_079_0061_apgtwa_2_0_co_2.xml?tab_body=fulltext-display.

R code:
data <- read.csv(file.choose())
# Check column names
names(data)
# Extract time and x-velocity
t <- data$time
u <- data$ux
# Total duration
T <- max(t) - min(t)
plot(
 t,
 u,
 type = "l",
 col = "black",
 lwd = 1,
 xlab = "Time (s)",
 ylab = expression(u[x](t)),
 main = "Original x-Velocity Signal"
)
length(u)
range(t)
# Sampling interval
dt <- mean(diff(t))

# Number of observations
N <- length(u)
# Sampling frequency
fs <- 1 / dt
cat("Number of samples:", N, "\n")
cat("Sampling interval:", dt, "\n")
cat("Sampling frequency:", fs, "\n")
cat("Total duration:", T, "\n")
F <- fft(u)
# Frequency vector
freq <- (0:(N - 1)) / (N * dt)
# Power spectrum
power <- Mod(F)^2
# Positive frequencies
half <- 2:(N / 2)
u_fluct <- u - mean(u)
# Forward signal
u_forward <- u_fluct
# Reverse signal
u_reverse <- rev(u_fluct)

F_forward <- fft(u_forward)
F_reverse <- fft(u_reverse)
# Power spectra
power_forward <- Mod(F_forward)^2
power_reverse <- Mod(F_reverse)^2
# Frequency vector
freq <- (0:(N - 1)) / (N * dt)
# Positive, non-zero frequencies
half <- 2:(N / 2)
plot(
 freq[half],
 power_forward[half],
 type = "l",
 log = "xy",
 col = "blue",
 xlab = "Frequency",
 ylab = "Power",
 main = "Forward vs Reverse Fourier Power"
)
lines(
 freq[half],
 power_reverse[half],
 col = "red"
)
legend(
 "topright",
 legend = c("Forward", "Reverse"),
 col = c("blue", "red"),
 lty = 1
)

# Numerical comparison
max(abs(power_forward - power_reverse))
mean(abs(power_forward - power_reverse))
# Install WaveletComp if necessary:
# install.packages("WaveletComp")
library(WaveletComp)
# ------------------------------------------------------------
# Create data frames for wavelet analysis
# ------------------------------------------------------------
wavelet_forward_data <- data.frame(
 time = t,
 velocity = u_forward
)
wavelet_reverse_data <- data.frame(
 time = t,
 velocity = u_reverse
)
cat("\n================ WAVELET ANALYSIS ================\n")
cat("Performing CWT on forward signal...\n")
wt_forward <- analyze.wavelet(
 wavelet_forward_data,
 my.series = "velocity",

 loess.span = 0,
 dt = dt,
 dj = 1 / 12,
 lowerPeriod = 2 * dt,
 upperPeriod = T / 2,
 make.pval = TRUE,
 n.sim = 100
)
cat("Performing CWT on reversed signal...\n")
wt_reverse <- analyze.wavelet(
 wavelet_reverse_data,
 my.series = "velocity",
 loess.span = 0,
 dt = dt,
 dj = 1 / 12,
 lowerPeriod = 2 * dt,
 upperPeriod = T / 2,
 make.pval = TRUE,
 n.sim = 100
)
wt.image(
 wt_forward,
 color.key = "quantile",
 main = "Wavelet Power Spectrum - Forward Signal",
 legend.params = list(
 lab = "Wavelet Power"
 )
)
power_forward_wavelet <- wt_forward$Power
power_reverse_wavelet <- wt_reverse$Power
# Wavelet periods/scales
periods_forward <- wt_forward$Period

periods_reverse <- wt_reverse$Period
# Wavelet time axis
wavelet_time <- wt_forward$axis.1
# Check dimensions
dim(power_forward_wavelet)
length(periods_forward)
length(wavelet_time)
max_location_forward <- which(
 power_forward_wavelet ==
 max(power_forward_wavelet, na.rm = TRUE),
 arr.ind = TRUE
)
row_forward <- max_location_forward[1, 1]
col_forward <- max_location_forward[1, 2]
strongest_power_forward <- power_forward_wavelet[
 row_forward,
 col_forward
]
strongest_period_forward <- periods_forward[row_forward]
strongest_time_forward <- wavelet_time[col_forward]
strongest_frequency_forward <- 1 / strongest_period_forward
cat("\n========================================\n")
cat("STRONGEST FORWARD WAVELET EVENT\n")
cat("========================================\n")

cat(
 "Wavelet time:",
 strongest_time_forward,
 "\n"
)
cat(
 "Period / Scale:",
 strongest_period_forward,
 "\n"
)
cat(
 "Frequency:",
 strongest_frequency_forward,
 "\n"
)
cat(
 "Wavelet Power:",
 strongest_power_forward,
 "\n"
)
max_location_reverse <- which(
 power_reverse_wavelet ==
 max(power_reverse_wavelet, na.rm = TRUE),
 arr.ind = TRUE
)
row_reverse <- max_location_reverse[1, 1]
col_reverse <- max_location_reverse[1, 2]
strongest_power_reverse <- power_reverse_wavelet[
 row_reverse,
 col_reverse

]
strongest_period_reverse <- periods_reverse[row_reverse]
strongest_time_reverse <- wavelet_time[col_reverse]
strongest_frequency_reverse <- 1 / strongest_period_reverse
cat("\n========================================\n")
cat("STRONGEST REVERSED WAVELET EVENT\n")
cat("========================================\n")
cat(
 "Wavelet time:",
 strongest_time_reverse,
 "\n"
)
cat(
 "Period / Scale:",
 strongest_period_reverse,
 "\n"
)
cat(
 "Frequency:",
 strongest_frequency_reverse,
 "\n"
)
cat(
 "Wavelet Power:",
 strongest_power_reverse,
 "\n"
)

strongest_events <- data.frame(
 Signal = c(
 "Forward",
 "Reversed"
 ),
 
 Time = c(
 strongest_time_forward,
 strongest_time_reverse
 ),
 
 Period = c(
 strongest_period_forward,
 strongest_period_reverse
 ),
 
 Frequency = c(
 strongest_frequency_forward,
 strongest_frequency_reverse
 ),
 
 Wavelet_Power = c(
 strongest_power_forward,
 strongest_power_reverse
 )
)
print(strongest_events)
forward_physical_time <- t[col_forward]
reverse_physical_index <- N + 1 - col_reverse
reverse_original_time <- t[reverse_physical_index]

expected_reverse_time <- T - forward_physical_time
time_difference <- abs(
 reverse_original_time -
 expected_reverse_time
)
period_difference <- abs(
 strongest_period_forward -
 strongest_period_reverse
)
power_difference <- abs(
 strongest_power_forward -
 strongest_power_reverse
)
cat("\n========================================\n")
cat("FORWARD vs REVERSED COMPARISON\n")
cat("========================================\n")
cat(
 "Forward physical time:",
 forward_physical_time,
 "\n"
)
cat(
 "Reversed physical time:",
 reverse_original_time,
 "\n"
)
cat(
 "Expected reversed time:",
 expected_reverse_time,
 "\n"

)
cat(
 "Time-location difference:",
 time_difference,
 "\n"
)
cat(
 "Period difference:",
 period_difference,
 "\n"
)
cat(
 "Wavelet-power difference:",
 power_difference,
 "\n"
)
forward_events <- expand.grid(
 Scale_Index = 1:nrow(power_forward_wavelet),
 Time_Index = 1:ncol(power_forward_wavelet)
)
forward_events$Power <- as.vector(
 power_forward_wavelet
)
forward_events$Time <- wavelet_time[
 forward_events$Time_Index
]
forward_events$Period <- periods_forward[
 forward_events$Scale_Index

]
forward_events$Frequency <- 1 /
 forward_events$Period
# Sort by wavelet power
forward_events <- forward_events[
 order(-forward_events$Power),
]
# Select top 10
top10_forward <- head(
 forward_events,
 10
)
rownames(top10_forward) <- NULL
print(top10_forward)
number_events <- 10
minimum_separation <- 0.05
candidate_events <- forward_events
candidate_events <- candidate_events[
 order(-candidate_events$Power),
]
detected_events <- data.frame()
for (i in 1:nrow(candidate_events)) {
 

 candidate_time <- candidate_events$Time[i]
 
 if (nrow(detected_events) == 0) {
 
 accept_event <- TRUE
 
 } else {
 
 time_distance <- abs(
 detected_events$Time - candidate_time
 )
 
 accept_event <- all(
 time_distance >= minimum_separation
 )
 }
 
 if (accept_event) {
 
 detected_events <- rbind(
 detected_events,
 candidate_events[i, ]
 )
 }
 
 if (nrow(detected_events) >= number_events) {
 break
 }
}
rownames(detected_events) <- NULL
print(detected_events)
plot(
 t,
 u_fluct,
 type = "l",
 col = "black",

 lwd = 1,
 xlab = "Time (s)",
 ylab = expression(u^prime(t)),
 main = "Detected High-Power Wavelet Events"
)
detected_signal_values <- approx(
 t,
 u_fluct,
 xout = detected_events$Time
)$y
points(
 detected_events$Time,
 detected_signal_values,
 pch = 19,
 col = "red",
 cex = 1.2
)
text(
 detected_events$Time,
 detected_signal_values,
 labels = 1:nrow(detected_events),
 pos = 3,
 col = "red"
)
wt.image(
 wt_forward,
 color.key = "quantile",
 main = "Wavelet Power Spectrum with Detected Events",
 legend.params = list(
 lab = "Wavelet Power"
 )
)

points(
 detected_events$Time,
 detected_events$Period,
 pch = 19,
 col = "white",
 cex = 1.3
)
text(
 detected_events$Time,
 detected_events$Period,
 labels = 1:nrow(detected_events),
 pos = 3,
 col = "white"
)
forward_index <- col_forward
reverse_index <- N + 1 - forward_index
forward_time <- t[forward_index]
reverse_time <- t[reverse_index]
cat("\n============================================\n")
cat("DISCRETE SAMPLE MAPPING\n")
cat("============================================\n")
cat(
 "Forward index:",
 forward_index,
 "\n"
)

cat(
 "Forward time:",
 forward_time,
 
"
\n"
)
cat(
 "Corresponding reversed index:",
 reverse_index,
 
"
\n"
)
cat(
 "Corresponding reversed time:",
 reverse_time,
 
"
\n"
)
cat(
 "Time sum:",
 forward_time + reverse_time,
 
"
\n"
)
P <
- power_forward_wavelet
wavelet_t <
-
t
wavelet_period <
- periods_forward
max_index <
- which(
 P == max(P, na.rm = TRUE),
 arr.ind = TRUE )
peak_scale_index <
- max_index[1, 1]

peak_time_index <- max_index[1, 2]
peak_power <- P[
 peak_scale_index,
 peak_time_index
]
peak_time <- wavelet_t[
 peak_time_index
]
peak_period <- wavelet_period[
 peak_scale_index
]
peak_frequency <- 1 / peak_period
cat("\n============================================\n")
cat("LOCAL WAVELET PEAK\n")
cat("============================================\n")
cat(
 "Peak time:",
 peak_time,
 "\n"
)
cat(
 "Peak period:",
 peak_period,
 "\n"
)
cat(
 "Peak frequency:",
 peak_frequency,

 
"
\n"
)
cat(
 "Peak power:",
 peak_power,
 
"
\n"
)
window <
- 100
start_index <
- max(
 1,
 peak_time_index 
- window
)
end_index <
- min(
 length(t),
 peak_time_index + window )
local_time <
- t[
 start_index:end_index ]
local_power <
- P[
 peak_scale_index,
 start_index:end_index ]
plot(
 local_time,
 local_power,
 type = "l",

 lwd = 2,
 col = "blue",
 xlab = "Time (s)",
 ylab = "Wavelet Power",
 main = "Wavelet Power Around Strongest Event"
)
abline(
 v = peak_time,
 col = "red",
 lty = 2,
 lwd = 2
)
half_max <- peak_power / 2
above_half <- which(
 local_power >= half_max
)
if (length(above_half) > 0) {
 
 event_start_local <- local_time[
 min(above_half)
 ]
 
 event_end_local <- local_time[
 max(above_half)
 ]
 
 event_width <- event_end_local -
 event_start_local
 
} else {
 
 event_start_local <- NA
 event_end_local <- NA

 event_width <- NA
}
cat("\n============================================\n")
cat("LOCAL EVENT WIDTH\n")
cat("============================================\n")
cat(
 "Peak time:",
 peak_time,
 "\n"
)
cat(
 "Half-maximum:",
 half_max,
 "\n"
)
cat(
 "Event start:",
 event_start_local,
 "\n"
)
cat(
 "Event end:",
 event_end_local,
 "\n"
)
cat(
 "FWHM event width:",
 event_width,
 "\n"
)

plot(
 t,
 u_fluct,
 type = "l",
 col = "black",
 lwd = 1,
 xlab = "Time (s)",
 ylab = expression(u^prime(t)),
 main = "Wavelet
-Detected Transient Event"
)
# Highlight event boundaries
abline(
 v = event_start_local,
 col = "red",
 lty = 2,
 lwd = 2 )
abline(
 v = event_end_local,
 col = "red",
 lty = 2,
 lwd = 2 )
# Mark event centre
abline(
 v = peak_time,
 col = "blue",
 lwd = 2 )
legend(
 "topright",
 legend = c(
 "Fluctuating velocity",

 "Event boundaries",
 "Event centre"
 ),
 col = c(
 "black",
 "red",
 "blue"
 ),
 lty = c(
 1,
 2,
 
1
 ),
 lwd = c(
 1,
 2,
 
2
 
)
)
plot(
 local_time,
 local_power,
 type = "l",
 lwd = 2,
 col = "blue",
 xlab = "Time (s)",
 ylab = "Wavelet Power",
 main = "Strongest Wavelet Event and FWHM" )
abline(
 h = half_max,
 col = "gray40",
 lty = 2 )
abline(

 v = peak_time,
 col = "red",
 lwd = 2 )
if (!is.na(event_start_local)) {
 
 abline(
 v = event_start_local,
 col = "darkgreen",
 lty = 2,
 lwd = 2
 
)
 
 abline(
 v = event_end_local,
 col = "darkgreen",
 lty = 2,
 lwd = 2
 
)
 
 legend(
 "topright",
 legend = c(
 "Wavelet power",
 "Peak",
 "50% of peak",
 "FWHM boundaries"
 ),
 col = c(
 "blue",
 "red",
 "gray40",
 "darkgreen"
 ),
 lty = c(
 1,
 1,
 2,
 
2
 ),
 lwd = c(
 2,

 2,
 1,
 2
 )
 )
}
P_reverse <- power_reverse_wavelet
max_index_reverse <- which(
 P_reverse == max(P_reverse, na.rm = TRUE),
 arr.ind = TRUE
)
reverse_scale_index <- max_index_reverse[1, 1]
reverse_time_index <- max_index_reverse[1, 2]
reverse_peak_power <- P_reverse[
 reverse_scale_index,
 reverse_time_index
]
reverse_peak_period <- periods_reverse[
 reverse_scale_index
]
reverse_peak_frequency <- 1 /
 reverse_peak_period
# Wavelet-array time
reverse_wavelet_time <- wavelet_time[
 reverse_time_index
]
# Convert reversed wavelet time back to

# original physical time
reverse_peak_physical_time <- T -
 reverse_wavelet_time
cat("\n============================================\n")
cat("REVERSED WAVELET EVENT\n")
cat("============================================\n")
cat(
 "Reversed wavelet time:",
 reverse_wavelet_time,
 "\n"
)
cat(
 "Original physical time:",
 reverse_peak_physical_time,
 "\n"
)
cat(
 "Peak period:",
 reverse_peak_period,
 "\n"
)
cat(
 "Peak frequency:",
 reverse_peak_frequency,
 "\n"
)
cat(
 "Peak power:",
 reverse_peak_power,
 "\n"
)

cat("\n============================================\n")
cat("FINAL WAVELET SUMMARY\n")
cat("============================================\n")
cat(
 "Strongest forward event time:",
 peak_time,
 "s\n"
)
cat(
 "Strongest event period:",
 peak_period,
 "s\n"
)
cat(
 "Strongest event frequency:",
 peak_frequency,
 "Hz\n"
)
cat(
 "Strongest event power:",
 peak_power,
 "\n"
)
cat(
 "FWHM event width:",
 event_width,
 "s\n"
)
cat(
 "Corresponding reversed physical time:",
36
 reverse_peak_physical_time,
 "s
\n"
)
