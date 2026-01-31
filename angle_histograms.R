# For both trajectories (from parameters trained with binning and parameters
# trained without), make a histogram of the angles, in the first picosecond and
# the last picosecond (assuming 10 fs per frame, so first vs last 100 frames)
library(tidyverse)
library(cowplot)
theme_set(theme_cowplot() + theme(
    # White background, to replace the default transparent background
    plot.background = element_rect(fill = 'white', color = NA)
    ))
# Size of plots for use in powerpoint
powerpoint_height = unit(5.36, 'in')
powerpoint_width_half = unit(6.22, 'in')
powerpoint_width_full = unit(12.62, 'in')

angles_types <- cols( 
    frame = col_double(), 
    angle_type = col_character(), 
    center_index = col_double(), 
    center_symbol = col_character(), 
    nbr1_index = col_double(), 
    nbr1_symbol = col_character(), 
    nbr2_index = col_double(), 
    nbr2_symbol = col_character(), 
    angle_deg = col_double(), 
    r_center_nbr1 = col_double(), 
    r_center_nbr2 = col_double(), 
    r_nbr1_nbr2 = col_double() 
)
Cd68Se55_binning_10fs_angles <- read_csv('Cd68Se55_binning_10fs_angles.csv', col_types = angles_types)

Cd68Se55_no_binning_10fs_angles <- read_csv('Cd68Se55_no_binning_10fs_angles.csv', col_types = angles_types)

angles <- dplyr::bind_rows(
        binning = Cd68Se55_binning_10fs_angles,
        no_binning = Cd68Se55_no_binning_10fs_angles,
        .id = 'training_type') |>
    group_by(training_type) |>
    mutate(beginning = frame <= 100,
           end = frame > max(frame) - 100) |>
    ungroup()

fd_binwidth <- function(xs) 2*IQR(xs)/length(xs)^(1/3)
angle_histograms <- angles |>
    filter(angle_type == 'Cd-Se-Cd') |>
    filter(beginning | end) |>
    mutate(segment = if_else(beginning, 'first ps', 'last ps')) |>
    ggplot(aes(x = angle_deg)) +
    facet_grid(training_type ~ segment) +
    geom_histogram(binwidth = fd_binwidth) +
    ggtitle('Cd-Se-Cd angles')
ggsave('angle_histograms.png', angle_histograms,
       height = powerpoint_height, width = powerpoint_width_half)
