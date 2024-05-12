# Fit Extraction

## Overview

1. **Navigate to the 'check_for_errors' folder**
   - This will help you understand the final script for writing a fit to a .csv file.
   - This script allows you to check the overall loop and verify your results with a simple script.
   - These scripts are meant to ensure the complex script works as desired.

2. **Navigate to the 'Read_Src_2021' folder**
   - **Contents:** Three bash scripts are present: `run_overall_data.sh`, `run_overall_sim.sh`, and `run_overall_thrown.sh`.
   - These scripts loop over the targets, fit the histogram, and save the overall output.

### How does the script work?

   A. **Data**
   
  For the data, I will be using the combination of three fitting scripts. The first script works up to a trange of 2.6. The second script will work for the 2.6-3.4 tmin range, 
  and the third script will work for the last bin. Then, using the `cat` command in Linux to merge the output to the final CSV file which includes all the fits.
      
   | t_min | t_max | Signal                   | Background1             | Background2 |
   |-------|-------|--------------------------|-------------------------|-------------|
   | 1.0   | 1.2   | Relativistic Breit–Wigner | first order polynomial | f2 meson    |
   | 1.2   | 1.4   | Relativistic Breit–Wigner | first order polynomial | f2 meson    |
   | 1.4   | 1.8   | Relativistic Breit–Wigner | first order polynomial | f2 meson    |
   | 1.8   | 2.6   | Relativistic Breit–Wigner | first order polynomial | f2 meson    |
   | 2.6   | 3.4   | Relativistic Breit–Wigner | second order polynomial | None        |
   | 3.4   | 4.6   | Relativistic Breit–Wigner | second order polynomial | None        |

   B. **Reconstruction Simulation**
   
  For the reconstruction simulation, I will be using the combination of two fitting scripts. The first script works up to the range of 2.6. The second script will work for the 2.6-3.4 tmin range, 
  and the third script will work for the last bin. Then, using the `cat` command in Linux to merge the output to the final CSV file which includes all the fits.
      
  | t_min | t_max | Signal                   | Background1             |
  |-------|-------|--------------------------|-------------------------|
  | 1.0   | 1.2   | Relativistic Breit–Wigner | None                    |
  | 1.2   | 1.4   | Relativistic Breit–Wigner | None                    |
  | 1.4   | 1.8   | Relativistic Breit–Wigner | None                    |
  | 1.8   | 2.6   | Relativistic Breit–Wigner | None                    |
  | 2.6   | 3.4   | Relativistic Breit–Wigner | None                    |
  | 3.4   | 4.6   | Relativistic Breit–Wigner | first order polynomial |
