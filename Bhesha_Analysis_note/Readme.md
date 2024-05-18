# Yield Extraction.

Instructions for Writing, Reading, Fitting, and Dumping Integrated Yields to `.csv` Files

## Overview

This project contains scripts for processing integrated yields from data and simulations. These scripts handle reading, writing, fitting, and exporting the data to `.csv` files for further processing.

## Steps

1. **Navigate to the `Write_histogram` Folder**
    - **Contents:** Two scripts are present: `Write_data_histogram.C` and `Write_Sim_histogram.C`.
    
    ### `Write_data_histogram.C`
    - **Setup:** Ensure that the header file is included and that the directories of root files are properly listed.
    - **Data Source:** Uses `filename.root` with `rho0_Tree`.
    - **Variables:** 
        - Confidence Level: `kinfit_Cl`
        - Invariant Mass of PiPlusPiMinus: `mass_2pi_kin`
        - Scaling Factor: `accidweight`
        - Beam Energy: `beam_energy`
        - Proton's Theta Angle: `Proton_kin_Theta `
        - Measured Vertex of the Proton: `Proton_meas_vertex`
        - `t_min`: Mandelstam variable (-).
        - Missing Momentum: `Pmiss_kinfit_cut`
    - **Base Selection Cuts:**
        - **Vertex Cut:** Range from 52 to 78.
        - **Pmiss:** Less than or equal to 300 MeV.
        - **Confidence Level:** Greater than 0.001.
        - **Beam Energy:** Greater than 6.5 GeV.
    - **Data Filling:** Fill invariant mass as a function of `t_min`.
          
            
- **Range of `t_min`:**
    | t_min | t_max | Proton angle |
    |-------|-------|--------------|
    | 1     | 1.2   | > 25 degree  |
    | 1.2   | 1.4   | > 25 degree  |
    | 1.4   | 1.8   | > 25 degree  |
    | 1.8   | 2.6   | > 25 degree  |
    | 2.6   | 3.4   | > 25 degree  |
    | 3.4   | 4.6   | > **20 degree**  |

- **Systematic Study:**
    For the systematic study, apply a 10% cut on confidence level, and proton's theta. For Missing Momentum we will differ +- 10 MeV
    Note that in the last t-bin (3.4–4.6), an angle cut greater than 20 is applied. For other bins, the angle cut is 25.
    
    | t_min | t_max | Proton angle | Confidence level | Missing Momentum |
    |-------|-------|--------------|------------------|------------------|
    | 1.0   | 1.2   |> (**25**, 27.5, 22.5) degree | > (**0.001**, 0.0011, 0.0009)  | < (**300**, 290, 310) MeV |
    | 1.2   | 1.4   |> (**25**, 27.5, 22.5) degree | > (**0.001**, 0.0011, 0.0009) | < (**300**, 290, 310) MeV |
    | 1.4   | 1.8   |> (**25**, 27.5, 22.5) degree | > (**0.001**, 0.0011, 0.0009)  | < (**300**, 290, 310) MeV |
    | 1.8   | 2.6   |> (**25**, 27.5, 22.5) degree | > (**0.001**, 0.0011, 0.0009)  | < (**300**, 290, 310) MeV |
    | 2.6   | 3.4   |> (**25**, 27.5, 22.5) degree | > (**0.001**, 0.0011, 0.0009) | < (**300**, 290, 310) MeV |
    | 3.4   | 4.6   |> (**20**, 27.5, 22.5) degree | > (**0.001**, 0.0011, 0.0009) | < (**300**, 290, 310) MeV |

    
    **Target Selection:**
    - We have three targets: helium, deuterium, and carbon.
    - To obtain output histograms for all targets, use the command:
        ```shell
        bash run_data.sh
        ```
    - Similarly, `Write_Sim_histogram.C` works for the simulation. The only extra cuts included are the trigger cuts.
  
     **Next Step:**
    - Save the output root files and follow the next folder `ReadHistogram`
