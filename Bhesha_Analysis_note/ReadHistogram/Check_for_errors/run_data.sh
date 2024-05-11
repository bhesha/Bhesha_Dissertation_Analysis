#!/bin/bash

### Behsha ji ko mathi
DEUTERIUM="/home/dutta/Documents/SRC_CT_Rho_Analysis/Ifarm_root_file/Systematic/Deuterium_data";
OFNAME="D2_output_yield1.csv" 
root -b -l -q 'data_fit1.C("'$DEUTERIUM'","'$OFNAME'")'

HELIUM="/home/dutta/Documents/SRC_CT_Rho_Analysis/Ifarm_root_file/Systematic/Helium_data";
OFNAME="He4_output_yield1.csv" 
root -b -l -q 'data_fit1.C("'$HELIUM'","'$OFNAME'")'

#
CARBON="/home/dutta/Documents/SRC_CT_Rho_Analysis/Ifarm_root_file/Systematic/Carbon_data";
OFNAME="C12_output_yield1.csv" 
root -b -l -q 'data_fit1.C("'$CARBON'","'$OFNAME'")'


