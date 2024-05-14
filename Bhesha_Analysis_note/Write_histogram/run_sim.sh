#!/bin/bash
# Sim_D2_Flat.root ,Sim_He4_Flat.root and #Sim_C12_Flat.root are the flat root processed from DSelector.
DEUTERIUM_SIM="Sim_D2_Flat.root"
OUTPUT_SIM="Deuterium_sim_root"
echo "Openinng :${DEUTERIUM_SIM} and writing output to ${OUTPUT_SIM}"
root -l -b -q 'Write_data_histogram.C("'$DEUTERIUM_SIM'","'$OUTPUT_SIM'")'

HELIUM="Sim_He4_Flat.root"
OUTPUT="Helium_sim.root" 
echo "Openinng :${HELIUM} and writing output to ${OUTPUT}"
root -b -l -q 'Write_data_histogram.C("'$HELIUM'","'$OUTPUT'")'

CARBON="Sim_C12_Flat.root"
OUTPUT="Carbon_sim.root" 
echo "Openinng :${CARBON} and writing output to ${OUTPUT}"
root -b -l -q 'Write_data_histogram.C("'$CARBON'","'$OUTPUT'")'
