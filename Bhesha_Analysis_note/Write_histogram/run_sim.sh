#!/bin/bash
# Sim_D2_Flat.root ,Sim_He4_Flat.root and #Sim_C12_Flat.root are the flat root processed from DSelector.
DEUTERIUM_SIM="Sim_D2_Flat.root"
OUTPUT_SIM="Deuterium_sim_root"
echo "Opening :${DEUTERIUM_SIM} and writing output to ${OUTPUT_SIM}"
root -l -b -q 'Write_Sim_histogram.C("'$DEUTERIUM_SIM'","'$OUTPUT_SIM'")'

HELIUM="Sim_He4_Flat.root"
OUTPUT="Helium_sim.root" 
echo "Opening :${HELIUM} and writing output to ${OUTPUT}"
root -b -l -q 'Write_Sim_histogram.C("'$HELIUM'","'$OUTPUT'")'

CARBON="Sim_C12_Flat.root"
OUTPUT="Carbon_sim.root" 
echo "Opening :${CARBON} and writing output to ${OUTPUT}"
root -b -l -q 'Write_Sim_histogram.C("'$CARBON'","'$OUTPUT'")'
