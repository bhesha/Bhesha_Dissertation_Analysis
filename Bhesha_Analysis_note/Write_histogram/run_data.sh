#!/bin/bash
# Data_D2_Flat1.root, Data_He4_Flat1.root and Data_C12_Flat1.root are output flat trees from the DSelector.

DEUTERIUM="Data_D2_Flat1.root"
OUTPUT="Deuterium_data.root" 
echo "Openinng :${DEUTERIUM} and writing output to ${OUTPUT}"
root -b -l -q 'Write_data_histogram.C("'$DEUTERIUM'","'$OUTPUT'")'

HELIUM="Data_He4_Flat1.root"
OUTPUT="Helium_data.root" 
echo "Openinng :${HELIUM} and writing output to ${OUTPUT}"
root -b -l -q 'Write_data_histogram.C("'$HELIUM'","'$OUTPUT'")'

CARBON="Data_C12_Flat1.root"
OUTPUT="Carbon_data.root" 
echo "Openinng :${CARBON} and writing output to ${OUTPUT}"
root -b -l -q 'Write_data_histogram.C("'$CARBON'","'$OUTPUT'")'

