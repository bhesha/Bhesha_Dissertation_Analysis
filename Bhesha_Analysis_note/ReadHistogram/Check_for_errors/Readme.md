 # Histogram Fit Quality Testing Scripts

This repository contains several scripts designed to test the quality of fits of histograms. Each script serves a specific purpose and utilizes different methods to analyze histogram data.

## A) One_Array_method.C

This script employs an array-based method to analyze histograms, similar to early stages of analysis.

## B) One_Vector_method.C

An alternate version of One_Array_method.C, this script utilizes a vector loop method to analyze histograms.

## C) Multiple_vector_method.C

An extension of One_Vector_method.C, this script focuses on selected bins of histograms and outputs the results. However, it has a disadvantage in output naming convention, as detailed in the script comments.

Histogram Integral,Error
//h_2Pi1 integral: 88873 +/- 365
//h_2Pi2 integral: 89602 +/- 368
//h_2Pi3 integral: 87968 +/- 362
//h_2Pi4 integral: 81786 +/- 348   So, It dosent give information about h_2Pi1 vector.

To overcome this issue I tried to make another script which can output 
t_min,  t_max,    CL, Pmiss, Angle, Signal, error 
//1, 1.2, 0.001, 0.3, 25, 90828, 377
//1, 1.2, 0.001, 0.3, 22.5, 91575, 380
//1, 1.2, 0.001, 0.3, 27.5, 89899, 374

## D) Using_Struct_Method.C

This script introduces a struct-based method  and use of functions to save all relevant information for analysis for a particular range of parameters.

## E) Multiple_tbin_Method.C

Similar to Using_Struct_Method.C, this script extends the analysis loop for a wider range of parameters.

## F) Data_fit1.C

This script is designed to run for all histograms. It utilizes a combination of a bash script and a C++ script to obtain fit results.

