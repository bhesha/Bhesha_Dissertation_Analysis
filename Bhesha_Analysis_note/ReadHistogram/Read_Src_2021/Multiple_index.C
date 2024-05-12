#include "TF1.h"
#include "TH1.h"
#include "TMath.h"
#include <iostream>
#include <string>
#include <TH1D.h>
#include <TFile.h>
#include <TCanvas.h>
#include <TPad.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TLine.h>
#include <fstream>
#include <vector>
#include "/home/dutta/Script_library/User_fit.h"

void Multiple_index(){
    gStyle->SetOptFit(111111);  
    Double_t h_min = 0.45;    // Maximum range of histogram (0.42,1.5) (0.5,1.19)
    Double_t h_max = 1.7;
    Double_t Ig_min = 0.6;
    Double_t Ig_max = 0.92;
    //TString Deuterium_cut = "/home/dutta/Documents/SRC_CT_Rho_Analysis/Ifarm_root_file/Systematic/Deuterium_data";
        //TString Deuterium_cut = "/home/dutta/Documents/SRC_CT_Rho_Analysis/Ifarm_root_file/Systematic/Carbon_data";
        TString Deuterium_cut = "/home/dutta/Documents/SRC_CT_Rho_Analysis/Ifarm_root_file/Systematic/Helium_data";
    TFile* file = new TFile(Deuterium_cut + ".root", "read");
    if (!file || file->IsZombie()) {
        std::cout << "Error opening file: " << Deuterium_cut << ".root" << std::endl;
        return;
    }
    std::cout << "File " << Deuterium_cut << ".root" << " opened successfully." << std::endl;

    std::vector<TH1F*> h_2Pi; // Declare a vector of histograms
    std::vector<Double_t> kinfit_CL_variations = {0.001, 0.0011, 0.0009};
    std::vector<Double_t> Pmiss_kinfit_variations = {0.300, 0.270, 0.330};
    std::vector<Double_t> Proton_kin_Theta_lowt = {25, 22.5, 27.5};
    std::vector<Double_t> Proton_kin_Theta_hight = {20, 18, 22};
    std::vector<Double_t> t_min_vector = {1.0, 1.2, 1.4, 1.8, 2.6, 3.4};
    std::vector<Double_t> t_max_vector = {1.2, 1.4, 1.8, 2.6, 3.4, 4.6};

   // Double_t t_min = t_min_vector[3];
   // Double_t t_max = t_max_vector[3];
    int print_count = 0;  
    //TCanvas *c1 = new TCanvas("c1", "c1",0,71,1920,1009);
    //c1->Divide(6,5);

    // Iterate over the indices of the vectors
for (size_t t_index = 0; t_index < t_min_vector.size(); t_index++) { // All bins of t_min
//for (size_t t_index = 0; t_index < 4; t_index++) { //first 4 bins
//for (size_t t_index = 4; t_index < t_min_vector.size(); t_index++) { //last 2 bins
    for (size_t i = 0; i < kinfit_CL_variations.size(); i++) {
        for (size_t j = 0; j < Pmiss_kinfit_variations.size(); j++) {
            for (size_t k = 0; k < Proton_kin_Theta_lowt.size(); k++) {
                Double_t kinfit_CL_cut = kinfit_CL_variations[i];
                Double_t Pmiss_kinfit_cut = Pmiss_kinfit_variations[j];
               // Double_t Proton_kin_Theta_cut = Proton_kin_Theta[k];
                double Proton_kin_Theta_cut = 0.0; //initalize proton_kin_Theta_Cut
            if (t_index == 5) {
        // Use high t variation for the range 3.4 - 4.6
        Proton_kin_Theta_cut = Proton_kin_Theta_hight[k];
      } else {
        // Use low t variation for other ranges
        Proton_kin_Theta_cut = Proton_kin_Theta_lowt[k];
      }
                double t_min = t_min_vector[t_index];
                double t_max = t_max_vector[t_index];

                // Construct the histogram name
                TString hist_name = Form("dHist:t-(%.1f-%.1f),CL > %.4f, Pmiss < %.2f ,Angle >%.1f", t_min, t_max, kinfit_CL_cut, Pmiss_kinfit_cut, Proton_kin_Theta_cut);
                TH1F* hist = (TH1F*)file->Get(hist_name);

                // Check if histogram is found
                if (!hist) {
                    std::cerr << "Histogram " << hist_name << " not found in the file." << std::endl;
                    continue;
                }
                std::cout << "Histogram " << hist_name << " found in the file." << std::endl;

             //   hist->SetLineColor(print_count + 1);
             //   int pad_index = print_count + 1;
             //   c1->cd(pad_index);
             //   hist->Draw();
                print_count++;
            }
        }
    }
}
    std::cout << "I am successful in retrieving those files." << std::endl;
    std::cout << "Total number of histograms are  " << print_count << std::endl;
  //  c1->Update();
}
