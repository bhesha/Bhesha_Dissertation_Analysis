#include <iostream>
#include "TFile.h"
#include "TGraph.h"
#include "TGraphErrors.h"
#include "TCanvas.h"

void DSigma_dt() {
TFile* Helium_file_data = TFile::Open("~/Documents/SRC_CT_Rho_Analysis/Ifarm_root_file/Graph_root/graph_He_cross_section.root");   
TGraph* graphs_He4 = (TGraph*) Helium_file_data->Get("Cross_section_He4");
//Divide the two graphs and create a new one with the errors
    TGraphErrors *gr_dsigma_he = new TGraphErrors();    
    for (int i = 0; i < graphs_He4->GetN(); i++) {
        double xval, yval, eyval;
        graphs_He4->GetPoint(i, xval, yval);
        eyval = graphs_He4->GetErrorY(i);
        // Divide the y-value by the corresponding factor
         if (i == 0) {
            yval /= 0.4;    //   double xq ={0.025,0.025,0.155,0.4,0.45,0.75,0.75};
            eyval /= 0.4;
        } else if (i == 1) {
            yval /= 0.4;
            eyval /= 0.4;
        } else if (i == 2) {
            yval /= 0.8;
            eyval /= 0.8;
        } else if (i == 3) {
            yval /= 0.8;
            eyval /= 0.8;
        
        } else if (i == 4) {
            yval /= 1.2;
            eyval /= 1.2;
        
        } 


        gr_dsigma_he->SetPoint(i, xval, yval);
        gr_dsigma_he->SetPointError(i, 0, eyval);
    }
       
       gr_dsigma_he->GetXaxis()->SetTitle("|t| (GeV^{2})");
      gr_dsigma_he->SetTitle("#frac{d#sigma}{dt} (pb/GeV^{2}) vs |t| for helium");
      gr_dsigma_he->GetYaxis()->SetTitle("#frac{d#sigma}{dt} (pb/GeV^{2})");
    
    // Set the name and style of the graph
    gr_dsigma_he->SetName("dsigma_dt_helium");
   // gr_dsigma_he->SetNameSize(0.04);
    gr_dsigma_he->SetMarkerStyle(33);
    gr_dsigma_he->SetMarkerColor(kBlack);
    gr_dsigma_he->SetMarkerSize(1.5);
       
        gr_dsigma_he->GetYaxis()->CenterTitle();
        gr_dsigma_he->GetXaxis()->CenterTitle();
     TCanvas *c1 = new TCanvas("c1", "cross_section");
     gr_dsigma_he->Draw("APE");
     TFile *new_file = new TFile("~/Documents/SRC_CT_Rho_Analysis/Ifarm_root_file/Graph_root/graph_He_dsigma.root", "recreate");
    gr_dsigma_he->Write();
    new_file->Close();

    
}

