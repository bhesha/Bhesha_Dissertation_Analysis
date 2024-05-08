#include <iostream>
#include "TFile.h"
#include "TGraph.h"
#include "TGraphErrors.h"
#include "TCanvas.h"

void DSigma_dt() {
TFile* Carbon_file_data = TFile::Open("~/Documents/SRC_CT_Rho_Analysis/Ifarm_root_file/Graph_root/graph_c12_cross_section.root");   
TGraph* graphs_C12 = (TGraph*) Carbon_file_data->Get("Cross_section_C12");
//Divide the two graphs and create a new one with the errors
    TGraphErrors *gr_dsigma_C12 = new TGraphErrors();    
    for (int i = 0; i < graphs_C12->GetN(); i++) {
        double xval, yval, eyval;
        graphs_C12->GetPoint(i, xval, yval);
        eyval = graphs_C12->GetErrorY(i);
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


        gr_dsigma_C12->SetPoint(i, xval, yval);
        gr_dsigma_C12->SetPointError(i, 0, eyval);
    }
       
       gr_dsigma_C12->GetXaxis()->SetTitle("|t| (GeV^{2})");
      gr_dsigma_C12->SetTitle("#frac{d#sigma}{dt} (pb/GeV^{2}) vs |t| for carbon");
      gr_dsigma_C12->GetYaxis()->SetTitle("#frac{d#sigma}{dt} (pb/GeV^{2})");
    
    // Set the name and style of the graph
    gr_dsigma_C12->SetName("dsigma_dt_carbon");
   // gr_dsigma_he->SetNameSize(0.04);
    gr_dsigma_C12->SetMarkerStyle(33);
    gr_dsigma_C12->SetMarkerColor(2);
    gr_dsigma_C12->SetMarkerSize(1.5);
       
        gr_dsigma_C12->GetYaxis()->CenterTitle();
        gr_dsigma_C12->GetXaxis()->CenterTitle();
     TCanvas *c1 = new TCanvas("c1", "cross_section");
     gr_dsigma_C12->Draw("APE");
     TFile *new_file = new TFile("~/Documents/SRC_CT_Rho_Analysis/Ifarm_root_file/Graph_root/graph_c12_dsigma.root", "recreate");
    gr_dsigma_C12->Write();
    new_file->Close();

    
}

