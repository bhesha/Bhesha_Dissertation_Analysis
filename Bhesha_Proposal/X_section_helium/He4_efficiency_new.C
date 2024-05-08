#include <TCanvas.h>
#include <TGraphErrors.h>
#include <TMultiGraph.h>
#include <TCanvas.h>
#include <TGraphErrors.h>

void He4_efficiency_new() {
    // Define the data
     double x[] = {1.1,1.3,1.6, 2.2, 3.0,4.0};

     double y[] = {4116137,1423008,772582,349375,153829,128141};     //thrown_data


   //double y2[] = {1802136,231952,78812,22547,11777,4876};        //observed helium_fit
   double y2[] = {1343285,459220,232075,78923,22712,11627};        //observed helium_fit only cut on proton
    // Create TGraphErrors objects for both sets of data
    TGraphErrors *graph1 = new TGraphErrors(6, x, y, 0, 0);
    TGraphErrors *graph2 = new TGraphErrors(6, x, y2, 0, 0);

    // Create a canvas
    TCanvas *c1 = new TCanvas("c1", "Yield Ratio");

    // Create a new TGraphErrors object for the ratio of the two graphs
    TGraphErrors *graph_ratio = new TGraphErrors();
    graph_ratio->SetTitle("Yield ratio of Truth vs Reconstructed MC for Helium");
    graph_ratio->SetMarkerStyle(20);
    graph_ratio->SetMarkerSize(1.2);
    graph_ratio->SetLineColor(kBlue);
    graph_ratio->SetMarkerColor(kBlue);
    graph_ratio->SetFillColor(0);

    // Loop through the points of the two graphs and calculate the ratio
    for (int i=0; i<6; i++) {
        double xval, yval, y1val, y2val, eyval, ey1val, ey2val;
        graph1->GetPoint(i, xval, y1val);
        graph2->GetPoint(i, xval, y2val);
        
        yval = y2val / y1val;
        
        graph_ratio->SetPoint(i, xval, yval);
        graph_ratio->SetPointError(i, 0, 0);
       // graph_ratio->SetPointError(i, ey1val, eyval);
    }

    // Set the axis labels and titles
    graph_ratio->GetXaxis()->SetTitle("|t| for helium");
    graph_ratio->GetYaxis()->SetTitle("Yield Ratio (Efficiency) using Relativistic Corrected MC");
    graph_ratio->GetYaxis()->CenterTitle();
    graph_ratio->GetXaxis()->CenterTitle();

    // Set the range for the X axis
    graph_ratio->GetXaxis()->SetLimits(1, 5);

    // Draw the ratio graph
    graph_ratio->Draw("APE");
    graph_ratio->SetName("graph_he_efficiency");

    // Show the canvas
    c1->Draw();

 TFile *new_file = new TFile("~/Documents/SRC_CT_Rho_Analysis/Ifarm_root_file/Graph_root/he_efficiency.root", "recreate");
    graph_ratio->Write();
    new_file->Close();

     }
