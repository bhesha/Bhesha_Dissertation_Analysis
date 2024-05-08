#include <TCanvas.h>
#include <TGraphErrors.h>
#include <TMultiGraph.h>
#include <TCanvas.h>
#include <TGraphErrors.h>

void D_efficiency_new() {
    // Define the data
     
     double x[] = {1.1,1.3,1.6, 2.2, 3.0,4.0};
   
     double y[] ={3628042,1207764,627223,265224,115039,94652};//thrown
     //double y2[] ={1664232,200111,64017,18069,9361,4020};// nocl All angle cut
     double y2[] ={1253429,410918,200181,64105,18181,9168};// nocl Proton Angle cut

    // Create TGraphErrors objects for both sets of data
    TGraphErrors *graph1 = new TGraphErrors(6, x, y, 0, 0);
    TGraphErrors *graph2 = new TGraphErrors(6, x, y2, 0, 0);
    // Create a canvas
    TCanvas *c1 = new TCanvas("c1", "Yield Ratio");
    // Create a new TGraphErrors object for the ratio of the two graphs
    TGraphErrors *graph_ratio = new TGraphErrors();
    graph_ratio->SetTitle("Yield ratio of Truth vs Reconstructed MC for Deuterium");
    graph_ratio->SetMarkerStyle(20);
    graph_ratio->SetMarkerSize(1.2);
    graph_ratio->SetLineColor(kRed);
    graph_ratio->SetMarkerColor(kRed);
    graph_ratio->SetFillColor(0);
     //   double xq ={0.025,0.025,0.155,0.4,0.45,0.75,0.75};
     
    // Loop through the points of the two graphs and calculate the ratio
    for (int i=0; i<6; i++) {
        double xval, yval, y1val, y2val, eyval, ey1val, ey2val;
        graph1->GetPoint(i, xval, y1val);
        graph2->GetPoint(i, xval, y2val);
       // ey1val = graph1->GetErrorY(i);
       // ey2val = graph2->GetErrorY(i);
        yval = y2val / y1val;
        //eyval = yval * sqrt(pow(ey2val/y2val, 2) + pow(ey1val/y1val, 2));
        graph_ratio->SetPoint(i, xval, yval);
        graph_ratio->SetPointError(i, 0, 0);
       // graph_ratio->SetPointError(i, ey1val, eyval);
    }

    // Set the axis labels and titles
    graph_ratio->GetXaxis()->SetTitle("|t|");
    graph_ratio->GetYaxis()->SetTitle("Yield Ratio (Efficiency) using Relativistic Corrected MC");
    graph_ratio->GetYaxis()->CenterTitle();
    graph_ratio->GetXaxis()->CenterTitle();

    // Set the range for the X axis
    graph_ratio->GetXaxis()->SetLimits(1, 5);

    // Draw the ratio graph
    graph_ratio->Draw("APE");
    graph_ratio->SetName("graph_D_efficiency");

    // Show the canvas
    c1->Draw();
    
 TFile *new_file = new TFile("~/Documents/SRC_CT_Rho_Analysis/Ifarm_root_file/Graph_root/D_efficiency.root", "recreate");
    graph_ratio->Write();
    new_file->Close();

     }
