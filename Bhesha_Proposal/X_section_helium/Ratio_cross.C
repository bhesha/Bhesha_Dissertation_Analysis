#include <TCanvas.h>
#include <TGraphErrors.h>
#include <TMultiGraph.h>
#include <TCanvas.h>
#include <TGraphErrors.h>

void He4_efficiency_new() {
    // Define the data
     double x[] = {1.25, 1.75, 2.5, 4, 7};
     double y[] = {2441971, 235240, 122524, 89332,103571 };     //thrown_data
     double ey[] = {1562, 485, 350, 298, 321};



   // double y2[] = {537649, 60648, 29633, 13595, 5205};        //observed deuterium_fit
   // double ey2[] = {733, 246, 172, 116, 72};

 double y2[] = {548942, 47443, 20815, 13497, 8494};        //observed deuterium_fit
    double ey2[] = {740, 217, 144, 116, 92};


    // Create TGraphErrors objects for both sets of data
    TGraphErrors *graph1 = new TGraphErrors(5, x, y, 0, ey);
    TGraphErrors *graph2 = new TGraphErrors(5, x, y2, 0, ey2);

    // Create a canvas
    TCanvas *c1 = new TCanvas("c1", "Yield Ratio");

    // Create a new TGraphErrors object for the ratio of the two graphs
    TGraphErrors *graph_ratio = new TGraphErrors();
    graph_ratio->SetTitle("Ratio of Observed Sim to thrown_sim");
    graph_ratio->SetMarkerStyle(20);
    graph_ratio->SetMarkerSize(1.2);
    graph_ratio->SetLineColor(6);
    graph_ratio->SetMarkerColor(6);
    graph_ratio->SetFillColor(0);

    // Loop through the points of the two graphs and calculate the ratio
    for (int i=0; i<5; i++) {
        double xval, yval, y1val, y2val, eyval, ey1val, ey2val;
        graph1->GetPoint(i, xval, y1val);
        graph2->GetPoint(i, xval, y2val);
        ey1val = graph1->GetErrorY(i);
        ey2val = graph2->GetErrorY(i);
        yval = y2val / y1val;
        eyval = yval * sqrt(pow(ey2val/y2val, 2) + pow(ey1val/y1val, 2));
        graph_ratio->SetPoint(i, xval, yval);
        graph_ratio->SetPointError(i, 0, eyval);
       // graph_ratio->SetPointError(i, ey1val, eyval);
    }

    // Set the axis labels and titles
    graph_ratio->GetXaxis()->SetTitle("|t| for helium");
    graph_ratio->GetYaxis()->SetTitle("Yield Ratio (Efficiency) using Relativistic Corrected MC");
    graph_ratio->GetYaxis()->CenterTitle();
    graph_ratio->GetXaxis()->CenterTitle();

    // Set the range for the X axis
    graph_ratio->GetXaxis()->SetLimits(1, 9);

    // Draw the ratio graph
    graph_ratio->Draw("APE");
    graph_ratio->SetName("graph_he_efficiency");

    // Show the canvas
    c1->Draw();

 TFile *new_file = new TFile("~/Documents/SRC_CT_Rho_Analysis/Ifarm_root_file/Graph_root/he_efficiency.root", "recreate");
    graph_ratio->Write();
    new_file->Close();

     }
