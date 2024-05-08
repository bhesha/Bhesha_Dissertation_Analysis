#include <TCanvas.h>
#include <TGraphErrors.h>

void Normalised_yield_Deuterium() {
    // Define the data
    const int npoints = 6;
    double x[] = {1.1,1.3,1.6, 2.2, 3.0,4.0};

    // double y[] = {138880,31335,8097,992,286};
    //double ey[] = {372, 177, 89,31,16};

     // double y[] = {136885,29845,7501,916,175};  //Only Proton_angle
    //double ey[] = {370, 172, 86,30,13};

    // double y[] = {135844,29442,6863,872,224};  /look slide of Nov_7_23
    //double ey[] = {368, 171, 82,29,15};

     double y[] = {88873,43944,29353,5886,1068,288};  //(Range 0.45-1.7)
    double ey[] = {365, 270, 251,168,59,32};
    //const double luminosity = (14.5742576/2); // integrated luminosity in pb^-1
   const double luminosity = (16.9930015*2); // integrated luminosity in pb^-1
    // Scale the yield values and errors by the integrated luminosity
    for (int i = 0; i < npoints; i++) {
        y[i] /= luminosity;
        ey[i] /= luminosity;
    }

    // Create a TGraphErrors object
      TGraphErrors *graph = new TGraphErrors(6, x, y, 0, ey);    //thrown
     

    // Create a canvas
    TCanvas *c1 = new TCanvas("c1", "Histogram Integral vs. Error");
            c1->SetLogy();
    // Set the axis labels and titles
    graph->GetXaxis()->SetTitle("|t| (GeV/c)^{2}");
    graph->GetYaxis()->SetTitle("Normalised Yield/pb^{-1}");
    graph->SetTitle("Yield/pb^{-1}  vs. |t| for observed Data Deuterium.");
    graph->SetMarkerStyle(20);
    graph->SetMarkerSize(1.2);
    graph->SetLineColor(kRed);
    graph->SetMarkerColor(kRed);
    graph->SetFillColor(0);
    graph->GetXaxis()->SetLabelSize(0.04);
    graph->GetXaxis()->SetTitleSize(0.05);
    graph->GetYaxis()->SetTitleSize(0.05);
    graph->GetYaxis()->SetLabelSize(0.04);
    graph->GetYaxis()->SetLabelOffset(0.002);
    graph->GetYaxis()->SetTitleFont(32);
    graph->GetXaxis()->SetTitleFont(32);
    graph->GetXaxis()->SetTitleOffset(0.65);
    graph->GetYaxis()->SetTitleOffset(0.65);
    graph->GetYaxis()->SetLabelFont(32);
    graph->GetYaxis()->CenterTitle();
    graph->GetXaxis()->CenterTitle();

    // Set the range for the X axis
    graph->GetXaxis()->SetLimits(1, 5);

    // Draw the graph
   graph->Draw("AEP");
   graph->SetName("Data_D_yield_normalised");
    // Show the canvas
    c1->Draw();
 TFile *new_file = new TFile("~/Documents/SRC_CT_Rho_Analysis/Ifarm_root_file/Graph_root/graph_D_normalised_yield.root", "recreate");
    graph->Write();
    new_file->Close();
   // c1->close();
}
