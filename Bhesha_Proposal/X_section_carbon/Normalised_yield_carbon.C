#include <TCanvas.h>
#include <TGraphErrors.h>

void Normalised_yield_carbon() {
    // Define the data
    const int npoints = 6;
    double x[] = {1.1,1.3,1.6, 2.2, 3.0,4.0};
    //double y[] = {98082, 16686, 3563, 773, 320};
    //double ey[] = {313, 129, 59, 27,17};
   // double y[] = {128506,31970,9931,1049,288};
   // double ey[] = {358,178,99,32,16};

    //   double y[] = {126179,31418,9049,814,166};
    //double ey[] = {355,177,95,28,12};

     // double y[] = {124507,30527,8461,1065,235};
    //double ey[] = {352,174,91,32,15};

   //  double y[] = {132472,30905,9056,1075,271}; ///3rd order polynomial background free December 1
   // double ey[] = {363,175,95,32,16};
   
      double y[] = {81832,41237,31247,8579,1051,357}; ///3rd order polynomial background free December 1
    double ey[] = {353,261,246,165,58,31};
         const double luminosity = (8.1446971 * 12); // integrated luminosity in pb^-1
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
    graph->SetTitle("Yield/pb^{-1}  vs. |t| for observed Data Carbon.");
    graph->SetMarkerStyle(20);
    graph->SetMarkerSize(1.2);
    graph->SetLineColor(6);
    graph->SetMarkerColor(6);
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
   graph->SetName("Data_c12_yield_normalised");
    // Show the canvas
    c1->Draw();
 TFile *new_file = new TFile("~/Documents/SRC_CT_Rho_Analysis/Ifarm_root_file/Graph_root/graph_c12_normalised_yield.root", "recreate");
    graph->Write();
    new_file->Close();
   // c1->close();
}

