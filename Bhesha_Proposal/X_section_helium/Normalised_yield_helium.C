#include <TCanvas.h>
#include <TGraphErrors.h>

void Normalised_yield_helium() {
    // Define the data
    const int npoints = 6;
    double x[] = {1.1,1.3,1.6, 2.2, 3.0,4.0};
    //double y[] = {98082, 16686, 3563, 773, 320};
    //double ey[] = {313, 129, 59, 27,17};
   // double y[] = {143902,34193,9934,1072,373};
   // double ey[] = {379,184,99,32,19};

     //double y[] = {141442,33372,9049,967,218};  //proton
    //double ey[] = {376,182,95,31,14};


   //   double y[] = {139964,32409,8452,1050,293};  //All fixed
   // double ey[] = {375,180,91,32,17};


    //  double y[] = {152185,33310,9148,1157,451};  //All allowed  3rd order polynomial. Slide December1
    //double ey[] = {390,182,95,34,21};

      double y[] = {91898,46425,33253,7950,1057,330};  //All allowed  3rd order polynomial. Slide December12
    double ey[] = {377,279,262,176,63,35};
   
         const double luminosity = (15.9513589 * 4); // integrated luminosity in pb^-1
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
    graph->SetTitle("Yield/pb^{-1}  vs. |t| for observed Data Helium.");
    graph->SetMarkerStyle(20);
    graph->SetMarkerSize(1.2);
    graph->SetLineColor(kBlue);
    graph->SetMarkerColor(kBlue);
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
   graph->SetName("Data_he_yield_normalised");
    // Show the canvas
    c1->Draw();
 TFile *new_file = new TFile("~/Documents/SRC_CT_Rho_Analysis/Ifarm_root_file/Graph_root/graph_he_normalised_yield.root", "recreate");
    graph->Write();
    new_file->Close();
   // c1->close();
}

