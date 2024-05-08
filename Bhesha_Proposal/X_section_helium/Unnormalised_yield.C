#include <TCanvas.h>
#include <TGraphErrors.h>
void Unnormalised_yield() {
    // Define the data
    const int npoints = 5;
    double x[] = {1.25, 1.75, 2.5, 4,7};
    double y[] = {98082, 16686, 3563, 773,320};
    double ey[] = {313, 129, 59, 27,17};
        // Create a TGraphErrors object
    TGraphErrors *graph = new TGraphErrors(5, x, y, 0, ey);    //thrown
    TCanvas *c1 = new TCanvas("c1", "Histogram Integral vs. Error");
        c1->SetLogy();
    graph->GetXaxis()->SetTitle("|t|  (GeV/c)^{2}");
    graph->GetXaxis()->CenterTitle();
    graph->GetYaxis()->SetTitle("Helium Yield(Unnormalised) ");
    graph->GetYaxis()->CenterTitle();
    graph->SetTitle("Helium Yield  vs. |t| for Data");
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



    graph->SetMarkerStyle(20);
    graph->SetMarkerSize(1.2);
    graph->SetLineColor(kBlack);
    graph->SetMarkerColor(kBlack);
    graph->SetFillColor(0);
    graph->GetXaxis()->SetLimits(1, 9);
    graph->Draw("AEP");
    graph->SetName("D_yield");
    // Show the canvas
    c1->Draw();
    TFile *new_file = new TFile("~/Documents/SRC_CT_Rho_Analysis/Ifarm_root_file/Graph_root/graph_he_yield.root", "recreate");
    graph->Write();
    new_file->Close();
   // c1->close();
}
