void Compare(){
TFile* he_file = TFile::Open("helium.root"); 
TFile* D_file = TFile::Open("carbon.root");
// Get the two input graphs from the file
TGraph* graphs_He4 = (TGraph*) he_file->Get("Cross_section_ratio");
TGraph* graphs_D = (TGraph*) D_file->Get("Cross_section_ratio");

 TCanvas *canvas = new TCanvas("canvas", "canvas", 800, 600);
    TMultiGraph *mg = new TMultiGraph();
    mg->Add(graphs_He4);
    mg->Add(graphs_D);
    mg->Draw("APE");

    mg->GetXaxis()->SetTitle("|t| (GeV^{2})");
    mg->SetTitle("Cross_section ratio (He4/D2) & (C/D2)");
    mg->GetYaxis()->SetTitle("Cross_section ratio");
        // Set the name and style of the graph
    mg->SetName("Cross_section_ratio");
    //mg->SetMarkerStyle(33);
        //mg->SetMarkerColor(kBlack);
        //mg->SetMarkerSize(2.0);
        mg->GetYaxis()->CenterTitle();
        mg->GetXaxis()->CenterTitle();
        mg->GetYaxis()->SetRangeUser(0.1, 1.0);

   // mg->GetYaxis()->SetRangeUser(0, 1.2);
    TLegend *legend = new TLegend(0.7,0.7,0.9,0.9);
    legend->AddEntry(graphs_He4, "^{4}He/^{2}H", "P");
    legend->AddEntry(graphs_D, "^{12}C/^{2}H", "P");
    legend->Draw();
   


   


}
