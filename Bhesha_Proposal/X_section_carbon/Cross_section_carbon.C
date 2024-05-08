void Cross_section_carbon(){
TFile* Carbon_file_data = TFile::Open("~/Documents/SRC_CT_Rho_Analysis/Ifarm_root_file/Graph_root/graph_c12_normalised_yield.root");    //Data Yield     
TFile* effic_file = TFile::Open("~/Documents/SRC_CT_Rho_Analysis/Ifarm_root_file/Graph_root/c12_efficiency.root");       // efficiency
TGraph* graphs_C12 = (TGraph*) Carbon_file_data->Get("Data_c12_yield_normalised");
TGraph* graphs_efficiency = (TGraph*) effic_file->Get("graph_c12_efficiency");

//Divide the two graphs and create a new one with the errors
        TGraphErrors *gr_cross_section = new TGraphErrors();
        std::cout <<"[n] in x axis" <<graphs_C12->GetN() << endl;
               for (int i=0; i<graphs_C12->GetN(); i++) {
              double xval, yval, y1val, y2val, eyval, ey1val, ey2val;
            graphs_efficiency->GetPoint(i, xval, y1val);  // efficiency
            graphs_C12->GetPoint(i, xval, y2val);   // helium-yield
            ey1val = graphs_efficiency->GetErrorY(i);
            ey2val = graphs_C12->GetErrorY(i);
            yval = y2val / y1val;  //Cross_section
            eyval = ey2val/y1val;  //Cross_section(error)
            gr_cross_section->SetPoint(i, xval, yval);
            gr_cross_section->SetPointError(i, 0, eyval);
        }

        // Set the axis labels and titles
        gr_cross_section->GetXaxis()->SetTitle("|t| (GeV^{2})");
        gr_cross_section->SetTitle("Efficiency Corrected Normalised Yield(pb) Carbon target");
        gr_cross_section->GetYaxis()->SetTitle("Efficiency Corrected Normalised Yield(pb)");
        // Set the name and style of the graph
        gr_cross_section->SetName("Cross_section_C12");
        gr_cross_section->SetMarkerStyle(33);
        gr_cross_section->SetMarkerColor(8);
        gr_cross_section->SetMarkerSize(2.5);
        gr_cross_section->GetYaxis()->CenterTitle();
        gr_cross_section->GetXaxis()->CenterTitle();


    TCanvas *c1 = new TCanvas("c1", "cross_section");
    c1->SetLogy();
     gr_cross_section->Draw("APE");

    TCanvas *c2 = new TCanvas("c2", "yield");
     graphs_C12->Draw("APE");

     TCanvas *c4 = new TCanvas("c4", "efficiency");
     graphs_efficiency->Draw("APE");

     TFile *new_file = new TFile("~/Documents/SRC_CT_Rho_Analysis/Ifarm_root_file/Graph_root/graph_c12_cross_section.root", "recreate");
    gr_cross_section->Write();
    new_file->Close();




}
