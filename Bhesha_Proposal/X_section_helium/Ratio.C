void Ratio(){
//TFile* Helium_file_data = TFile::Open("~/Documents/SRC_CT_Rho_Analysis/Ifarm_root_file/Graph_root/graph_He_dsigma.root");    //Data Yield     
//TFile* Deuterium_file_data = TFile::Open("~/Documents/SRC_CT_Rho_Analysis/Ifarm_root_file/Graph_root/graph_D_dsigma.root");       // efficiency
//TGraph* graphs_He4 = (TGraph*) Helium_file_data->Get("dsigma_dt_helium");
//TGraph* graphs_D2 = (TGraph*) Deuterium_file_data->Get("dsigma_dt_deuterium");

TFile* Helium_file_data = TFile::Open("~/Documents/SRC_CT_Rho_Analysis/Ifarm_root_file/Graph_root/graph_He_cross_section.root");    //Data Yield     
TFile* Deuterium_file_data = TFile::Open("~/Documents/SRC_CT_Rho_Analysis/Ifarm_root_file/Graph_root/graph_D_cross_section.root");       // efficiency
TGraph* graphs_He4 = (TGraph*) Helium_file_data->Get("Cross_section_He4");
TGraph* graphs_D2 = (TGraph*) Deuterium_file_data->Get("Cross_section_D");

//Divide the two graphs and create a new one with the errors
        TGraphErrors *gr_cross_section = new TGraphErrors();
               for (int i=0; i<graphs_He4->GetN(); i++) {
            double xval, yval, y1val, y2val, eyval, ey1val, ey2val;
            graphs_D2->GetPoint(i, xval, y1val);  // Deuterium
            graphs_He4->GetPoint(i, xval, y2val);   // helium-yield
            ey1val = graphs_D2->GetErrorY(i);
            ey2val = graphs_He4->GetErrorY(i);
            yval = y2val / y1val;  //Cross_section ratio
            eyval = yval * sqrt(pow(ey2val/y2val, 2) + pow(ey1val/y1val, 2));
            gr_cross_section->SetPoint(i, xval, yval);
            gr_cross_section->SetPointError(i, 0, eyval);
        }

        // Set the axis labels and titles
        gr_cross_section->GetXaxis()->SetTitle("|t| (GeV^{2})");
        gr_cross_section->SetTitle("Cross_section ratio (He4/D2)");
        gr_cross_section->GetYaxis()->SetTitle("Cross_section ratio");
        // Set the name and style of the graph
        gr_cross_section->SetName("Cross_section_ratio");
        gr_cross_section->SetMarkerStyle(33);
        gr_cross_section->SetMarkerColor(kBlack);
        gr_cross_section->SetMarkerSize(2.0);
        gr_cross_section->GetYaxis()->CenterTitle();
        gr_cross_section->GetXaxis()->CenterTitle();
        gr_cross_section->GetYaxis()->SetRangeUser(0.1, 1.0);


    TCanvas *c1 = new TCanvas("c1", "cross_section");
     gr_cross_section->Draw("APE");

     TFile *new_file = new TFile("helium.root", "recreate");
    gr_cross_section->Write();
    new_file->Close();
   

    }