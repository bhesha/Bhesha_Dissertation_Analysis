    void Combined_efficiencies(){
        TFile* effic_file_D2 = TFile::Open("~/Documents/SRC_CT_Rho_Analysis/Ifarm_root_file/Graph_root/D_efficiency.root");  
        TFile* effic_file_He4 = TFile::Open("~/Documents/SRC_CT_Rho_Analysis/Ifarm_root_file/Graph_root/he_efficiency.root"); 
        TFile* effic_file_C12 = TFile::Open("~/Documents/SRC_CT_Rho_Analysis/Ifarm_root_file/Graph_root/c12_efficiency.root"); 


        TGraph* graphs_efficiency_D2 = (TGraph*) effic_file_D2->Get("graph_D_efficiency");
        TGraph* graphs_efficiency_He4 = (TGraph*) effic_file_He4->Get("graph_he_efficiency");
        TGraph* graphs_efficiency_C12 = (TGraph*) effic_file_C12->Get("graph_c12_efficiency");
        graphs_efficiency_D2->SetMarkerStyle(20);
        graphs_efficiency_D2->SetMarkerColor(6);
        graphs_efficiency_He4->SetMarkerStyle(33);
        graphs_efficiency_He4->SetMarkerColor(kBlue);
        graphs_efficiency_C12->SetMarkerStyle(22);
        graphs_efficiency_C12->SetMarkerColor(8);
        graphs_efficiency_C12->SetMarkerSize(1.5);
        graphs_efficiency_D2->SetMarkerSize(1.5);
        graphs_efficiency_He4->SetMarkerSize(1.5);
        
// Get the two input graphs from the file

        TCanvas *canvas = new TCanvas("canvas", "canvas", 800, 600);
        TMultiGraph *mg = new TMultiGraph();
        mg->Add(graphs_efficiency_D2 );
        mg->Add(graphs_efficiency_He4);
        mg->Add(graphs_efficiency_C12 );
        mg->Draw("APE");
        mg->GetXaxis()->SetTitle("|-t| (GeV^{2})");
        mg->SetTitle("Efficiency between targets");
        mg->GetYaxis()->SetTitle("#epsilon");
        // Set the name and style of the graph
        mg->SetName("Efficiency over Mandelstoam |-t|");
    //mg->SetMarkerStyle(33);
        //mg->SetMarkerColor(kBlack);
        //mg->SetMarkerSize(2.0);
        mg->GetYaxis()->CenterTitle();
        mg->GetXaxis()->CenterTitle();
       // mg->GetYaxis()->SetRangeUser(0.1, 1.0);

   // mg->GetYaxis()->SetRangeUser(0, 1.2);
        TLegend *legend = new TLegend(0.7,0.7,0.9,0.9);
        legend->AddEntry(graphs_efficiency_D2, "Efficiency of ^{2}H ", "P");
        legend->AddEntry(graphs_efficiency_He4, "Efficiency of ^{4}He", "P");
        legend->AddEntry(graphs_efficiency_He4, "Efficiency of ^{12}C", "P");
        legend->Draw();
        


        


    }
