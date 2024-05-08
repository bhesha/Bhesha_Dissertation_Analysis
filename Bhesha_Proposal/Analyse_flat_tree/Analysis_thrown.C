#include "/home/dutta/Script_library/Thrown_Flat_branch.h" 
#include "/home/dutta/Script_library/User_fit.h"
void Analysis_thrown() {
  TString data_dir = "/home/dutta/Documents/SRC_CT_Rho_Analysis/Ifarm_root_file/Flat_root_file/";
  // TString root_file_name =  "Thrown_D2_Flat.root"; 
  //TString root_file_name ="Thrown_He4_flat.root";
  TString root_file_name ="Thrown_C12_Flat.root";
  TString root_tree_name = "rho0_Tree_MC";    
  TFile* file = get_file(data_dir + root_file_name);
  if (!file || file->IsZombie()) {
    std::cout << "Unable to retrieve TFile." << std::endl;
    return 1;
  }
  TTree *tree = get_tree(file,root_tree_name);
  if (!tree) {
    std::cout << "Unable to retrieve TTree.  " << root_tree_name<< std::endl;
    return 1 ;
  } 
  ///1  Invariant Mass
  TH1D *dHist_2Pi_1 = new TH1D("2Pi_1", "1.0 < -t GeV^{2} <= 1.2  ;Invariant Mass of #pi^{+}#pi^{-} (GeV) ;",400 ,0 ,4); 
  TH1D *dHist_2Pi_2 = new TH1D("2Pi_2", "1.2 < -t GeV^{2} <= 1.4  ;Invariant Mass of #pi^{+}#pi^{-} (GeV) ;",400 ,0 ,4); 
  TH1D *dHist_2Pi_3 = new TH1D("2Pi_3", "1.4 < -t GeV^{2} <= 1.8  ;Invariant Mass of #pi^{+}#pi^{-} (GeV) ;",400 ,0 ,4); 
  TH1D *dHist_2Pi_4 = new TH1D("2Pi_4", "1.8 < -t GeV^{2} <= 2.6  ;Invariant Mass of #pi^{+}#pi^{-} (GeV) ;",400 ,0 ,4); 
  TH1D *dHist_2Pi_5 = new TH1D("2Pi_5", "2.6 < -t GeV^{2} <= 3.4  ;Invariant Mass of #pi^{+}#pi^{-} (GeV) ;",400 ,0 ,4); 
  TH1D *dHist_2Pi_6 = new TH1D("2Pi_6", "3.4 < -t GeV^{2} <= 4.6  ;Invariant Mass of #pi^{+}#pi^{-} (GeV) ;",400 ,0 ,4); 
  
  TH2D* dHist_Proton_Theta_vs_mass_1= new TH2D("Proton_Theta_mass_1","1.0 < -t GeV^{2} <= 1.2:Angle of Proton vs Invariant Mass of #pi^{+}#pi^{-} (GeV);#pi^{+}#pi^{-} Invariant Mass;Proton Theta",400,0,4,400,0,100);
  TH2D* dHist_Proton_Theta_vs_mass_2= new TH2D("Proton_Theta_mass_2","1.2 < -t GeV^{2} <= 1.4:Angle of Proton vs Invariant Mass of #pi^{+}#pi^{-} (GeV);#pi^{+}#pi^{-} Invariant Mass;Proton Theta",400,0,4,400,0,100);
  TH2D* dHist_Proton_Theta_vs_mass_3= new TH2D("Proton_Theta_mass_3","1.4 < -t GeV^{2} <= 1.8:Angle of Proton vs Invariant Mass of #pi^{+}#pi^{-} (GeV);#pi^{+}#pi^{-} Invariant Mass;Proton Theta",400,0,4,400,0,100);
  TH2D* dHist_Proton_Theta_vs_mass_4= new TH2D("Proton_Theta_mass_4","1.8 < -t GeV^{2} <= 2.6:Angle of Proton vs Invariant Mass of #pi^{+}#pi^{-} (GeV);#pi^{+}#pi^{-} Invariant Mass;Proton Theta",400,0,4,400,0,100);
  TH2D* dHist_Proton_Theta_vs_mass_5= new TH2D("Proton_Theta_mass_5","2.6 < -t GeV^{2} <= 3.4:Angle of Proton vs Invariant Mass of #pi^{+}#pi^{-} (GeV);#pi^{+}#pi^{-} Invariant Mass;Proton Theta",400,0,4,400,0,100);
  TH2D* dHist_Proton_Theta_vs_mass_6= new TH2D("Proton_Theta_mass_6","3.4 < -t GeV^{2} <= 4.6:Angle of Proton vs Invariant Mass of #pi^{+}#pi^{-} (GeV);#pi^{+}#pi^{-} Invariant Mass;Proton Theta",400,0,4,400,0,100);
  Long64_t numEntries =   tree->GetEntries();
  for (Long64_t i = 0; i < numEntries; ++i) {
    tree->GetEntry(i);
    Bool_t t_1 = ((fabs(Minus_t_kin) > 1.0) && (fabs(Minus_t_kin) <= 1.2));  //bin 2
    Bool_t t_2 = ((fabs(Minus_t_kin) > 1.2) && (fabs(Minus_t_kin) <= 1.4));  //bin 2
    Bool_t t_3 = ((fabs(Minus_t_kin) > 1.4) && (fabs(Minus_t_kin) <= 1.8));   //bin 0.05
    Bool_t t_4 = ((fabs(Minus_t_kin) > 1.8) && (fabs(Minus_t_kin) <= 2.6));   //bin 0.05
    Bool_t t_5 = ((fabs(Minus_t_kin) > 2.6) && (fabs(Minus_t_kin) <= 3.4));    //bin 0.31   
    Bool_t t_6 = ((fabs(Minus_t_kin) > 3.4) && (fabs(Minus_t_kin) <= 4.6));   //   20 degree               
    Bool_t Pminus_cut =  (Proton_kin_vertex > 52) && (Proton_kin_vertex < 78) && (Pmiss <=0.300) ;
    
    if (t_1 && Pminus_cut )//  && PiPlus_kin_Theta < 35&& PiMinus_kin_Theta < 35 ) // && (pMinus_kin > 0.7) && (Minus_u_kin >6))// && graphical1)
      { dHist_2Pi_1->Fill(mass_2pi_kin,accidweight);
        dHist_Proton_Theta_vs_mass_1->Fill(mass_2pi_kin,theta_proton,accidweight);          
      }
    if (t_2 && Pminus_cut)
      { 
        dHist_2Pi_2->Fill(mass_2pi_kin,accidweight);
        dHist_Proton_Theta_vs_mass_2->Fill(mass_2pi_kin,theta_proton,accidweight);          
	      }
    
    if (t_3 && Pminus_cut)//  && PiPlus_kin_Theta < 35&& PiMinus_kin_Theta < 35 ) // && (pMinus_kin > 0.7) && (Minus_u_kin >6))// && graphical1)
      { 
        dHist_2Pi_3->Fill(mass_2pi_kin,accidweight);
        dHist_Proton_Theta_vs_mass_3->Fill(mass_2pi_kin,theta_proton,accidweight);          
      }
    
    if (t_4 && Pminus_cut)//  && PiPlus_kin_Theta < 35&& PiMinus_kin_Theta < 35 ) // && (pMinus_kin > 0.7) && (Minus_u_kin >6))// && graphical1)
      { 
        dHist_2Pi_4->Fill(mass_2pi_kin,accidweight);
        dHist_Proton_Theta_vs_mass_4->Fill(mass_2pi_kin,theta_proton,accidweight);          
      }
    
    if (t_5 && Pminus_cut)//  && PiPlus_kin_Theta < 35&& PiMinus_kin_Theta < 35 ) // && (pMinus_kin > 0.7) && (Minus_u_kin >6))// && graphical1)
      { 
	dHist_2Pi_5->Fill(mass_2pi_kin,accidweight);
        dHist_Proton_Theta_vs_mass_5->Fill(mass_2pi_kin,theta_proton,accidweight);          
      }
    if (t_6 && Pminus_cut)//  && PiPlus_kin_Theta < 35&& PiMinus_kin_Theta < 35 ) // && (pMinus_kin > 0.7) && (Minus_u_kin >6))// && graphical1)
      { 
	dHist_2Pi_6->Fill(mass_2pi_kin,accidweight);
	dHist_Proton_Theta_vs_mass_6->Fill(mass_2pi_kin,theta_proton,accidweight);          
      }
  }
  TCanvas *inv = new TCanvas("inv", "Invariant mass low |t|", 1000,700);
  //c1->SetFillColor(42);
  inv->Divide(3,2);
  inv->cd(1);
  dHist_2Pi_1->Draw("e");
  dHist_2Pi_1->SetLineWidth(2);
  //dHist_2Pi_1->SetLineColor(kBlack);
  inv->cd(2);
  dHist_2Pi_2->Draw("e");
  dHist_2Pi_2->SetLineWidth(2);
  //dHist_2Pi_2->SetLineColor(kBlack);
  inv->cd(3);
  dHist_2Pi_3->Draw("e");
  dHist_2Pi_3->SetLineWidth(2);
  //dHist_2Pi_3->SetLineColor(kBlack);
  inv->cd(4);
  dHist_2Pi_4->Draw("e");
  dHist_2Pi_4->SetLineWidth(2);
  //dHist_2Pi_4->SetLineColor(kBlack);
  inv->cd(5);
  dHist_2Pi_5->Draw("e");
  dHist_2Pi_5->SetLineWidth(2);
  //dHist_2Pi_5->SetLineColor(kBlack);
  inv->cd(6);
  dHist_2Pi_6->Draw("e");
  dHist_2Pi_6->SetLineWidth(2);
  //dHist_2Pi_6->SetLineColor(kBlack);
  //2
  TCanvas *P_mp = new TCanvas("P_mp", "Proton Theta vs (Mass and Momentum) ", 1000,700);
  //c1->SetFillColor(42);
  P_mp->Divide(3, 2);
  P_mp->cd(1);
  dHist_Proton_Theta_vs_mass_1->Draw("colz");
  gPad->SetLogz(); 
  P_mp->cd(2);
  dHist_Proton_Theta_vs_mass_2->Draw("colz");
  gPad->SetLogz(); 
  P_mp->cd(3);
  dHist_Proton_Theta_vs_mass_3->Draw("colz");
  gPad->SetLogz(); 
  P_mp->cd(4);
  dHist_Proton_Theta_vs_mass_4->Draw("colz");
  gPad->SetLogz(); 
  P_mp->cd(5);
  dHist_Proton_Theta_vs_mass_5->Draw("colz");
  gPad->SetLogz(); 
  P_mp->cd(6);
  dHist_Proton_Theta_vs_mass_6->Draw("colz");
  gPad->SetLogz(); 
  
  TFile* new_file = new TFile("Thrown_C12.root", "recreate");
  dHist_2Pi_1->Write(); 
  dHist_2Pi_2->Write();
  dHist_2Pi_3->Write(); 
  dHist_2Pi_4->Write();
  dHist_2Pi_5->Write(); 
  dHist_2Pi_6->Write(); 
  dHist_Proton_Theta_vs_mass_1->Write(); 
  dHist_Proton_Theta_vs_mass_2->Write();
  dHist_Proton_Theta_vs_mass_3->Write();
  dHist_Proton_Theta_vs_mass_4->Write();
  dHist_Proton_Theta_vs_mass_5->Write();
  dHist_Proton_Theta_vs_mass_6->Write(); 
 }


   

