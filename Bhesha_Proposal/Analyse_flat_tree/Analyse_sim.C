#include "/home/dutta/Script_library/Recon_Flat_branch_unknown.h" 
#include "/home/dutta/Script_library/User_fit.h"
void Jpsi_sim() {
  //  gStyle->SetOptStat(0);
  gStyle->SetOptFit(11111111);  
  TString data_dir = "/home/dutta/Documents/SRC_CT_Rho_Analysis/Ifarm_root_file/Flat_root_file/";    
  //TString root_file_name =  "Sim_C12_Flat.root ";
  //TString root_file_name =  "Sim_He4_Flat.root";
  TString root_file_name =  "Sim_D2_Flat.root  ";
  TString root_tree_name = "rho0_Tree";    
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
  
  TH1D* dHist_t = new TH1D("t",";-t GeV^{2};",250,0,10 );
  TH1D* dHist_t1 = new TH1D("t1",";-t GeV^{2};",250,1,10 );
  TH1D* dHist_t2 = new TH1D("t2",";-t GeV^{2};",250,1,10 );
  dHist_t2->SetLineWidth(2);
  dHist_t2->SetLineColor(kRed);
  Long64_t numEntries =   tree->GetEntries();
  for (Long64_t i = 0; i < numEntries; ++i) {
    tree->GetEntry(i);
    Bool_t t_1 = ((fabs(Minus_t_kin) > 1.0) && (fabs(Minus_t_kin) <= 1.2));  //bin 2
    Bool_t t_2 = ((fabs(Minus_t_kin) > 1.2) && (fabs(Minus_t_kin) <= 1.4));  //bin 2
    Bool_t t_3 = ((fabs(Minus_t_kin) > 1.4) && (fabs(Minus_t_kin) <= 1.8));   //bin 0.05
    Bool_t t_4 = ((fabs(Minus_t_kin) > 1.8) && (fabs(Minus_t_kin) <= 2.6));   //bin 0.05
    Bool_t t_5 = ((fabs(Minus_t_kin) > 2.6) && (fabs(Minus_t_kin) <= 3.4));    //bin 0.31   
    Bool_t t_6 = ((fabs(Minus_t_kin) > 3.4) && (fabs(Minus_t_kin) <= 4.6));   //   20 degree               
    Bool_t Pminus_cut = L1TriggerBits > 0 &&  kinfit_CL > 0.001 && (Proton_meas_vertex > 52) && (Proton_meas_vertex < 78) && (Pmiss_kinfit <=0.300) ;
    if (Pminus_cut)
      {
	dHist_t->Fill(Minus_t_kin,accidweight);
      }    
    if (Pminus_cut && (fabs(Minus_t_kin) > 1.0))
      {
	dHist_t1->Fill(Minus_t_kin,accidweight);
      }    
    
    if (Pminus_cut && (fabs(Minus_t_kin) > 1.0) && mass_2pi_kin > 0.6 && mass_2pi_kin < 0.9)
      {
	dHist_t2->Fill(Minus_t_kin,accidweight);
      }    
    
    if (t_1 && Pminus_cut && Proton_kin_Theta > 25)//  && PiPlus_kin_Theta < 35&& PiMinus_kin_Theta < 35 ) // && (pMinus_kin > 0.7) && (Minus_u_kin >6))// && graphical1)
      { dHist_2Pi_1->Fill(mass_2pi_kin,accidweight);
        dHist_Proton_Theta_vs_mass_1->Fill(mass_2pi_kin,Proton_kin_Theta,accidweight);          
	      }
    if (t_2 && Pminus_cut && Proton_kin_Theta > 25)
      { 
        dHist_2Pi_2->Fill(mass_2pi_kin,accidweight);
        dHist_Proton_Theta_vs_mass_2->Fill(mass_2pi_kin,Proton_kin_Theta,accidweight);          
      }
    
    if (t_3 && Pminus_cut && Proton_kin_Theta > 25)//  && PiPlus_kin_Theta < 35&& PiMinus_kin_Theta < 35 ) // && (pMinus_kin > 0.7) && (Minus_u_kin >6))// && graphical1)
      { 
        dHist_2Pi_3->Fill(mass_2pi_kin,accidweight);
        dHist_Proton_Theta_vs_mass_3->Fill(mass_2pi_kin,Proton_kin_Theta,accidweight);          
      }
    if (t_4 && Pminus_cut && Proton_kin_Theta > 25 )//  && PiPlus_kin_Theta < 35&& PiMinus_kin_Theta < 35 ) // && (pMinus_kin > 0.7) && (Minus_u_kin >6))// && graphical1)
      { 
        dHist_2Pi_4->Fill(mass_2pi_kin,accidweight);
        dHist_Proton_Theta_vs_mass_4->Fill(mass_2pi_kin,Proton_kin_Theta,accidweight);          
      }
    
    if (t_5 && Pminus_cut && Proton_kin_Theta > 25)//  && PiPlus_kin_Theta < 35&& PiMinus_kin_Theta < 35 ) // && (pMinus_kin > 0.7) && (Minus_u_kin >6))// && graphical1)
      { 
	dHist_2Pi_5->Fill(mass_2pi_kin,accidweight);
        dHist_Proton_Theta_vs_mass_5->Fill(mass_2pi_kin,Proton_kin_Theta,accidweight);          
      }
    if (t_6 && Pminus_cut && Proton_kin_Theta > 20)//  && PiPlus_kin_Theta < 35&& PiMinus_kin_Theta < 35 ) // && (pMinus_kin > 0.7) && (Minus_u_kin >6))// && graphical1)
      { 
	dHist_2Pi_6->Fill(mass_2pi_kin,accidweight);
	dHist_Proton_Theta_vs_mass_6->Fill(mass_2pi_kin,Proton_kin_Theta,accidweight);          
      }
    
  }
  TCanvas *inv = new TCanvas("inv", "Invariant mass low |t|", 1000,700);
          //c1->SetFillColor(42);
  inv->Divide(3,2);
  inv->cd(1);
  dHist_2Pi_1->Draw("e");
  dHist_2Pi_1->SetLineWidth(2);
  //dHist_2Pi_1->SetLineColor(kRed);
  inv->cd(2);
  dHist_2Pi_2->Draw("e");
  dHist_2Pi_2->SetLineWidth(2);
  //dHist_2Pi_2->SetLineColor(kRed);
  inv->cd(3);
  dHist_2Pi_3->Draw("e");
  dHist_2Pi_3->SetLineWidth(2);
  //dHist_2Pi_3->SetLineColor(kRed);
  inv->cd(4);
  dHist_2Pi_4->Draw("e");
  dHist_2Pi_4->SetLineWidth(2);
  //dHist_2Pi_4->SetLineColor(kRed);
  inv->cd(5);
  dHist_2Pi_5->Draw("e");
  dHist_2Pi_5->SetLineWidth(2);
  //dHist_2Pi_5->SetLineColor(kRed);
  inv->cd(6);
  dHist_2Pi_6->Draw("e");
  dHist_2Pi_6->SetLineWidth(2);
  //dHist_2Pi_6->SetLineColor(kRed);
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
  
  TFile* new_file = new TFile("Sim_deuterium.root", "recreate");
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
 dHist_t1->Write();
 dHist_t->Write();
 dHist_t2->Write();
}






