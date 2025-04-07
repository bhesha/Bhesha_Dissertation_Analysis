       #include "/u/home/bhesha/Code/Data_Flat_branch_unknown.h"

void Make_CL_cut(std::string filename, std::string output_filename) {
  gStyle->SetOptFit(11111111);

  TString data_dir = "/w/halld-scshelf2101/halld2/home/bhesha/Analysis2/DSelector/Data_analysis/Ifarm_root_file/Flat_root_file/";
  TString root_file_name(filename);
  TFile* file = get_file(data_dir + root_file_name);
  if (!file || file->IsZombie()) {
    std::cerr << "Error opening file: " << data_dir + root_file_name << std::endl;
    return;
  }

  TString root_tree_name = "rho0_Tree";
  TTree* tree = get_tree(file, root_tree_name);
  if (!tree) {
    std::cerr << "Error retrieving TTree: " << root_tree_name << std::endl;
    file->Close();
    return;
  }

  std::vector<Double_t> u_thresholds = {
    2.5 , 3.5,4.5,5.5,6.5,7.5
  };

  std::vector<Double_t> t_min = {1.0, 1.2, 1.4, 1.8, 2.6, 3.4};
  std::vector<Double_t> t_max = {1.2, 1.4, 1.8, 2.6, 3.4, 4.6};
//  std::vector<Double_t> t_min = {1.0};
 // std::vector<Double_t> t_max = {1.2};

  std::map<TString, TH1D*> hist_map;

  // Create histograms for all u thresholds and -t bins
  for (double u: u_thresholds) {
    for (int i = 0; i < 6; ++i) {
      TString name = Form("Invariant_Mass--t%.1f--%.1f__U_cut%.2f", t_min[i], t_max[i], u);
        if (hist_map.find(name) == hist_map.end()) {

      hist_map[name] = new TH1D(name, name + ";M_{#pi^{+}#pi^{-}} (GeV);Counts", 100, 0, 2.5);
    }
  }
}
  Long64_t numEntries = tree->GetEntries();
  for (Long64_t i = 0; i < numEntries; ++i) {
    tree->GetEntry(i);
for (double u: u_thresholds) {
   for (int i = 0; i < 6; ++i) {
     Bool_t Pminus_cut = (extraE < 0.1) && beam_energy > 6.5  && (Proton_meas_vertex > 52) && (Proton_meas_vertex < 78)
    && kinfit_CL > 0.001 &&  mass_2pi_kin < 2.5 && (pMinus_kin >0.5) && (pMinus_kin <1.2)  && Pmiss_kinfit <0.35;
        Bool_t test_cut = Minus_u_kin > u ;
         Bool_t t_within_range = (fabs(Minus_t_kin) > t_min[i]) && (fabs(Minus_t_kin) <= t_max[i]);

      if (Pminus_cut && t_within_range && test_cut) {
          TString name = Form("Invariant_Mass--t%.1f--%.1f__U_cut%.2f", t_min[i],t_max[i],u);
            if (hist_map.find(name) != hist_map.end() && hist_map[name] != nullptr) {
          hist_map[name]->Fill(mass_2pi_kin, accidweight);
        }
      }
    }
  }
}
  TFile* outfile = new TFile(output_filename.c_str(), "RECREATE");
  for (auto& pair : hist_map) {
    pair.second->Write();
    delete pair.second;
  }

  outfile->Close();
  file->Close();
  std::cout << "U cut scan histograms saved to: " << output_filename << std::endl;
}

