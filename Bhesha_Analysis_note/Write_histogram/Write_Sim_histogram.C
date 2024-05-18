#include "../Include/Recon_Flat_branch_unknown.h"
void MethodSystematic_sim(std::string filename, std::string output_filename) {
  gStyle->SetOptFit(11111111);
  TString data_dir = "/w/halld-scshelf2101/halld2/home/bhesha/Analysis2/DSelector/Data_analysis/Ifarm_root_file/Flat_root_file/";
  TString root_file_name(filename);// = "Sim_C12_Flat.root";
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
  std::vector<Double_t> kinfit_CL_variations = {0.001,0.0011, 0.0009};
  std::vector<Double_t> Pmiss_kinfit_variations = {0.300, 0.270, 0.330};
  std::vector<Double_t> Proton_kin_Theta_variations_lowt = {25,22.5,27.5};
  std::vector<Double_t> Proton_kin_Theta_variations_hight = {20,18,22};
  std::vector<Double_t> t_min = {1.0, 1.2, 1.4, 1.8, 2.6, 3.4};
  std::vector<Double_t> t_max = {1.2, 1.4, 1.8, 2.6, 3.4, 4.6};
  // Initialize a map to hold the histograms for each combination of cuts and t ranges
  std::map<TString, TH1D*> histograms;
  // Create histograms for each combination of cuts and t ranges
  for (Double_t kinfit_CL_cut : kinfit_CL_variations) {
    for (Double_t Pmiss_kinfit_cut : Pmiss_kinfit_variations) {
      for (int t_index = 0; t_index < 6; ++t_index) {
	// Determine the correct Proton_kin_Theta variations based on the t_index
	std::vector<Double_t>* Proton_kin_Theta_variations;
	if (t_index < 5) {
	  Proton_kin_Theta_variations = &Proton_kin_Theta_variations_lowt;
	} else {
	  Proton_kin_Theta_variations = &Proton_kin_Theta_variations_hight;
	}
	// Create histograms for each combination of variations and t ranges
	for (Double_t Proton_kin_Theta_cut : *Proton_kin_Theta_variations) {
	  TString hist_name = Form("sHist:t-(%.1f-%.1f),CL > %.4f, Pmiss < %.2f ,Angle >%.1f", t_min[t_index], t_max[t_index], kinfit_CL_cut, Pmiss_kinfit_cut, Proton_kin_Theta_cut);
	  // Check if the histogram already exists
	  if (histograms.find(hist_name) == histograms.end()) {
	    // Create the histogram and add it to the map if it does not already exist
	    histograms[hist_name] = new TH1D(hist_name, hist_name, 400, 0, 4);
	  }
	}
      }
    }
  }
  // Process tree entries and fill histograms
  Long64_t numEntries = tree->GetEntries();
  for (Long64_t j = 0; j < numEntries; ++j) {
    tree->GetEntry(j);
    // Iterate through each combination of cuts and t ranges
    for (Double_t kinfit_CL_cut : kinfit_CL_variations) {
      for (Double_t Pmiss_kinfit_cut : Pmiss_kinfit_variations) {
	// Process the first five t-ranges using lower Proton_kin_Theta variations
	for (int i = 0; i < 5; ++i) {
	  for (Double_t Proton_kin_Theta_cut : Proton_kin_Theta_variations_lowt) {
	    Bool_t Pminus_cut = L1TriggerBits > 0 && beam_energy > 6.5 && kinfit_CL > kinfit_CL_cut && (Proton_meas_vertex > 52) && (Proton_meas_vertex < 78) && (Pmiss_kinfit <= Pmiss_kinfit_cut) && (Proton_kin_Theta > Proton_kin_Theta_cut);
	    Bool_t t_within_range = (fabs(Minus_t_kin) > t_min[i]) && (fabs(Minus_t_kin) <= t_max[i]);
	    //   std::cout << "t_range: (" << t_min[i] << ", " << t_max[i] << ")"
	    if (Pminus_cut && t_within_range) {
	      // Construct the histogram name
	      TString hist_name = Form("sHist:t-(%.1f-%.1f),CL > %.4f, Pmiss < %.2f ,Angle >%.1f", t_min[i], t_max[i], kinfit_CL_cut, Pmiss_kinfit_cut, Proton_kin_Theta_cut);
	      // Check if the histogram exists and is not null
	      if (histograms.find(hist_name) != histograms.end() && histograms[hist_name] != nullptr) {
		// Fill the histogram
		histograms[hist_name]->Fill(mass_2pi_kin, accidweight);
	      }
	    }
	  }
	}
	// Process the last t-range using higher Proton_kin_Theta variations
	for (Double_t Proton_kin_Theta_cut : Proton_kin_Theta_variations_hight) {
	  int i = 5; // Index for the last t-range
	  Bool_t Pminus_cut =L1TriggerBits >0 && beam_energy >6.5 && kinfit_CL > kinfit_CL_cut && (Proton_meas_vertex > 52) && (Proton_meas_vertex < 78) && (Pmiss_kinfit <= Pmiss_kinfit_cut) && (Proton_kin_Theta > Proton_kin_Theta_cut);
	  Bool_t t_within_range = (fabs(Minus_t_kin) > t_min[i]) && (fabs(Minus_t_kin) <= t_max[i]);
	  // Log conditions for each entry
	  //  std::cout << "t_range: (" << t_min[i] << ", " << t_max[i] << ")"
	  //          << ", Kinfit CL Cut: " << kinfit_CL_cut
	  //       << ", Pmiss Kinfit Cut: " << Pmiss_kinfit_cut
	  //      << ", Proton Kin Theta Cut: " << Proton_kin_Theta_cut << std::endl;
	  // Construct the histogram name
	  if (Pminus_cut && t_within_range) {
	    TString hist_name = Form("sHist:t-(%.1f-%.1f),CL > %.4f, Pmiss < %.2f ,Angle >%.1f", t_min[i], t_max[i], kinfit_CL_cut, Pmiss_kinfit_cut, Proton_kin_Theta_cut);
	    
	    // Check if the histogram exists and is not null
	    if (histograms.find(hist_name) != histograms.end() && histograms[hist_name] != nullptr) {
	      // Fill the histogram
	      histograms[hist_name]->Fill(mass_2pi_kin, accidweight);
	    }
	  }
	}
      }
    }  
  }
  // Save histograms to a new file
  TFile* new_file = new TFile(TSTring(output_filename), "RECREATE");
  for (auto& pair : histograms) {
    pair.second->Write();  // Write each histogram
    delete pair.second;    // Free memory for each histogram
  }
  // Close files
  new_file->Close();
  file->Close();
  // Script completed successfully
  std::cout << "Systematic study completed successfully." << std::endl;
}
