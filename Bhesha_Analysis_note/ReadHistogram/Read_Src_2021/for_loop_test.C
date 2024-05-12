#include <iostream>
#include <vector>
using namespace std;
int main() {
  // Define the parameter vectors
  vector<double> kinfit_CL_variations = {0.001, 0.0011, 0.0009};
  vector<double> Pmiss_kinfit_variations = {0.300, 0.270, 0.330};
  vector<double> Proton_kin_Theta_lowt = {25, 22.5, 27.5};
  vector<double> Proton_kin_Theta_hight = {98, 99, 97};
  vector<double> t_min_vector = {1.0, 1.2, 1.4, 1.8, 2.6, 3.6};
  vector<double> t_max_vector = {1.2, 1.4, 1.8, 2.6, 3.4, 4.6};
  // Initialize print count
  int print_count = 0;
  // Nested loops
  // for (size_t t_index = 0; t_index < t_min_vector.size(); t_index++) {
  for (size_t t_index = 4 ;t_index < t_min_vector.size(); t_index++) {
    for (size_t i = 0; i < kinfit_CL_variations.size(); i++) {
      for (size_t j = 0; j < Pmiss_kinfit_variations.size(); j++) {
	for (size_t k = 0; k < Proton_kin_Theta_lowt.size(); k++) {
	  // Access parameter values using indices
	  double kinfit_CL_cut = kinfit_CL_variations[i];
	  double Pmiss_kinfit_cut = Pmiss_kinfit_variations[j];
	  // double Proton_kin_Theta_cut = Proton_kin_Theta[k];
	  double Proton_kin_Theta_cut = 0.0; // Initialize Proton_kin_Theta_cut
          
	  if (t_index == 5) {
	    // Use high t variation for the range 3.4 - 4.6
	    Proton_kin_Theta_cut = Proton_kin_Theta_hight[k];
	  } else {
	    // Use low t variation for other ranges
	    Proton_kin_Theta_cut = Proton_kin_Theta_lowt[k];
	  }
	  double t_min = t_min_vector[t_index];
	  double t_max = t_max_vector[t_index];
	  
	  // Print the values of each loop variable to see the order of iteration
	  cout << "dHist:t-(" << t_min << "-" << t_max << "), CL >" << kinfit_CL_cut
	       << ", Pmiss <" << Pmiss_kinfit_cut << ", Angle >" << Proton_kin_Theta_cut << endl;
                    
	  print_count++;
	}
      }
    }
  }
  // Print the total number of loop iterations
  cout << "The loop printed " << print_count << " times." << endl;
  return 0;
}
