#include "TF1.h"
#include "TH1.h"
#include "TMath.h"
#include <iostream>
#include <string>
#include <TH1D.h>
#include <TFile.h>
#include <TCanvas.h>
#include <TPad.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TLine.h>
#include <fstream>
#include <vector>
#include "/home/dutta/Script_library/User_fit.h"
Double_t h_min = 0.45;    // Maximum range of histogram (0.42,1.5) (0.5,1.19)
Double_t h_max = 1.7;
Double_t Ig_min = 0.6;
Double_t Ig_max = 1.012;
TCanvas *c2 = new TCanvas("c2", "c2",0,71,1920,1009);

struct chaine_kura {
		std::string name;
		double cl;
		double missing_momentum;
		double angle;
		TH1D* gram;
		int signal;
		int error; 
		double tmin;
		double tmax;
};

void show_it(std::vector<chaine_kura>& sabai_chaine_kura){
		std::ofstream outfile("outputfile.csv");
	    outfile << "t_min,  t_max,    CL, Pmiss, Angle, Signal, error "<<std::endl;
		for(auto kura: sabai_chaine_kura){
				outfile
						//kura.name << "  "
						<< kura.tmin<<", "
						<< kura.tmax<<", "
						<< kura.cl<<", "
						<< kura.missing_momentum<<", "
						<< kura.angle<<", "
						<< kura.signal<<", "
						<< kura.error<<std::endl;

		}
}

void fit_gar_signal_ra_error_le(TH1D* hist, int& r_signal, int& r_error, int canvasno=0){
		//for(int i = 1;i<2;++i){ 
		c2->cd(canvasno);   //  uncomment if not using canvas index
		hist->Draw();  


		int bin_min = hist->GetXaxis()->FindBin(0.7);
		int bin_max = hist->GetXaxis()->FindBin(0.8);
		// Estimate initial parameters for the fit function within the specified range
		double amplitude = 0.0;
		double mean = 0.0;
		double width = 0.0;
		int num_bins = 0;
		for (int bin = bin_min; bin <= bin_max; ++bin) {
				double bin_content = hist->GetBinContent(bin);
				double bin_center = hist->GetBinCenter(bin);
				amplitude += bin_content;
				mean += bin_content * bin_center;
				num_bins++;
		}
		if (amplitude != 0.0) {
				mean /= amplitude;
				for (int bin = bin_min; bin <= bin_max; ++bin) {
						double bin_content = hist->GetBinContent(bin);
						double bin_center = hist->GetBinCenter(bin);
						width += bin_content * (bin_center - mean) * (bin_center - mean);
				}
				width = std::sqrt(width / amplitude);
		}
		std::cout << "Amplitude: " << amplitude << std::endl;
		std::cout << "Mean: " << mean << std::endl;
		std::cout << "Width: " << width << std::endl;

		TF1 *func1 = new TF1("func1",User_fit::totalbw1,h_min,h_max,8);
		func1->SetParName(0,"const"); 
		func1->SetParName(2,"mean_rh0");
		func1->SetParName(1,"sigma_rh0");                                                 
		func1->SetParName(5,"const_f0");
		func1->SetParName(6,"sigma_f0");
		func1->SetParName(7,"mean_f0");
		func1->SetParName(3,"po");
		func1->SetParName(4,"p1");



		func1->SetParameter(0, amplitude );
		//func1->SetParameter(1, 0.1491); 
		func1->SetParameter(2, 0.77526);
		func1->FixParameter(6, 0.1867); 
		func1->FixParameter(7, 1.2755);
		func1->SetParameter(1,0.1525);

		hist->Fit("func1","ER+");
		TLine *line_min = new TLine(Ig_min, 0, Ig_min, hist->GetMaximum());
		line_min->SetLineColor(kBlack);
		line_min->SetLineStyle(2);
		line_min->Draw();
		TLine *line_max = new TLine(Ig_max, 0, Ig_max, hist->GetMaximum());
		line_max->SetLineColor(kBlack);
		line_max->SetLineStyle(2);
		line_max->Draw();

		TF1 *f2_poly = new TF1("f2_poly",User_fit::Backgnd_pol1,h_min ,h_max,2);
		f2_poly->SetParameter(0,func1->GetParameter(3)); 
		f2_poly->FixParameter(1,func1->GetParameter(4)); 
		f2_poly->FixParameter(2,func1->GetParameter(5)); 
		f2_poly->SetLineColor(4);
		f2_poly->Draw("same");



		TF1 *f2_bw1 = new TF1("f2_bw1",User_fit::mybw_relative,h_min ,h_max,3);
		f2_bw1->FixParameter(0,func1->GetParameter(0)); 
		f2_bw1->FixParameter(1,func1->GetParameter(1) ); 
		f2_bw1->FixParameter(2,func1->GetParameter(2) ); 
		f2_bw1->SetLineColor(6);///Blue color for polynomial
		f2_bw1->Draw("same");

		TF1 *f3_bw1 = new TF1("f3_bw1",User_fit::mybw_relative,h_min ,h_max,3);
		f3_bw1->FixParameter(0,func1->GetParameter(5)); 
		f3_bw1->FixParameter(1,func1->GetParameter(6) ); 
		f3_bw1->FixParameter(2,func1->GetParameter(7) ); 
		f3_bw1->SetLineColor(8);///Blue color for polynomial
		f3_bw1->Draw("same");

		TLegend *leg2= new TLegend(0.45, 0.75, 0.58, 0.9);
		leg2->SetBorderSize(0);      
		leg2->AddEntry(func1, "Total_fit", "l");   
		//leg2->AddEntry(f2_bw1, "signal_rh0_fit", "l");
		//leg2->AddEntry(f3_bw1, "f0_meson", "l");    
		//leg2->Draw();
		Double_t x, purity, ex, epurity, background , ebackground;
		Int_t signal = static_cast<Int_t>(f2_bw1->Integral(Ig_min, Ig_max) / hist->GetBinWidth(1));
		Int_t bg1 = static_cast<Int_t>(f2_poly->Integral(Ig_min, Ig_max) / hist->GetBinWidth(1));
		Int_t bg2 = static_cast<Int_t>(f3_bw1->Integral(Ig_min, Ig_max) / hist->GetBinWidth(1));
		//Int_t signal = static_cast<Int_t>(f2_bw1->Integral(Ig_min, Ig_max) / h_2Pi->GetBinWidth(1));

		Int_t esignal = static_cast<Int_t>(sqrt(signal + bg1 + bg1 + bg2 + bg2));
		TLatex latex;
		latex.SetNDC();
		latex.SetTextSize(0.03);
		latex.SetTextAlign(12);
		TString integral_text = Form("Integral: %.4d +/- %.1d", signal, esignal);
		latex.DrawLatex(0.5, 0.15, integral_text);

		r_signal =  signal;
		r_error = esignal; 
}

void Multiple_tbin_Method(){
		gStyle->SetOptFit(111111);  
		//TString Deuterium_cut = "/home/dutta/Documents/SRC_CT_Rho_Analysis/Ifarm_root_file/Systematic/Deuterium_data";
		TString Deuterium_cut = "/home/dutta/Documents/SRC_CT_Rho_Analysis/Ifarm_root_file/Systematic/Carbon_data";
		//TString Deuterium_cut = "/home/dutta/Documents/SRC_CT_Rho_Analysis/Ifarm_root_file/Systematic/Helium_data";

		TFile* file = new TFile(Deuterium_cut + ".root", "read");
		if (!file || file->IsZombie()) {
				std::cout << "Error opening file: " << Deuterium_cut << ".root" << std::endl;
				return;
		}

		std::vector<chaine_kura> sabai_chaine_kura;

		std::cout << "File " << Deuterium_cut << ".root" << " opened successfully." << std::endl;
	//	ofstream output_file("output_struct.csv");
	//	output_file << "Histogram Integral,Error" << endl;
		std::vector<TH1D*> h_2Pi; // Declare a vector of histograms
		//std::vector<Result> results;
		std::vector<Double_t> kinfit_CL_variations = {0.001, 0.0011, 0.0009};
		std::vector<Double_t> Pmiss_kinfit_variations = {0.300, 0.270, 0.330};
		std::vector<Double_t> Proton_kin_Theta = {25, 22.5, 27.5};
		std::vector<Double_t> t_min_vector = {1.0, 1.2, 1.4, 1.8};
		std::vector<Double_t> t_max_vector = {1.2, 1.4, 1.8, 2.6};

		//Double_t t_min = t_min_vector[3];
		//Double_t t_max = t_max_vector[3];
		int print_count = 0;  

		int all_size = kinfit_CL_variations.size() * Pmiss_kinfit_variations.size() * Proton_kin_Theta.size();
		
		int nHist = all_size;
		int nCols = 6;
		int nRows = (nHist + nCols - 1) / nCols;
		c2->Divide(nCols,nRows);
		//c2->Divide(22,6);
		int canvas_no = 0;
       for (size_t t_index = 0; t_index < t_min_vector.size(); t_index++) {
		for (size_t i = 0; i < kinfit_CL_variations.size(); i++) {
				for (size_t j = 0; j < Pmiss_kinfit_variations.size(); j++) {
						for (size_t k = 0; k < Proton_kin_Theta.size(); k++) {
								Double_t kinfit_CL_cut = kinfit_CL_variations[i];
								Double_t Pmiss_kinfit_cut = Pmiss_kinfit_variations[j];
								Double_t Proton_kin_Theta_cut = Proton_kin_Theta[k];
                                double t_min = t_min_vector[t_index];
                                double t_max = t_max_vector[t_index];

								// Construct the histogram name
								TString hist_name = Form("dHist:t-(%.1f-%.1f),CL > %.4f, Pmiss < %.2f ,Angle >%.1f", t_min, t_max, kinfit_CL_cut, Pmiss_kinfit_cut, Proton_kin_Theta_cut);
								TH1D* hist = (TH1D*)file->Get(hist_name);

								// Check if histogram is found
								if (!hist) {
										std::cerr << "Histogram " << hist_name << " not found in the file." << std::endl;
										continue;
								}
								//h_2Pi.push_back(hist);
								std::cout << "Histogram " << hist_name << " found in the file." << std::endl;

								int signal = 0; int error= 0;
								fit_gar_signal_ra_error_le(hist, signal, error,++canvas_no);
								chaine_kura yo_chaine_kura  = {
										std::string(hist_name),
										kinfit_CL_cut,
										Pmiss_kinfit_cut,
										Proton_kin_Theta_cut,
										hist,
										signal,
										error,
										t_min,
										t_max 
								};

								sabai_chaine_kura.push_back(yo_chaine_kura);
						
										
								hist->SetLineColor(print_count + 1);
						}
				}
		}
}
		std::cout << "I am successful in retrieving those files." << std::endl;
		std::cout << "Total number of histograms are  " << print_count << std::endl;
		c2->Update();
		show_it(sabai_chaine_kura);

	//	c2->Print("sabai_plots.gif");
}
