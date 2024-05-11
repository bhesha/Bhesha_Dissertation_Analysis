#include "TF1.h"
#include "TH1.h"
#include "TMath.h"
#include<iostream>          // For printing messages to the terminal
#include<string>            // For strings
#include<TH1D.h>            // ROOT histograms
#include<TFile.h>           // ROOT files
#include<TCanvas.h>         // ROOT canvas for plotting
#include<TPad.h>            // ROOT pads for advanced plotting
#include<TLegend.h>         // ROOT legends for plots
#include<TLatex.h>          // ROOT latex for flexible text drawing
#include<TLine.h>  
#include "/home/dutta/Script_library/User_fit.h"
void One_Array_method(){
  // gStyle->SetOptStat(0);
  gStyle->SetOptFit(1111);      
  Double_t h_min =0.45;         //Lower_Range of Total functions 
  Double_t h_max =1.7;          //Upper_Range of Total functions
  Double_t Ig_min =0.6;         //Lower_Range for Integrated Yields
  Double_t Ig_max =0.92;        //Upper_Range for Integrated Yield 
  TString Deuterium_cut = "/home/dutta/Documents/SRC_CT_Rho_Analysis/Ifarm_root_file/Systematic/Deuterium_data.root"; //Open file.
  //TString Deuterium_cut = "/home/dutta/Documents/SRC_CT_Rho_Analysis/Ifarm_root_file/Systematic/Deuterium_data.root"; 
  ofstream output_file("output_observed.csv");        //Create output.csv file to save yield and integral
  output_file << "Histogram Integral,Error" << endl;
  TFile *file = new TFile(Deuterium_cut, "read");
  TH1F *h_2Pi[6]; // Declare an array of histograms
  h_2Pi[0] = (TH1F*)file->Get("dHist:t-(1.0-1.2),CL > 0.0010, Pmiss < 0.30 ,Angle >25.0;1");
  h_2Pi[1] = (TH1F*)file->Get("dHist:t-(1.2-1.4),CL > 0.0010, Pmiss < 0.30 ,Angle >25.0;1");   
  h_2Pi[2] = (TH1F*)file->Get("dHist:t-(1.4-1.8),CL > 0.0010, Pmiss < 0.30 ,Angle >25.0;1");  
  h_2Pi[3] = (TH1F*)file->Get("dHist:t-(1.8-2.6),CL > 0.0010, Pmiss < 0.30 ,Angle >25.0;1");  
  h_2Pi[4] = (TH1F*)file->Get("dHist:t-(2.6-3.4),CL > 0.0010, Pmiss < 0.30 ,Angle >25.0;1");  
  h_2Pi[5] = (TH1F*)file->Get("dHist:t-(3.4-4.6),CL > 0.0010, Pmiss < 0.30 ,Angle >20.0;1"); 
  TCanvas *c1 = new TCanvas("c1", "c1", 1000, 700); // Canvas for printing the yields with histograms
  // c1->Divide(1,1);
  c1->Divide(2,2);
  //  Int_t i =4;
  for (int i = 0; i <4 ; ++i) {   //looping over the histograms
    c1->cd(i+1);
    h_2Pi[i]->Draw();        
    /////////////////////%%%%%%%%%%%/////////////////////////
    // We want to fit the histogram, knowing that the mass of rho0 mesons peaks at 0.7756 GeV. To obtain the initial amplitude, we select two bins
    // from 0.7 to 0.8 GeV. We loop over the selected bins to obtain the bin centers for the x-axis and y-axis. To calculate the amplitude, we sum
    // the contents of all the bins and set this value as the initial amplitude during the fitting process. This helps in initializing the amplitude.
    ////////////////////%%%%%%%%%%%%////////////////////////
    int bin_min = h_2Pi[i]->GetXaxis()->FindBin(0.7);     
    int bin_max = h_2Pi[i]->GetXaxis()->FindBin(0.8);
    // Estimate initial parameters for the fit function within the specified range
    double amplitude = 0.0;
    double mean = 0.0;
    double width = 0.0;
    int num_bins = 0;
    for (int bin = bin_min; bin <= bin_max; ++bin) {
      double bin_content = h_2Pi[i]->GetBinContent(bin);
      double bin_center = h_2Pi[i]->GetBinCenter(bin);
      amplitude += bin_content;
      mean += bin_content * bin_center;
      num_bins++;
    }
    if (amplitude != 0.0) {
      mean /= amplitude;
      for (int bin = bin_min; bin <= bin_max; ++bin) {
	double bin_content = h_2Pi[i]->GetBinContent(bin);
	double bin_center = h_2Pi[i]->GetBinCenter(bin);
	width += bin_content * (bin_center - mean) * (bin_center - mean);
      }
      width = std::sqrt(width / amplitude);
    }
    std::cout << "Amplitude: " << amplitude << std::endl;
    std::cout << "Mean: " << mean << std::endl;
    std::cout << "Width: " << width << std::endl;
    ///////////////////////////%%%%%%%%%%%%%%%%%%//////////////////////////////
    // TF1 *func1 = new TF1("func1",User_fit::global1,h_min,h_max,5);
    TF1 *func1 = new TF1("func1",User_fit::totalbw1,h_min,h_max,8);  // BW + pol1 +BW 
    func1->SetParName(0,"const"); 
    func1->SetParName(2,"mean_rh0");
    func1->SetParName(1,"sigma_rh0");                                                 
    func1->SetParName(5,"const_f0");
    func1->SetParName(6,"sigma_f0");
    func1->SetParName(7,"mean_f0");
    func1->SetParName(3,"po");
    func1->SetParName(4,"p1");
    func1->SetParameter(0, amplitude );
    func1->SetParameter(2, 0.77526);
    func1->FixParameter(6, 0.1867); 
    func1->FixParameter(7, 1.2755);
    func1->SetParameter(1,0.1491);
    h_2Pi[i]->Fit("func1","ER+");
    Double_t chiSquare = func1->GetChisquare();
    Double_t ndf = func1->GetNDF();
    Double_t chiSquareNDF = chiSquare / ndf;
    // Draw horizontal lines at h_min and h_max
    TLine *line_min = new TLine(Ig_min, 0, Ig_min, h_2Pi[i]->GetMaximum());
    line_min->SetLineColor(kBlack);
    line_min->SetLineStyle(2);
    line_min->Draw();
    TLine *line_max = new TLine(Ig_max, 0, Ig_max, h_2Pi[i]->GetMaximum());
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

    //////////////////%%%%%%%%%%%%%%%%%%%%%%%%%%%%/////////////////////////////////
    //Here, the signal yields of functions are calculated by integrating the functions over the range.
    //To account for normalization with data, we divide that by the bin width. 
    ////////////////////%%%%%%%%%%%%%%%%%%%%%%%%%%/////////////////////////////////////
    Int_t signal = static_cast<Int_t>(f2_bw1->Integral(Ig_min, Ig_max) / h_2Pi[i]->GetBinWidth(1)); 
    Int_t bg1 = static_cast<Int_t>(f2_poly->Integral(Ig_min, Ig_max) / h_2Pi[i]->GetBinWidth(1));
    Int_t bg2 = static_cast<Int_t>(f3_bw1->Integral(Ig_min, Ig_max) / h_2Pi[i]->GetBinWidth(1));
    Int_t esignal = static_cast<Int_t>(sqrt(signal + bg1 + bg1 + bg2 + bg2)); ///Uncertainity in Yield assuming poission distributions.
    TLatex latex;
    latex.SetNDC();
    latex.SetTextSize(0.03);
    latex.SetTextAlign(12);
    TString integral_text = Form("Integral: %.4d +/- %.1d", signal, esignal);
    latex.DrawLatex(0.5, 0.15, integral_text);
    cout << "h_2Pi" << i+1 << " integral: " << signal << " +/- " << esignal << endl;
    output_file << "h_2Pi" << i+1 << " integral: " << signal << " +/- " << esignal << endl;
    //output_file << "h_2Pi" << i+1 << " Chisquare " << chiSquare << "," << ndf <<","<< chiSquareNDF << endl;
  }
}
