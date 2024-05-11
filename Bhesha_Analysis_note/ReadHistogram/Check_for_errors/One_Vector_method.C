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
void One_Vector_method()
{
  gStyle->SetOptFit(111111);  
  Double_t h_min =0.45;         //Lower_Range of Total functions 
  Double_t h_max =1.7;          //Upper_Range of Total functions
  Double_t Ig_min =0.6;         //Lower_Range for Integrated Yields
  Double_t Ig_max =0.92;        //Upper_Range for Integrated Yield 
  TString Deuterium_cut = "/home/dutta/Documents/SRC_CT_Rho_Analysis/Ifarm_root_file/Systematic/Deuterium_data";
  TFile* file = new TFile(Deuterium_cut + ".root", "read");
  if (!file || file->IsZombie()) {
    std::cout << "Error opening file: myFile.root" << std::endl;
    return;
  }
  std::cout << "File " << Deuterium_cut << ".root" << " opened successfully." << std::endl;
  std::vector<TH1F*> h_2Pi(4); // Declare a vector of histograms
  std::vector<Double_t> t_min = {1.0, 1.2, 1.4 ,1.8};
  std::vector<Double_t> t_max = {1.2, 1.4, 1.8, 2.6};
  for (int i = 0; i < h_2Pi.size(); ++i) {
    TString hist_name = Form("dHist:t-(%.1f-%.1f),CL > 0.0010, Pmiss < 0.30 ,Angle >25.0;1",t_min[i],t_max[i]);
    h_2Pi[i] = (TH1F*)file->Get(hist_name);
    if (h_2Pi[i] != nullptr) {
      std::cout << "Histogram " << hist_name << " found in the file." << std::endl;
    } else {
      std::cout << "Histogram " << hist_name << " not found in the file." << std::endl;
    }
  }
  ofstream output_file("output_data_alternate.csv");
  output_file << "Histogram Integral,Error" << endl;
  //int nHist = h_2Pi.size();
  //int nCols = 2;
  //int nRows = (nHist + nCols - 1) / nCols;
  TCanvas *c1 = new TCanvas("c1", "c1",0,71,1920,1009);
  //c1->Divide(nCols, nRows);
  c1->Divide(2,2);
  for (int i = 0; i < h_2Pi.size(); ++i) {
    //c1->cd(canvasIndex);   //////only for canvas index
    c1->cd(i+1);   //  uncomment if not using canvas index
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
    // Fit the histogram with the total function
    TF1* func1 = new TF1("func1", User_fit::totalbw1, h_min, h_max, 8);  // BW + pol1 +BW 
    //TF1* func1 = new TF1("func1", User_fit::mybw_relative, h_min, h_max, 3);
    func1->SetParName(0,"const"); 
    func1->SetParName(2,"mean_rh0");
    func1->SetParName(1,"sigma_rh0");                                                 
    func1->SetParName(5,"const_f0");
    func1->SetParName(6,"sigma_f0");
    func1->SetParName(7,"mean_f0");
    func1->SetParName(3,"po");
    func1->SetParName(4,"p1");            
    func1->SetParameter(0, amplitude );
    //func1->SetParameter(0, 88.82); 
    func1->SetParameter(2, 0.77526);
    func1->FixParameter(6, 0.1867); 
    func1->FixParameter(7, 1.2755);
    func1->SetParameter(1,0.1491);
    h_2Pi[i]->SetLineColor(i+1);
    h_2Pi[i]->Fit("func1","R+");
    h_2Pi[i]->GetXaxis()->SetTitle("Invariant Mass (GeV/c^2)");
    h_2Pi[i]->GetYaxis()->SetTitle("Counts");
    Double_t chiSquare = func1->GetChisquare();
    Double_t ndf = func1->GetNDF();
    Double_t chiSquareNDF = chiSquare / ndf;
    TLine *line_min = new TLine(Ig_min, 0, Ig_min, h_2Pi[i]->GetMaximum());
    line_min->SetLineColor(kBlack);
    line_min->SetLineStyle(2);
    line_min->Draw();
    TLine *line_max = new TLine(Ig_max, 0, Ig_max, h_2Pi[i]->GetMaximum());
    line_max->SetLineColor(kBlack);
    line_max->SetLineStyle(2);
    line_max->Draw();
    
    TF1 *f2_poly = new TF1("f2_poly",User_fit::Backgnd_pol1,h_min ,h_max,2);
    f2_poly->FixParameter(0,func1->GetParameter(3)); 
    f2_poly->FixParameter(1,func1->GetParameter(4) ); 
    f2_poly->FixParameter(2,func1->GetParameter(5) ); 
    f2_poly->SetLineColor(4);///Blue color for polynomial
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
    Int_t signal = static_cast<Int_t>(f2_bw1->Integral(Ig_min, Ig_max) / h_2Pi[i]->GetBinWidth(1));
    Int_t bg1 = static_cast<Int_t>(f2_poly->Integral(Ig_min, Ig_max) / h_2Pi[i]->GetBinWidth(1));
    Int_t bg2 = static_cast<Int_t>(f3_bw1->Integral(Ig_min, Ig_max) / h_2Pi[i]->GetBinWidth(1));
    //Int_t signal = static_cast<Int_t>(f2_bw1->Integral(Ig_min, Ig_max) / h_2Pi->GetBinWidth(1));
    Int_t esignal = static_cast<Int_t>(sqrt(signal + bg1 + bg1 + bg2 + bg2));
    // output_file << signal << "," << esignal << endl;
    output_file << "dHist:t-(" << t_min[i] << "-" << t_max[i] << "),CL > 0.0010, Pmiss < 0.30 ,Angle >25.0;1::integral " << signal << ", error " << esignal << std::endl;    
    TLatex latex;
    latex.SetNDC();
    latex.SetTextSize(0.03);
    latex.SetTextAlign(12);
    TString integral_text = Form("Integral: %.4d +/- %.1d", signal, esignal);
    latex.DrawLatex(0.5, 0.15, integral_text);
    // delete fit_func;
  }
  
  output_file.close();
  // file->Close();
  //c1->Print("output_plots_alternate.gif");
  // delete c1;
}
  /*  
    Int_t Npar = 6;
    Double_t x[Npar];
    func1->GetParameters(&x[0]);
 
    Int_t NP = 100;
    Double_t xx[NP], yy[NP];
    
    for (Int_t i = 0; i < NP; ++i) {
      xx[i] = h_min + (h_max - h_min) / NP * (i + 0.5);
      yy[i] = User_fit::total1(&xx[i], &x[0]);
    }
    
    TGraph *gr = new TGraph(NP, xx, yy);
    gr->SetLineColor(i + 1);
    gr->SetLineWidth(1);
    gr->Draw("c,same");
    
    Double_t igmin, igmax;
    igmin = h_2Pi[i]->GetXaxis()->GetXmin();
    igmax = h_2Pi[i]->GetXaxis()->GetXmax();
    TF1 *f1_g = new TF1("f1_g", User_fit::total1, igmin, igmax, Npar);
    f1_g->SetParameters(&x[0]);
    
    Double_t yIgmin = f1_g->Integral(igmin, igmax) / (h_max - h_min);
    Double_t yIgmax = f1_g->Integral(Ig_min, Ig_max) / (h_max - h_min);
    Double_t Yield_Integral = yIgmax - yIgmin;
    Double_t Yield_Error = TMath::Sqrt(yIgmax + yIgmin);
    
    output_file << Yield_Integral << "," << Yield_Error << endl;
  }
  
  //output_file.close();
  
  c1->Print("output_plots_alternate.pdf");
  //file->Close();
}
*/
