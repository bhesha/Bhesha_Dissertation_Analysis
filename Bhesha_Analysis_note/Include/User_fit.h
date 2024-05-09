#ifndef Breight_H_06_09_2023
#define Breight_H_06_09_2023
namespace User_fit{
  Double_t mybw_relative(Double_t* x, Double_t* par)
  {
    Double_t amplitude = par[0];
    // Double_t amplitude = par[0]*0.63661977236;
    Double_t gamma0 = par[1]; // Gamma = par[1] M =par2
    Double_t mass = par[2]; 
    //Apply the variable width correction.
    Double_t mpi = 0.13957039;  
    Double_t y = pow((x[0]*x[0] - 4*mpi*mpi)/(mass*mass-4*mpi*mpi),1.5);
    Double_t gamma = ((mass*gamma0*y)/x[0]);    //gamma correction
    // Calcuate the Breit-Weigner resonance function.
    Double_t xxMinusmm = pow(mass, 2) - pow(x[0], 2);
    Double_t bw  = amplitude*mass*gamma*x[0]/((pow(xxMinusmm, 2)) + (pow(mass*gamma, 2))); //Width corrected applied
    //Double_t bw  = amplitude*mass*gamma0*x[0]/((pow(xxMinusmm, 2)) + (pow(mass*gamma0, 2))); //Width corrected not applied
    return bw;
  }
  /*////// Breit-weigner Relativistic Case
    Double_t mybw_relative(Double_t* x, Double_t* par)
    {
    Double_t mm = (par[2]*par[2]); // Gamma = par[1] M =par2
    Double_t gg = (par[1]*par[1]); 
    Double_t mg = (par[2]*par[1]); 
    Double_t xxMinusmm = ((x[0]*x[0]) - (par[2]*par[2]));
    Double_t y = sqrt(mm *(mm +gg));
    Double_t k = (0.90031631615710606*mg*y)/(sqrt(mm+y)); //2*sqrt(2)/pi = 0.9003163....
    Double_t bw = (par[0]*(k/(xxMinusmm*xxMinusmm + mg*mg)));
    return bw;
    }
  */
  Double_t Backgnd_pol1(Double_t* x, Double_t* par)
  {
    Double_t poly_1 = par[0] + par[1]*x[0];
    return poly_1;
  }
  Double_t Backgnd_pol2(Double_t* x, Double_t* par)
  {
    Double_t poly_2 = par[0] + par[1]*x[0] + par[2]*x[0]*x[0];
    return poly_2;
  }
  Double_t Backgnd_pol3(Double_t* x, Double_t* par)
  {  
    Double_t poly_3 = par[0] + par[1]*x[0] + par[2]*x[0]*x[0] + par[3]*x[0]*x[0]*x[0];
    return poly_3;
  }
  Double_t Backgnd_pol4(Double_t* x, Double_t* par)
  {
    Double_t poly_4 = par[0] + par[1]*x[0] + par[2]*x[0]*x[0] + par[3]*x[0]*x[0]*x[0] + par[4]*x[0]*x[0]*x[0]*x[0];
    return poly_4;
  }
  Double_t Bernister_pol4(Double_t* x, Double_t* par)
  {
    Double_t t = x[0];
    Double_t t2 = t * t;
    Double_t t3 = t2 * t;
    Double_t t4 = t3 * t;
    Double_t bernister = par[0] * (1 - t) * (1 - t) * (1 - t) * (1 - t) +
      par[1] * 4 * t * (1 - t) * (1 - t) * (1 - t) +
      par[2] * 6 * t2 * (1 - t) * (1 - t) +
      par[3] * 4 * t3 * (1 - t) +
      par[4] * t4;
    return bernister;
  }
  Double_t global1(Double_t* x, Double_t* par)
  {
    return mybw_relative(x, par) + Backgnd_pol1(x, &par[3]);
  }
  Double_t global2(Double_t* x, Double_t* par)
  {
    return mybw_relative(x, par) + Backgnd_pol2(x, &par[3]);
  }
  Double_t totalbw2(Double_t* x, Double_t* par)
  {
    return mybw_relative(x, par) + Backgnd_pol2(x, &par[3]) + mybw_relative(x, &par[6]);
  }
  Double_t totalbw1(Double_t* x, Double_t* par)
  {
    return mybw_relative(x, par) + Backgnd_pol1(x, &par[3]) + mybw_relative(x, &par[5]);
  }
  Double_t totalbw3(Double_t* x, Double_t* par)
  {
    return mybw_relative(x, par) + Backgnd_pol3(x, &par[3]) + mybw_relative(x, &par[7]);
  }
  Double_t totalbw4(Double_t* x, Double_t* par)
  {
    return mybw_relative(x, par) + Backgnd_pol4(x, &par[3]) + mybw_relative(x, &par[8]);
  }
  Double_t totalberni4(Double_t* x, Double_t* par)
  {
    return mybw_relative(x, par) + Bernister_pol4(x, &par[3]) + mybw_relative(x, &par[8]);
  }
  Double_t totalbw1_bw(Double_t* x, Double_t* par)
  {
    return mybw_relative(x, par) + Backgnd_pol2(x, &par[3]) + mybw_relative(x, &par[5]) + mybw_relative(x, &par[8]);
  }
  Double_t totalbw2_bw(Double_t* x, Double_t* par)
  {
    return mybw_relative(x, par) + Backgnd_pol2(x, &par[3]) + mybw_relative(x, &par[6]) + mybw_relative(x, &par[9]);
  }
  Double_t totalbw4_bw(Double_t* x, Double_t* par)
  {
    return mybw_relative(x, par) + Backgnd_pol4(x, &par[3]) + mybw_relative(x, &par[8]) + mybw_relative(x, &par[11]);
  }
}
#endif
