#include <iostream>
#include <cmath>
#include "TMath.h"

void error() {
    // Define the given values
    Double_t y1val = 3628042.0;
    Double_t ey1val = TMath::Sqrt(y1val);
    Double_t y2val = 1253429.0;
    Double_t ey2val = TMath::Sqrt(y2val);

    // Calculate the expression
    Double_t error = TMath::Sqrt(TMath::Power(ey2val / y2val, 2) + TMath::Power(ey1val / y1val, 2));

    // Print the result
    std::cout << "Error: " << error << std::endl;

    return 0;
}
