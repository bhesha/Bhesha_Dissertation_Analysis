void multiple_error() {
    // Define the arrays of y1val and ey2val
   Double_t y1val[] = {3628042,1207764,627223,265224,115039,94652}; //thrown deuterium
        Int_t nPoints = sizeof(y1val) / sizeof(y1val[0]);

    double_t y2val[] = {1253429,410918,200181,64105,18181,9168};   //observed deuterium
     
    // Calculate and print the error for each pair of values
    for (Int_t i = 0; i < nPoints; ++i) {
        Double_t ey1val = TMath::Sqrt(y1val[i]);
        Double_t ey2val = TMath::Sqrt(y2val[i]);

        Double_t error = TMath::Sqrt(TMath::Power(ey2val / y2val[i], 2) + TMath::Power(ey1val / y1val[i], 2));

       // std::cout << "Error for point " << i + 1 << ": " << error << std::endl;
        std::cout << "Error in terms of percentage " << i + 1 << ": " <<100* error << std::endl;
    }
}


