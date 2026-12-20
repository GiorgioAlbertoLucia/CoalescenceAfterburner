/*
    Code for the Levy-Tsallis fit of the pT spectra
*/
#pragma once

#include <cmath>

double LevyTsallisTF1(double* x, double* params)
{
  double Norm = params[0];
  double n = params[1];
  double T = params[2];
  double m = params[3];
  return (x[0] * Norm * (n - 1) * (n - 2)) / (n * T * (n * T + m * (n - 2))) *
         std::pow(1 + (std::sqrt(m * m + x[0] * x[0]) - m) / (n * T), -n);
}

