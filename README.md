# CIR Model Calibration in C++

## Overview

This project implements maximum likelihood parameter estimation for the Cox–Ingersoll–Ross (CIR) stochastic interest rate model.

The project was developed as part of the 1TD184 Optimisation course at Uppsala University.

## Methodology

- Financial time-series data processing
- CIR conditional transition density
- Maximum likelihood estimation
- Negative log-likelihood minimization
- Feller-condition enforcement
- Derivative-free numerical optimization
- Sensitivity analysis using multiple initial guesses

## Technologies

- C++17
- Boost.Math
- NLopt
- MATLAB for visualization
- LaTeX for scientific reporting

## Results

| Parameter | Estimated value |
|---|---:|
| Mean-reversion speed (a) | 5.598135 |
| Long-term mean (b) | 0.04956560 |
| Volatility (sigma) | 0.153168 |
| Negative log-likelihood | -3180.143892 |

COBYLA and BOBYQA were investigated as optimization methods. Under the tested settings, BOBYQA reached its stopping tolerance more efficiently.

Five different initial guesses produced nearly identical parameter estimates, providing evidence of numerical robustness without establishing global optimality.

## Installation

Install the required numerical libraries on macOS:

```bash
brew install boost nlopt
```

## Compilation

```bash
clang++ -std=c++17 -O2 -Wall -Wextra \
    -I"$(brew --prefix boost)/include" \
    -I"$(brew --prefix nlopt)/include" \
    -L"$(brew --prefix nlopt)/lib" \
    main.cc -lnlopt -o main
```

## Execution

Place the authorized input dataset, CIRDataSet.csv, in the working directory.

```bash
./main
```

## Limitations

- Local optimization does not guarantee global optimality.
- The standard CIR model does not accommodate negative interest rates.
- The parameters are expressed in the time units of the supplied dataset.
- Robustness to initial guesses does not establish statistical model accuracy or out-of-sample predictive performance.

## Acknowledgements

The assignment formulation, dataset and original MATLAB transition-density function were supplied through Uppsala University.

AI-assisted tutoring, debugging and report preparation were used during development.
