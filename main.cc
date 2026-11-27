#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#include <iomanip>
#include <nlopt.hpp>
#include <boost/math/distributions/non_central_chi_squared.hpp>

double cirpdf(double y, double t, double x, double s, double a, double b,
              double sigma) {

  double d = std::exp(-a * (t - s));

  double c = (2 * a) / (std::pow(sigma, 2) * (1 - d));

  double q = ((2 * a * b) / std::pow(sigma, 2)) - 1;

  double z = 2 * c * y;

  double lambda = 2 * c * x * d;

  double dg = 2 * q + 2;

  if (!(2 * a * b > sigma * sigma)) {
    return 1e-100;
  } else {
    boost::math::non_central_chi_squared_distribution<double> dist(dg, lambda);

    return 2 * c * boost::math::pdf(dist, z);
  }
}

double negativeLogLikelihood(double a, double b, double sigma,
                             const std::vector<double> &t,
                             const std::vector<double> &data) {

  if (a <= 0 || b <= 0 || sigma <= 0) {
    return 1e10;
  }

  if (2 * a * b <= sigma * sigma) {
    return 1e10;
  }

  double logLikelihood = 0.0;

  for (std::size_t i = 1; i < data.size(); i++) {

    double x = data[i - 1];
    double y = data[i];

    double s = t[i - 1];
    double currentTime = t[i];

    double p = cirpdf(y, currentTime, x, s, a, b, sigma);

    if (p <= 0 || !std::isfinite(p)) {
      return 1e10;
    }

    logLikelihood += std::log(p);
  }

  return -logLikelihood;
}

struct CIRData {
  const std::vector<double> &t;
  const std::vector<double> &data;
};

double objective(const std::vector<double> &params,
                 std::vector<double> & /*grad*/, void *userData) {

  const CIRData *dataset = static_cast<const CIRData *>(userData);

  double a = params[0];
  double b = params[1];
  double sigma = params[2];

  return negativeLogLikelihood(a, b, sigma, dataset->t, dataset->data);
}

double fellerConstraint(const std::vector<double> &params,
                        std::vector<double> & /*grad*/, void * /*userData*/) {

  double a = params[0];
  double b = params[1];
  double sigma = params[2];

  return sigma * sigma - 2 * a * b + 1e-8;
}

int main() {
  std::ifstream file("CIRDataSet.csv");

  if (!file.is_open()) {
    std::cerr << "Cannot open file\n";
    return 1;
  }

  std::string line;

  int count = 0;

  std::getline(file, line, '\r');

  std::vector<double> t;
  std::vector<double> data;

  while (std::getline(file, line, '\r')) {
    std::istringstream ss(line);

    std::string timeStr;
    std::string rateStr;

    std::getline(ss, timeStr, ',');
    std::getline(ss, rateStr);

    double time = std::stod(timeStr);
    double rate = std::stod(rateStr);

    t.push_back(time);
    data.push_back(rate);

    // std::cout << time << "|" << rate << '\n';
    count++;
  }

  std::cout << "Time vector size: " << t.size() << '\n';
  std::cout << "Data vector size: " << data.size() << '\n';

  std::cout << "First time: " << t[0] << '\n';
  std::cout << "First rate: " << data[0] << '\n';

  std::cout << "Number of observations: " << count << '\n';

  double a = 0.8;
  double b = 0.05;

  for (double sigma : {0.05, 0.10, 0.15, 0.30}) {

    double result = negativeLogLikelihood(a, b, sigma, t, data);

    std::cout << "Sigma: " << sigma << " | NLL: " << result << '\n';
  }

  nlopt::opt opt(nlopt::LN_BOBYQA, 3);

  std::cout << "Optimizer dimension: " << opt.get_dimension() << '\n';

  CIRData dataset{t, data};

  std::vector<double> params = {4.0, 0.03, 0.12};

  // std::vector<double> grad;

  // double result = objective(params, grad, &dataset);

  // std::cout << "Objective test: " << result << '\n';

  opt.set_min_objective(objective, &dataset);

  opt.set_lower_bounds({1e-6, 1e-6, 1e-6});

  // opt.add_inequality_constraint(fellerConstraint, nullptr, 1e-10);

  opt.set_initial_step({0.5, 0.002, 0.01});

  opt.set_xtol_rel(1e-7);

  opt.set_ftol_abs(1e-8);

  opt.set_maxeval(5000);

  double minNLL;

  nlopt::result status = opt.optimize(params, minNLL);

  std::cout << std::setprecision(10);

  std::cout << "\nOptimization results:\n";

  std::cout << "a: " << params[0] << '\n';
  std::cout << "b: " << params[1] << '\n';
  std::cout << "sigma: " << params[2] << '\n';

  std::cout << "Minimum NLL: " << minNLL << '\n';

  std::cout << "Status: " << status << '\n';

  std::cout << "Function evaluations: " << opt.get_numevals() << '\n';

  std::cout << "Feller margin: "
            << 2 * params[0] * params[1] 
            - params[2] * params[2] << '\n';

  return 0;
}