#pragma once
#include <cstdint>
#include <vector>

#include "keta/wind_buffeting.h"

namespace keta {

void fft(std::vector<std::complex<double>>& a, int sign);

struct WindSeries {
  double dt = 0;
  int nt = 0;
  std::vector<std::array<std::vector<double>, 2>> series;
  std::array<Eigen::MatrixXd, 2> cov;
};
WindSeries synthesize_wind(const TurbulenceModel& m, const std::vector<WindPoint>& pts, double n_max, int n_freq,
                           std::uint64_t seed);

Eigen::MatrixXd modal_time_response(const ModalSystem& sys, const Eigen::MatrixXd& Q, double dt);

struct TemporalResponse {
  double sigma = 0, max = 0, min = 0;
  std::vector<double> series;
};
struct TemporalBuffeting {
  double dt = 0;
  std::vector<TemporalResponse> responses;
};
TemporalBuffeting temporal_buffeting(const Model& model, const ModalResults& modal, const BuffetingSpec& spec,
                                     const std::vector<BuffetingRequest>& requests, double n_max, int n_freq,
                                     std::uint64_t seed, int periods = 2);

}
