#pragma once
#include <vector>

#include "keta/link_history.h"

namespace keta {

struct TrackDeck {
  double length = 0;
  double A = 0, I = 0, E = 210e9, alpha = 1e-5;
  double e_track = 0;
  double e_bearing = 0;
  double k_left = 0, k_right = 0;
  double dT = 0;
};

struct TrackBridgeInput {
  double element = 2.0;
  double emb_left = 300, emb_right = 300;
  double rail_A = 0, rail_I = 0, rail_E = 210e9, rail_alpha = 1.2e-5, rail_dT = 0;
  double k_unloaded = 0, r_unloaded = 0, k_loaded = 0, r_loaded = 0;
  std::vector<TrackDeck> decks;
};

struct TrainPass {
  double length = 300;
  double horizontal = 20e3;
  double vertical = 80e3;
  bool forward = true;
  double front_first = 0, front_last = 0;
  int positions = 16;
};

struct TrackState {
  double rail_min = 0, rail_max = 0;
  std::vector<double> bearing;
  double rel_deck = 0;
  double rel_ground = 0;
};

struct TrackBridgeResult {
  TrackState thermal;
  std::vector<TrackState> positions;
  TrackState envelope;
};

TrackBridgeResult track_bridge_uic774(const TrackBridgeInput& in, const TrainPass& train, int steps = 10);

}
