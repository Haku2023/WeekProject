#pragma once
struct InitData {
  int nx = 100;

  double dx = 5.0;
  double dt = 1.0;
  double nu = 0.001;
  double rho = 1000;

  double inv_dx = 1.0 / dx;
  double inv_dx2 = inv_dx * inv_dx;
};
