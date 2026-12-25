#pragma once
#include <vector>

struct FieldsBase {
  std::vector<double> u;
  std::vector<double> u_star;
  std::vector<double> u_n;

  std::vector<double> p;
  std::vector<double> pn;
  explicit FieldsBase(int nx)
      : u(nx + 1), u_star(nx + 1), u_n(nx + 1), p(nx), pn(nx) {}
};
