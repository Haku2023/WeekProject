#include "myproject/field.hpp"
#include "myproject/init_data.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <numbers>
#include <print>
#include <ranges>
#include <vector>

using std::println, std::print;

// 26-12-23: finished simplify and init u
// next    : implement poisson

// continuity equation:
//    ∇·U = 0
// momentum equation:
//    ∂U/∂t + ∇·(U ⊗ U) = -∇p/ρ + ν∇²U
// with continuity equation:
//    ∂U/∂t + (U·∇)U = -∇p/ρ + ν∇²U
// Task 1: prove ∇·(cU) = c(∇·U)+U·(∇c)
//       : and ∇·(U⊗U) = (∇·U)U + (U·∇)U
// ===
// Start Task 1
//    ∇·(cU) = c(∇·U)+U·(∇c)
//    cU = |cu|
//         |cv|
//         |cw|
//    ∇·(cU) = ∂(cu)/∂x + ∂(cv)/∂y + ∂(cw)/∂z
//           = u∂c/∂x + c∂u/∂x + v∂c/∂y + c∂v/∂y + w∂c/∂z + c∂w/∂z
//           = c(∇·U) + U·(∇c)
//    ---
//    ∇·(U⊗U) = (∇·U)U + (U·∇)U
//    U⊗U = |uu uv uw|
//          |vu vv vw|
//          |wu wv ww|
//    ∇·(U⊗U) = |∂(uu)/∂x + ∂(uv)/∂y + ∂(uw)/∂z|
//              |∂(vu)/∂x + ∂(vv)/∂y + ∂(vw)/∂z|
//              |∂(wu)/∂x + ∂(wv)/∂y + ∂(ww)/∂z|
//    ∂(uu)/∂x + ∂(uv)/∂y + ∂(uw)/∂z
//    = u∂u/∂x + u∂u/∂x + u∂v/∂y + v∂u/∂y + u∂w/∂z + w∂u/∂z
//    = u(∂u/∂x + ∂v/∂y + ∂w/∂z )+ (u∂u/∂x +  v∂u/∂y  + w∂u/∂z)
//    ⇒ (∇·U)U + (U·∇)U
// End Task 1
// ===
// Task 2: get the poisson equation
// Start Taks 2
// ∂U/∂t + (U·∇)U = -∇p/ρ + ν∇²U
// ∇·U = 0
// (U_n - U_star)/ Δt = -∇p/ρ
// U_n = U_star - Δt∇p/ρ
// ∇·U_n = ∇·(U_star - Δt∇p/ρ ) = 0
// ∇²p = (ρ/Δt)∇·U_star
// ∂²p/∂x² = (ρ/Δt)*(∂u_star/∂x)
// Taylor(+): p_(x+1)  =
//            p_x +  p_x' * Δx + p_x'' * Δx²/2!  + p_x''' * Δx³/3! + ...
// Taylor(-): p_(x-1)  =
//            p_x -  p_x' * Δx + p_x'' * Δx²/2!  - p_x''' * Δx³/3! + ...
// Δ²p :
//      p_(x+1) + p_(x-1) - 2*p_x = p_x''*Δx² + O(Δx⁴)
//      p_x'' =  (p_(x+1) + p_(x-1) - 2*p_x)/Δx² + O(Δx²)
//
// End Task 2
// ===
// Project 1 : using mesh method + poisson equation to solve it
// init + advect + diffusion + poisson + final
// init + advect + diffusion
// Normal Implementation
// ====== INIT

void predictor(std::span<const double> u, std::span<double> u_star, double dx,
               double dt, double nu) {
  const double inv_dx = 1.0 / dx;
  const double inv_dx2 = inv_dx * inv_dx;

  const auto last = std::ssize(u) - 1;

#pragma omp parallel for
  for (std::ptrdiff_t i = 1; i < last; ++i) {
    const double l = u[i - 1];
    const double c = u[i];
    const double r = u[i + 1];

    const double du_dx = (c > 0.0) ? (c - l) * inv_dx : (r - c) * inv_dx;

    const double d2u_dx2 = (r - 2.0 * c + l) * inv_dx2;

    u_star[i] = c + dt * (-c * du_dx + nu * d2u_dx2);
  }
} // namespace std::print_ln
  //
void poisson_hk(std::span<double> p, std::span<double> pn,
                std::span<double> u_star, double rho, double dt, double dx) {
  double p_l{0}, p_r{0}, B{0}, u_star_l{0}, u_star_r{0};
  for (int count = 0; count < 1000; count++) {
    for (int i = 0; i < p.size(); i++) {
      if (i == 0) {
        u_star_l = 0.0;
        p_l = 0.0;
      } else {
        u_star_l = u_star[i - 1];
        p_l = p[i - 1];
      }
      if (i == p.size() - 1) {
        u_star_r = 0.0;
        p_r = 0.0;
      } else {
        u_star_r = u_star[i + 1];
        p_r = p[i + 1];
      }

      B = (rho / dt) * (u_star_r - u_star_l / 2 / dx);
      pn[i] = (p_r + p_l - B * dx * dx) / 2.0;
    }
    p = pn;
  }
};
bool poisson_codex(std::vector<double> &p, std::vector<double> &pn,
                   std::span<const double> u_star, double rho, double dt,
                   double dx) {
  constexpr int max_iter = 10'000;
  constexpr double tol = 1e-8;

  const auto nx = p.size();

  if (nx < 2 || pn.size() != nx || u_star.size() != nx + 1 || &p == &pn) {
    return false;
  }

  const double dx2 = dx * dx;
  const double inv_dx2 = 1.0 / dx2;
  const double factor = rho / (dt * dx);

  // Calculate RHS once
  std::vector<double> B(nx);

  for (std::size_t i = 0; i < nx; ++i) {
    B[i] = factor * (u_star[i + 1] - u_star[i]);
  }

  // Reference pressure
  p[0] = 0.0;

  // Jacobi iteration
  for (int k = 0; k < max_iter; ++k) {
    double residual = 0.0;

    for (std::size_t i = 0; i < nx; ++i) {
      const double p_l = (i == 0) ? p[i] : p[i - 1];

      const double p_r = (i + 1 == nx) ? p[i] : p[i + 1];

      // Discrete Laplacian
      const double lap = (p_l - 2.0 * p[i] + p_r) * inv_dx2;

      // Maximum absolute residual
      residual = std::max(residual, std::abs(lap - B[i]));

      // Jacobi update
      pn[i] = 0.5 * (p_l + p_r - B[i] * dx2);
    }

    // Current p already satisfies the equation
    if (residual < tol) {
      println("iter counts:{}", k + 1);
      return true;
    }

    // Maintain reference pressure
    pn[0] = 0.0;

    // Exchange pressure buffers
    p.swap(pn);
  }

  return false;
}

void init_u_sin(std::span<double> u) {
  for (int i = 0; i < u.size() - 1; i++) {
    u[i] = std::sin(i / static_cast<double>(u.size()) * 2 * std::numbers::pi);
  }
}

// void poisson(std::span<double> pn, std::span<const double> p,
//              std::span<const double> u_star, double dx, double dt, double nx)
//
//     const
//     double umax = std::ranges::max(u | std::views::transform([](double value)
//     {
//                                      return std::abs(value);
//                                    }));

int main() {

  const InitData cfg{.nx = 6};
  FieldsBase fields_1d{cfg.nx};
  auto &[u, u_star, u_n, p, pn] = fields_1d;
  std::ranges::fill(p, 100.0);
  std::ranges::fill(pn, 100.0);
  init_u_sin(u);
  u_star = u;
  u_n = u;

  println("field U: {}", u);
  println("field U_star: {}", u_star);

  // std::ranges::fill(p, 0.0);
  predictor(u, u_star, cfg.dx, cfg.dt, cfg.nu);
  println("after ade field U: {}", u);
  println("after ade field U_star: {}", u_star);
  println("before poisson p: {}", p);
  println("before poisson pn: {}", pn);
  // poisson(p, pn, u_star, cfg.rho, cfg.dt, cfg.dx);
  const bool converged = poisson_codex(p, pn, u_star, cfg.rho, cfg.dt, cfg.dx);

  if (!converged) {
    println("Poisson solver failed to converge");
  }
  println("after poisson p: {}", p);
  println("after poisson pn: {}", pn);
}
