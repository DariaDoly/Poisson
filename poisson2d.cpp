#include <numbers>
#include <cmath>
#include <vector>
#include <iostream>
#include <iomanip>
#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <chrono>
#include <functional>
#include <utility>
#include <stdexcept>

using SpMat = Eigen::SparseMatrix<double>;

#include "grid.h"

double f_rhs_2d(double xi, double yi) { return 2*std::numbers::pi*std::numbers::pi*std::sin(std::numbers::pi*xi)*std::sin(std::numbers::pi*yi); }

double unit_rhs_2d(double, double) { return 1.0; }

Eigen::VectorXd LDLT_decomp(const SpMat& M, const Eigen::VectorXd& rhs) {
	Eigen::SimplicialLDLT<SpMat> solver;
    solver.compute(M);                          // разложение
    if (solver.info() != Eigen::Success) {
        throw std::runtime_error("LDLT decomposition failed");
    }
    Eigen::VectorXd u = solver.solve(rhs);
	
	return u;
}

std::pair<Eigen::VectorXd, int> grad_method(const SpMat& M, const Eigen::VectorXd& rhs) {
	Eigen::ConjugateGradient<SpMat, Eigen::Lower | Eigen::Upper> cg;
    cg.setTolerance(1e-10);
    cg.compute(M);
    Eigen::VectorXd u = cg.solve(rhs);
    // std::cout << cg.iterations() << ";       ";
	
	return {u, static_cast<int>(cg.iterations())};
}

SpMat poisson_matrix_2d(double hx, double hy, int m) {
	std::vector<Eigen::Triplet<double>> triplets;
    triplets.reserve(5 * m*m);
	
	auto idx = [m](int i, int j) { return i + j * m; };

    for (int j = 0; j < m; ++j) {
        for (int i = 0; i < m; ++i) {
            int k = idx(i, j);
            triplets.push_back({k, k, 2.0 / (hx * hx) + 2.0 / (hy * hy)});   // диагональ
			if (i>0) {
				triplets.push_back({idx(i, j), idx(i-1, j), -1.0 / (hx * hx)});  // сосед слева  (i-1, j) существует, если i > 0
			}
			if (i<m-1) {
				triplets.push_back({idx(i, j), idx(i+1, j), -1.0 / (hx * hx)});  // сосед справа (i+1, j) — если i < m - 1
			}
            if (j>0) {
				triplets.push_back({idx(i, j), idx(i, j-1), -1.0 / (hy * hy)});  // сосед снизу  (i, j-1) — если j > 0
			}
			if (j<m-1) {
				triplets.push_back({idx(i, j), idx(i, j+1), -1.0 / (hy * hy)});  // сосед сверху  (i, j+1) — если j < m − 1
			}
        }
    }
	
	SpMat A(m*m, m*m);
	A.setFromTriplets(triplets.begin(), triplets.end());
	
	return A;
}

void convergence_table(double a, double b, double c, double d) {
	std::cout << "N;   error;    error_ratio;      time;" << "\n";
	double err_sp_old = 0.0;
	for (std::size_t n = 16; n <= 256; n *= 2) {
		std::vector<double> x = linspace(a, b, n+1);
		std::vector<double> y = linspace(c, d, n+1);
		double hx = x[1] - x[0];
		double hy = y[1] - y[0];
		std::size_t n_in_nodes = n-1;
		std::vector<double> x_internal = linspace(a+hx, b-hx, n_in_nodes);
		std::vector<double> y_internal = linspace(c+hy, d-hy, n_in_nodes);
		std::vector<double> Y = apply_func_2d(x_internal, y_internal, f_rhs_2d);
		Eigen::VectorXd rhs = Eigen::Map<Eigen::VectorXd>(Y.data(), Y.size());
		
		auto start = std::chrono::steady_clock::now();
		SpMat A = poisson_matrix_2d(hx, hy, static_cast<int>(n_in_nodes));
		Eigen::VectorXd u_inner_sp = LDLT_decomp(A, rhs);
		auto end = std::chrono::steady_clock::now();
		double seconds_sp = std::chrono::duration<double>(end - start).count();
	
		double max_err = (u_inner_sp - rhs / (2 * std::numbers::pi * std::numbers::pi)).cwiseAbs().maxCoeff();
	
		std::cout << n << ";  ";
		if (n==16) {
		    std::cout << max_err << ";            ; " << seconds_sp << "; ";
		}
		else {
			std::cout << max_err << "; " << err_sp_old/max_err << "; " << seconds_sp << "; ";
		}
		std::cout << "\n";
		err_sp_old = max_err;
	}
}

void time_table(double a, double b, double c, double d) {
	std::cout << "N;   time(LDLT); iter(grad);  time(grad);  max|u_LDLT − u_CG|;" << "\n";
	for (std::size_t n = 128; n <= 512; n *= 2) {
		std::vector<double> x = linspace(a, b, n+1);
		std::vector<double> y = linspace(c, d, n+1);
		double hx = x[1] - x[0];
		double hy = y[1] - y[0];
		std::size_t n_in_nodes = n-1;
		std::vector<double> x_internal = linspace(a+hx, b-hx, n_in_nodes);
		std::vector<double> y_internal = linspace(c+hy, d-hy, n_in_nodes);
		std::vector<double> Y = apply_func_2d(x_internal, y_internal, unit_rhs_2d);
		Eigen::VectorXd rhs = Eigen::Map<Eigen::VectorXd>(Y.data(), Y.size());
		
		SpMat A = poisson_matrix_2d(hx, hy, static_cast<int>(n_in_nodes));
		auto start = std::chrono::steady_clock::now();
		Eigen::VectorXd u_inner_ld = LDLT_decomp(A, rhs);
		auto end = std::chrono::steady_clock::now();
		double seconds_sp = std::chrono::duration<double>(end - start).count();
		
		std::cout << n << ";  ";
		
		std::cout << seconds_sp << "; ";
		
		start = std::chrono::steady_clock::now();
		auto [u_inner_gr, iters] = grad_method(A, rhs);
		end = std::chrono::steady_clock::now();
		seconds_sp = std::chrono::duration<double>(end - start).count();
		
		std::cout << iters << "; ";
		std::cout << seconds_sp << "; ";
	
		double max_err = (u_inner_ld - u_inner_gr).cwiseAbs().maxCoeff();
	
		std::cout << max_err << ";  ";
		std::cout << "\n";
	}
}

int main() {
	
	double x0 = 0.0;
	double xL = 1.0;
	
	double y0 = 0.0;
	double yL = 1.0;
	
	convergence_table(x0, xL, y0, yL);
	time_table(x0, xL, y0, yL);
	
    return 0;
}