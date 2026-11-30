#include <numbers>
#include <cmath>
#include <vector>
#include <iostream>
#include <iomanip>
#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <chrono>

using SpMat = Eigen::SparseMatrix<double>;

#include "grid.h"

double f_rhs(double t) { return std::numbers::pi*std::numbers::pi*std::sin(std::numbers::pi*t); }

Eigen::VectorXd linear_sol(const Eigen::VectorXd& rhs, double h, int n){
	Eigen::MatrixXd L = Eigen::MatrixXd::Zero(n, n);
	
	L.diagonal().setConstant(2.0/h/h);
    L.diagonal(1).setConstant(-1.0/h/h);
    L.diagonal(-1).setConstant(-1.0/h/h);
	
	Eigen::VectorXd u_inner = L.lu().solve(rhs);
	return u_inner;
}

Eigen::VectorXd linear_sol_sparse(const Eigen::VectorXd& rhs, double h, int m){
	std::vector<Eigen::Triplet<double>> triplets;
    triplets.reserve(3 * m);
	
	for (int i = 0; i < m; ++i) {
        triplets.push_back({i, i, 2.0 / (h * h)});          // диагональ
        if (i > 0) {
            triplets.push_back({i, i - 1, -1.0 / (h * h)});  // слева от диагонали
        }
        if (i < m - 1) {
            triplets.push_back({i, i + 1, -1.0 / (h * h)});  // справа от диагонали
        }
    }
	
	SpMat A(m, m);
	A.setFromTriplets(triplets.begin(), triplets.end());
	
	Eigen::SimplicialLDLT<SpMat> solver;
    solver.compute(A);                          // разложение
    if (solver.info() != Eigen::Success) {
        std::cerr << "decomposition failed\n";
    }
    Eigen::VectorXd u_inner = solver.solve(rhs);
	
	return u_inner;
}

void time_table(double a, double b) {
	std::cout << "n;   f_time;  f_time_ratio;  sp_time; sp_time_ratio   |dense-sparse|" << "\n";
	double seconds_full_old = 0.0;
	double seconds_sp_old = 0.0;
	for (std::size_t n = 500; n <= 2000; n *= 2) {
		std::vector<double> x = linspace(a, b, n+1);
		double h = x[1] - x[0];
		std::size_t n_in_nodes = n-1;
		std::vector<double> x_internal = linspace(a+h, b-h, n_in_nodes);
		std::vector<double> y = apply_func(x_internal, f_rhs);
		Eigen::VectorXd rhs = Eigen::Map<Eigen::VectorXd>(y.data(), y.size());
	    
		auto start = std::chrono::steady_clock::now();
		Eigen::VectorXd u_inner = linear_sol(rhs, h, static_cast<int>(n_in_nodes));
		auto end = std::chrono::steady_clock::now();
		double seconds_full = std::chrono::duration<double>(end - start).count();
		
		start = std::chrono::steady_clock::now();
		Eigen::VectorXd u_inner_sp = linear_sol_sparse(rhs, h, static_cast<int>(n_in_nodes));
		end = std::chrono::steady_clock::now();
		double seconds_sp = std::chrono::duration<double>(end - start).count();
		
		Eigen::VectorXd u(static_cast<int>(n_in_nodes)+2);
		u << 0.0, u_inner, 0.0;
	
		double max_err = 0.0;
    	for (int i = 0; i < static_cast<int>(n-1); ++i) {
			double max_err_i = std::abs(u_inner(i) - u_inner_sp(i));
			if (max_err_i > max_err) {
				max_err = max_err_i;
			}
		}
	
		std::cout << n << ";  ";
		if (n==500) {
		    std::cout << seconds_full << ";             " << seconds_sp << ";            ; " << max_err << "; ";
		}
		else {
			std::cout << seconds_full << "; " << seconds_full/seconds_full_old << "; " << seconds_sp << "; " << seconds_sp/seconds_sp_old << "; " << max_err << "; ";
		}
		std::cout << "\n";
		seconds_full_old = seconds_full;
		seconds_sp_old = seconds_sp;
	}
}

int main() {
	
	double lb = 0.0;
	double rb = 1.0;
	
	time_table(lb, rb);
	
    return 0;
}