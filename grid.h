#pragma once
#include <vector>
#include <functional>

std::vector<double> linspace(double a, double b, std::size_t n);
//std::vector<double> apply_sin(const std::vector<double>& x);
std::vector<double> apply_func(const std::vector<double>& x, const std::function<double(double)>& f);

std::vector<double> apply_func_2d(const std::vector<double>& x,
                               const std::vector<double>& y,
                               const std::function<double(double, double)>& f);