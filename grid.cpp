#include "grid.h"
#include <cmath>

std::vector<double> linspace(double a, double b, std::size_t n) {
    std::vector<double> r;
    for (std::size_t i = 0; i < n; ++i) {
        r.push_back(a + (b - a) * i / (n - 1));
    }
    return r;
}

/* std::vector<double> apply_sin(const std::vector<double>& x) {
    std::vector<double> y;
    for (double xi : x) {
        y.push_back(std::sin(xi));
    }
    return y;
} */

std::vector<double> apply_func(const std::vector<double>& x,
                               const std::function<double(double)>& f) {
    std::vector<double> y;
    for (double xi : x) {
        y.push_back(f(xi));     // f вызывается как обычная функция
    }
    return y;
}

std::vector<double> apply_func_2d(const std::vector<double>& x,
                               const std::vector<double>& y,
                               const std::function<double(double, double)>& f) {
    std::vector<double> fun;
	fun.reserve(x.size() * y.size());
	for (double yi : y) {
    for (double xi : x) {
        fun.push_back(f(xi, yi));     // f вызывается как обычная функция
    }
	}
    return fun;
}
