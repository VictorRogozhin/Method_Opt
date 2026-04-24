#include <iostream>
#include <vector>
#include <cmath>
#include <iomanip>

double f(double x) {
    return -(4 * x) / (x * x + 4);
}

std::pair<double, int> method_dichotomy(double a, double b, double eps) {
    double delta = eps / 2;
    int calls = 0;

    while ((b - a) / 2 > eps) {
        double x1 = (a + b) / 2 - delta;
        double x2 = (a + b) / 2 + delta;
        double f1 = f(x1);
        double f2 = f(x2);
        calls += 2;

        if (f1 < f2) {
            b = x2;
        }
        else {
            a = x1;
        }
    }

    double x_min = (a + b) / 2;
    return { x_min, calls };
}

std::pair<double, int> method_fibonacci(double a, double b, double eps) {
    std::vector<double> F = { 1, 1 };

    while (F.back() < (b - a) / eps) {
        F.push_back(F[F.size() - 1] + F[F.size() - 2]);
    }
    int n = F.size() - 1;

    int calls = 0;
    double x1 = a + (F[n - 2] / F[n]) * (b - a);
    double x2 = a + (F[n - 1] / F[n]) * (b - a);
    double f1 = f(x1);
    double f2 = f(x2);
    calls += 2;

    int k = 1;
    while (k < n - 1) {
        if (f1 < f2) {
            b = x2;
            x2 = x1;
            f2 = f1;
            x1 = a + (F[n - k - 2] / F[n - k]) * (b - a);
            f1 = f(x1);
            calls++;
        }
        else {
            a = x1;
            x1 = x2;
            f1 = f2;
            x2 = a + (F[n - k - 1] / F[n - k]) * (b - a);
            f2 = f(x2);
            calls++;
        }
        k++;
    }

    double x_min = (a + b) / 2;
    return { x_min, calls };
}

void run_tests() {
    std::vector<double> eps_values = { 0.1, 0.01, 0.001 };
    double a = 0.0;
    double b = 4.0;

    for (double eps : eps_values) {
        auto [min_dichotomy, calls_dichotomy] = method_dichotomy(a, b, eps);
        auto [min_fibonacci, calls_fibonacci] = method_fibonacci(a, b, eps);

        std::cout << std::fixed << std::setprecision(6);
        std::cout << "Eps: " << eps << std::endl;
        std::cout << "Dichotomy: x = " << min_dichotomy << ", calls = " << calls_dichotomy << std::endl;
        std::cout << "Fibonacci: x = " << min_fibonacci << ", calls = " << calls_fibonacci << std::endl;
        std::cout << "---" << std::endl;
    }
}

int main() {
    run_tests();
    return 0;
}