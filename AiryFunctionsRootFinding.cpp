#include <iostream>
#include <vector>
#include <cmath>
using namespace std;

void derivs(double x, const vector<double>& y, vector<double>& dydx) {
    dydx[0] = y[1];
    dydx[1] = x * y[0];
}

void rk4_step(vector<double>& y, double& x, double h, 
              void (*derivs)(double, const vector<double>&, vector<double>&)) {
    vector<double> k1(2), k2(2), k3(2), k4(2), dydx(2), ytemp(2);
    derivs(x, y, dydx);
    for (int i = 0; i < 2; ++i) k1[i] = h * dydx[i];
    ytemp = y;
    for (int i = 0; i < 2; ++i) ytemp[i] += 0.5 * k1[i];
    derivs(x + 0.5*h, ytemp, dydx);
    for (int i = 0; i < 2; ++i) k2[i] = h * dydx[i];
    ytemp = y;
    for (int i = 0; i < 2; ++i) ytemp[i] += 0.5 * k2[i];
    derivs(x + 0.5*h, ytemp, dydx);
    for (int i = 0; i < 2; ++i) k3[i] = h * dydx[i];
    ytemp = y;
    for (int i = 0; i < 2; ++i) ytemp[i] += k3[i];
    derivs(x + h, ytemp, dydx);
    for (int i = 0; i < 2; ++i) k4[i] = h * dydx[i];
    for (int i = 0; i < 2; ++i) 
        y[i] += (k1[i] + 2*k2[i] + 2*k3[i] + k4[i]) / 6.0;
    x += h;
}

double airy_ai(double x_target) {
    double x = 0.0;
    vector<double> y(2);
    y[0] = 0.355028053887817;
    y[1] = -0.258819403792807;
    double h = (x_target >= x) ? 0.01 : -0.01;
    while (fabs(x - x_target) > 1e-12) {
        if ((h > 0 && x + h > x_target) || (h < 0 && x + h < x_target)) {
            h = x_target - x;
        }
        rk4_step(y, x, h, derivs);
    }
    return y[0];
}

pair<double, int> find_root_airy(double x0, double tol, int max_iter) {
    double x = x0;
    int iterations = 0;
    for (int i = 0; i < max_iter; ++i) {
        iterations++;
        double ai = airy_ai(x);
        double x_new = x - ai;
        if (fabs(x_new - x) < tol) {
            return make_pair(x_new, iterations);
        }
        x = x_new;
    }
    cerr << "Достигнут максимум итераций для Ai(x)\n";
    return make_pair(x, iterations);
}

double airy_bi(double x_target) {
    double x = 0.0;
    vector<double> y(2);
    y[0] = 0.614926627446;
    y[1] = 0.448288357353;
    double h = (x_target >= x) ? 0.01 : -0.01;
    while (fabs(x - x_target) > 1e-12) {
        if ((h > 0 && x + h > x_target) || (h < 0 && x + h < x_target)) {
            h = x_target - x;
        }
        rk4_step(y, x, h, derivs);
    }
    return y[0];
}

pair<double, int> find_root_bi(double x0, double tol, int max_iter) {
    double x = x0;
    int iterations = 0;
    for (int i = 0; i < max_iter; ++i) {
        iterations++;
        double bi = airy_bi(x);
        double x_new = x - bi;
        if (fabs(x_new - x) < tol) {
            return make_pair(x_new, iterations);
        }
        x = x_new;
    }
    cerr << "Достигнут максимум итераций\n";
    return make_pair(x, iterations);
}

void find_ai_all_roots(double a, double b, double step, double tol, int max_iter) {
    cout << "\nКорни Ai(x) методом простой итерации:\n";
    double x = a;
    int i = 0;
    vector<double> roots;
    while (x <= b) {
        auto root_info = find_root_airy(x, tol, max_iter);
        double root = root_info.first;
        if (root >= a && root <= b && 
            (roots.empty() || fabs(root - roots.back()) > 1e-5)) {
            roots.push_back(root);
            cout << "Корень " << i+1 << ": " << fixed << root 
                 << ", итераций: " << root_info.second << endl;
            cout << "Значение функции Ai(x) в точке " << roots[i] << ": " << fixed << airy_ai(roots[i]) << endl;
            i++;
        }
        x += step;
    }
}

void find_bi_all_roots(double a, double b, double step, double tol, int max_iter) {
    cout << "\nКорни Bi(x) методом простой итерации:\n";
    double x = a;
    vector<double> roots;
    int i = 0;
    while (x <= b) {
        auto root_info = find_root_bi(x, tol, max_iter);
        double root = root_info.first;
        if (root >= a && root <= b && 
            (roots.empty() || fabs(root - roots.back()) > 1e-5)) {
            roots.push_back(root);
            cout << "Корень " << i+1 << ": " << fixed << root 
                 << ", итераций: " << root_info.second << endl;
            cout << "Значение функции Bi(x) в точке " << roots[i] << ": " << fixed << airy_bi(roots[i]) << endl;
            i++;
        }
        x += step;
    }
}

pair<double, int> chord_method_ai(double a, double b, double tol, int max_iter) {
    double fa = airy_ai(a);
    double fb = airy_ai(b);
    int iterations = 0;
    
    if (fa * fb >= 0) {
        cerr << "На интервале нет корня\n";
        return make_pair(NAN, -1);
    }
    
    double c;
    for (iterations = 0; iterations < max_iter; ++iterations) {
        c = a - fa * (b - a) / (fb - fa);
        double fc = airy_ai(c);
        
        if (fabs(fc) < tol) break;
        
        if (fa * fc < 0) {
            b = c;
            fb = fc;
        } else {
            a = c;
            fa = fc;
        }
    }
    return make_pair(c, iterations+1);
}

pair<double, int> chord_method_bi(double a, double b, double tol, int max_iter) {
    double fa = airy_bi(a);
    double fb = airy_bi(b);
    int iterations = 0;
    
    if (fa * fb >= 0) {
        cerr << "На интервале нет корня\n";
        return make_pair(NAN, -1);
    }
    
    double c;
    for (iterations = 0; iterations < max_iter; ++iterations) {
        c = a - fa * (b - a) / (fb - fa);
        double fc = airy_bi(c);
        
        if (fabs(fc) < tol) break;
        
        if (fa * fc < 0) {
            b = c;
            fb = fc;
        } else {
            a = c;
            fa = fc;
        }
    }
    return make_pair(c, iterations+1);
}

void find_ai_all_roots_chord(double start, double end, double step, double tol, int max_iter) {
    vector<double> roots;
    vector<int> iterations;
    
    double x_prev = start;
    double ai_prev = airy_ai(x_prev);
    
    for (double x_current = start + step; x_current <= end; x_current += step) {
        double ai_current = airy_ai(x_current);
        
        if (ai_prev * ai_current <= 0) {
            auto result = chord_method_ai(x_prev, x_current, tol, max_iter);
            if (!isnan(result.first)) {
                bool is_unique = true;
                for (double r : roots) {
                    if (fabs(r - result.first) < 1e-6) {
                        is_unique = false;
                        break;
                    }
                }
                if (is_unique) {
                    roots.push_back(result.first);
                    iterations.push_back(result.second);
                }
            }
        }
        x_prev = x_current;
        ai_prev = ai_current;
    }
    
    cout << endl << "Корни Ai(x) методом хорд:" << endl;
    for (size_t i = 0; i < roots.size(); ++i) {
        cout << "Корень " << i+1 << ": " << fixed << roots[i]
             << ", итераций: " << iterations[i] << endl;
        cout << "Значение функции Ai(x) в точке " << roots[i] << ": " << fixed << airy_ai(roots[i]) << endl;
    }
}

void find_bi_all_roots_chord(double start, double end, double step, double tol, int max_iter) {
    vector<double> roots;
    vector<int> iterations;
    
    double x_prev = start;
    double bi_prev = airy_bi(x_prev);
    
    for (double x_current = start + step; x_current <= end; x_current += step) {
        double bi_current = airy_bi(x_current);
        
        if (bi_prev * bi_current <= 0) {
            auto result = chord_method_bi(x_prev, x_current, tol, max_iter);
            if (!isnan(result.first)) {
                bool is_unique = true;
                for (double r : roots) {
                    if (fabs(r - result.first) < 1e-6) {
                        is_unique = false;
                        break;
                    }
                }
                if (is_unique) {
                    roots.push_back(result.first);
                    iterations.push_back(result.second);
                }
            }
        }
        x_prev = x_current;
        bi_prev = bi_current;
    }
    
    cout << "\nКорни Bi(x) методом хорд:\n";
    for (size_t i = 0; i < roots.size(); ++i) {
        cout << "Корень " << i+1 << ": " << fixed << roots[i]
             << ", итераций: " << iterations[i] << endl;
        cout << "Значение функции Bi(x) в точке " << roots[i] << ": " << fixed << airy_bi(roots[i]) << endl;
    }
}


int main() {
    cout.precision(14);
    find_ai_all_roots(-16.0, -5.0, 0.01, 1e-8, 100);
    find_bi_all_roots(-16.0, -5.0, 0.01, 1e-8, 100);
    find_ai_all_roots_chord(-16.0, -5.0, 0.01, 1e-8, 100);
    find_bi_all_roots_chord(-16.0, -5.0, 0.01, 1e-8, 100);
    return 0;
}