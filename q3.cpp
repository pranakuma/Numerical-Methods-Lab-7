#include <iostream>
#include <iomanip>
#include <cmath>
using namespace std;

double f(double t) {
    return sin(t) * sin(t);
}

double lagrange(double x[], double y[], int n, double xp) {
    double yp = 0;
    for (int i = 0; i < n; i++) {
        double p = 1;
        for (int j = 0; j < n; j++) {
            if (j != i) p *= (xp - x[j]) / (x[i] - x[j]);
        }
        yp += p * y[i];
    }
    return yp;
}

int main() {
    int n = 8;
    double x[8], y[8];
    double step = (2 * M_PI) / (n - 1);

    for (int i = 0; i < n; i++) {
        x[i] = i * step;
        y[i] = f(x[i]);
    }

    cout << "\nSeventh-Order Interpolating Polynomial (Lagrange Form):\n";
    cout << scientific << setprecision(10);
    for (int i = 0; i < n; i++) {
        cout << "Term " << i + 1 << ": " << y[i];
        for (int j = 0; j < n; j++) {
            if (j != i) {
                cout << " * (x - " << x[j]
                     << ")/(" << x[i] << " - " << x[j] << ")";
            }
        }
        cout << "\n";
    }
    cout << endl;

    cout << "Interpolation at 8 nodes:\n";
    cout << setw(15) << "x"
         << setw(20) << "f(x)"
         << setw(20) << "P(x)"
         << setw(20) << "Abs.Err"
         << setw(20) << "Rel.Err\n";
    cout << string(95, '-') << endl;

    for (int i = 0; i < n; i++) {
        double pval = lagrange(x, y, n, x[i]);
        double absErr = fabs(y[i] - pval);
        double relErr = (y[i] != 0) ? absErr / fabs(y[i]) : 0;
        cout << setw(15) << x[i]
             << setw(20) << y[i]
             << setw(20) << pval
             << setw(20) << absErr
             << setw(20) << relErr << endl;
    }
    cout << string(95, '-') << endl << endl;

    int m = 50;
    double xx[50], yy[50], yp[50];
    double st = (2 * M_PI) / (m - 1);

    for (int i = 0; i < m; i++) {
        xx[i] = i * st;
        yy[i] = f(xx[i]);
        yp[i] = lagrange(x, y, n, xx[i]);
    }

    double ss_res = 0, ss_tot = 0, ymean = 0;
    for (int i = 0; i < m; i++) ymean += yy[i];
    ymean /= m;

    cout << "Evaluation at 50 points:\n";
    cout << setw(15) << "x"
         << setw(20) << "f(x)"
         << setw(20) << "P(x)"
         << setw(20) << "Abs.Err"
         << setw(20) << "Rel.Err\n";
    cout << string(95, '-') << endl;

    for (int i = 0; i < m; i++) {
        double absErr = fabs(yy[i] - yp[i]);
        double relErr = (yy[i] != 0) ? absErr / fabs(yy[i]) : 0;
        ss_res += (yy[i] - yp[i]) * (yy[i] - yp[i]);
        ss_tot += (yy[i] - ymean) * (yy[i] - ymean);
        cout << setw(15) << xx[i]
             << setw(20) << yy[i]
             << setw(20) << yp[i]
             << setw(20) << absErr
             << setw(20) << relErr << endl;
    }

    double r2 = 1 - ss_res / ss_tot;
    cout << string(95, '-') << endl;
    cout << "SSR = " << ss_res << endl;
    cout << "SST = " << ss_tot << endl;
    cout << "R^2 = " << r2 << endl;
}
