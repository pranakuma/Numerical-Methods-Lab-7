#include <iostream>
#include <iomanip>
#include <cmath>
using namespace std;

double f(double t) {
    return sin(t)*sin(t) ;
}

void dividedDifference(double x[], double y[], double dd[][8], int n) {
    for (int i = 0; i < n; i++) dd[i][0] = y[i];
    for (int j = 1; j < n; j++) {
        for (int i = 0; i < n - j; i++) {
            dd[i][j] = (dd[i+1][j-1] - dd[i][j-1]) / (x[i+j] - x[i]);
        }
    }
}

double newtonInterp(double x[], double dd[][8], int n, double xp) {
    double yp = dd[0][0];
    double term = 1;
    for (int j = 1; j < n; j++) {
        term *= (xp - x[j-1]);
        yp += dd[0][j] * term;
    }
    return yp;
}

int main() {
    int n = 8;
    double x[8], y[8], dd[8][8];
    double step = (2 * M_PI) / (n - 1);

    for (int i = 0; i < n; i++) {
        x[i] = i * step;
        y[i] = f(x[i]);
    }

    dividedDifference(x, y, dd, n);

    cout << "\nNewton Interpolating Polynomial (P(x)):\n";
    cout << "P(x) = " << setprecision(12) << dd[0][0];
    for (int j = 1; j < n; j++) {
        cout << " + (" << setprecision(12) << dd[0][j] << ")";
        for (int k = 0; k < j; k++) {
            cout << " * (x - " << setprecision(6) << x[k] << ")";
        }
    }
    cout << "\n\n";

    cout << "Interpolation Points (8 nodes):\n";
    cout << setw(15) << "x"
         << setw(20) << "f(x)"
         << setw(20) << "P(x)"
         << setw(20) << "Abs.Err"
         << setw(20) << "Rel.Err\n";
    cout << string(95, '-') << endl;

    cout << scientific << setprecision(10);
    for (int i = 0; i < n; i++) {
        double pval = newtonInterp(x, dd, n, x[i]);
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
        yp[i] = newtonInterp(x, dd, n, xx[i]);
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
