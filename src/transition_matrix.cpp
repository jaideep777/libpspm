#include "transition_matrix.h"

#include <cmath>
#include <string>
#include <stdexcept>

#include <Eigen/Dense>
#include <unsupported/Eigen/MatrixFunctions>

using Eigen::MatrixXd;

namespace {

void throw_invalid(double dt, std::string reason){
	throw std::runtime_error("State transitions: the transition matrix P has no valid power P^dt for dt = " + std::to_string(dt) + " (" + reason + "). "
	                         "Use transition intervals that are whole numbers of time units, or a different P.");
}

// P^n for whole n >= 0, by repeated squaring
MatrixXd whole_power(MatrixXd P, double n){
	MatrixXd result = MatrixXd::Identity(P.rows(), P.cols());
	while (n >= 1){
		if (std::fmod(n, 2) == 1) result = result * P;
		n = std::floor(n/2);
		if (n >= 1) P = P * P;
	}
	return result;
}

// P^s for 0 < s < 1
MatrixXd fractional_power(MatrixXd P, double s, double dt){
	// A negative eigenvalue has no real fractional power (Eigen would silently return a wrong matrix)
	Eigen::VectorXcd ev = P.eigenvalues();
	for (int i=0; i<ev.size(); ++i){
		if (ev[i].real() < -1e-12 && std::fabs(ev[i].imag()) < 1e-12) throw_invalid(dt, "P has a negative eigenvalue");
	}

	// P is singular if, for example, a transition has probability 1. Eigen does not handle all such cases.
	// Let Z be the projection onto the null space of P. Then P+Z is invertible, and P^s = (P+Z)^s - Z.
	MatrixXd Z = MatrixXd::Zero(P.rows(), P.cols());
	Eigen::FullPivLU<MatrixXd> lu(P);
	if (!lu.isInvertible()){
		MatrixXd right = lu.kernel();
		MatrixXd left  = Eigen::FullPivLU<MatrixXd>(P.transpose()).kernel();
		Eigen::FullPivLU<MatrixXd> lr(left.transpose()*right);
		if (!lr.isInvertible()) throw_invalid(dt, "P is singular and has no fractional power");
		Z = right * lr.inverse() * left.transpose();
	}

	return MatrixXd((P+Z).pow(s)) - Z;
}

} // namespace


std::vector<std::vector<double>> transition_matrix_power(const std::vector<std::vector<double>>& P, double dt){
	const int n = P.size();
	for (auto& row : P) if (row.size() != n) throw std::runtime_error("State transitions: the transition matrix must be square");
	if (!(dt >= 0) || std::isinf(dt)) throw std::runtime_error("State transitions: the transition interval must be finite and non-negative");

	// Intervals are differences of times, so match whole numbers with a tolerance
	const double tol = 1e-9;
	double whole = std::floor(dt + tol);
	double frac  = dt - whole;
	if (frac < tol) frac = 0;

	if (whole == 1 && frac == 0) return P; // the most common case

	MatrixXd M(n,n);
	for (int i=0; i<n; ++i) for (int j=0; j<n; ++j) M(i,j) = P[i][j];

	MatrixXd R = whole_power(M, whole);
	if (frac > 0) R = R * fractional_power(M, frac, dt);

	std::vector<std::vector<double>> result(n, std::vector<double>(n));
	for (int i=0; i<n; ++i){
		for (int j=0; j<n; ++j){
			if (frac > 0 && !(R(i,j) >= -1e-9)) throw_invalid(dt, "it contains negative probabilities");
			result[i][j] = (frac > 0 && R(i,j) < 0)? 0 : R(i,j);  // remove rounding errors
		}
	}
	return result;
}
