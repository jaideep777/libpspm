#ifndef  PSPM_PSPM_TRANSITION_MATRIX_H_
#define  PSPM_PSPM_TRANSITION_MATRIX_H_

#include <vector>

/// @brief    Transition probabilities over an interval dt, given the probabilities P over one unit of time (e.g. a year)
/// @param P  square matrix, P[i][j] = probability of being in category j one time unit after being in category i
/// @param dt length of the interval, in the same time unit
/// @return   P^dt
/// @details  If transitions occur at constant rates Q over the interval, then P = exp(Q), and the probabilities over dt are  
///           exp(Q dt) = P^dt. Hence, two transitions over dt1 and dt2 are the same as one over dt1+dt2: P^dt1 P^dt2 = P^(dt1+dt2).
///           For two categories with P = [1-p, p; 0, 1], this gives [(1-p)^dt, 1-(1-p)^dt; 0, 1].
///
///           For whole dt (up to rounding error), P^dt is a repeated product, which is valid for every P.
///           For fractional dt, not every P has a valid P^dt. For example, if P allows only 0->1 and 1->2 within a year, but not 0->2, 
///           then no constant rates can produce it. In such cases, this function throws std::runtime_error. 
std::vector<std::vector<double>> transition_matrix_power(const std::vector<std::vector<double>>& P, double dt);

#endif
