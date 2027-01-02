#pragma once

#include <algorithm> // for std::max
#include <cmath>     // for std::pow
#include <boost/numeric/odeint.hpp> // assuming you're using Boost odeint

using namespace boost::numeric::odeint;

// Discharge (m^3/s) evolves under constant runoff and upstream inflow
// throughout a solver interval. The independent time variable is in minutes.
struct RHS {
    double inflow;
    double lambda_1;
    double invtau;

    void operator()(double q, double& dQdt, double /* t */) const {
        const double q_safe = std::max(q, 1e-8);
        dQdt = invtau * std::pow(q_safe, lambda_1) * (inflow - q_safe);
    }
};

// RK45 Solver typedef
typedef runge_kutta_dopri5<
    double, double, double, double,
    vector_space_algebra, default_operations, never_resizer
> rk45_type;
