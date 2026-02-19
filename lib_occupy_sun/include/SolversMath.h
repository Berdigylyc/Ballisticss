//
// Created by berdigylych on 2/12/26.
//

#ifndef MATH_H
#define MATH_H

#include <array>
#include <complex>

[[nodiscard]] inline std::array<std::complex<double>, 3.> solve_cubic(const std::complex<double>& b,
                                                                     const std::complex<double>& c,
                                                                     const std::complex<double>& d) {
    const double s = std::sqrt(3.) / 2.;

    const auto delta = b / 3.;
    const auto p = (3. * c - b * b) / 3.;
    const auto q = (2. * b * b * b - 9. * b * c + 27. * d) / 27.;

    const auto Q = p * p * p / 27. + q * q / 4.;
    const auto Qqrt = std::sqrt(Q);

    const auto resolvent1 = -q / 2. - Qqrt;
    const auto resolvent2 = -q / 2. + Qqrt;
    const bool check = std::abs(resolvent1) > std::abs(resolvent2);
    const auto alpha1 = check ? std::pow(resolvent1, 1. / 3.) : std::pow(resolvent2, 1. / 3.);

    if (std::abs(alpha1) == 0.) {
        const auto root1 = -delta;
        const auto root2 = -delta;
        const auto root3 = -delta;

        return {root1, root2, root3};
    } else {
        const auto alpha2 = alpha1 * std::complex<double>(-0.5, s);
        const auto alpha3 = alpha1 * std::complex<double>(-0.5, -s);

        const auto root1 = alpha1 - p / (3. * alpha1) - delta;
        const auto root2 = alpha2 - p / (3. * alpha2) - delta;
        const auto root3 = alpha3 - p / (3. * alpha3) - delta;

        return {root1, root2, root3};
    }
}

#endif //MATH_H
