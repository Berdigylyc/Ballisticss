//
// Created by berdigylych on 2/5/26.
//

#ifndef KEPLERSOLVER_H
#define KEPLERSOLVER_H

#include <cmath>
#include <bits/valarray_after.h>

#include "include/SolversMath.h"
#include "Eigen/Eigen"


class KeplerianElements
{
private:
    Eigen::Vector3d x_{1, 0, 0};
    Eigen::Vector3d y_{0, 1, 0};
    Eigen::Vector3d z_{0, 0, 1};
    Eigen::Vector3d zeros_{0, 0, 0};
    Eigen::Vector3d r_;
    Eigen::Vector3d v_;
public:

    // KeplerianElements(Eigen::Vector3d r, Eigen::Vector3d v, double mu = 3.986004418 * std::pow(10,14))
    // {
    //
    //     const Eigen::Vector3d L = r.cross(v);
    //     Eigen::Vector3d N1;
    //     if (L.cross(z_) == zeros_) N1 = x_;
    //     else N1 = L.cross(z_) / ( L.cross(z_).norm() );
    //     const Eigen::Vector3d N2 = N1.cross(z_) / ( N1.cross(z_).norm() );
    //     const double i = std::atan2( L.dot(N2), L.dot(z_));
    //     const double OMEGA = std::atan2( N1.dot(y_), N1.dot(x_) );
    //     const Eigen::Vector3d e_vector = v_ - mu * r_ -(r_.dot(v_) * v_) / mu;
    //     const double e_scalar = e_vector.norm();
    //     const Eigen::Vector3d g1 = N1;
    //     const Eigen::Vector3d g2 = (L/ L.norm()).cross(g1);
    //     Eigen::Vector3d f1;
    //     if (e_scalar == 0) f1 = N1;
    //     else f1 = e_vector / e_scalar;
    //     const double omega = std::atan2(f1.dot(g2), f1.dot(g1));
    //     const Eigen::Vector3d f2 = (L/ L.norm()).cross(f1);
    //     const double nu = std::atan2(f2.dot(r_), f1.dot(r_));
    //     const double a = - mu / (v_.dot(v_) - 2*mu / r_.norm());
    //
    //     return
    // }

    double M_from_E (double E, double e)
    {
        return E - e * std::sin(E);
    }


    double E_from_M (const double M, const double e, const double eps = std::numeric_limits<T>::epsilon() * 100)
    {
        double E_current = M;
        if (1 - e * std::cos(E_current) > e * std::cos(E_current)) //Newton Method
        {
            for (int iter = 0; iter < 100; ++iter)
            {
                double sin_E   = std::sin(E_current) ;
                double cos_E   = std::cos(E_current) ;
                double  F   = [](double E) {return E - e * sin_E - M     ;};
                double  F1  = [](double E) {return 1 - e * cos_E         ;};
                double  E_function= [](double E) {return E - F(E) / F1(E);};
                E_current = E_function(E_current);
                if (std::abs( F(E)/F1(E) ) < eps)break;
                if (iter == 100) throw std::exception();
            }
        }
        else
        {
            for (int iter = 0; iter < 100; ++iter)
            {
                auto dE{111.};
                double sin_E   = std::sin(E_current) ;
                double cos_E   = std::cos(E_current) ;
                double  F   = [](double E) {return E - e * sin_E - M ;};
                double  F1  = [](double E) {return 1 - e * cos_E     ;};
                double  F2  = [](double E) {return e * sin_E         ;};
                double  F3  = [](double E) {return e * cos_E         ;};
                std::array<std::complex<double>, 3> root_array = solve_cubic(std::complex<double>(3 * F2 / F3),
                                                                             std::complex<double>(6 * F1 / F3),
                                                                             std::complex<double>(6 / F3)    );

                for (int iter = 0; iter < 3; ++iter)
                {
                    if (F(E_current + root_array[iter].real()) < F(E_current + dE))
                    {
                        dE = root_array[iter].real();
                    }
                }
                E_current += dE;

                if (std::abs( dE ) < eps)break;
                if (iter == 100) throw std::exception();
            }
        }
    }

};




#endif //KEPLERSOLVER_H
