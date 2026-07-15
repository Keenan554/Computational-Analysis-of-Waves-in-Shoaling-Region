#ifndef SHALLOW_WATER_H
#define SHALLOW_WATER_H
///////////////////////////////////////////////////////////////////////
//                  Shallow_Water.h
//                  MCG4139 Winter 2026
///////////////////////////////////////////////////////////////////////
#include<Eigen/Core>


///////////////////////////////////////////////////////////////////////
//                   Shallow_Water_Equations
///////////////////////////////////////////////////////////////////////
class Shallow_Water_Equations {
public:

  using Vector_type = Eigen::Vector3d;
  static constexpr int number_of_unknowns = 3;

  ////////////////////////////////////
  //  Flux x
  template<typename Vec_in>
  Vector_type Fx(const Vec_in& U) const {
    Vector_type F;
    F[0] = U[1];
    F[1] = U[1]*U[1]/U[0] + 0.5*g*U[0]*U[0];
    F[2] = U[1]*U[2]/U[0];
    return F;
  }

  ////////////////////////////////////
  //  Rotate
  template<typename Vec_in>
  Vector_type rotate(const Vec_in& U, Node2D n_hat) const {
    Vector_type U_rot;
    U_rot[0] =  U[0];
    U_rot[1] =  U[1]*n_hat.x() + U[2]*n_hat.y();
    U_rot[2] = -U[1]*n_hat.y() + U[2]*n_hat.x();
    return U_rot;
  }

  ////////////////////////////////////
  //  Rotate back
  template<typename Vec_in>
  Vector_type rotate_back(const Vec_in& U, Node2D n_hat) const {
    Vector_type U_rot;
    U_rot[0] = U[0];
    U_rot[1] = U[1]*n_hat.x() - U[2]*n_hat.y();
    U_rot[2] = U[1]*n_hat.y() + U[2]*n_hat.x();
    return U_rot;
  }

  ////////////////////////////////////
  //  reflect_x
  template<typename Vec_in>
  Vector_type reflect_x(const Vec_in& U) const {
    Vector_type U_ref = U;
    U_ref[1] *= -1.0;
    return U_ref;
  }

  ////////////////////////////////////
  //  max_lambda_x
  template<typename Vec_in>
  double max_lambda_x(const Vec_in& U) const {
    return fabs(U[1]/U[0])+sqrt(U[0]*g);
  }

private:
  static constexpr double g = 9.81; //Earth's gravity
};


#endif //#ifndef SHALLOW_WATER_H
