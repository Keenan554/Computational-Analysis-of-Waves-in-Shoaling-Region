#include"Unstructured_FV_Solver.h"
#include"Unstructured_Mesh.h"
#include"Shallow_Water.h"
#include <chrono>
///////////////////////////////////////////////////////////////////////
//                         Main
///////////////////////////////////////////////////////////////////////

double bathymetry(const Node2D& n) {
    const double x = n.x();
    const double pi = std::acos(-1.0);
// sea floor geometry
    double h;
    const double x_start = 1000.0;
    const double x_end = 1500.0;    
    const double h_deep = 0.0;
    const double h_shelf = 62.5;
    if (x < x_start)      h = h_deep;
    else if (x > x_end)   h = h_shelf;
    else {
        const double s = (x - x_start) / (x_end - x_start);
        h = h_deep + (h_shelf - h_deep) * 0.5 * (1.0 - std::cos(pi * s));
    }

    return h;
}

int main() {

  std::cout << " --------------------------------------------------------\n"
               " |                                                      |\n"
               " |          unstructured shallow-water solver           |\n"
               " |                                                      |\n"
               " --------------------------------------------------------\n\n";

  auto start_time = std::chrono::high_resolution_clock::now();

  auto ics = [](const Node2D& n) {
      Eigen::Vector3d U;

      const double H = 80.0; //Height of water surface
      const double x_wave = 100.0;//starting position of wave
      const double sigma = 25.0;
      const double amp = 10.0;//Wave peak amplitude
      const double dx = n.x() - x_wave;
      const double eta = amp * std::exp(-dx * dx / (sigma * sigma));

      const double b = bathymetry(n);
      U[0] = std::max(1e-3, H + eta - b);

      // initial wave velocity
      const double u_wave = 15.0;
      const double v_wave = 0.0;

      const double x_vel_min = 75.0;//x coords range where velocity is
      const double x_vel_max = 125.0;

      double u0 = 0.0;
      double v0 = 0.0;

      if (n.x() >= x_vel_min && n.x() <= x_vel_max) {
          u0 = u_wave;
          v0 = v_wave;
      }

      U[1] = U[0] * u0;
      U[2] = U[0] * v0;

      return U;
      };

  const auto pde = Shallow_Water_Equations();

  auto solver = Unstructured_FV_Solver(pde, "mesh_low.msh", ics, bathymetry);
  solver.make_movie(70,0.5,401,"movie");

  const double H = 80.0;
  std::cout << "Maximum eta = "
      << solver.max_eta(H)
      << " m\n";

  auto end_time = std::chrono::high_resolution_clock::now();

  std::chrono::duration<double> run_time = end_time - start_time;

  std::cout << "run time = "
      << run_time.count()
      << " seconds" << std::endl;

  return 0;
}

