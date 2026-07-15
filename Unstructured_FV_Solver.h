#ifndef UNSTRUCTURED_FV_SOLVER_H
#define UNSTRUCTURED_FV_SOLVER_H
///////////////////////////////////////////////////////////////////////
//                  Unstructured_FV_Solver.h
//                  MCG4139 Winter 2026
///////////////////////////////////////////////////////////////////////
#include<cmath>
#include<string>
#include<functional>
#include<Eigen/Core>
#include"Unstructured_Mesh.h"
#include <vector>
#include <tuple>
#include <iostream>
#include <fstream>
#include <sstream>
#include <iomanip>
#include <stdexcept>
#include <algorithm>

///////////////////////////////////////////////////////////////////////
//                    Local Lax-Friedrichs
///////////////////////////////////////////////////////////////////////
template<typename PDE_type, typename Vec_type>
auto Local_Lax_Friedrichs(const PDE_type& pde, const Vec_type& Ul, const Vec_type& Ur) -> typename PDE_type::Vector_type {
    const auto Fl = pde.Fx(Ul);
    const auto Fr = pde.Fx(Ur);
    const auto max_lambda = std::max(pde.max_lambda_x(Ul), pde.max_lambda_x(Ur));
    const auto F = 0.5 * (Fl + Fr - max_lambda * (Ur - Ul));
    return F;
}

///////////////////////////////////////////////////////////////////////
//             Unstructured Finite-Volume Scheme
///////////////////////////////////////////////////////////////////////
template<typename PDE_type>
class Unstructured_FV_Solver {
public:

    using SolutionVector_type = typename PDE_type::Vector_type;

    //  Default Constructors
    Unstructured_FV_Solver() = default;
    Unstructured_FV_Solver(const Unstructured_FV_Solver&) = default;
    Unstructured_FV_Solver(Unstructured_FV_Solver&&) = default;
    Unstructured_FV_Solver& operator=(const Unstructured_FV_Solver&) = default;
    Unstructured_FV_Solver& operator=(Unstructured_FV_Solver&&) = default;

    //  Constructor taking a filename and initial condition
    Unstructured_FV_Solver(const PDE_type& pde_in,
        const std::string& mesh_filename,
        const std::function<SolutionVector_type(const Node2D&)>& ic,
        const std::function<double(const Node2D&)>& bathy);

    //  Solution vector in cell "i"
    auto& U(int i) {
        return Global_U[i];
    }

    //  dUdt in cell "i"
    auto& dUdt(int i) {
        return Global_dUdt[i];
    }

    //  number of cells, nodes, and edges.
    auto number_of_cells() const { return cells.size(); }
    auto number_of_nodes() const { return nodes.size(); }
    auto number_of_edges() const { return edges.size(); }

    //  time march to time
    void time_march_to_time(double final_time, double CFL);

    //  Make movie
    void make_movie(double final_time, double CFL, int num_frames, const std::string& filename_base);

    //  write to VTK
    void write_to_vtk(const std::string& filename);

    // maximum surface elev
    double max_eta(double H) const {
        double eta_max = -1.0e100;

        for (int i = 0; i < number_of_cells(); ++i) {
            double eta = Global_U[i][0] + b_cell[i] - H;
            eta_max = std::max(eta_max, eta);
        }

        return eta_max;
    }

    double x_location_of_max_eta(double H) const {
        double eta_max = -1.0e100;
        double x_peak = 0.0;

        for (int i = 0; i < number_of_cells(); ++i) {
            int n0 = cells[i].node0;
            int n1 = cells[i].node1;
            int n2 = cells[i].node2;

            double x_centroid =
                (nodes[n0].x() + nodes[n1].x() + nodes[n2].x()) / 3.0;

            double eta = Global_U[i][0] + b_cell[i] - H;

            if (eta > eta_max) {
                eta_max = eta;
                x_peak = x_centroid;
            }
        }

        return x_peak;
    }

private:

    //  Member variables
    std::vector<Node2D>                     nodes;
    std::vector<Cell>                       cells;
    std::vector<Edge>                       edges;
    std::vector<double>                     areas;
    std::vector<double>                    b_cell;
    std::vector<SolutionVector_type>     Global_U;
    std::vector<SolutionVector_type>  Global_dUdt;
    double                                   time;

    PDE_type pde;

    //  compute all areas
    void compute_areas() {
        areas.resize(number_of_cells());
        for (int i = 0; i < number_of_cells(); ++i) {
            const Cell& cell = cells[i];
            const Node2D& n0 = nodes[cell.node0];
            const Node2D& n1 = nodes[cell.node1];
            const Node2D& n2 = nodes[cell.node2];
            areas[i] = 0.5 * fabs(n0.x() * n1.y() - n0.y() * n1.x()
                + n1.x() * n2.y() - n1.y() * n2.x()
                + n2.x() * n0.y() - n2.y() * n0.x());
        }
    }

};

//  Constructor
template<typename PDE_type>
Unstructured_FV_Solver<PDE_type>::Unstructured_FV_Solver(const PDE_type& pde_in,
    const std::string& mesh_filename,
    const std::function<SolutionVector_type(const Node2D&)>& ic,
    const std::function<double(const Node2D&)>& bathy) :
    pde(pde_in) {

    std::tie(nodes, cells) = read_gmsh_file(mesh_filename);
    edges = compute_edges(nodes, cells);

    Global_U.resize(number_of_cells());
    Global_dUdt.resize(number_of_cells());

    for (int i = 0; i < number_of_cells(); ++i) {
        const auto centroid = (nodes[cells[i].node0] + nodes[cells[i].node1] + nodes[cells[i].node2]) / 3.0;
        U(i) = ic(centroid);
    }
    compute_areas();

    // geometry at centroid
    b_cell.resize(number_of_cells());
    for (int i = 0; i < number_of_cells(); ++i) {
        const auto centroid = (nodes[cells[i].node0] + nodes[cells[i].node1] + nodes[cells[i].node2]) / 3.0;
        b_cell[i] = bathy(centroid);
    }

    time = 0.0;
}

//  time march to time
template<typename PDE_type>
void Unstructured_FV_Solver<PDE_type>::time_march_to_time(double final_time, double CFL) {

    constexpr double tolerance = 1.0e-12;
    constexpr double g = 9.81;

    while (time < final_time - tolerance) {

        double dt = final_time - time;

        for (auto& entry : Global_dUdt) {
            entry.fill(0.0);
        }

        // Green Gauss
        std::vector<Node2D> grad_b(number_of_cells(), Node2D::Zero());

        for (const auto& edge : edges) {

            double l;
            Node2D n_hat;
            std::tie(n_hat, l) = n_hat_and_length(nodes[edge.node0], nodes[edge.node1]);

            SolutionVector_type Ul;
            SolutionVector_type Ur;
            SolutionVector_type Ul_rot;
            SolutionVector_type Ur_rot;

            if (edge.cell_l != -1) {
                Ul = U(edge.cell_l);
                Ul_rot = pde.rotate(Ul, n_hat);
            }

            if (edge.cell_r != -1) {
                Ur = U(edge.cell_r);
                Ur_rot = pde.rotate(Ur, n_hat);
            }

            // Boundary conditions
            if (edge.cell_l == -1 || edge.cell_r == -1) {

                const double x_mid = 0.5 * (nodes[edge.node0].x() + nodes[edge.node1].x());
                const double y_mid = 0.5 * (nodes[edge.node0].y() + nodes[edge.node1].y());

                const double x_min = 0.0;
                const double x_max = 2000.0;
                const double y_min = 0.0;
                const double y_max = 1000.0;

                const double tol = 1.0e-8;

                const bool left_boundary = std::abs(x_mid - x_min) < tol;
                const bool right_boundary = std::abs(x_mid - x_max) < tol;
                const bool bottom_boundary = std::abs(y_mid - y_min) < tol;
                const bool top_boundary = std::abs(y_mid - y_max) < tol;

                if (edge.cell_l == -1) {
                    if (left_boundary || right_boundary) {
                        // open flow boundary
                        Ul_rot = Ur_rot;
                    }
                    else if (bottom_boundary || top_boundary) {
                        // reflective boundary
                        Ul_rot = pde.reflect_x(Ur_rot);
                    }
                    else {
                        // default safety choice
                        Ul_rot = pde.reflect_x(Ur_rot);
                    }
                }

                if (edge.cell_r == -1) {
                    if (left_boundary || right_boundary) {
                        
                        Ur_rot = Ul_rot;
                    }
                    else if (bottom_boundary || top_boundary) {
                        
                        Ur_rot = pde.reflect_x(Ul_rot);
                    }
                    else {
                        
                        Ur_rot = pde.reflect_x(Ul_rot);
                    }
                }
            }

            auto F_rot = Local_Lax_Friedrichs(pde, Ul_rot, Ur_rot);

            auto F = pde.rotate_back(F_rot, n_hat);

            double b_face;
            if (edge.cell_l != -1 && edge.cell_r != -1) {
                b_face = 0.5 * (b_cell[edge.cell_l] + b_cell[edge.cell_r]);
            }
            else if (edge.cell_l != -1) {
                b_face = b_cell[edge.cell_l];
            }
            else {
                b_face = b_cell[edge.cell_r];
            }

            if (edge.cell_l != -1) {
                dUdt(edge.cell_l) -= F * l / areas[edge.cell_l];
                grad_b[edge.cell_l] += b_face * n_hat * l / areas[edge.cell_l];
                dt = std::min(dt, CFL * sqrt(areas[edge.cell_l]) / pde.max_lambda_x(Ul));
            }

            if (edge.cell_r != -1) {
                dUdt(edge.cell_r) += F * l / areas[edge.cell_r];
                grad_b[edge.cell_r] -= b_face * n_hat * l / areas[edge.cell_r];
                dt = std::min(dt, CFL * sqrt(areas[edge.cell_r]) / pde.max_lambda_x(Ur));
            }

        }

        for (int i = 0; i < number_of_cells(); ++i) {
            dUdt(i)[1] -= g * U(i)[0] * grad_b[i].x();
            dUdt(i)[2] -= g * U(i)[0] * grad_b[i].y();
        }

        for (int i = 0; i < number_of_cells(); ++i) {
            U(i) += dt * dUdt(i);
        }
        time += dt;

        std::cout << "Time = " << time
            << "    dt = " << dt << '\n';
    }
}

//  Make movie
template<typename PDE_type>
void Unstructured_FV_Solver<PDE_type>::make_movie(double final_time,
    double CFL,
    int num_frames,
    const std::string& filename_base) {

    const auto dt = final_time / static_cast<double>(num_frames - 1);

    auto get_name = [&filename_base](int i) {
        std::stringstream ss;
        ss << filename_base << std::setfill('0') << std::setw(10) << i << ".vtk";
        return ss.str();
        };


    write_to_vtk(get_name(0));

    double x_peak_start = 0.0;
    double t_start = 25.0;
    bool saved_start_peak = false;

    for (int i = 1; i < num_frames; ++i) {
        double t_current = dt * static_cast<double>(i);

        std::cout << "Time Marching to time =" << t_current << '\n';

        time_march_to_time(t_current, CFL);
        write_to_vtk(get_name(i));

        double x_peak_current = x_location_of_max_eta(80.0);

        if (!saved_start_peak && t_current >= t_start) {
            x_peak_start = x_peak_current;
            saved_start_peak = true;

            std::cout << "Peak location at t = "
                << t_current << " s is "
                << x_peak_start << " m" << std::endl;
        }

        if (i == num_frames - 1 && saved_start_peak) {
            double average_wave_speed =
                (x_peak_current - x_peak_start) / (t_current - t_start);

            std::cout << "Average wave speed from "
                << t_start << " s to "
                << t_current << " s is "
                << average_wave_speed
                << " m/s" << std::endl;

            std::cout << "Final peak location = "
                << x_peak_current
                << " m" << std::endl;
        }
    }
}

//  write to VTK
template<typename PDE_type>
void Unstructured_FV_Solver<PDE_type>::write_to_vtk(const std::string& filename) {

    std::ofstream fout(filename);
    if (!fout) {
        throw std::runtime_error("error opening vtk file.");
    }

    fout << "# vtk DataFile Version 2.0\n"
        << "Unstructured Solver\n"
        << "ASCII\n"
        << "DATASET UNSTRUCTURED_GRID\n"
        << "POINTS " << number_of_nodes() << " double\n";

    for (const auto& node : nodes) {
        fout << node.x() << " " << node.y() << " 0\n";
    }

    fout << "\nCELLS " << number_of_cells() << " " << 4 * number_of_cells() << '\n';
    for (const auto& cell : cells) {
        fout << "3 " << cell.node0 << " " << cell.node1 << " " << cell.node2 << '\n';
    }

    fout << "\nCELL_TYPES " << number_of_cells() << '\n';
    for (int i = 0; i < number_of_cells(); ++i) {
        fout << "5\n";
    }

    fout << "\nCELL_DATA " << number_of_cells() << '\n'
        << "SCALARS variable1 double 1\n"
        << "LOOKUP_TABLE default\n";
    for (int i = 0; i < number_of_cells(); ++i) {
        fout << U(i)[0] << '\n';
    }

    fout << "\nSCALARS eta double 1\n"
        << "LOOKUP_TABLE default\n";
    for (int i = 0; i < number_of_cells(); ++i) {
        fout << U(i)[0] + b_cell[i] - 100.0 << '\n';
    }

}

#endif //#ifndef UNSTRUCTURED_FV_SOLVER_H