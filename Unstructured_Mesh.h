#ifndef UNSTRUCTURED_MESH_H
#define UNSTRUCTURED_MESH_H
///////////////////////////////////////////////////////////////////////
//                  Unstructured_Mesh.h
//                  MCG4139 Winter 2026
//
//  This file provides funtions to read meshes generated and saved
//  with "gmsh".  It can read meshes stored in "Version 2 ASCII"
//  format.  To ensure you get this format in gmsh, choose
//  "file -> Export".  Leave the format as "Guess From Extension
//  (*.*)" and give your file a name that ends in ".msh".  When
//  presented with "Mesh Options", choose "Version 2 ASCII".
//
///////////////////////////////////////////////////////////////////////
#include<iostream>
#include<iomanip>
#include<fstream>
#include<string>
#include<stdexcept>
#include<sstream>
#include<Eigen/Core>
#include<vector>
#include<algorithm>
#include<cmath>

///////////////////////////////////////////////////////////////////////
//                    Some useful types
///////////////////////////////////////////////////////////////////////
struct Cell {
  int node0;
  int node1;
  int node2;
};

struct Edge {
  int node0;
  int node1;
  int cell_l;
  int cell_r;
};

using Node2D = Eigen::Vector2d;

///////////////////////////////////////////////////////////////////////
//                   n_hat_and_length
///////////////////////////////////////////////////////////////////////
auto n_hat_and_length(const Node2D& n0, const Node2D& n1) {
  auto length = (n1-n0).norm();
  Node2D n_hat;
  n_hat.x() =  (n1.y()-n0.y())/length;
  n_hat.y() = -(n1.x()-n0.x())/length;
  return std::make_pair(n_hat, length);
}

///////////////////////////////////////////////////////////////////////
//                    Read gmsh file
///////////////////////////////////////////////////////////////////////
auto read_gmsh_file(const std::string& filename) {

  std::ifstream fin(filename);
  if(!fin) {
    throw std::runtime_error("Cannot open file: " + filename + ".");
  }

  ///////////////////////////////////////////////////////
  // Lambda function to consume lines that are expected but should be ignored
  auto expect_line = [filename] (std::ifstream& fin, const std::string& expected) {
    std::string s;
    do {
      std::getline(fin,s);
    } while (s.empty());

    if(s != expected) {
      throw std::runtime_error("Error reading file: " + filename + ".\n" +
                               "Expected \"" + expected + "\", but got \"" + s +
                               "\".");
    }
  };

  std::cout << "Reading gmsh file: " << filename << '\n';

  expect_line(fin, "$MeshFormat");
  expect_line(fin, "2.2 0 8");
  expect_line(fin, "$EndMeshFormat");
  expect_line(fin, "$Nodes");

  int number_of_nodes;
  fin >> number_of_nodes;

  std::vector<Node2D> nodes(number_of_nodes);
  for(int i = 0; i < number_of_nodes; ++i) {
    int    dummy_index;
    double dummy_z_coordinate;
    fin >> dummy_index
        >> nodes[i].x()
        >> nodes[i].y()
        >> dummy_z_coordinate;
    if(dummy_index != i+1) {
      throw std::runtime_error("Error with node index.");
    }
    if(fabs(dummy_z_coordinate) > 1.0e-12) {
      throw std::runtime_error("Error, node has z component.");
    }
  }

  expect_line(fin, "$EndNodes");
  expect_line(fin, "$Elements");

  int number_of_elements;
  fin >> number_of_elements;

  std::vector<Cell> cells;
  for(int i = 0; i < number_of_elements; ++i) {
    std::string s;
    do {
      std::getline(fin,s);
    } while (s.empty());

    std::istringstream ss(s);

    int element_num;
    ss >> element_num;
    if(element_num - 1 != i) {
      throw std::runtime_error("Error reading element number.");
    }

    int element_type;
    ss >> element_type;

    if(element_type == 2) {

      int dummy;
      Cell c;

      ss >> dummy >> dummy >> dummy >> c.node0 >> c.node1 >> c.node2;

      c.node0 -= 1;
      c.node1 -= 1;
      c.node2 -= 1;

      cells.push_back(c);

    }
  }

  expect_line(fin, "$EndElements");

  std::cout << "done.\n";

  return std::make_pair(nodes, cells);

}

///////////////////////////////////////////////////////////////////////
//                      Compute Edges
///////////////////////////////////////////////////////////////////////
auto compute_edges(const std::vector<Node2D>& nodes, const std::vector<Cell>& cells) {

  std::cout << "Computing Edges.\n";
  double target = 0.01;

  std::vector<Edge> edges;

  for(int i = 0; i < cells.size(); ++i) {

    const auto& cell = cells[i];

    auto e = std::find_if(edges.begin(), edges.end(), [&cell] (const Edge& edge) {
        if(cell.node0 == edge.node0 && cell.node1 == edge.node1) return true;
        if(cell.node0 == edge.node1 && cell.node1 == edge.node0) return true;
        return false;
      });

    if(e != edges.end()) {
      e->cell_r = i;
    } else {
      edges.push_back({cell.node0, cell.node1, i, -1});
    }

    e = std::find_if(edges.begin(), edges.end(), [&cell] (const Edge& edge) {
        if(cell.node1 == edge.node0 && cell.node2 == edge.node1) return true;
        if(cell.node1 == edge.node1 && cell.node2 == edge.node0) return true;
        return false;
      });

    if(e != edges.end()) {
      e->cell_r = i;
    } else { 
      edges.push_back({cell.node1, cell.node2, i, -1});
    }

    e = std::find_if(edges.begin(), edges.end(), [&cell] (const Edge& edge) {
        if(cell.node2 == edge.node0 && cell.node0 == edge.node1) return true;
        if(cell.node2 == edge.node1 && cell.node0 == edge.node0) return true;
        return false;
      });

    if(e != edges.end()) { 
      e->cell_r = i;
    } else {
      edges.push_back({cell.node2, cell.node0, i, -1});
    }

    if(static_cast<double>(i+1)/static_cast<double>(cells.size()) >= target) {
      std::cout << i+1 << "/" << cells.size() << " cells processed.\n";
      std::cout.flush();
      target += 0.01;
    }

  }

  std::cout << "All cells processed.\n";

  //make sure all edges are properly aligned
  // (that the unit normal points from cell_l to cell_r)
  for(auto& edge: edges) {
      using std::swap;

      const auto edge_centroid = 0.5*(nodes[edge.node0]+nodes[edge.node1]);

      const auto& cell_left = cells[edge.cell_l];  //cell_left is never -1
      const auto left_cell_centroid = ( nodes[cell_left.node0]
                                       +nodes[cell_left.node1]
                                       +nodes[cell_left.node2])/3.0;

      const auto vec1 = left_cell_centroid - edge_centroid;

      auto n_hat_l = n_hat_and_length(nodes[edge.node0],nodes[edge.node1]);
      const auto& n_hat = n_hat_l.first;

      if(n_hat.dot(vec1) > 0.0) swap(edge.cell_l, edge.cell_r);
  }


  return edges;

}


#endif //o#ifndef UNSTRUCTURED_MESH_H
