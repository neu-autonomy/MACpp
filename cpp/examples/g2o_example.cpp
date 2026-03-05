#include "mac/mac.hpp"
#include <iostream>
#include <fstream>
#include <optional>
#include <chrono>

using namespace mac;

struct G2oResult {
    std::string name;
    double time_seconds;
    double objective;
    int iterations;
};
Eigen::MatrixXd get_symmetric_matrix_from_list_column_major(
    const std::vector<double>& vals, int size)
{
    Eigen::MatrixXd mat = Eigen::MatrixXd::Zero(size, size);

    int idx = 0;
    for (int col = 0; col < size; ++col)
    {
        for (int row = 0; row <= col; ++row)
        {
            mat(row, col) = vals[idx];
            mat(col, row) = vals[idx];
            idx++;
        }
    }
    return mat;
}

void get_measurement_precisions_from_info_matrix(
    const Eigen::MatrixXd& info_mat,
    double& trans_precision,
    double& rot_precision)
{
    // Translation block: top-left 3x3
    Eigen::Matrix3d trans_block = info_mat.block<3,3>(0,0);

    // Rotation block: bottom-right 3x3
    Eigen::Matrix3d rot_block = info_mat.block<3,3>(3,3);

    // Use trace as precision proxy (can modify if needed)
    // trans_precision = mean(eig(trans_block));
    // rot_precision = mean(eig(rot_block));
    Eigen::EigenSolver<Eigen::MatrixXd> eigenTrans(trans_block);
    Eigen::EigenSolver<Eigen::MatrixXd> eigenRot(rot_block);

    if (eigenTrans.info() != Eigen::Success) {
        std::cerr << "Eigenvalue computation failed" << std::endl;
    }
    if (eigenRot.info() != Eigen::Success) {
        std::cerr << "Eigenvalue computation failed" << std::endl;
    }
    trans_precision = eigenTrans.eigenvalues().real().mean();
    rot_precision = eigenRot.eigenvalues().real().mean();
}

std::optional<Edge> convert_se3_measurement_line_to_edge(
    const std::vector<std::string>& line_items)
{
    if (line_items[0] != "EDGE_SE3:QUAT")
        throw std::runtime_error("Line type is not EDGE_SE3:QUAT");

    if (line_items.size() != 31)
        throw std::runtime_error("Line does not have 31 items");

    int from_id = std::stoi(line_items[1]);
    int to_id   = std::stoi(line_items[2]);

    // Translation
    Eigen::Vector3d translation(
        std::stod(line_items[3]),
        std::stod(line_items[4]),
        std::stod(line_items[5])
    );

    // Quaternion
    double qx = std::stod(line_items[6]);
    double qy = std::stod(line_items[7]);
    double qz = std::stod(line_items[8]);
    double qw = std::stod(line_items[9]);

    Eigen::Quaterniond quat(qw, qx, qy, qz);
    Eigen::Matrix3d rot = quat.toRotationMatrix();

    bool no_translation = translation.cwiseAbs().maxCoeff() < 1e-10;
    bool no_rotation = (rot - Eigen::Matrix3d::Identity())
                        .cwiseAbs().maxCoeff() < 1e-10;

    if (no_translation && no_rotation)
        return std::nullopt;

    // Parse upper-triangular information matrix (21 values)
    std::vector<double> info_vals(21);
    for (int i = 0; i < 21; ++i)
        // info_vals[i] = std::stod(line_items[10 + i]);
        info_vals[i] = std::stod(line_items[10 + i]);

    Eigen::MatrixXd info_mat =
        get_symmetric_matrix_from_list_column_major(info_vals, 6);

    double trans_precision, rot_precision;
    get_measurement_precisions_from_info_matrix(
        info_mat, trans_precision, rot_precision);

    double weight = std::sqrt(trans_precision * rot_precision);

    return Edge{from_id, to_id, weight};
}

EdgeList readG2oFile(const std::string& filename) {
    EdgeList edges;
    std::ifstream infile(filename);
    if (!infile.is_open()) {
        std::cerr << "Error opening file: " << filename << std::endl;
        return edges;
    }
    
    std::string line;
    while (std::getline(infile, line)) {
        std::istringstream iss(line);
        std::string tag;
        if (!(iss >> tag)) { continue; }
        
        if (tag == "EDGE_SE2") {
            int i, j;
            double x, y, theta, weight = 1.0;
            if (iss >> i >> j >> x >> y >> theta) {
                edges.emplace_back(i, j, weight);
            }
        }
        if (tag == "EDGE_SE3:QUAT") {
            std::vector<std::string> line_items;
            std::istringstream line_stream(line);
            std::string item;
            while (line_stream >> item) {
                line_items.push_back(item);
            }
            std::optional<Edge> edge = convert_se3_measurement_line_to_edge(line_items);
            if (edge) {
                edges.push_back(*edge);
            }
        }
    }
    
    infile.close();
    return edges;
}
void writeEdgesToFile(const std::string& filename, const EdgeList& edges) {
    std::ofstream outfile(filename);
    if (!outfile.is_open()) {
        std::cerr << "Error opening file for writing: " << filename << std::endl;
        return;
    }
    
    for (const auto& edge : edges) {
        outfile << edge.i << " " << edge.j << " " << edge.weight << "\n";
    }
    
    outfile.close();
}


int main(int argc, char** argv) {
    // infile name from command line argument
    if (argc < 2) {
        std::cerr << "Usage: " << argv[0] << " <input_file.g2o>" << std::endl;
        return 1;
    }
    std::string input_file = argv[1];
    // parse out file name without extension for output
    std::string base_name = input_file.substr(0, input_file.find_last_of('.'));
    std::string maxst_output_file = base_name + "_maxst.txt";
    std::string effr_st_output_file = base_name + "_effrst.txt";
    std::string effr_output_file = base_name + "_effr.txt";
    std::string edge_output_file = base_name + "_edges.txt";
    std::string backbone_output_file = base_name + "_backbone.txt";
    std::string candidates_output_file = base_name + "_candidates.txt";

    EdgeList edges = readG2oFile(input_file);
    // print number of edges read
    std::cout << "Read " << edges.size() << " edges from " << input_file << std::endl;

    std::cout << "Calculating MaxST for all edges...\n";
    EdgeList max_spanning_tree = generateMaxST(edges);
    std::cout << "Done calculating MaxST.\n";

    std::cout << "Calculating effective resistance for all edges...\n";
    EdgeList eff_res_edges_spanning_tree = generateEffR(edges);
    std::cout << "Done calculating effective resistance.\n";

    int n_nodes = 0;
    for (const auto& edge : edges) {
        n_nodes = std::max(n_nodes, std::max(edge.i, edge.j));
    }
    n_nodes++; // since vertices are 0-indexed
    
    // Write output files
    std::sort(edges.begin(), edges.end(), std::greater<Edge>());
    std::sort(max_spanning_tree.begin(), max_spanning_tree.end(), std::greater<Edge>());
    std::sort(eff_res_edges_spanning_tree.begin(), eff_res_edges_spanning_tree.end(), std::greater<Edge>());
    // std::sort(eff_res_edges_spanning_tree.begin(), eff_res_edges_spanning_tree.end(), [](const Edge& a, const Edge& b) {
    //         if (a.i == b.i) {
    //             return a.j < b.j;
    //         } else {
    //             return a.i < b.i;
    //         }
    //     });
    // std::sort(eff_res_edges.begin(), eff_res_edges.end(), [](const Edge& a, const Edge& b) {
    //         if (a.i == b.i) {
    //             return a.j < b.j;
    //         } else {
    //             return a.i < b.i;
    //         }
    //     });
    
    

    writeEdgesToFile(edge_output_file, edges);
    writeEdgesToFile(maxst_output_file, max_spanning_tree);
    writeEdgesToFile(effr_st_output_file, eff_res_edges_spanning_tree);

    // Take the edges in the effective resistance based spanning tree, and extract out their edges, with their original weights
    EdgeList backbone;
    EdgeList candidates;
    for (const auto& edge : edges) {
        // Find the original edge with the same nodes
        auto it = std::find_if(eff_res_edges_spanning_tree.begin(), eff_res_edges_spanning_tree.end(), [&](const Edge& e) {
            return (e.i == edge.i && e.j == edge.j);
        });
        if (it != eff_res_edges_spanning_tree.end()) {
            // If found, add to the effective resistance edges
            backbone.push_back(edge);
        }
        else {
            candidates.push_back(edge);
        }
    }
    std::cout << "Backbone edges: " << backbone.size() << std::endl;
    std::cout << "Candidate edges: " << candidates.size() << std::endl;

    writeEdgesToFile(candidates_output_file, candidates);
    writeEdgesToFile(backbone_output_file, backbone);

    FiedlerOptions fiedler_opts;
    fiedler_opts.use_cholesky = true;
    fiedler_opts.tol = 1e-8;
    MACSolver solver(backbone, candidates, n_nodes, fiedler_opts);
    
    FrankWolfeOptions fw_opts;
    fw_opts.max_iterations = 100;
    fw_opts.relative_gap_tol = 1e-6;
    fw_opts.verbose = true;
    fw_opts.step_size_rule = FrankWolfeOptions::NAIVE;
    int cardinality = 0.9*candidates.size(); // select 90% of candidate edges
    std::cout << "Running MAC solver with " << backbone.size() << " backbone edges and " 
              << candidates.size() << " candidate edges, selecting " << cardinality << " edges.\n";
    // Warm-up run
    solver.solve(cardinality, Vector(), fw_opts);

    auto start = std::chrono::high_resolution_clock::now();
    auto result = solver.solve(cardinality, Vector(), fw_opts);
    auto end = std::chrono::high_resolution_clock::now();
    std::chrono::duration<double> elapsed = end - start;

    G2oResult bench;
    bench.name = "isec";
    bench.time_seconds = elapsed.count();
    bench.objective = result.objective;
    bench.iterations = result.iterations;
    
    std::cout << "Results:\n";
    std::cout << "  Time: " << bench.time_seconds << " s\n";
    std::cout << "  Objective: " << bench.objective << "\n";
    std::cout << "  Iterations: " << bench.iterations << "\n";
    std::cout << "  Time/iteration: " 
              << (bench.time_seconds / bench.iterations * 1000) << " ms\n";
    
    return 0;
}

