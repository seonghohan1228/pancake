#include <petsc.h>

#include <algorithm>
#include <exception>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <filesystem>
#include <cmath>
#include <limits>
#include <sstream>
#include <vector>

#include "command_line.hpp"
#include "full_film.hpp"
#include "communicator.hpp"
#include "config.hpp"
#include "coupling.hpp"
#include "coupled_cavitation.hpp"
#include "diagnostics.hpp"
#include "cross_film.hpp"
#include "energy.hpp"
#include "equation_of_state.hpp"
#include "fbns.hpp"
#include "field.hpp"
#include "film_thickness.hpp"
#include "fluid_properties.hpp"
#include "gas_transport.hpp"
#include "io.hpp"
#include "journal_motion.hpp"
#include "steady_equilibrium.hpp"
#include "linear_system.hpp"
#include "mixed_lubrication.hpp"
#include "mesh.hpp"
#include "property_table_io.hpp"
#include "reynolds.hpp"
#include "resolved_cross_film.hpp"
#include "utils.hpp"
#include "pancake_version.hpp"

#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#endif

namespace {
namespace fs = std::filesystem;

fs::path executable_directory(const char* argv0) {
#ifdef _WIN32
    wchar_t path[MAX_PATH] = {};
    const DWORD length = GetModuleFileNameW(nullptr, path, MAX_PATH);
    if (length > 0 && length < MAX_PATH) {
        return fs::path(path).parent_path();
    }
#endif

    if (argv0 != nullptr && argv0[0] != '\0') {
        fs::path exe_path(argv0);
        if (exe_path.has_parent_path()) {
            return fs::absolute(exe_path).parent_path();
        }
    }
    return fs::current_path();
}

/// Share of film cells not completely filled by liquid (all ranks). The coupled
/// two-phase solve marks them by theta < 1; the other models by the full-film test.
double cavitated_fraction_now(const Fields& fields, const Mesh& mesh, const SimulationConfig& cfg,
                              bool coupled) {
    double local = 0.0;
    for (int i = 0; i < mesh.n_theta_local; ++i)
        for (int j = 0; j < mesh.n_z_local; ++j) {
            const bool cavitated = coupled ? fields["theta"](i, j) < 1.0 - 1e-8
                                           : !FullFilm::is_full_film(fields, cfg, i, j);
            if (cavitated) local += 1.0;
        }
    double total = 0.0;
    MPI_Allreduce(&local, &total, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    return total / (double(mesh.n_theta_global) * double(mesh.n_z_global));
}

double global_min_field(const Field& field, const Mesh& mesh) {
    double local_min = 1e300;
    for (int i = 0; i < mesh.n_theta_local; ++i) {
        for (int j = 0; j < mesh.n_z_local; ++j) {
            local_min = std::min(local_min, field(i, j));
        }
    }
    double global_min = local_min;
    MPI_Allreduce(&local_min, &global_min, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
    return global_min;
}

void global_min_max_field(const Field& field, const Mesh& mesh, double& out_min, double& out_max) {
    double local_min = 1e300, local_max = -1e300;
    for (int i = 0; i < mesh.n_theta_local; ++i) {
        for (int j = 0; j < mesh.n_z_local; ++j) {
            local_min = std::min(local_min, field(i, j));
            local_max = std::max(local_max, field(i, j));
        }
    }
    MPI_Allreduce(&local_min, &out_min, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
    MPI_Allreduce(&local_max, &out_max, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
}

// Copy physical (non-ghost) cells of src into dst, for outer-iteration snapshots.
void copy_physical(const Field& src, Field& dst, const Mesh& mesh) {
    for (int i = 0; i < mesh.n_theta_local; ++i)
        for (int j = 0; j < mesh.n_z_local; ++j)
            dst(i, j) = src(i, j);
}

// Global max |cur - prev| over physical cells, normalized by ref (pressure space).
double normalized_max_change(const Field& cur, const Field& prev, const Mesh& mesh, double ref) {
    double local_max = 0.0;
    for (int i = 0; i < mesh.n_theta_local; ++i) {
        for (int j = 0; j < mesh.n_z_local; ++j) {
            const double change = std::abs(cur(i, j) - prev(i, j));
            local_max = !std::isfinite(change) ? std::numeric_limits<double>::infinity()
                                              : std::max(local_max, change);
        }
    }
    double global_max = local_max;
    MPI_Allreduce(&local_max, &global_max, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
    return global_max / std::max(std::abs(ref), 1.0);
}

// Under-relax field toward its pre-sweep snapshot: field = omega*field + (1-omega)*prev.
void relax_field(Field& field, const Field& prev, double omega, const Mesh& mesh) {
    if (omega >= 1.0) return;
    for (int i = 0; i < mesh.n_theta_local; ++i)
        for (int j = 0; j < mesh.n_z_local; ++j)
            field(i, j) = omega * field(i, j) + (1.0 - omega) * prev(i, j);
}

struct CoupledBalanceScales {
    double oil = 0.0, species = 0.0, liquid = 0.0;
};

// Absolute external throughput, so opposing reservoir fluxes cannot cancel the scale.
CoupledBalanceScales coupled_balance_scales(const Fields& fields, const Mesh& mesh) {
    double local[3]{};
    auto add = [&](double oil, double dissolved, double free) {
        local[0] += std::abs(oil);
        local[1] += std::abs(dissolved + free);
        local[2] += std::abs(oil + dissolved);
    };
    for (int i=0; i<mesh.n_theta_local; ++i) {
        for (int j : {0, mesh.n_z_local}) {
            double phase[3]{};
            for (int k=0; k<3; ++k) for (const char* component : {"pressure", "moving", "diffusion"})
                phase[k] += fields["coupled_" + std::string(component) + "_" + std::to_string(k) + "_z"](i,j);
            add(phase[0],phase[1],phase[2]);
        }
        for (int j=0; j<mesh.n_z_local; ++j)
            add(fields["coupled_source_0"](i,j), fields["coupled_source_1"](i,j), fields["coupled_source_2"](i,j));
    }
    double global[3]{};
    MPI_Allreduce(local,global,3,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
    return {global[0],global[1],global[2]};
}

void update_film_geometry(Fields& fields, const Mesh& mesh,
                          const SimulationConfig& cfg,
                          const JournalMotion::BearingState& bearing_state,
                          double time = 0.0) {
    if (cfg.motion_model != MotionModel::STATIC) {
        FilmThickness::compute_moving_bearing(fields["h"], fields["dh_dt"], mesh, cfg, bearing_state);
    } else {
        FilmThickness::compute_static(fields["h"], mesh, cfg);
        fields["dh_dt"].fill(0.0);
    }
    if (cfg.motion_model == MotionModel::STEADY_EQUILIBRIUM) fields["dh_dt"].fill(0.0);
    JournalMotion::write_state_fields(fields, bearing_state, cfg, time);
    // Turning inlets move through the mesh: refresh the indicator the property and
    // gas-transport updates read.
    if (cfg.inlet_rotation_speed != 0.0 && fields.has("inlet_indicator"))
        FilmThickness::compute_inlet_indicator(fields["inlet_indicator"], mesh, cfg);
}

// One row of motion.csv: the bearing state, the load and the film summary of a
// completed MOVING_BEARING step. Global reductions; rank 0 writes.
void append_motion_csv(const fs::path& path, bool header, double t, int step,
                       const Fields& fields, const Mesh& mesh, const SimulationConfig& cfg,
                       const JournalMotion::BearingState& state,
                       const Reynolds::ForceComponents& forces,
                       int coupling_solves, double coupling_residual, double coupling_correction) {
    const double d_theta = mesh.get_d_theta();
    struct { double value; int index; } local_min{std::numeric_limits<double>::infinity(), 0}, global_min{};
    double local[2] = {-std::numeric_limits<double>::infinity(), 0.0};  // p_max, cavitated cells
    for (int i = 0; i < mesh.n_theta_local; ++i) {
        for (int j = 0; j < mesh.n_z_local; ++j) {
            const double h = fields["h"](i, j);
            if (h < local_min.value) local_min = {h, mesh.offset_theta + i};
            local[0] = std::max(local[0], fields["pressure"](i, j));
            if (fields["theta"](i, j) < 1.0 - 1e-8) local[1] += 1.0;
        }
    }
    MPI_Allreduce(&local_min, &global_min, 1, MPI_DOUBLE_INT, MPI_MINLOC, MPI_COMM_WORLD);
    double global_max = 0.0, global_cavity = 0.0;
    MPI_Allreduce(&local[0], &global_max, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
    MPI_Allreduce(&local[1], &global_cavity, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    int failed = 0;
    if (mesh.rank == 0) {
        std::ofstream out(path, header ? std::ios::trunc : std::ios::app);
        if (header) {
            out << "time_s,step,load_phase_deg,load_x_N,load_y_N,bearing_x_m,bearing_y_m,"
                   "bearing_vx_m_s,bearing_vy_m_s,eccentricity_ratio,attitude_angle_deg,"
                   "h_min_m,h_min_theta_deg,friction_torque_Nm,p_max_Pa,cavitated_fraction,"
                   "fluid_force_x_N,fluid_force_y_N,coupling_solves,coupling_residual,coupling_correction,"
                   "attitude_to_load_deg\n";
        }
        const JournalMotion::Vector3 load = JournalMotion::external_load(cfg, t);
        // attitude_angle_deg is the fixed-frame angle of the line of centres;
        // attitude_to_load_deg is phi of the key results: the angle between the
        // load on the shaft (-load, the solver load acts on the bearing) and the
        // shaft displacement relative to the bearing (-state).
        double attitude_to_load = std::numeric_limits<double>::quiet_NaN();
        if (std::hypot(load.x, load.y) > 0.0 && std::hypot(state.x, state.y) > 0.0) {
            const double shaft_dir = std::atan2(-state.y, -state.x);
            const double load_dir = std::atan2(-load.y, -load.x);
            attitude_to_load = std::abs(std::remainder(shaft_dir - load_dir, 2.0 * M_PI)) * 180.0 / M_PI;
        }
        out << std::setprecision(12) << t << ',' << step << ',' << JournalMotion::load_phase_deg(cfg, t)
            << ',' << load.x << ',' << load.y << ',' << state.x << ',' << state.y
            << ',' << state.vx << ',' << state.vy
            << ',' << JournalMotion::equivalent_eccentricity(state) / cfg.c
            << ',' << JournalMotion::equivalent_attitude_angle_deg(state, cfg)
            << ',' << global_min.value << ',' << (global_min.index + 0.5) * d_theta * 180.0 / M_PI
            << ',' << forces.friction_torque << ',' << global_max
            << ',' << global_cavity / (static_cast<double>(mesh.n_theta_global) * mesh.n_z_global)
            << ',' << forces.fluid_x << ',' << forces.fluid_y
            << ',' << coupling_solves << ',' << coupling_residual << ',' << coupling_correction
            << ',' << attitude_to_load << '\n';
        failed = !out;
    }
    MPI_Bcast(&failed, 1, MPI_INT, 0, MPI_COMM_WORLD);
    if (failed) throw std::runtime_error("Cannot write " + path.string());
}
}

/// Loads the tables a case names and validates it. Errors in the tables come
/// with their file name; an exception from validate() becomes an error line.
void check_case(SimulationConfig& cfg, std::vector<std::string>& errors,
                std::vector<std::string>& warnings) {
    std::vector<std::string> table_errors;
    FluidProperties::load_config_property_tables(cfg, table_errors);
    JournalMotion::load_config_load_table(cfg, table_errors);
    try {
        cfg.validate(errors, warnings);
    } catch (const std::exception& ex) {
        // With a table missing, validate() only repeats it without the file name.
        if (table_errors.empty()) errors.push_back(ex.what());
    }
    errors.insert(errors.end(), table_errors.begin(), table_errors.end());
}

/// Usage text of `pancake --help`.
void print_usage() {
    std::cout <<
        pancake_version::version_line() << "\n"
        "Journal bearing film solver (Reynolds equation, mass-conserving cavitation).\n\n"
        "Usage:\n"
        "  pancake.exe -c <case.txt>                    run a case on one core\n"
        "  mpiexec -n <cores> pancake.exe -c <case.txt>  run a case on several cores\n"
        "  pancake.exe -c <case.txt> --check            check the case and its tables\n"
        "  pancake.exe -c <case.txt> --print-config     print every key with its value\n"
        "  pancake.exe --version                        print the version\n\n"
        "Without -c the solver reads config.txt next to pancake.exe.\n"
        "Results go to the case's output_dir, relative to the folder the solver is started in.\n"
        "Exit codes: 0 finished, 1 invalid case, 3 results folder cannot be created,\n"
        "            4 stopped unconverged. Other options are passed to PETSc.\n";
}

/// `--print-config`: writes the full config (defaults filled in) to stdout.
/// `--check`: loads the config and its tables, validates, and prints one
/// `warning: ...` or `error: ...` line per finding; exit code 1 on errors.
/// Without `-c`, `--print-config` prints the defaults and `--check` checks the
/// config.txt next to the executable (the file a plain run would use).
int run_config_tool(const fs::path& config_path, bool config_given, bool check_only) {
    try {
        SimulationConfig cfg;
        if (config_given || (check_only && fs::exists(config_path))) cfg.load_from_file(config_path);
        if (!check_only) {
            std::cout << cfg.to_config_text();
            return 0;
        }
        std::vector<std::string> errors;
        std::vector<std::string> warnings;
        check_case(cfg, errors, warnings);
        for (const auto& w : cfg.parse_warnings) std::cout << "warning: " << w << '\n';
        for (const auto& w : warnings) std::cout << "warning: " << w << '\n';
        for (const auto& e : errors) std::cout << "error: " << e << '\n';
        return errors.empty() ? 0 : 1;
    } catch (const std::exception& ex) {
        std::cout << "error: " << ex.what() << '\n';
        return 1;
    }
}

int main(int argc, char** argv) {
    // UTF-8 arguments, so a case path may hold any character (e.g. Korean folders).
    const std::vector<std::string> arguments = CommandLine::utf8_arguments(argc, argv);
    fs::path config_path = executable_directory(argc > 0 ? argv[0] : nullptr) / "config.txt";
    bool config_given = false;
    bool check_only = false;
    bool print_config = false;
    int petsc_argc = argc > 0 ? 1 : 0;
    for (int i = 1; i < argc; ++i) {
        const std::string& arg = arguments[static_cast<std::size_t>(i)];
        if (arg == "-c" || arg == "--config") {
            if (i + 1 >= argc) {
                std::cout << "error: " << arg << " needs a case file\n";
                return 1;
            }
            config_path = fs::path(arguments[static_cast<std::size_t>(i) + 1]);
            config_given = true;
            i++;
        } else if (arg == "--check") {
            check_only = true;
        } else if (arg == "--print-config") {
            print_config = true;
        } else if (arg == "--version") {
            std::cout << pancake_version::version_line() << '\n';
            return 0;
        } else if (arg == "-h" || arg == "--help") {
            print_usage();
            return 0;
        } else {
            argv[petsc_argc++] = argv[i];
        }
    }
    argc = petsc_argc;
    if (config_given) {
        std::error_code exists_error;
        if (!fs::is_regular_file(config_path, exists_error)) {
            std::cout << "error: cannot open case file '" << config_path.string() << "'\n";
            return 1;
        }
    }

    // Front-end modes (Python GUI, scripts): no MPI, no output folder.
    if (check_only || print_config) return run_config_tool(config_path, config_given, check_only);

    const PetscErrorCode initialization_error=PetscInitialize(&argc, &argv, nullptr, nullptr);
    if (initialization_error) return initialization_error;

    SimulationConfig cfg;

    Utils::log(pancake_version::version_line());
    cfg.load_from_file(config_path);
    Utils::log("Loaded configuration from: " + config_path.string());
    for (const auto& warning : cfg.parse_warnings) {
        Utils::log("Config warning: " + warning, Utils::Color::YELLOW, 1);
    }

    std::vector<std::string> config_errors;
    std::vector<std::string> config_warnings;
    // Property and load tables load before validation, so the saturation
    // context sees them.
    check_case(cfg, config_errors, config_warnings);
    for (const auto& warning : config_warnings) {
        Utils::log("Config warning: " + warning, Utils::Color::YELLOW, 1);
    }
    if (!config_errors.empty()) {
        Utils::log("Configuration failed validation:", Utils::Color::RED, 1);
        for (const auto& error : config_errors) {
            Utils::log("- " + error, Utils::Color::RED, 2);
        }
        PetscFinalize();
        return 1;
    }

    Mesh mesh(cfg);
    Communicator comm(mesh);
    try {
        IO::prepare_output_directory(cfg, MPI_COMM_WORLD);
    } catch (const std::exception& ex) {
        Utils::log(std::string("Output directory setup failed: ") + ex.what(),
                   Utils::Color::RED, 1);
        PetscFinalize();
        return 3;
    }

    bool nonlinear_failed = false;
    {
        // Initialize fields
        Fields fields;
        const double pressure_initial = cfg.initial_pressure();
        // FBNS carries no bulk modulus, so its film content starts at the
        // full-film value; the solver detects that as a cold start and builds its
        // own uncavitated initial guess.
        const bool coupled = cfg.cavitation_model == CavitationModel::COUPLED;
        const double theta_initial = (FBNS::active(cfg) || coupled)
            ? 1.0
            : std::max(EOS::theta_from_pressure(pressure_initial, cfg.effective_p_cav(), cfg.bulk_modulus), cfg.theta_min);
        fields.add("pressure", mesh).fill(pressure_initial);
        fields.add("theta",    mesh).fill(theta_initial);
        fields.add("h",        mesh).fill(cfg.c);
        fields.add("dh_dt",    mesh).fill(0.0);
        fields.add("rho",      mesh).fill(cfg.rho);
        fields.add("mu",       mesh).fill(cfg.mu);
        fields.add("rho_liquid_solution", mesh).fill(cfg.rho);
        fields.add("mu_liquid_solution", mesh).fill(cfg.mu);
        fields.add("cp_liquid_solution", mesh).fill(cfg.rho_cp / cfg.rho);
        fields.add("rho_cp_liquid_solution", mesh).fill(cfg.rho_cp);
        fields.add("k_liquid_solution", mesh).fill(cfg.thermal_conductivity);
        fields.add("dissolved_gas", mesh).fill(cfg.dissolved_gas_initial);
        fields.add("free_gas_mass", mesh).fill(0.0);
        fields.add("alpha_gas", mesh).fill(0.0);
        fields.add("gas_mass_transfer", mesh).fill(0.0);
        fields.add("rho_gas", mesh).fill(0.0);
        // Lagged, under-relaxed cavitated-zone plateau. Only VOID_COUPLED needs it;
        // its presence is what switches Reynolds from recomputing p_void every
        // assembly (which limit-cycles) to relaxing it once per outer iteration.
        if (cfg.gas_pressure_coupling == GasPressureCoupling::VOID_COUPLED) {
            fields.add("p_void", mesh).fill(cfg.effective_p_cav());
        }
        fields.add("temperature", mesh).fill(cfg.temperature_initial);
        fields.add("heat_generation", mesh).fill(0.0);
        CrossFilm::register_fields(fields, mesh, cfg);
        fields.add("inlet_indicator", mesh).fill(0.0);
        fields.add("velocity_theta", mesh, 2, GridLocation::FACE_THETA);
        fields.add("velocity_z",     mesh, 2, GridLocation::FACE_Z);
        fields.add("pressure_force_x", mesh).fill(0.0);
        fields.add("pressure_force_y", mesh).fill(0.0);
        fields.add("pressure_force_z", mesh).fill(0.0);
        fields.add("viscous_force_x", mesh).fill(0.0);
        fields.add("viscous_force_y", mesh).fill(0.0);
        fields.add("viscous_force_z", mesh).fill(0.0);
        fields.add("fluid_force_x", mesh).fill(0.0);
        fields.add("fluid_force_y", mesh).fill(0.0);
        fields.add("fluid_force_z", mesh).fill(0.0);
        fields.add("external_load_x", mesh).fill(cfg.external_load_x);
        fields.add("external_load_y", mesh).fill(cfg.external_load_y);
        fields.add("external_load_z", mesh).fill(cfg.external_load_z);
        fields.add("bearing_x", mesh).fill(0.0);
        fields.add("bearing_y", mesh).fill(0.0);
        fields.add("bearing_z", mesh).fill(0.0);
        fields.add("bearing_attitude_angle", mesh).fill(cfg.attitude_angle_deg);
        fields.add("friction_torque", mesh).fill(0.0);
        if (MixedLubrication::contact_active(cfg)) {
            fields.add("contact_pressure", mesh).fill(0.0);
            fields.add("contact_force_x", mesh).fill(0.0);
            fields.add("contact_force_y", mesh).fill(0.0);
            fields.add("contact_force_z", mesh).fill(0.0);
            fields.add("contact_friction_torque", mesh).fill(0.0);
        }
        fields.add("cavitation_clamp_mass", mesh).fill(0.0);
        fields.add("gas_clamp_mass", mesh).fill(0.0);
        // Per-cell continuity residual [kg/s]. Registered only when selected, so
        // an unselected run allocates nothing and takes the original code path.
        if (cfg.output_field_enabled("mass_residual")) {
            fields.add("mass_residual", mesh).fill(0.0);
        }

        Utils::log("Starting Simulation...");

        // Geometry initialization
        JournalMotion::BearingState bearing_state = JournalMotion::initial_state(cfg);
        update_film_geometry(fields, mesh, cfg, bearing_state);
        FilmThickness::compute_inlet_indicator(fields["inlet_indicator"], mesh, cfg);
        if (!cfg.steady_initial_state_file.empty()) {
            try {
                IO::read_steady_initial_state(cfg.steady_initial_state_file, fields, mesh, cfg);
            } catch (const std::exception& ex) {
                Utils::log(ex.what(), Utils::Color::RED, 1);
                MPI_Abort(MPI_COMM_WORLD, 3);
            }
        }
        if (!coupled) FluidProperties::update_solution_fields(fields, mesh, cfg);
        comm.update_ghosts(fields);

        std::unique_ptr<CoupledCavitation::Solver> coupled_solver;
        if (coupled) {
            coupled_solver = std::make_unique<CoupledCavitation::Solver>(mesh,comm,
                cfg.temperature_model==TemperatureModel::ENERGY_EQUATION &&
                cfg.cross_film_thermal_model==CrossFilmModel::NONE);
            if (cfg.log_outer_iters) Utils::log("Coupled hydraulic system constructed.");
            coupled_solver->initialize(fields,cfg);
            if (cfg.log_outer_iters) Utils::log("Coupled inventories initialized.");
        }

        LinearSystem sys(mesh, linear_solver_options_from_config(cfg));
        bool coupled_fbns_initialized = false;
        Field p_outer_prev("p_outer_prev", mesh);  // pre-sweep snapshots for the
        Field T_outer_prev("T_outer_prev", mesh);  // outer (Picard) coupling residual
        Field c_outer_prev("c_outer_prev", mesh);
        Field alpha_outer_prev("alpha_outer_prev", mesh);

        // Initialize old_time to current state
        fields["pressure"].store_old_time();
        fields["theta"].store_old_time();
        fields["h"].store_old_time();
        fields["rho_liquid_solution"].store_old_time();
        fields["temperature"].store_old_time();
        fields["dissolved_gas"].store_old_time();
        fields["free_gas_mass"].store_old_time();

        double t = 0.0;
        double output_time = 0;
        int step = 0;
        const bool steady_state = cfg.solution_mode == SolutionMode::STEADY_STATE;
        const bool equilibrium = cfg.motion_model == MotionModel::STEADY_EQUILIBRIUM;
        const bool coupled_outer = coupled && steady_state && (equilibrium || CrossFilm::active(cfg));
        if (equilibrium) bearing_state.vx = bearing_state.vy = bearing_state.vz = 0.0;
        Reynolds::ForceComponents previous_forces;
        // Implicit motion coupling: each step re-solves the film at trial bearing
        // positions until the backward-Euler force balance closes. Every trial
        // starts from the step-start fields (motion_snapshot) with the latest
        // pressure and film content as the Newton initial guess.
        const bool implicit_motion = !steady_state && cfg.motion_model == MotionModel::MOVING_BEARING &&
                                     cfg.motion_coupling == MotionCoupling::IMPLICIT;
        JournalMotion::ImplicitCoupling implicit_coupling(cfg);
        Coupling::Snapshot motion_snapshot;
        const bool write_motion_csv = !steady_state && cfg.motion_model == MotionModel::MOVING_BEARING;
        bool motion_csv_header = true;
        if (!steady_state) {
            SimulationConfig initial_cfg = cfg;
            initial_cfg.omega = cfg.omega_at_time(0);
            Reynolds::calculate_velocities(fields, mesh, initial_cfg);
            previous_forces = Reynolds::calculate_macroscopic_properties(fields, mesh, initial_cfg);
            JournalMotion::write_state_fields(fields, bearing_state, cfg, 0.0);
            comm.update_ghosts(fields["velocity_theta"]);
            comm.update_ghosts(fields["velocity_z"]);
            IO::write_timestep(0, 0, mesh, fields, cfg);
            output_time = cfg.write_interval;
        }

        // Inlet angles at t = 0; with inlet_rotation_speed the inlets are placed
        // at the target time of each step (both cfg and step_cfg carry them).
        std::vector<double> inlet_theta_start;
        for (const auto& inlet : cfg.inlets) inlet_theta_start.push_back(inlet.theta);

        // Time loop
        while (steady_state ? (step == 0) : (t < cfg.end_t)) {
            SimulationConfig step_cfg = cfg;
            if (!steady_state) {
                const double remaining = cfg.end_t - t;
                const double time_roundoff = 1e-12 * std::max(cfg.dt, cfg.end_t);
                step_cfg.dt = remaining <= cfg.dt + time_roundoff ? remaining : cfg.dt;
                t = step_cfg.dt == remaining ? cfg.end_t : t + step_cfg.dt;
                ++step;
                cfg.place_inlets(inlet_theta_start, t);
                step_cfg.place_inlets(inlet_theta_start, t);
                if (implicit_motion) {
                    motion_snapshot.capture(fields);
                    bearing_state = implicit_coupling.begin_step(bearing_state, step_cfg.dt, t);
                } else {
                    // Explicit fluid-force predictor: geometry and the field solution
                    // now share the target time. The force stays lagged by one step.
                    JournalMotion::advance(bearing_state,
                        {previous_forces.fluid_x, previous_forces.fluid_y, previous_forces.fluid_z},
                        cfg, step_cfg.dt, t);
                }
            }
            step_cfg.omega = cfg.omega_at_time(t);

            update_film_geometry(fields, mesh, cfg, bearing_state, t);
            double h_min = global_min_field(fields["h"], mesh);
            if (cfg.stop_on_nonpositive_film && h_min <= cfg.min_film_thickness) {
                nonlinear_failed = true;
                Utils::log("Stopping: minimum film thickness reached " + std::to_string(h_min),
                           Utils::Color::RED, 1);
                break;
            }

            // Outer (Picard) coupling: in STEADY_STATE repeat the segregated sweep
            // until the pressure/temperature residuals converge (a real fixed
            // point, reported in pressure space). TRANSIENT runs exactly one
            // sweep, identical to before.
            Reynolds::ElrodStats elrod_stats;
            CoupledCavitation::Stats coupled_stats;
            Reynolds::ForceComponents forces;
            const double gas_dt = steady_state ? 0.0 : step_cfg.dt;
            const int max_coupling = steady_state ? std::max(1, cfg.coupling_max_iters)
                                                  : (implicit_motion ? cfg.motion_coupling_max_iters : 1);
            const double p_ref = std::max(cfg.property_reference_pressure, 1.0);
            const double T_ref = std::max(cfg.temperature_reference, 1.0);
            int coupling_iters = 0;
            double coupling_R_p = 0.0;
            double coupling_R_T = 0.0;
            CrossFilm::WallState cross_film_state;

            // Outer-loop control: convergence test, relaxation schedule and
            // best-iterate bookkeeping. The snapshot below is what makes a
            // cap-exhausted run deliver its lowest-residual iterate instead of
            // whatever the limit cycle happened to land on.
            SimulationConfig coupling_cfg = cfg;
            // A mechanical iterate must never roll back by thermal residual alone.
            if (equilibrium || coupled_outer) coupling_cfg.coupling_keep_best_iterate = false;
            Coupling::Controller coupling_control(coupling_cfg);
            SteadyEquilibrium::Stats equilibrium_stats;
            std::ofstream equilibrium_history;
            if (equilibrium && mesh.rank == 0) {
                std::error_code history_error;
                fs::create_directories(cfg.output_dir, history_error);
                equilibrium_history.open(fs::path(cfg.output_dir) / "equilibrium_history.csv");
                equilibrium_history << "iteration,force_residual,x_m,y_m,position_change,pressure_solves,R_p,R_T,R_X,fluid_x_N,fluid_y_N\n";
                equilibrium_history << std::setprecision(17);

            }
            if (equilibrium) {
                int history_failed = mesh.rank == 0 && !equilibrium_history ? 1 : 0;
                MPI_Bcast(&history_failed, 1, MPI_INT, 0, MPI_COMM_WORLD);
                if (history_failed) throw std::runtime_error("Cannot write equilibrium_history.csv");
            }
            Coupling::Snapshot coupling_best;
            Reynolds::ElrodStats best_elrod_stats;
            Reynolds::ForceComponents best_forces;
            CrossFilm::WallState best_cross_film_state;
            const bool track_best =
                steady_state && !equilibrium && !coupled && cfg.coupling_keep_best_iterate && max_coupling > 1;

            for (int outer = 0; outer < max_coupling; ++outer) {
                std::vector<std::pair<std::string, std::vector<double>>> thermal_previous;
                if (coupled_outer && CrossFilm::active(cfg)) {
                    for (const auto& [name, field] : fields) {
                        const bool layer = name.starts_with("cross_film_layer_") &&
                            name.size() > 17 && name[17] >= '0' && name[17] <= '9';
                        if (layer || name.starts_with("cross_film_solid_") || name == "temperature" ||
                            name == "cross_film_t_shaft" || name == "cross_film_t_bush" ||
                            name == "temperature_housing_outer" || name == "temperature_journal" || name == "temperature_bearing")
                            thermal_previous.emplace_back(name, field->data);
                    }
                }
                if (coupled && !coupled_outer) {
                    try {
                        coupled_stats = coupled_solver->solve(fields,step_cfg,step_cfg.dt,cfg.coupled_phase_equilibrium);
                    } catch (const std::exception& ex) {
                        nonlinear_failed = true;
                        Utils::log(ex.what(),Utils::Color::RED,1);
                        break;
                    }
                    elrod_stats.converged = coupled_stats.converged;
                    elrod_stats.outer_iters = coupled_stats.iterations;
                    if (!coupled_stats.converged) {
                        nonlinear_failed = true;
                        Utils::log("Coupled conservation/volume solve failed; residual = " + std::to_string(coupled_stats.residual),Utils::Color::RED,1);
                        break;
                    }
                    forces = Reynolds::calculate_macroscopic_properties(fields,mesh,step_cfg);
                    JournalMotion::write_state_fields(fields,bearing_state,cfg,t);
                    coupling_iters = 1;
                    break;
                }
                if (steady_state) {
                    copy_physical(fields["pressure"], p_outer_prev, mesh);
                    copy_physical(fields["temperature"], T_outer_prev, mesh);
                    copy_physical(fields["dissolved_gas"], c_outer_prev, mesh);
                    copy_physical(fields["alpha_gas"], alpha_outer_prev, mesh);
                }

                if (!coupled) FluidProperties::update_solution_fields(fields, mesh, cfg);
                comm.update_ghosts(fields);

                // Cross-film profile, conjugate walls and the Dowson F-integrals.
                // Runs before Reynolds so the generalized coefficients it produces
                // are the ones the pressure solve uses this iteration, and the wall
                // temperatures it solves are the ones the energy solve closes on.
                // No-op unless cross_film_thermal_model is enabled.
                if (CrossFilm::active(cfg)) {
                    try {
                        cross_film_state = CrossFilm::update(fields, mesh, cfg,
                            coupled && steady_state ? coupling_control.relaxation() : 1.0);
                    } catch (const std::exception& ex) {
                        nonlinear_failed = true;
                        Utils::log(ex.what(), Utils::Color::RED, 1);
                        break;
                    }
                    // The Reynolds assembly reads these on both theta ghost layers.
                    comm.update_ghosts(fields["cross_film_f0"]);
                    comm.update_ghosts(fields["cross_film_f1"]);
                    comm.update_ghosts(fields["cross_film_f2"]);
                    comm.update_ghosts(fields["cross_film_couette_h"]);
                }

                if (cfg.coupled_fbns_initialization && !coupled_fbns_initialized) {
                    try {
                        int invalid_seed = 0;
                        auto seed_cfg = step_cfg;
                        seed_cfg.cavitation_model = CavitationModel::FBNS;
                        seed_cfg.fluid_property_model = FluidPropertyModel::SINGLE_PHASE;
                        seed_cfg.coupled_phase_equilibrium = false;
                        seed_cfg.coupled_fbns_initialization = false;
                        seed_cfg.cross_film_thermal_model = CrossFilmModel::NONE;
                        for (int i=0; i<mesh.n_theta_local; ++i) for (int j=0; j<mesh.n_z_local; ++j) {
                            invalid_seed |= fields["free_gas_mass"](i,j) != 0 || fields["alpha_gas"](i,j) != 0;
                            const double c_d = fields["dissolved_gas"](i,j);
                            const double p = fields["pressure"](i,j), t = fields["temperature"](i,j);
                            try {
                                fields["rho_liquid_solution"](i,j) = FluidProperties::liquid_solution_density(c_d,p,t,step_cfg);
                                fields["mu"](i,j) = FluidProperties::liquid_solution_viscosity(c_d,p,t,step_cfg);
                            } catch (const std::exception&) { invalid_seed = 1; }
                        }
                        MPI_Allreduce(MPI_IN_PLACE,&invalid_seed,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD);
                        if (invalid_seed) throw std::runtime_error("FBNS initialization requires supported liquid properties and no existing free-gas inventory.");
                        comm.update_ghosts(fields);
                        const auto seed = FBNS::solve(fields,sys,comm,mesh,seed_cfg);
                        double minimum_theta = std::numeric_limits<double>::infinity();
                        double minimum_pressure = minimum_theta;
                        for (int i=0; i<mesh.n_theta_local; ++i) for (int j=0; j<mesh.n_z_local; ++j) {
                            minimum_theta = std::min(minimum_theta,fields["theta"](i,j));
                            minimum_pressure = std::min(minimum_pressure,fields["pressure"](i,j));
                        }
                        MPI_Allreduce(MPI_IN_PLACE,&minimum_theta,1,MPI_DOUBLE,MPI_MIN,MPI_COMM_WORLD);
                        MPI_Allreduce(MPI_IN_PLACE,&minimum_pressure,1,MPI_DOUBLE,MPI_MIN,MPI_COMM_WORLD);
                        if (!seed.converged || !std::isfinite(minimum_theta) || minimum_theta <= 0 ||
                            !std::isfinite(minimum_pressure) || minimum_pressure < cfg.p_cav)
                            throw std::runtime_error("FBNS initialization did not produce a converged admissible initial guess.");
                        coupled_solver->initialize(fields,cfg);
                        coupled_fbns_initialized = true;
                        std::ostringstream message;
                        message << std::setprecision(17) << "Coupled FBNS initialization: residual=" << seed.residual
                            << " iterations=" << seed.newton_iters << " theta_min=" << minimum_theta;
                        Utils::log(message.str(),Utils::Color::BLUE,1);
                    } catch (const std::exception& ex) {
                        nonlinear_failed = true;
                        Utils::log(ex.what(),Utils::Color::RED,1);
                        break;
                    }
                }
                if (equilibrium) {
                    try {
                        equilibrium_stats = SteadyEquilibrium::update(fields, sys, comm, mesh, step_cfg, bearing_state,
                            coupled_solver.get());
                    } catch (const std::exception& ex) {
                        nonlinear_failed = true;
                        Utils::log(ex.what(), Utils::Color::RED, 1);
                        break;
                    }
                    if (coupled) {
                        coupled_stats = equilibrium_stats.coupled;
                        elrod_stats.outer_iters = coupled_stats.iterations;
                        elrod_stats.converged = coupled_stats.converged;
                    } else {
                        elrod_stats.outer_iters = equilibrium_stats.pressure.newton_iters;
                        elrod_stats.max_theta_change = equilibrium_stats.pressure.max_theta_change;
                        elrod_stats.converged = equilibrium_stats.pressure.converged;
                    }
                } else if (coupled) {
                    try {
                        coupled_stats = coupled_solver->solve(fields, step_cfg, step_cfg.dt, cfg.coupled_phase_equilibrium);
                    } catch (const std::exception& ex) {
                        nonlinear_failed = true;
                        Utils::log(ex.what(), Utils::Color::RED, 1);
                        break;
                    }
                    elrod_stats.outer_iters = coupled_stats.iterations;
                    elrod_stats.converged = coupled_stats.converged;
                    if (!coupled_stats.converged) {
                        nonlinear_failed = true;
                        Utils::log("Coupled steady conservation/volume solve did not converge", Utils::Color::RED, 1);
                        break;
                    }
                } else if (FBNS::active(cfg)) {
                    // The FBNS Newton stats are reported through the same
                    // diagnostics columns: outer_iters is the Newton count and
                    // flag_flips stays 0 (there is no switch function to flip).
                    const FBNS::Stats fbns_stats =
                        FBNS::solve(fields, sys, comm, mesh, step_cfg);
                    elrod_stats.outer_iters = fbns_stats.newton_iters;
                    elrod_stats.flag_flips = 0;
                    elrod_stats.max_theta_change = fbns_stats.max_theta_change;
                    elrod_stats.converged = fbns_stats.converged;
                    if (!fbns_stats.converged) {
                        std::ostringstream msg;
                        msg << "FBNS did not converge in " << fbns_stats.newton_iters
                            << " Newton iterations: |G|=" << fbns_stats.residual_mass
                            << " |FB|=" << fbns_stats.residual_complementarity;
                        Utils::log(msg.str(), Utils::Color::YELLOW, 1);
                    }
                } else if (cfg.cavitation_model == CavitationModel::JFO) {
                    elrod_stats = Reynolds::solve_elrod(fields, sys, mesh, step_cfg);
                } else {
                    Reynolds::solve(fields, sys, mesh, step_cfg);
                }
                if (!steady_state && cfg.mass_conserving_cavitation() && !elrod_stats.converged)
                    nonlinear_failed = true;

                if (!coupled) {
                FluidProperties::update_solution_fields(fields, mesh, cfg);

                // Sync the flow + property fields the gas transport and velocity solve read.
                comm.update_ghosts(fields["pressure"]);
                comm.update_ghosts(fields["theta"]);
                comm.update_ghosts(fields["rho"]);
                comm.update_ghosts(fields["mu"]);
                comm.update_ghosts(fields["rho_liquid_solution"]);
                comm.update_ghosts(fields["mu_liquid_solution"]);
                comm.update_ghosts(fields["rho_cp_liquid_solution"]);
                comm.update_ghosts(fields["k_liquid_solution"]);

                // Gaseous cavitation (operator splitting): transport dissolved gas with the
                // liquid film mass flux, then exchange dissolved <-> free gas locally, then
                // refresh mixture properties (rho, mu) for the velocity/energy solves. In
                // STEADY_STATE with steady_gas_model = EQUILIBRIUM, flash to the local
                // feed flash instead; conservative steady species transport is still absent.
                if (steady_state && cfg.steady_gas_model == SteadyGasModel::EQUILIBRIUM) {
                    FluidProperties::equilibrate_gas(fields, mesh, cfg);
                } else {
                    comm.update_ghosts(fields["dissolved_gas"]);
                    comm.update_ghosts(fields["free_gas_mass"]);
                    GasTransport::solve(fields, sys, mesh, step_cfg, gas_dt);
                    FluidProperties::update_gas_state(fields, mesh, cfg, gas_dt);
                }
                FluidProperties::update_solution_fields(fields, mesh, cfg);
                comm.update_ghosts(fields["rho"]);
                comm.update_ghosts(fields["mu"]);
                // The free-gas fraction sets the full-film ceiling (FullFilm::bound)
                // under TWO_PHASE, and the energy, velocity and diagnostics passes
                // below evaluate that ceiling on theta ghost cells. Without this the
                // ceiling would be one gas update stale across every rank boundary.
                if (cfg.fluid_property_model == FluidPropertyModel::TWO_PHASE) {
                    comm.update_ghosts(fields["alpha_gas"]);
                    comm.update_ghosts(fields["theta"]);
                    comm.update_ghosts(fields["rho_liquid_solution"]);
                    comm.update_ghosts(fields["mu_liquid_solution"]);
                    comm.update_ghosts(fields["rho_cp_liquid_solution"]);
                    comm.update_ghosts(fields["k_liquid_solution"]);
                }
                }

                // Calculate velocities and macroscopic properties
                if (!coupled) Reynolds::calculate_velocities(fields, mesh, step_cfg);
                forces = Reynolds::calculate_macroscopic_properties(fields, mesh, step_cfg);
                JournalMotion::write_state_fields(fields, bearing_state, cfg, t);

                comm.update_ghosts(fields["h"]);
                comm.update_ghosts(fields["temperature"]);
                try {
                    if (coupled && cfg.cross_film_thermal_model == CrossFilmModel::FINITE_VOLUME)
                        ResolvedCrossFilm::solve(fields, mesh, step_cfg);
                    else if (!coupled) Energy::solve(fields, sys, mesh, step_cfg);
                    if (cfg.cross_film_thermal_model == CrossFilmModel::FINITE_VOLUME)
                        cross_film_state = ResolvedCrossFilm::diagnostics(fields, mesh, step_cfg);
                } catch (const std::exception& ex) {
                    nonlinear_failed = true;
                    Utils::log(ex.what(), Utils::Color::RED, 1);
                    break;
                }

                coupling_iters = outer + 1;
                if (steady_state) {
                    coupling_R_p = normalized_max_change(fields["pressure"], p_outer_prev, mesh, p_ref);
                    coupling_R_T = normalized_max_change(fields["temperature"], T_outer_prev, mesh, T_ref);
                    const double coupling_R_g = cfg.fluid_property_model == FluidPropertyModel::TWO_PHASE
                        ? std::max(normalized_max_change(fields["dissolved_gas"], c_outer_prev, mesh, 1.0) /
                                       std::max(cfg.dissolved_gas_initial, 1e-6),
                                   normalized_max_change(fields["alpha_gas"], alpha_outer_prev, mesh, 1.0)) : 0.0;
                    bool energy_balanced = !CrossFilm::active(cfg) ||
                        (std::isfinite(cross_film_state.profile_residual) &&
                         cross_film_state.profile_residual < cfg.coupling_tolerance);
                    double coupling_R_E = std::numeric_limits<double>::quiet_NaN();
                    if (cfg.groove_mixing_model == GrooveMixingModel::FLUX_BALANCED) {
                        if (energy_balanced && coupling_R_T < cfg.coupling_tolerance &&
                            (cfg.steady_pressure_inner_only ? elrod_stats.converged :
                             coupling_R_p < cfg.coupling_tolerance)) {
                            comm.update_ghosts(fields["temperature"]);
                            const auto ledger = Energy::balance(fields, mesh, step_cfg);
                            coupling_R_E = std::abs(ledger.residual_W) / std::max(ledger.scale_W, 1.0);
                            energy_balanced = std::isfinite(ledger.residual_W) &&
                                std::isfinite(ledger.scale_W) && ledger.scale_W >= 0.0 &&
                                coupling_R_E < cfg.coupling_tolerance;
                        } else {
                            energy_balanced = false;
                        }
                    }
                    if (coupled) {
                        const auto scales = coupled_balance_scales(fields, mesh);
                        energy_balanced = energy_balanced && coupled_stats.converged &&
                            std::abs(coupled_stats.oil_balance) / std::max(scales.oil, 1e-30) < std::min(cfg.coupling_tolerance, 1e-8) &&
                            std::abs(coupled_stats.species_balance) / std::max(scales.species, 1e-30) < std::min(cfg.coupling_tolerance, 1e-8) &&
                            std::isfinite(coupled_stats.volume_error) &&
                            coupled_stats.volume_error < cfg.coupling_tolerance;
                        if (cfg.cross_film_thermal_model == CrossFilmModel::FINITE_VOLUME) {
                            energy_balanced = energy_balanced && std::isfinite(cross_film_state.viscosity_residual) &&
                                cross_film_state.viscosity_residual < cfg.coupling_tolerance;
                            const auto ledger = ResolvedCrossFilm::balance(fields, mesh, step_cfg);
                            coupling_R_E = std::abs(ledger.residual_W) / std::max(ledger.scale_W, 1.0);
                            energy_balanced = energy_balanced && std::isfinite(coupling_R_E) &&
                                coupling_R_E < cfg.coupling_tolerance;
                        }
                    }
                    if (equilibrium) {
                        equilibrium_stats.force_residual = SteadyEquilibrium::force_residual(forces, step_cfg);
                        energy_balanced = energy_balanced &&
                            std::isfinite(equilibrium_stats.force_residual) &&
                            equilibrium_stats.force_residual < cfg.steady_force_tolerance &&
                            equilibrium_stats.position_change < cfg.coupling_tolerance;
                        std::ostringstream e;
                        e << std::setprecision(17) << "Equilibrium iter=" << (outer + 1)
                          << " R_F=" << equilibrium_stats.force_residual
                          << " x=" << bearing_state.x << " y=" << bearing_state.y
                          << " position_change=" << equilibrium_stats.position_change
                          << " pressure_solves=" << equilibrium_stats.pressure_solves;
                        Utils::log(e.str(), Utils::Color::BLUE, 1);
                        if (mesh.rank == 0) {
                            equilibrium_history << (outer+1) << ',' << equilibrium_stats.force_residual
                                << ',' << bearing_state.x << ',' << bearing_state.y << ',' << equilibrium_stats.position_change
                                << ',' << equilibrium_stats.pressure_solves << ',' << coupling_R_p << ',' << coupling_R_T
                                << ',' << cross_film_state.profile_residual << ',' << forces.fluid_x << ',' << forces.fluid_y << '\n';
                            equilibrium_history.flush();

                        }
                        int history_failed = mesh.rank == 0 && !equilibrium_history ? 1 : 0;
                        MPI_Bcast(&history_failed, 1, MPI_INT, 0, MPI_COMM_WORLD);
                        if (history_failed) throw std::runtime_error("Cannot append equilibrium history");
                    }
                    {
                        // Live monitor: the film state after every outer iteration, so the
                        // GUI can plot h_min, torque and cavitated area while the run goes.
                        // Collective: every rank takes part in the reductions.
                        const double h_min_now = global_min_field(fields["h"], mesh);
                        const double cavitated_now = cavitated_fraction_now(fields, mesh, step_cfg, coupled);
                        std::ostringstream m;
                        m << std::setprecision(8) << "Outer iter=" << (outer + 1) << " | h_min=" << h_min_now
                          << " | M=" << forces.friction_torque << " Nm | cav=" << cavitated_now
                          << " | R_p=" << coupling_R_p << " R_T=" << coupling_R_T;
                        Utils::log(m.str(), Utils::Color::RESET, 1);
                    }
                    if (cfg.steady_pressure_inner_only) energy_balanced = energy_balanced && elrod_stats.converged;
                    const bool tolerance_met = coupling_control.record(
                        outer, coupling_R_p, coupling_R_T, coupling_R_g, energy_balanced);
                    if (cfg.log_coupling_history) {
                        std::ostringstream h;
                        h << "Coupling outer=" << (outer + 1) << " R_p=" << coupling_R_p
                          << " R_T=" << coupling_R_T
                          << " R_g=" << coupling_R_g
                          << " R_X=" << cross_film_state.profile_residual
                          << " R_mu=" << cross_film_state.viscosity_residual
                          << " R_E=" << coupling_R_E
                          << " omega=" << coupling_control.relaxation()
                          << (coupling_control.is_best() ? " *best" : "");
                        Utils::log(h.str(), Utils::Color::BLUE, 2);
                    }
                    // Snapshot BEFORE relaxation: the unrelaxed end-of-sweep state is
                    // the one the solvers produced and the one the residual just
                    // recorded describes.
                    if (track_best && coupling_control.is_best()) {
                        coupling_best.capture(fields);
                        best_elrod_stats = elrod_stats;
                        best_forces = forces;
                        best_cross_film_state = cross_film_state;
                    }
                    int requested_stop = 0;
                    if (mesh.rank == 0) {
                        std::error_code stop_error;
                        requested_stop = fs::exists(fs::path(cfg.output_dir) / "STOP", stop_error) ? 1 : 0;
                    }
                    MPI_Bcast(&requested_stop, 1, MPI_INT, 0, MPI_COMM_WORLD);
                    const bool snapshot_now = requested_stop || (cfg.steady_output_interval > 0 &&
                        ((outer + 1) % cfg.steady_output_interval == 0 || outer + 1 == max_coupling));
                    if (snapshot_now) {
                        SimulationConfig snapshot_cfg = cfg;
                        std::ostringstream iteration_name;
                        iteration_name << std::setw(6) << std::setfill('0') << (outer + 1);
                        snapshot_cfg.output_dir = (fs::path(cfg.output_dir) / "iterations" / iteration_name.str()).string();
                        IO::prepare_output_directory(snapshot_cfg);
                        comm.update_ghosts(fields["velocity_theta"]);
                        comm.update_ghosts(fields["velocity_z"]);
                        IO::write_timestep(0.0, 0, mesh, fields, snapshot_cfg);
                        if (cfg.single_phase_fbns_state()) {
                            IO::write_steady_initial_state(fs::path(snapshot_cfg.output_dir) / "steady_state.dat", fields, mesh, cfg);
                        }
                        MPI_Barrier(MPI_COMM_WORLD);
                        int snapshot_failed = 0;
                        if (mesh.rank == 0) {
                            std::ofstream metadata(fs::path(snapshot_cfg.output_dir) / "iteration.csv");
                            metadata << "iteration,converged,requested_stop,x_m,y_m,R_p,R_T,R_X,R_F\n"
                                << std::setprecision(17) << (outer + 1) << ',' << tolerance_met << ',' << requested_stop
                                << ',' << bearing_state.x << ',' << bearing_state.y << ',' << coupling_R_p << ',' << coupling_R_T
                                << ',' << cross_film_state.profile_residual << ',' << equilibrium_stats.force_residual << '\n';
                            metadata.close();
                            snapshot_failed = !metadata;
                        }
                        MPI_Bcast(&snapshot_failed, 1, MPI_INT, 0, MPI_COMM_WORLD);
                        if (snapshot_failed) throw std::runtime_error("Cannot complete steady iteration snapshot");
                    }
                    if (requested_stop) {
                        nonlinear_failed = true;
                        Utils::log("Requested steady stop: exporting latest completed iteration; not accepted as converged.", Utils::Color::YELLOW, 1);
                        break;
                    }
                    if (tolerance_met) break;
                    if (!coupled) {
                        relax_field(fields["pressure"], p_outer_prev, coupling_control.relaxation(), mesh);
                        relax_field(fields["temperature"], T_outer_prev, coupling_control.relaxation(), mesh);
                    } else if (!thermal_previous.empty() && outer + 1 < max_coupling && coupling_control.relaxation() < 1.0) {
                        const double omega = coupling_control.relaxation();
                        for (const auto& [name, previous] : thermal_previous) {
                            auto& current = fields[name].data;
                            for (std::size_t k=0; k<current.size(); ++k)
                                current[k] = omega*current[k] + (1-omega)*previous[k];
                        }
                        for (int i=0; i<mesh.n_theta_local; ++i) for (int j=0; j<mesh.n_z_local; ++j) {
                            double mean = 0;
                            for (int k=0; k<cfg.cross_film_layers; ++k)
                                mean += fields["cross_film_layer_" + std::to_string(k)](i,j) / cfg.cross_film_layers;
                            fields["temperature"](i,j) = mean;
                        }
                    }
                } else if (implicit_motion) {
                    if (nonlinear_failed) break;
                    bool motion_converged = false;
                    const double trial_x = bearing_state.x, trial_y = bearing_state.y;
                    try {
                        motion_converged = implicit_coupling.update(bearing_state,
                            {forces.fluid_x, forces.fluid_y, forces.fluid_z});
                    } catch (const std::exception& ex) {
                        nonlinear_failed = true;
                        Utils::log(ex.what(), Utils::Color::RED, 1);
                        break;
                    }
                    if (cfg.log_outer_iters) {
                        std::ostringstream m;
                        m << std::setprecision(12) << "Motion iter " << implicit_coupling.evaluations()
                          << " R=" << implicit_coupling.residual() << " dx/c=" << implicit_coupling.correction()
                          << " x=" << trial_x
                          << " y=" << trial_y << " F=(" << forces.fluid_x << ", " << forces.fluid_y
                          << ") fbns_newton=" << elrod_stats.outer_iters;
                        Utils::log(m.str(), Utils::Color::BLUE, 2);
                    }
                    if (motion_converged) break;
                    // Next trial: step-start fields, latest pressure/film content as guess.
                    const std::vector<double> pressure_guess = fields["pressure"].data;
                    const std::vector<double> theta_guess = fields["theta"].data;
                    motion_snapshot.restore(fields);
                    fields["pressure"].data = pressure_guess;
                    fields["theta"].data = theta_guess;
                    update_film_geometry(fields, mesh, cfg, bearing_state, t);
                    h_min = global_min_field(fields["h"], mesh);
                    if (cfg.stop_on_nonpositive_film && h_min <= cfg.min_film_thickness) {
                        nonlinear_failed = true;
                        Utils::log("Stopping: implicit motion trial reached minimum film thickness " +
                                   std::to_string(h_min), Utils::Color::RED, 1);
                        break;
                    }
                }
            }
            if (steady_state && (!coupled || coupled_outer)) {
                coupling_control.finish(coupling_iters);
                if (coupling_control.status().restored_best && coupling_best.valid()) {
                    // Ghost layers are part of the snapshot, so the restored state
                    // is bit-identical to the captured sweep and needs no exchange.
                    coupling_best.restore(fields);
                    elrod_stats = best_elrod_stats;
                    forces = best_forces;
                    cross_film_state = best_cross_film_state;
                }
            }
            if (equilibrium) {
                h_min = global_min_field(fields["h"], mesh);
                std::ostringstream e;
                e << std::setprecision(17) << "Equilibrium: "
                  << (!nonlinear_failed && coupling_control.status().converged ? "CONVERGED" : "NOT CONVERGED")
                  << " R_F=" << equilibrium_stats.force_residual
                  << " x=" << bearing_state.x << " y=" << bearing_state.y;
                Utils::log(e.str(), Utils::Color::CYAN, 1);
            }
            // The non-convergence verdict is not optional output: a run that ends
            // on the cap without meeting coupling_tolerance must say so whether or
            // not log_outer_iters is on.
            if (steady_state && (!coupled || coupled_outer) && !coupling_control.status().converged) {
                nonlinear_failed = true;
                Utils::log(coupling_control.summary_line(), Utils::Color::RED, 1);
                Utils::log(coupling_control.rollback_line(), Utils::Color::RED, 1);
            }
            if (cfg.mass_conserving_cavitation() && !elrod_stats.converged) nonlinear_failed = true;
            if (coupled && steady_state) {
                const auto scales = coupled_balance_scales(fields, mesh);
                Energy::Balance ledger;
                if (cfg.cross_film_thermal_model == CrossFilmModel::FINITE_VOLUME)
                    ledger = ResolvedCrossFilm::balance(fields, mesh, step_cfg);
                else ledger.residual_W = coupled_stats.energy_balance;
                const auto& status = coupling_control.status();
                int summary_failed = 0;
                if (mesh.rank == 0) {
                    std::ofstream summary(fs::path(cfg.output_dir) / "coupled_summary.csv");
                    summary << "converged,cap_exhausted,restored_best,outer_iters,pressure_converged,pressure_residual,volume_error,oil_balance_kg_s,species_balance_kg_s,liquid_balance_kg_s,energy_residual_W,energy_scale_W,force_residual,R_p,R_T,R_g,profile_residual,viscosity_residual,x_m,y_m,oil_balance_scale_kg_s,species_balance_scale_kg_s,oil_balance_rel,species_balance_rel\n"
                        << std::setprecision(17) << (!nonlinear_failed && (!coupled_outer || status.converged))
                        << ',' << status.cap_exhausted << ',' << status.restored_best << ',' << coupling_iters
                        << ',' << coupled_stats.converged << ',' << coupled_stats.residual << ',' << coupled_stats.volume_error
                        << ',' << coupled_stats.oil_balance << ',' << coupled_stats.species_balance << ',' << coupled_stats.liquid_balance
                        << ',' << ledger.residual_W << ',' << ledger.scale_W << ',' << equilibrium_stats.force_residual
                        << ',' << status.R_p << ',' << status.R_T << ',' << status.R_g << ',' << cross_film_state.profile_residual
                        << ',' << cross_film_state.viscosity_residual
                        << ',' << bearing_state.x << ',' << bearing_state.y
                        << ',' << scales.oil << ',' << scales.species
                        << ',' << std::abs(coupled_stats.oil_balance) / std::max(scales.oil, 1e-30)
                        << ',' << std::abs(coupled_stats.species_balance) / std::max(scales.species, 1e-30) << '\n';
                    summary.close();
                    summary_failed = !summary;
                }
                MPI_Bcast(&summary_failed, 1, MPI_INT, 0, MPI_COMM_WORLD);
                if (summary_failed) throw std::runtime_error("Cannot write coupled_summary.csv");
            }
            // A rejected coupled solve leaves inventories at the last accepted
            // time. Do not label that retained state with the failed target time.
            if (coupled && nonlinear_failed) break;
            if (steady_state && cfg.log_outer_iters) {
                if (coupling_control.status().converged) {
                    Utils::log(coupling_control.summary_line(), Utils::Color::CYAN, 1);
                }
                if (CrossFilm::active(cfg)) {
                    std::ostringstream xf;
                    xf << "CrossFilm: T_shaft=" << cross_film_state.t_shaft
                       << " K T_bush_mean=" << cross_film_state.t_bush_mean
                       << " K Q_shaft=" << cross_film_state.q_shaft_net
                       << " W Q_bush=" << cross_film_state.q_bush_net
                       << " W core_rise_max=" << cross_film_state.core_rise_max << " K";
                    Utils::log(xf.str(), Utils::Color::CYAN, 1);
                }
            }

            // Conservation/convergence diagnostics. Must run before
            // store_old_time so the step's storage terms are still formed
            // against the previous timestep.
            // No-op unless mass_residual was selected as an output field.
            if (!coupled) Diagnostics::mass_residual(fields, mesh, step_cfg,
                                                     steady_state ? 0.0 : step_cfg.dt);
            const bool diagnostics_now = cfg.diagnostics_interval > 0 &&
                step % cfg.diagnostics_interval == 0;
            Diagnostics::MassBalance balance;
            if (diagnostics_now) {
                if (coupled) {
                    balance.liquid_mass = coupled_stats.liquid_mass;
                    balance.gas_mass = coupled_stats.gas_mass;
                    balance.liquid_boundary_flux = coupled_stats.liquid_boundary_flux;
                    balance.gas_boundary_flux = coupled_stats.gas_boundary_flux;
                    balance.inlet_mass_source = coupled_stats.liquid_inlet_source;
                    balance.liquid_residual = coupled_stats.liquid_balance*step_cfg.dt/std::max(coupled_stats.liquid_mass,1e-30);
                    balance.gas_residual = coupled_stats.species_balance*step_cfg.dt/std::max(coupled_stats.gas_mass,1e-30);
                    balance.gas_volume_excess = coupled_stats.volume_error;
                    const auto scales = coupled_balance_scales(fields, mesh);
                    balance.liquid_residual_kg_s = coupled_stats.liquid_balance;
                    balance.liquid_balance_scale_kg_s = scales.liquid;
                    balance.liquid_residual_rel = std::abs(coupled_stats.liquid_balance) / std::max(scales.liquid, 1e-30);
                    if (cfg.temperature_model==TemperatureModel::ENERGY_EQUATION && !coupled_outer) {
                        balance.energy_residual_w=coupled_stats.energy_balance;
                        balance.internal_energy_j=coupled_stats.internal_energy;
                    }
                    if (cfg.cross_film_thermal_model == CrossFilmModel::FINITE_VOLUME) {
                        balance.energy = ResolvedCrossFilm::balance(fields, mesh, step_cfg);
                        balance.energy_residual_w = balance.energy->residual_W;
                    }
                    double local_cavity = 0, total_cavity = 0;
                    for (int i=0;i<mesh.n_theta_local;++i) for (int j=0;j<mesh.n_z_local;++j)
                        if (fields["theta"](i,j)<1-1e-8) local_cavity += 1;
                    MPI_Allreduce(&local_cavity,&total_cavity,1,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
                    balance.cavitated_fraction = total_cavity/(mesh.n_theta_global*mesh.n_z_global);
                } else balance = Diagnostics::mass_balance(fields, mesh, step_cfg,
                                                            steady_state ? 0.0 : step_cfg.dt);
                if (cfg.groove_mixing_model == GrooveMixingModel::FLUX_BALANCED) {
                    comm.update_ghosts(fields["temperature"]);
                    balance.energy = Energy::balance(fields, mesh, step_cfg);
                }
                if (CrossFilm::active(cfg)) {
                    balance.cross_film_profile_residual = cross_film_state.profile_residual;
                    balance.cross_film_profile_t_min_K = cross_film_state.profile_t_min;
                    balance.cross_film_profile_t_max_K = cross_film_state.profile_t_max;
                }
                Diagnostics::append_csv(
                    std::filesystem::path(cfg.output_dir) / "diagnostics.csv",
                    t, step, balance, elrod_stats,
                    steady_state && (!coupled || coupled_outer) ? &coupling_control.status() : nullptr);
            }

            if (write_motion_csv && !nonlinear_failed) {
                append_motion_csv(fs::path(cfg.output_dir) / "motion.csv", motion_csv_header, t, step,
                                  fields, mesh, cfg, bearing_state, forces,
                                  implicit_motion ? implicit_coupling.evaluations() : 1,
                                  implicit_motion ? implicit_coupling.residual() : 0.0,
                                  implicit_motion ? implicit_coupling.correction() : 0.0);
                motion_csv_header = false;
            }

            // Output: write VTK at the configured save cadence ...
            const bool save_now =
                (t >= output_time || std::abs(t - output_time) < 1e-8 || step == 0 ||
                 (!steady_state && t == cfg.end_t));
            if (save_now) {
                comm.update_ghosts(fields["velocity_theta"]);
                comm.update_ghosts(fields["velocity_z"]);
                IO::write_timestep(t, step, mesh, fields, cfg);
                output_time += cfg.write_interval;
            }

            // ... but log every timestep. SIMPLIFIED is a compact line; DETAILED adds
            // per-step diagnostics. "[saved]" marks the steps written to disk.
            {
                std::ostringstream line;
                line << "Step " << step << " t=" << std::to_string(t);
                if (cfg.output_verbosity == OutputVerbosity::DETAILED) {
                    double t_min = 0.0, t_max = 0.0;
                    global_min_max_field(fields["temperature"], mesh, t_min, t_max);
                    line << " | h_min=" << h_min
                         << " | T=[" << t_min << ", " << t_max << "] K"
                         << " | F=(" << forces.fluid_x << ", " << forces.fluid_y << ", "
                         << forces.fluid_z << ") N"
                         << " | M=" << forces.friction_torque << " Nm";
                    if (cfg.cavitation_model == CavitationModel::JFO) {
                        line << " | outer=" << elrod_stats.outer_iters
                             << " flips=" << elrod_stats.flag_flips;
                    } else if (FBNS::active(cfg)) {
                        line << " | newton=" << elrod_stats.outer_iters;
                    }
                    if (implicit_motion) {
                        line << " | motion_solves=" << implicit_coupling.evaluations()
                             << " R_motion=" << implicit_coupling.residual()
                             << " dx_motion/c=" << implicit_coupling.correction();
                    }
                    if (diagnostics_now) {
                        line << " | r_l=" << balance.liquid_residual;
                        if (cfg.fluid_property_model == FluidPropertyModel::TWO_PHASE) {
                            line << " r_gas=" << balance.gas_residual;
                            line << " gas_volume_excess=" << balance.gas_volume_excess
                                 << " gas_eos_defect=" << balance.gas_eos_defect;
                        }
                    }
                }
                if (save_now) line << "  [saved]";
                Utils::log(line.str(), Utils::Color::GREEN, 1);
            }

            if (nonlinear_failed) break;

            if (steady_state && cfg.single_phase_fbns_state()) {
                try {
                    IO::write_steady_initial_state(fs::path(cfg.output_dir) / "steady_state.dat", fields, mesh, cfg);
                } catch (const std::exception& ex) {
                    Utils::log(ex.what(), Utils::Color::RED, 1);
                    nonlinear_failed = true;
                    break;
                }
            }

            // Store the completed state for the next physical interval.
            fields["pressure"].store_old_time();
            fields["theta"].store_old_time();
            fields["h"].store_old_time();
            fields["rho_liquid_solution"].store_old_time();
            fields["temperature"].store_old_time();
            fields["dissolved_gas"].store_old_time();
            fields["free_gas_mass"].store_old_time();
            if (coupled) coupled_solver->store_old_time(fields);
            previous_forces = forces;
            if (steady_state) ++step;
        }

        // Restart state of a completed transient: the same file format as the steady
        // initial state, read back through steady_initial_state_file. The bearing
        // position and velocity of the last step are the last row of motion.csv.
        if (!steady_state && !nonlinear_failed && cfg.single_phase_fbns_state()) {
            try {
                IO::write_steady_initial_state(fs::path(cfg.output_dir) / "final_state.dat", fields, mesh, cfg);
            } catch (const std::exception& ex) {
                Utils::log(ex.what(), Utils::Color::RED, 1);
                nonlinear_failed = true;
            }
        }

        Utils::log(nonlinear_failed ? "Simulation stopped with an unconverged or inadmissible state."
                                    : "Simulation finished successfully.",
                   nonlinear_failed ? Utils::Color::RED : Utils::Color::GREEN);
    }  // LinearSystem and Fields destroyed before PetscFinalize

    PetscFinalize();
    return nonlinear_failed ? 4 : 0;
}
