// Config-key parsing contract.
//
// Test 1 — The shipped silent drop: `cross_film_model = NONE` (the key the
//   Ferron THD case templates carried through a whole validation campaign) is
//   rejected by name and points at `cross_film_thermal_model`.
// Test 2 — Deliberate legacy branches keep working: value aliases, key aliases,
//   and the warn-and-drop keys for removed models stay warnings, not errors.
// Test 3 — Manifest vs parser: every key in known_config_keys() is accepted.
// Test 4 — Round trip: to_config_text() writes only keys the parser knows.
// Test 5 — Every config file shipped in the tree parses without an unknown key.
//
// Run as: mpirun -n <N> ./test_config_keys

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#include <mpi.h>
#include <petsc.h>

#include "config.hpp"

namespace {

namespace fs = std::filesystem;

void check(bool condition, const std::string& message) {
    if (!condition) {
        int rank = 0;
        MPI_Comm_rank(MPI_COMM_WORLD, &rank);
        if (rank == 0) std::cerr << "FAIL: " << message << "\n";
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
}

bool mentions(const std::vector<std::string>& messages, const std::string& text) {
    return std::any_of(messages.begin(), messages.end(), [&](const std::string& m) {
        return m.find(text) != std::string::npos;
    });
}

// The exact line that shipped in cases/01_ferron_thd/config_template.txt: the
// parser only ever knew `cross_film_thermal_model`, so this was dropped without
// a word on every run and on ~100 generated fb_iter_*/config.txt copies.
void test_shipped_silent_drop_is_now_fatal() {
    SimulationConfig cfg;
    cfg.load_from_text("cross_film_model = NONE\n");

    check(cfg.parse_errors.size() == 1,
          "cross_film_model must produce exactly one parse error");
    check(mentions(cfg.parse_errors, "cross_film_model"),
          "the unknown-key error must name the offending key");
    check(mentions(cfg.parse_errors, "cross_film_thermal_model"),
          "the unknown-key error must suggest the closest known key");

    std::vector<std::string> errors, warnings;
    cfg.validate(errors, warnings);
    check(mentions(errors, "cross_film_model"),
          "validate() must promote the unknown key to a hard error");

    // A close misspelling of a long key still resolves; an unrelated token does
    // not attract a bogus suggestion.
    SimulationConfig typo;
    typo.load_from_text("bush_outer_radius_ = 0.04\ntotally_made_up_key = 3\n");
    check(typo.parse_errors.size() == 2, "both unknown keys must be reported");
    check(mentions(typo.parse_errors, "did you mean 'bush_outer_radius'"),
          "a one-character typo must suggest the intended key");
    check(!mentions({typo.parse_errors[1]}, "did you mean"),
          "an unrelated key must not be given a spurious suggestion");
}

void test_legacy_branches_still_parse() {
    SimulationConfig cfg;
    cfg.load_from_text(
        "viscosity_model = CONSTANT\n"              // alias of liquid_viscosity_model
        "oil_gas_solution_model = HENRY\n"          // alias of solubility_model
        "gas_mixture_viscosity_model = DUKLER\n"    // alias of mixture_viscosity_model
        "cavitation_model = ELROD_ADAMS\n"          // value alias of JFO
        "pressure_time_method = CRANK_NICOLSON\n"   // removed: warn and drop
        "temperature_time_method = RK4\n"           // removed: warn and drop
        "dissolved_gas_bunsen_coeff = 0\n");        // removed: warn and drop

    check(cfg.parse_errors.empty(),
          "deliberate legacy branches must not be reported as unknown keys");
    check(cfg.parse_warnings.size() == 3,
          "the three warn-and-drop keys must still warn");
    check(cfg.cavitation_model == CavitationModel::JFO,
          "ELROD_ADAMS must still map to JFO");
    check(cfg.liquid_viscosity_model == LiquidViscosityModel::CONSTANT,
          "the viscosity_model alias must still apply");
}

void test_manifest_matches_parser() {
    for (const std::string& key : SimulationConfig::known_config_keys()) {
        SimulationConfig cfg;
        if (key == "inlet_species")
            cfg.load_from_text("inlet_groove = 90 10 2e5\ninlet_species = 0 .001 0\n");
        else if (key == "asperity_contact_model" || key == "flow_factor_model")
            cfg.load_from_text(key + " = NONE\n");  // enumerations reject unknown values
        else if (key == "load_model") cfg.load_from_text(key + " = TABLE\n");
        else if (key == "motion_coupling") cfg.load_from_text(key + " = IMPLICIT\n");
        else if (key == "load_table_abscissa") cfg.load_from_text(key + " = PHASE_DEG\n");
        else if (key == "load_table_format") cfg.load_from_text(key + " = POLAR\n");
        else cfg.load_from_text(key + (key == "dissolved_gas_species" ? " = AIR\n" : " = 1\n"));
        // "1" is not a valid value of an option key (those reject it by name);
        // what matters here is that no key of the manifest is unknown.
        check(!mentions(cfg.parse_errors, "unrecognized config key"),
              "known_config_keys() lists '" + key + "' but the parser rejects it");
    }
}

void test_written_config_round_trips() {
    SimulationConfig cfg;
    SimulationConfig reloaded;
    reloaded.load_from_text(cfg.to_config_text());
    check(reloaded.parse_errors.empty(),
          "to_config_text() must write only keys the parser accepts: " +
              (reloaded.parse_errors.empty() ? std::string() : reloaded.parse_errors[0]));
}

void test_shipped_configs_parse() {
#ifdef PANCAKE_SOURCE_DIR
    const fs::path root(PANCAKE_SOURCE_DIR);
    int checked = 0;
    const auto check_file = [&](const fs::path& path) {
        if (path.extension() != ".txt") return;
        if (path.filename().string().find("config") == std::string::npos) return;
        std::ifstream file(path);
        if (!file.is_open()) return;
        std::string text((std::istreambuf_iterator<char>(file)),
                         std::istreambuf_iterator<char>());
        // *_template.txt files carry Python "{placeholder}" values the drivers
        // substitute. Replace them with a parseable number so the key names are
        // still policed -- the templates are exactly where the dropped
        // `cross_film_model` line lived.
        // Option keys reject "1" by value, so a placeholder line only polices
        // its key name: its value errors ("key: ...") are not counted.
        std::vector<std::string> placeholder_keys;
        for (size_t open = text.find('{'); open != std::string::npos;
             open = text.find('{', open)) {
            const size_t close = text.find('}', open);
            if (close == std::string::npos) break;
            const size_t line_start = text.rfind('\n', open) + 1;
            const size_t equals = text.find('=', line_start);
            if (equals != std::string::npos && equals < open) {
                std::string key = text.substr(line_start, equals - line_start);
                key.erase(key.find_last_not_of(" \t") + 1);
                placeholder_keys.push_back(key + ": ");
            }
            text.replace(open, close - open + 1, "1");
        }
        SimulationConfig cfg;
        cfg.load_from_text(text);
        std::vector<std::string> real_errors;
        for (const std::string& error : cfg.parse_errors) {
            const bool placeholder_value = std::any_of(placeholder_keys.begin(), placeholder_keys.end(),
                [&](const std::string& prefix) { return error.rfind(prefix, 0) == 0; });
            if (!placeholder_value) real_errors.push_back(error);
        }
        check(real_errors.empty(),
              path.string() + ": " + (real_errors.empty() ? std::string() : real_errors[0]));
        ++checked;
    };
    // Shipped starting points at the root, then every validation-case config.
    for (const auto& entry : fs::directory_iterator(root)) {
        if (entry.is_regular_file()) check_file(entry.path());
    }
    if (fs::exists(root / "cases")) {
        for (const auto& entry : fs::recursive_directory_iterator(root / "cases")) {
            if (entry.is_regular_file()) check_file(entry.path());
        }
    }
    check(checked > 0, "no shipped config files were found to check");

    // config.txt is the new user's starting point: it must not merely parse, it
    // must be a case the solver agrees to run. This is what pins the shipped
    // cavitation default against the FBNS scope rules in validate().
    SimulationConfig shipped;
    shipped.load_from_file(root / "config.txt");
    std::vector<std::string> errors, warnings;
    shipped.validate(errors, warnings);
    check(errors.empty(), "config.txt must pass validate(): " +
                              (errors.empty() ? std::string() : errors[0]));
#endif
}

void test_reservoir_states() {
    SimulationConfig cfg;
    cfg.load_from_text("bc_z_south_thermal = CONSTANT\nbc_z_north_thermal = CONSTANT\n"
        "bc_z_south_temperature = 310\nbc_z_north_temperature = 350\n"
        "bc_z_south_dissolved_gas = 0.01\nbc_z_north_dissolved_gas = 0.02\n"
        "bc_z_south_free_gas_mass_fraction = 0.001\nbc_z_north_free_gas_mass_fraction = 0.002\n"
        "gas_absorption_rate = 0\n");
    cfg.p_cav = 100;
    cfg.bc_z_south_val = cfg.bc_z_north_val = 1e5;
    cfg.dissolved_gas_max = 0.5;
    SimulationConfig copy;
    copy.load_from_text(cfg.to_config_text());
    check(copy.axial_inflow_temperature(true) == 310 && copy.axial_inflow_temperature(false) == 350,
          "distinct end temperatures must survive serialization");
    check(copy.axial_inflow_dissolved_gas(true) == 0.01 && copy.axial_inflow_dissolved_gas(false) == 0.02,
          "distinct end concentrations must survive serialization");
    check(copy.bc_z_south_free_gas_mass_fraction == 0.001 && copy.bc_z_north_free_gas_mass_fraction == 0.002,
          "entrained gas states must survive serialization");
    check(copy.effective_gas_absorption_rate() == 0, "zero absorption must survive serialization");
    std::vector<std::string> errors, warnings;
    cfg.validate(errors, warnings);
    check(errors.empty(), "valid end states must pass validation");
    cfg.bc_z_south_free_gas_mass_fraction = 1;
    cfg.validate(errors, warnings);
    check(mentions(errors, "bc_z_south_free_gas_mass_fraction"), "pure-gas inflow needs another transport closure");
    cfg.bc_z_south_free_gas_mass_fraction = 0;
    cfg.bc_z_south_thermal = ThermalInflowMode::ZERO_GRADIENT;
    cfg.validate(errors, warnings);
    check(mentions(errors, "bc_z_south_temperature"), "an explicit reservoir temperature must not be ignored");
    cfg.bc_z_south_thermal = ThermalInflowMode::CONSTANT;
    cfg.cavitation_threshold = CavitationThreshold::LOCAL_PSAT;
    cfg.fluid_property_model = FluidPropertyModel::SINGLE_PHASE;
    cfg.solubility_model = SolubilityModel::HENRY;
    cfg.dissolved_gas_henry_coeff = 1e-8;
    cfg.dissolved_gas_initial = 0.01;
    cfg.validate(errors, warnings);
    check(mentions(errors, "bc_z_south_val") && mentions(errors, "bc_z_north_val"),
          "a charge bubble point must not silently raise either reservoir pressure");
}

void test_coupled_nonlinear_tolerance() {
    SimulationConfig cfg;
    check(cfg.coupled_nonlinear_tolerance == 1e-10, "Preserve the native default tolerance");
    cfg.load_from_text("coupled_nonlinear_tolerance = 1e-8\n");
    SimulationConfig copy;
    copy.load_from_text(cfg.to_config_text());
    check(copy.coupled_nonlinear_tolerance == 1e-8, "Inner tolerance must survive serialization");
    cfg.cavitation_model = CavitationModel::COUPLED;
    for (double invalid : {0., -1., 1., std::numeric_limits<double>::infinity()}) {
        cfg.coupled_nonlinear_tolerance = invalid;
        std::vector<std::string> errors, warnings;
        cfg.validate(errors, warnings);
        check(mentions(errors, "coupled_nonlinear_tolerance"), "Reject invalid inner tolerance");
    }
}

// Every key that holds a value must be written by to_config_text(); a GUI save
// that drops one silently resets it to the default. Aliases, warn-and-drop keys,
// deprecated keys and the repeated inlet lines are not value keys.
void test_writer_covers_every_value_key() {
    static const std::vector<std::string> not_value_keys = {
        "oil_gas_solution_model", "viscosity_model", "gas_mixture_viscosity_model",
        "pressure_time_method", "temperature_time_method", "dissolved_gas_bunsen_coeff",
        "bc_z_south_theta", "bc_z_north_theta",
        "inlet_circular", "inlet_groove", "inlet_species"};
    const std::string text = SimulationConfig{}.to_config_text();
    for (const std::string& key : SimulationConfig::known_config_keys()) {
        if (std::find(not_value_keys.begin(), not_value_keys.end(), key) != not_value_keys.end())
            continue;
        const bool written = text.rfind(key + " =", 0) == 0 ||
                             text.find("\n" + key + " =") != std::string::npos;
        check(written, "to_config_text() does not write '" + key + "'");
    }
}

// Non-default values of the keys the writer used to drop survive write and parse.
void test_steady_coupling_keys_round_trip() {
    SimulationConfig cfg;
    cfg.load_from_text(
        "coupling_max_iters = 4000\n"
        "coupling_tolerance = 1e-4\n"
        "coupling_relaxation = 0.7\n"
        "coupling_relaxation_mode = ADAPTIVE\n"
        "coupling_relaxation_min = 0.2\n"
        "coupling_relaxation_backoff = 0.4\n"
        "coupling_relaxation_growth = 1.3\n"
        "coupling_keep_best_iterate = false\n"
        "log_coupling_history = true\n"
        "steady_gas_model = EQUILIBRIUM\n"
        "allow_frozen_gas_steady = true\n"
        "cavitated_film_model = STRIATED\n"
        "consistent_boundary_flux = true\n"
        "void_coupling_relaxation = 0.6\n");
    check(cfg.parse_errors.empty(), "the steady coupling keys must parse");
    SimulationConfig copy;
    copy.load_from_text(cfg.to_config_text());
    check(copy.coupling_max_iters == 4000 && copy.coupling_tolerance == 1e-4 &&
              copy.coupling_relaxation == 0.7 &&
              copy.coupling_relaxation_mode == CouplingRelaxationMode::ADAPTIVE &&
              copy.coupling_relaxation_min == 0.2 && copy.coupling_relaxation_backoff == 0.4 &&
              copy.coupling_relaxation_growth == 1.3 && !copy.coupling_keep_best_iterate &&
              copy.log_coupling_history,
          "steady outer-coupling settings must survive serialization");
    check(copy.steady_gas_model == SteadyGasModel::EQUILIBRIUM && copy.allow_frozen_gas_steady,
          "steady gas settings must survive serialization");
    check(copy.cavitated_film_model == CavitatedFilmModel::STRIATED &&
              copy.consistent_boundary_flux && copy.void_coupling_relaxation == 0.6,
          "cavitated-film and boundary-flux settings must survive serialization");
}

// STEADY_EQUILIBRIUM accepts FBNS with dissolved gas where the steady loop is
// defined (SINGLE_PHASE plateau, TWO_PHASE equilibrium flash), and still
// rejects the frozen TWO_PHASE gas and void coupling.
void test_fbns_equilibrium_with_dissolved_gas() {
    const auto errors_of = [](const std::string& extra) {
        SimulationConfig cfg;
        cfg.load_from_text(
            "R = 0.0105\nc = 3e-05\nL = 0.02\ne = 2.7e-05\nattitude_angle_deg = 280\n"
            "omega = 816.8\nmu = 0.005\nrho = 900\np_cav = 500\n"
            "bc_z_south_val = 2.45e6\nbc_z_north_val = 2.45e6\n"
            "solution_mode = STEADY_STATE\ncavitation_model = FBNS\n"
            "motion_model = STEADY_EQUILIBRIUM\nexternal_load_y = 3450\n"
            "dissolved_gas_species = PROPANE\ndissolved_gas_initial = 0.2\n"
            "solubility_model = HENRY\ndissolved_gas_henry_coeff = 8e-8\n" + extra);
        std::vector<std::string> errors, warnings;
        cfg.validate(errors, warnings);
        return errors;
    };
    const auto rejects_equilibrium = [](const std::vector<std::string>& errors) {
        return mentions(errors, "STEADY_EQUILIBRIUM requires steady");
    };
    check(!rejects_equilibrium(errors_of(
              "fluid_property_model = SINGLE_PHASE\ncavitation_threshold = LOCAL_PSAT\n")),
          "SINGLE_PHASE FBNS with a dissolved-gas plateau must allow STEADY_EQUILIBRIUM");
    check(!rejects_equilibrium(errors_of(
              "fluid_property_model = TWO_PHASE\nsteady_gas_model = EQUILIBRIUM\n"
              "cavitation_threshold = LOCAL_PSAT\n")),
          "TWO_PHASE FBNS with the equilibrium flash must allow STEADY_EQUILIBRIUM");
    check(rejects_equilibrium(errors_of(
              "fluid_property_model = TWO_PHASE\nsteady_gas_model = FROZEN\n"
              "allow_frozen_gas_steady = true\n")),
          "TWO_PHASE FBNS with frozen gas must still reject STEADY_EQUILIBRIUM");
}

}  // namespace

// LGE acceptance check, December 2026: misspelled option values and numbers
// with units were accepted silently (STEADY_EQUILIBRUM ran as STATIC, R = 20mm
// as 20 m). Every such value is now a parse error that names its key.
void test_misspelled_values_are_errors() {
    struct Case { const char* line; const char* key; const char* hint; };
    const Case cases[] = {
        {"motion_model = STEADY_EQUILIBRUM\n", "motion_model", "STEADY_EQUILIBRIUM"},
        {"temperature_model = ENERGY_EQAUTION\n", "temperature_model", "ENERGY_EQUATION"},
        {"cavitation_model = FBSN\n", "cavitation_model", "FBNS"},
        {"cavitation_threshold = LOCAL_PSTA\n", "cavitation_threshold", "LOCAL_PSAT"},
        {"solution_mode = STEADY_SATE\n", "solution_mode", "STEADY_STATE"},
        {"density_model = LINEAR_TEMP\n", "density_model", "LINEAR_TEMPERATURE"},
        {"liquid_viscosity_model = KINEMATIC_TABEL\n", "liquid_viscosity_model", "KINEMATIC_TABLE"},
        {"cavitated_film_model = HOMOGENEOUS\n", "cavitated_film_model", "FULL_FILM"},
        {"output_write_flat = ture\n", "output_write_flat", "true"},
        {"solution_table_clamp = yes\n", "solution_table_clamp", "true"},
        {"load_table_applies_to = CRANK\n", "load_table_applies_to", "SHAFT"},
        {"R = 20mm\n", "R", "without units"},
        {"R = 0.02x\n", "R", "not a number"},
        {"L = 0,025\n", "L", "not a number"},
        {"c = \n", "", ""},  // an empty value keeps the default (unchanged behaviour)
        {"n_theta_global = 360.5\n", "n_theta_global", "whole number"},
    };
    for (const Case& c : cases) {
        SimulationConfig cfg;
        cfg.load_from_text(c.line);
        if (std::string(c.key).empty()) {
            check(cfg.parse_errors.empty(), std::string("no error expected for: ") + c.line);
            continue;
        }
        check(cfg.parse_errors.size() == 1, std::string("one parse error expected for: ") + c.line);
        check(mentions(cfg.parse_errors, std::string(c.key) + ": "),
              std::string("the error must name the key: ") + c.line);
        check(mentions(cfg.parse_errors, c.hint),
              std::string("the error must list the allowed values or say why: ") + c.line);
        std::vector<std::string> errors, warnings;
        cfg.validate(errors, warnings);
        check(!errors.empty(), std::string("validate() must fail for: ") + c.line);
    }

    // Accepted spellings: canonical names, documented aliases, lower case for
    // the normalised keys, booleans in every documented form.
    SimulationConfig ok;
    ok.load_from_text("motion_model = steady_equilibrium\ntemperature_model = ENERGY\n"
                      "solution_mode = STEADY\nmixture_viscosity_model = KRIEGER_DOUGHERTY\n"
                      "output_write_flat = TRUE\nsolution_table_clamp = 0\nR = 2e-2\nL = .02 \n"
                      "n_theta_global = 360\nload_table_applies_to = shaft\n");
    check(ok.parse_errors.empty(), "documented spellings must still parse");
    check(ok.motion_model == MotionModel::STEADY_EQUILIBRIUM, "lower-case option values are normalised");
    check(ok.temperature_model == TemperatureModel::ENERGY_EQUATION, "ENERGY stays an alias");
    check(ok.load_table_applies_to == LoadTableAppliesTo::SHAFT, "load_table_applies_to = SHAFT");
    check(ok.R == 0.02 && ok.L == 0.02, "plain numbers parse");

    SimulationConfig defaults;
    check(defaults.load_table_applies_to == LoadTableAppliesTo::BEARING,
          "a load table describes the bearing unless the case says otherwise");
    SimulationConfig round;
    round.load_from_text(ok.to_config_text());
    check(round.parse_errors.empty() && round.load_table_applies_to == LoadTableAppliesTo::SHAFT,
          "load_table_applies_to must survive to_config_text()");
}

int main(int argc, char** argv) {
    PetscInitialize(&argc, &argv, nullptr, nullptr);
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    if (rank == 0) std::cout << "Running test_config_keys...\n";

    test_shipped_silent_drop_is_now_fatal();
    test_legacy_branches_still_parse();
    test_manifest_matches_parser();
    test_written_config_round_trips();
    test_shipped_configs_parse();
    test_reservoir_states();
    test_coupled_nonlinear_tolerance();
    test_writer_covers_every_value_key();
    test_steady_coupling_keys_round_trip();
    test_fbns_equilibrium_with_dissolved_gas();
    test_misspelled_values_are_errors();

    if (rank == 0) std::cout << "PASS: test_config_keys\n";
    PetscFinalize();
    return 0;
}
