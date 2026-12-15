#pragma once

#include <string>
#include <vector>
#include <map>


/**
 * @brief Configuration structure for the model.
 * This structure holds all the necessary parameters
 * and settings required to run the model simulation.
 */
struct ModelConfig {
    
    // Time period
    std::string start_date;
    std::string calendar;

    // Solver
    int rk4_level; // Level of RK4 solver, 1 for level 0, 2 for level 1
    double dt;
    double rtol;
    double atol;
    std::string traversal; // "counter" for dependency-driven path (default), "level" for level-synchronous path
       
    // Parameters
    std::string parameters_file;

    // Initial conditions
    int initial_conditions_flag;
    float initial_value; // constant value for initial conditions
    std::string initial_conditions_filename;
    std::string initial_conditions_varname;
    std::string initial_conditions_id_varname;

    // Boundary conditions
    int boundary_conditions_flag;
    int boundary_conditions_resolution; // resolution in minutes
    std::string boundary_conditions_filename;
    std::string boundary_conditions_varname;
    std::string boundary_conditions_id_varname;

    // Reservoirs
    int reservoir_routing_flag; // 0 for no reservoir routing, 1 for reservoir routing
    std::string reservoir_file; // file containing reservoir data if reservoir routing is used

    // Runoff
    int runoff_resolution; // resolution in minutes (user input)
    size_t chunk_size; // size of each time chunk in hours (user input)
    std::string runoff_path; // path to runoff data files
    std::string runoff_varname; // variable name for runoff data
    std::string runoff_id_varname; // ID variable name for runoff data

    // Output
    int output_flag;
    int min_level;
    int output_resolution;
    std::string link_list_filename;
    std::string series_filepath; 
    std::string snapshot_filepath; 
    int max_output; // 0 for no max output, 1 for max output
    int max_output_level; // lowest level written to max_output; default 0, every link
    std::string max_output_filepath;
    int max_period_days; // days per maximum; 0 (default) writes one maximum per chunk
    std::string max_period_anchor; // date on which a period starts; empty for start_date

    // Distribution across MPI ranks.
    // Empty is behaviour before partitioning: a single rank owning every link
    std::string mpi_partition_file; // built by tools/partition.py
    // Send slots per peer, i.e. chunks a rank may run ahead of the rank below it.
    // -1 (default) picks ceil(depth/2) from the rank graph; 0 is blocking.
    int mpi_lookahead_chunks;

    // Read the next chunk's runoff while the current one is being solved. 0 to disable.
    // The reader runs on its own thread and netCDF here is NOT thread safe
    // (`Threadsafety: no`), so nothing else may touch netCDF while it runs.
    int prefetch_runoff;

    // Profiling (all optional, defaults reproduce the previous behaviour exactly)
    int profile_level_timing; // 0 for no per-level timing, 1 to write the per-level CSV
    std::string profile_filepath; // path for the per-level CSV, only for flag 1
    std::string omp_schedule; // "static", "dynamic" or "guided" for the link loop
    int omp_chunk; // chunk size for the schedule above, 0 for the OpenMP default
    bool snapshot_per_year = false; // write one snapshot at end of year instead of every chunk

};

/**
 * @brief YAML parser for configuration files.
 * This class provides methods to parse a YAML configuration file
 * and retrieve configuration parameters in a structured way.   
 */
// Simple YAML parser class
class SimpleYamlParser {
public:
    // Public interface
    void parseFile(const std::string& filename);
    
    // Getter methods
    std::string getString(const std::string& key, const std::string& defaultValue = "");
    int getInt(const std::string& key, int defaultValue = 0);
    double getDouble(const std::string& key, double defaultValue = 0.0);
    bool getBool(const std::string& key, bool defaultValue = false);

private:
    // Member variables
    std::map<std::string, std::string> keyValueMap;
    std::map<std::string, std::vector<std::map<std::string, std::string>>> arrayMap;
    std::map<std::string, std::vector<std::string>> simpleArrayMap;
    
    // Private helper methods
    void parseLines(const std::vector<std::string>& lines);
    std::string getSectionKey(const std::vector<std::string>& path);
    
    // Static utility functions
    static std::string trim(const std::string& str);
    static std::string removeQuotes(const std::string& str);
    static bool isInlineArray(const std::string& str);
    static std::vector<std::string> parseInlineArray(const std::string& str);
    static int getIndentLevel(const std::string& line);
    static bool isArrayItem(const std::string& line);
    static bool isComment(const std::string& line);
};

/**
 * @brief Configuration loader class.
 * This class provides a method to load the model configuration
 * from a YAML file and return a ModelConfig object.
 */
class ConfigLoader {
public:
    static ModelConfig loadConfig(const std::string& filename);
};