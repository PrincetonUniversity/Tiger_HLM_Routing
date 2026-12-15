#pragma once

#include <cstddef>
#include <string>
#include <vector>

/**
 * @brief Running maximum of each link over a repeating period, independent of chunk length.
 *
 * Period boundaries sit at anchor + k * period_days for every integer k, so the anchor may
 * fall before, inside or after the simulation. A file is written when a period ends; a
 * period cut short by the start or end of the run is written as a stub that records the
 * span it covers. Taking the maximum of the stubs that share a nominal start gives the
 * maximum of the whole period.
 *
 * All times are minutes from the start of the run.
 */
class PeriodMax {
public:
    /// Disabled: no period is tracked and nothing is written.
    PeriodMax() = default;

    /**
     * @param start_date Start of the run, "YYYY-MM-DD HH:MM:SS".
     * @param calendar "julian" or "no_leap".
     * @param period_days Length of a period in days, at least 1.
     * @param anchor Date on which a period starts; empty for the start of the run.
     * @param links Position in `results` of each link to track.
     * @param link_ids LinkID of each of those links.
     * @param path Output path up to the date, as in output.max_output_filepath.
     * @param suffix Text between the date and ".nc", used for the rank.
     */
    PeriodMax(const std::string& start_date, const std::string& calendar,
              int period_days, const std::string& anchor,
              std::vector<size_t> links, std::vector<int> link_ids,
              const std::string& path, const std::string& suffix);

    bool enabled() const { return period_ > 0; }

    /**
     * @brief Adds one chunk and writes every period that ends in it.
     * @param results Discharge, [link][step].
     * @param n_steps Steps in this chunk.
     * @param chunk_start Time of the chunk's first step.
     * @param dt Minutes per step.
     * @param last_chunk Also write the period still open at the end of this chunk.
     */
    void addChunk(const std::vector<float>& results, size_t n_steps,
                  long long chunk_start, double dt, bool last_chunk);

private:
    void write() const;

    std::string calendar_;
    std::string path_;
    std::string suffix_;
    std::vector<size_t> links_;
    std::vector<int> link_ids_;
    std::vector<float> max_;

    long long run_start_ = 0;  // start of the run on the calendar's own minute count
    long long period_ = 0;     // minutes per period, 0 when disabled
    long long origin_ = 0;     // start of the period containing the start of the run, <= 0

    bool open_ = false;
    long long nominal_start_ = 0;   // start of the open period, whether or not simulated
    long long covered_start_ = 0;   // first time that contributed to it
    long long covered_end_ = 0;     // end of the last step that contributed, exclusive
};
