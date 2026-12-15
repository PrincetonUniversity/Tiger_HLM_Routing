#include "period_max.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <utility>

#include "I_O/output_series.hpp"
#include "utils/time.hpp"

PeriodMax::PeriodMax(const std::string& start_date, const std::string& calendar,
                     int period_days, const std::string& anchor,
                     std::vector<size_t> links, std::vector<int> link_ids,
                     const std::string& path, const std::string& suffix)
    : calendar_(calendar), path_(path), suffix_(suffix),
      links_(std::move(links)), link_ids_(std::move(link_ids)),
      max_(links_.size(), 0.0f),
      run_start_(calendarMinutes(start_date, calendar)),
      period_(period_days * 1440LL)
{
    if (!anchor.empty()) {
        // Shift the anchor by whole periods to the last boundary at or before the run start
        const long long offset = (calendarMinutes(anchor, calendar) - run_start_) % period_;
        origin_ = offset > 0 ? offset - period_ : offset;
    }
}

void PeriodMax::addChunk(const std::vector<float>& results, size_t n_steps,
                         long long chunk_start, double dt, bool last_chunk)
{
    size_t step = 0;
    while (step < n_steps) {
        const long long now = chunk_start + static_cast<long long>(step * dt);
        if (!open_) {
            open_ = true;
            nominal_start_ = origin_ + (now - origin_) / period_ * period_;
            covered_start_ = now;
            std::fill(max_.begin(), max_.end(), 0.0f);
        }

        const long long period_end = nominal_start_ + period_;
        const size_t steps_to_end =
            static_cast<size_t>(std::ceil((period_end - chunk_start) / dt));
        const size_t end = std::min(n_steps, steps_to_end);

        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < links_.size(); ++i) {
            const float* q = results.data() + links_[i] * n_steps;
            float link_max = max_[i];
            for (size_t t = step; t < end; ++t) {
                if (q[t] > link_max) link_max = q[t];
            }
            max_[i] = link_max;
        }

        covered_end_ = chunk_start + static_cast<long long>(end * dt);
        step = end;
        if (end == steps_to_end) {
            write();
            open_ = false;
        }
    }

    if (last_chunk && open_) {
        write();
        open_ = false;
    }
}

void PeriodMax::write() const
{
    if (links_.empty()) return;

    auto label = [this](long long minutes) {
        return formatCalendarMinutes(run_start_ + minutes, calendar_);
    };
    const long long nominal_end = nominal_start_ + period_;
    const bool complete = covered_start_ == nominal_start_ && covered_end_ >= nominal_end;

    const std::vector<std::pair<std::string, std::string>> attributes = {
        {"period_days", std::to_string(period_ / 1440)},
        {"period_start", label(nominal_start_)},
        {"period_end", label(nominal_end)},
        {"covered_start", label(covered_start_)},
        {"covered_end", label(covered_end_)},
        {"complete", complete ? "true" : "false"},
        {"comment", "Maximum over covered_start <= time < covered_end. complete is false when "
                    "the run starts or ends inside the period."},
    };

    const std::string filename = path_ + "_" + label(covered_start_) + suffix_ + ".nc";
    std::cout << "  Writing " << (complete ? "" : "partial ") << period_ / 1440 << "-day maximum: "
              << filename << std::endl;
    write_snapshot_netcdf(filename, max_.data(), link_ids_.data(),
                          static_cast<int>(links_.size()), 0, attributes);
}
