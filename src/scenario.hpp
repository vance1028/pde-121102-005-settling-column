#pragma once
// Parsing of samples/scenarios.csv.
//
// Columns: case,kind,particle,t0,t1,x,y,value,lo,hi
//
//   feed      particle 1|2   block centred (x,y), width=height=0.12,
//                            value = block concentration
//   sample    particle 1     box centred (x,y), width=height=0.06,
//                            window [t0,t1], value = volume flow Q
//   optical   particle 0     probe at (x,y) at time t0; value is the nominal
//                            reading, [lo,hi] the credible interval after
//                            saturation
//   resuspend particle 1     window [t0,t1], patch centred (x,y) size 0.12,
//                            value = nominal fractional release rate,
//                            [lo,hi] the credible rate interval
//   repeat_optical           same as optical, flagged as the additional
//                            (retest) measurement

#include <string>
#include <vector>

namespace column {

struct Scenario {
    std::string name;

    struct Feed {
        int particle = 1;
        double t = 0.0;
        double x = 0.0, y = 0.0;
        double size = 0.12;
        double concentration = 0.0;
    };
    struct Sample {
        double t0 = 0.0, t1 = 0.0;
        double x = 0.0, y = 0.0;
        double size = 0.06;
        double flow = 0.0;
    };
    struct Optical {
        double t = 0.0;
        double x = 0.0, y = 0.0;
        double nominal = 0.0;
        double lo = 0.0, hi = 1.0;
        bool repeat = false;
    };
    struct Resuspend {
        double t0 = 0.0, t1 = 0.0;
        double x = 0.0, y = 0.0;
        double size = 0.12;
        double nominal_rate = 0.0;
        double lo_rate = 0.0, hi_rate = 0.0;
    };

    std::vector<Feed> feeds;
    std::vector<Sample> samples;
    std::vector<Optical> opticals;
    std::vector<Resuspend> resuspends;
};

// Reads every record whose `case` equals `name`.  Throws on malformed input.
Scenario load_scenario(const std::string& path, const std::string& name);

// Names of all cases present in file order (deduplicated).
std::vector<std::string> scenario_names(const std::string& path);

}  // namespace column
