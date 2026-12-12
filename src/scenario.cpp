#include "scenario.hpp"

#include <cmath>
#include <fstream>
#include <sstream>
#include <stdexcept>

namespace column {

namespace {

std::vector<std::string> split(const std::string& line) {
    std::vector<std::string> out;
    std::string field;
    std::istringstream in(line);
    while (std::getline(in, field, ',')) out.push_back(field);
    if (!line.empty() && line.back() == ',') out.push_back("");
    return out;
}

double number(const std::string& s, const std::string& where) {
    std::size_t used = 0;
    double v = 0.0;
    try {
        v = std::stod(s, &used);
    } catch (const std::exception&) {
        throw std::runtime_error("bad number '" + s + "' in " + where);
    }
    if (used != s.size() || !std::isfinite(v))
        throw std::runtime_error("bad number '" + s + "' in " + where);
    return v;
}

int integer(const std::string& s, const std::string& where) {
    const double v = number(s, where);
    if (v != std::floor(v)) throw std::runtime_error("non-integer in " + where);
    return static_cast<int>(v);
}

}  // namespace

Scenario load_scenario(const std::string& path, const std::string& name) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot open " + path);
    std::string line;
    if (!std::getline(in, line) || line != "case,kind,particle,t0,t1,x,y,value,lo,hi")
        throw std::runtime_error("unexpected scenarios.csv header");

    Scenario s;
    s.name = name;
    std::size_t lineno = 1;
    while (std::getline(in, line)) {
        ++lineno;
        if (line.empty()) continue;
        const auto f = split(line);
        if (f.size() != 10)
            throw std::runtime_error("row " + std::to_string(lineno) +
                                     ": expected 10 fields");
        if (f[0] != name) continue;
        const std::string where = "row " + std::to_string(lineno);
        const std::string& kind = f[1];
        const int particle = integer(f[2], where);
        if (kind == "feed") {
            Scenario::Feed feed;
            feed.particle = particle;
            feed.t = number(f[3], where);
            feed.x = number(f[5], where);
            feed.y = number(f[6], where);
            feed.concentration = number(f[7], where);
            s.feeds.push_back(feed);
        } else if (kind == "sample") {
            Scenario::Sample sample;
            sample.t0 = number(f[3], where);
            sample.t1 = number(f[4], where);
            sample.x = number(f[5], where);
            sample.y = number(f[6], where);
            sample.flow = number(f[7], where);
            s.samples.push_back(sample);
        } else if (kind == "optical" || kind == "repeat_optical") {
            Scenario::Optical o;
            o.t = number(f[3], where);
            o.x = number(f[5], where);
            o.y = number(f[6], where);
            o.nominal = number(f[7], where);
            o.lo = number(f[8], where);
            o.hi = number(f[9], where);
            o.repeat = (kind == "repeat_optical");
            if (o.lo > o.hi) throw std::runtime_error(where + ": lo > hi");
            s.opticals.push_back(o);
        } else if (kind == "resuspend") {
            Scenario::Resuspend r;
            r.t0 = number(f[3], where);
            r.t1 = number(f[4], where);
            r.x = number(f[5], where);
            r.y = number(f[6], where);
            r.nominal_rate = number(f[7], where);
            r.lo_rate = number(f[8], where);
            r.hi_rate = number(f[9], where);
            if (r.lo_rate > r.hi_rate)
                throw std::runtime_error(where + ": rate lo > hi");
            s.resuspends.push_back(r);
        } else {
            throw std::runtime_error(where + ": unknown kind " + kind);
        }
    }
    return s;
}

std::vector<std::string> scenario_names(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot open " + path);
    std::string line;
    if (!std::getline(in, line)) throw std::runtime_error("empty " + path);
    std::vector<std::string> names;
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        const auto comma = line.find(',');
        const std::string name = line.substr(0, comma);
        bool seen = false;
        for (const auto& n : names) seen = seen || (n == name);
        if (!seen) names.push_back(name);
    }
    return names;
}

}  // namespace column
