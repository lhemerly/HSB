// Experimental isolated-process probe; this is not a production FFI wrapper.
#include <algorithm>
#include <cmath>
#include <dlfcn.h>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

template <typename T> T symbol(void* lib, const char* name) {
    void* ptr = dlsym(lib, name);
    if (!ptr) throw std::runtime_error(std::string("missing symbol: ") + name);
    return reinterpret_cast<T>(ptr);
}

int main(int argc, char** argv) {
    try {
        if (argc != 4) throw std::runtime_error("expected library, input and arm");
        std::string arm(argv[3]);
        if (arm != "baseline" && arm != "same" && arm != "perturbed")
            throw std::runtime_error("invalid arm");
        void* lib = dlopen(argv[1], RTLD_NOW | RTLD_LOCAL);
        if (!lib) throw std::runtime_error(dlerror());
        auto init = symbol<void (*)(const char*, int&, int&, char*)>(lib, "initialize_1d");
        auto set_dt = symbol<void (*)(int, double)>(lib, "set_external_step_size_1d");
        auto get = symbol<void (*)(int, double*, int)>(lib, "return_1d_solution");
        auto reset = symbol<void (*)(int, const double*, int)>(lib, "update_1d_solution");
        auto step = symbol<void (*)(int, double, int, char*, double*, double*, double&, char*, int&)>(lib, "run_1d_simulation_step_1d");
        char coupling[] = "NEU";
        int id = -1, size = -1;
        init(argv[2], id, size, coupling);
        if (id < 0 || size <= 0 || size > 10000 || size % 2 != 0) throw std::runtime_error("bad initialization result");
        set_dt(id, 0.002);
        std::vector<double> saved(size), out(size);
        auto advance = [&](double t, double start, double end, bool accepted) {
            double params[] = {2., t, t + 0.002, start, end};
            double bc = NAN;
            int status = -999;
            char done[] = "L", trial[] = "D";
            step(id, t, 100000, coupling, params, out.data(), bc, accepted ? done : trial, status);
            if (status != 0 || !std::isfinite(bc)) throw std::runtime_error("step failed");
            for (double x : out) if (!std::isfinite(x)) throw std::runtime_error("nonfinite solution");
            return bc;
        };
        advance(0., 0., 10., true);
        get(id, saved.data(), size);
        double reset_error = 0.;
        if (arm != "baseline") {
            advance(0.002, 10., arm == "same" ? 20. : 90., false);
            reset(id, saved.data(), size);
            std::vector<double> restored(size);
            get(id, restored.data(), size);
            for (int i = 0; i < size; ++i) {
                if (!std::isfinite(saved[i]) || !std::isfinite(restored[i])) throw std::runtime_error("nonfinite reset");
                reset_error = std::max(reset_error, std::abs(saved[i] - restored[i]));
            }
        }
        double bc = advance(0.002, 10., 20., true);
        std::cout << std::setprecision(17) << "SVONED_PROBE {\"arm\":\"" << arm
                  << "\",\"size\":" << size << ",\"boundary\":" << bc << ",\"reset_error\":" << reset_error << ",\"saved\":[";
        for (int i = 0; i < size; ++i) std::cout << (i ? "," : "") << saved[i];
        std::cout << "],\"solution\":[";
        for (int i = 0; i < size; ++i) std::cout << (i ? "," : "") << out[i];
        std::cout << "]}" << std::endl;
        // Process exit cleans up the upstream process-global solver state.
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "probe error: " << e.what() << std::endl;
        return 1;
    }
}
