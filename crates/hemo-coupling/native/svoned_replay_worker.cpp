// Bounded diagnostic worker for the pinned synthetic svOneDSolver RCR fixture.
#include <cmath>
#include <cstdlib>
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
        if (argc != 3 && argc != 4) throw std::runtime_error("expected library and fixture");
        double dt=0.002;
        if (argc==4) {
            char* end=nullptr;dt=std::strtod(argv[3],&end);
            if(end==argv[3]||*end!='\0'||(dt!=0.002&&dt!=0.001&&dt!=0.0005))
                throw std::runtime_error("invalid window size");
        }
        int count = 0;
        if (!(std::cin >> count) || count < 1 || count > 33) throw std::runtime_error("bad window count");
        std::vector<double> ends(count);
        for (double& end : ends) {
            if (!(std::cin >> end) || !std::isfinite(end) || std::abs(end) > 100.)
                throw std::runtime_error("invalid flow");
        }
        std::string excess;
        if (std::cin >> excess) throw std::runtime_error("extra input");
        void* lib = dlopen(argv[1], RTLD_NOW | RTLD_LOCAL);
        if (!lib) throw std::runtime_error(dlerror());
        auto init = symbol<void (*)(const char*, int&, int&, char*)>(lib, "initialize_1d");
        auto set_dt = symbol<void (*)(int, double)>(lib, "set_external_step_size_1d");
        auto step = symbol<void (*)(int, double, int, char*, double*, double*, double&, char*, int&)>(lib, "run_1d_simulation_step_1d");
        char coupling[] = "NEU", done[] = "L", trial[] = "D";
        int id = -1, size = -1;
        init(argv[2], id, size, coupling);
        if (id < 0 || size != 102) throw std::runtime_error("unexpected fixture system size");
        set_dt(id, dt);
        std::vector<double> out(size);
        double start = 0., time = 0.;
        for (int i = 0; i < count; ++i) {
            double params[] = {2., time, time + dt, start, ends[i]};
            double bc = NAN;
            int status = -999;
            step(id, time, 100000, coupling, params, out.data(), bc,
                 i + 1 == count ? trial : done, status);
            if (status != 0 || !std::isfinite(bc)) throw std::runtime_error("native step failed");
            for (double x : out) if (!std::isfinite(x)) throw std::runtime_error("nonfinite output");
            for (int j = 0; j < size; j += 2) if (out[j] <= 0.) throw std::runtime_error("nonpositive area");
            std::cout << std::setprecision(17) << "SVONED_REPLAY {\"index\":" << i
                      << ",\"time\":" << time + dt << ",\"boundary\":" << bc << ",\"solution\":[";
            for (int j = 0; j < size; ++j) std::cout << (j ? "," : "") << out[j];
            std::cout << "]}" << std::endl;
            time += dt;
            start = ends[i];
        }
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "replay error: " << e.what() << std::endl;
        return 1;
    }
}
