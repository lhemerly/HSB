// Development probe: call the retained native TTP implementation, without
// reimplementing ionic equations or changing the production solver.
#include "physics/electrophysiology/src/IonicModelTTP.h"
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>

class Probe : public TTP {
public:
  using TTP::getf;
  using TTP::update_g;
};

static void row(std::ostream& out, double time, const Vector<double>& x,
                const Vector<double>& g) {
  out << time << ',' << x(0) << ',' << x(1) << ',' << x(2) << ',' << x(3);
  for (int j=0;j<6;++j) out << ',' << g(j);
  out << ',' << x(4);
  for (int j=6;j<12;++j) out << ',' << g(j);
  out << ',' << x(5) << ',' << x(6) << '\n';
}

int main(int argc, char** argv) {
  try {
    if (argc<3 || std::filesystem::exists(argv[2])) throw std::runtime_error("new output required");
    Probe model; Vector<double> x(model.nX()), g(model.nG()); model.init(x,g);
    std::ofstream out(argv[2]); out << std::setprecision(17);
    if (std::string(argv[1])=="trace" && argc==5) {
      const double dt=std::stod(argv[3]), duration=std::stod(argv[4]);
      if (!(dt==1 || dt==0.1 || dt==0.01 || dt==0.005 || dt==0.0025) || !std::isfinite(duration) || duration<=0 || duration>500) throw std::runtime_error("bounded timestep/duration required");
      const int steps=std::lround(duration/dt), stride=std::max(1,int(std::lround(0.01/dt)));
      if (std::fabs(steps*dt-duration)>1e-10) throw std::runtime_error("nonintegral duration");
      odeType ode; ode.tIntType=TimeIntegrationType::RK4;
      out << "time_ms,V,Ki,Nai,Cai,xr1,xr2,xs,m,h,j,Cass,d,f,f2,fcass,s,r,Casr,Rprime\n";
      row(out,0,x,g);
      for (int i=0;i<steps;++i) {
        const double stimulus=(i>=std::lround(10/dt) && i<std::lround(11/dt)) ? -52.0 : 0.0;
        model.integ(ode,1,i*dt,dt,stimulus,0.0,x,g);
        for (int j=0;j<x.size();++j) if (!std::isfinite(x(j))) throw std::runtime_error("nonfinite native ionic state");
        for (int j=0;j<g.size();++j) if (!std::isfinite(g(j))) throw std::runtime_error("nonfinite native gate");
        if ((i+1)%stride==0) row(out,(i+1)*dt,x,g);
      }
    } else if (std::string(argv[1])=="rates" && argc==4) {
      std::ifstream in(argv[3]); if (!in) throw std::runtime_error("missing rate inputs");
      unsigned id,count=0; double dt,stimulus;
      while (in>>id>>dt>>stimulus) {
        if (++count>10000 || !(dt>0 && dt<=1) || !std::isfinite(stimulus)) throw std::runtime_error("invalid rate input");
        for (int j=0;j<x.size();++j) if (!(in>>x(j)) || !std::isfinite(x(j))) throw std::runtime_error("invalid state");
        for (int j=0;j<g.size();++j) if (!(in>>g(j)) || !std::isfinite(g(j))) throw std::runtime_error("invalid gate");
        const auto rhs=model.getf(1,x,g,stimulus,0.0); model.update_g(1,dt,x,g);
        out << id; for (int j=0;j<rhs.size();++j) out << ' ' << rhs(j);
        for (int j=0;j<g.size();++j) out << ' ' << g(j); out << '\n';
      }
      if (!in.eof() || count==0) throw std::runtime_error("truncated rate input");
    } else throw std::runtime_error("usage: probe trace NEW.csv DT_MS DURATION_MS | rates NEW.txt INPUT.txt");
    if (!out) throw std::runtime_error("write failed");
    return 0;
  } catch (const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }
}
