// Synthetic native svZeroDSolver state/derivative replay and analytic RCR check.
#include <algorithm>
#include <cmath>
#include <dlfcn.h>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using Vec = std::vector<double>;
using Names = std::vector<std::string>;
using Init = void (*)(std::string, int&, int&, int&, int&, Names&, Names&);
using SetStep = void (*)(int, double);
using Nodes = void (*)(int, std::string, std::vector<int>&);
using SetParams = void (*)(int, std::string, Vec&);
using SetState = void (*)(int, Vec, Vec);
using GetState = void (*)(int, Vec&);
using Run = void (*)(int, double, Vec&, Vec&, int&);

template <typename T> T symbol(void* lib, const char* name) {
  void* value = dlsym(lib, name);
  if (!value) throw std::runtime_error(std::string("missing symbol: ")+name);
  return reinterpret_cast<T>(value);
}

double exact_pressure(double pc, double q0, double q1, double dt) {
  constexpr double rp=121., rd=1212., c=1.5e-4;
  const double tau=rd*c, one_minus_exp=-std::expm1(-dt/tau);
  const double slope=(q1-q0)/dt;
  const double end_pc=pc*(1.-one_minus_exp)+rd*(q0*one_minus_exp+slope*(dt-tau*one_minus_exp));
  return end_pc+rp*q1;
}

double normalized_max(const Vec& a,const Vec& b) {
  if (a.size()!=b.size()) throw std::runtime_error("vector shape");
  double result=0.;
  for (size_t i=0;i<a.size();++i) {
    if (!std::isfinite(a[i]) || !std::isfinite(b[i])) throw std::runtime_error("nonfinite state");
    result=std::max(result,std::abs(a[i]-b[i])/std::max(1.,std::abs(a[i])));
  }
  return result;
}

void emit(const Vec& v) {
  std::cout << '[';
  for (size_t i=0;i<v.size();++i) { if (i) std::cout << ','; std::cout << v[i]; }
  std::cout << ']';
}

struct Trial { Vec times, solutions, y, ydot; };

int main(int argc,char** argv) {
 try {
  if (argc!=3) throw std::runtime_error("usage: probe LIBRARY CASE");
  void* lib=dlopen(argv[1],RTLD_NOW|RTLD_LOCAL);
  if (!lib) throw std::runtime_error(dlerror());
  auto initialize=symbol<Init>(lib,"initialize"); auto set_step=symbol<SetStep>(lib,"set_external_step_size");
  auto nodes=symbol<Nodes>(lib,"get_block_node_IDs"); auto set_params=symbol<SetParams>(lib,"update_block_params");
  auto set_state=symbol<SetState>(lib,"update_state");auto get_y=symbol<GetState>(lib,"return_y");
  auto get_ydot=symbol<GetState>(lib,"return_ydot");auto run=symbol<Run>(lib,"run_simulation");
  int id=-1,points=0,cycles=0,outputs=0;Names blocks,names;
  initialize(argv[2],id,points,cycles,outputs,blocks,names);
  if (names.size()!=3 || outputs!=50) throw std::runtime_error("unexpected upstream model shape");
  std::vector<int> ids;nodes(id,"RCR",ids);
  if (ids.size()!=4 || ids[0]!=1 || ids[3]!=0) throw std::runtime_error("unexpected RCR ports");
  int flow=ids[1],pressure=ids[2];
  auto it=std::find(names.begin(),names.end(),"pressure_c:RCR");
  if (it==names.end()) throw std::runtime_error("missing capacitor state");
  int capacitor=static_cast<int>(it-names.begin());
  if (flow<0 || pressure<0 || flow>=3 || pressure>=3 || flow==pressure || capacitor==flow || capacitor==pressure)
    throw std::runtime_error("invalid RCR variable indices");
  constexpr double dt=.005,t0=1.9899999999999796;
  constexpr double q0=-6.2506662041472836e+01,q1=-6.2599344518688739e+01,q2=-6.2630248751732964e+01;
  Vec initial(3),initial_dot(3);initial[flow]=-6.2506662304695681e+01;initial[pressure]=-3.8067539421845140e+04;
  initial[capacitor]=-3.0504233282976966e+04;initial_dot[flow]=-3.0873806830951793e+01;
  initial_dot[pressure]=-2.5267653962355386e+05;initial_dot[capacitor]=-2.4894080899699836e+05;
  set_step(id,dt);
  auto trial=[&](double time,double a,double b) {
    Vec params={2.,time,time+dt,a,b};set_params(id,"RCR_coupling",params);
    Trial result{Vec(outputs),Vec(outputs*names.size()),Vec(names.size()),Vec(names.size())};int error=0;
    run(id,time,result.times,result.solutions,error);if (error) throw std::runtime_error("external solver error");
    get_y(id,result.y);get_ydot(id,result.ydot);return result;
  };
  set_state(id,initial,initial_dot);const Trial a=trial(t0,q0,q1);
  set_state(id,initial,initial_dot);const Trial b=trial(t0,q0,-50.);
  set_state(id,initial,initial_dot);const Trial replay=trial(t0,q0,q1);
  const double replay_error=std::max({normalized_max(a.times,replay.times),normalized_max(a.solutions,replay.solutions),
                                      normalized_max(a.y,replay.y),normalized_max(a.ydot,replay.ydot)});
  const double response=std::abs(a.y[pressure]-b.y[pressure]);
  const Trial next=trial(t0+dt,q1,q2);
  const double expected1=exact_pressure(initial[capacitor],q0,q1,dt);
  const double expected2=exact_pressure(replay.y[capacitor],q1,q2,dt);
  const double error1=std::abs(a.y[pressure]-expected1)/std::max(1.,std::abs(expected1));
  const double error2=std::abs(next.y[pressure]-expected2)/std::max(1.,std::abs(expected2));
  double time_error=0.;
  for (const auto* trial_ptr:{&a,&b,&replay,&next}) {
    const double start=trial_ptr==&next ? t0+dt : t0;
    for (int i=0;i<outputs;++i) time_error=std::max(time_error,std::abs(trial_ptr->times[i]-(start+dt*i/(outputs-1))));
    normalized_max(trial_ptr->solutions,trial_ptr->solutions);
    normalized_max(trial_ptr->y,trial_ptr->y);normalized_max(trial_ptr->ydot,trial_ptr->ydot);
  }
  const bool ok=std::isfinite(error1)&&std::isfinite(error2)&&time_error<1e-12&&replay_error<1e-12&&response>1.&&error1<1e-5&&error2<1e-5;
  std::cout<<std::setprecision(17)<<"{\"schema\":\"heart-svzerod-native-coupling-probe-v1\","
           <<"\"passed\":"<<(ok?"true":"false")<<",\"flow_index\":"<<flow<<",\"pressure_index\":"<<pressure
           <<",\"capacitor_index\":"<<capacitor<<",\"time_max_absolute_error\":"<<time_error
           <<",\"rollback_max_normalized_error\":"<<replay_error<<",\"changed_input_pressure_difference\":"<<response
           <<",\"first_pressure\":"<<a.y[pressure]<<",\"first_exact_pressure\":"<<expected1<<",\"first_normalized_error\":"<<error1
           <<",\"second_pressure\":"<<next.y[pressure]<<",\"second_exact_pressure\":"<<expected2<<",\"second_normalized_error\":"<<error2
           <<",\"initial_y\":";emit(initial);std::cout<<",\"initial_ydot\":";emit(initial_dot);
  std::cout<<",\"first_y\":";emit(a.y);std::cout<<",\"first_ydot\":";emit(a.ydot);
  std::cout<<",\"changed_y\":";emit(b.y);std::cout<<",\"changed_ydot\":";emit(b.ydot);
  std::cout<<",\"replayed_y\":";emit(replay.y);std::cout<<",\"replayed_ydot\":";emit(replay.ydot);
  std::cout<<",\"second_y\":";emit(next.y);std::cout<<",\"second_ydot\":";emit(next.ydot);
  std::cout<<",\"first_times\":";emit(a.times);std::cout<<",\"first_solutions\":";emit(a.solutions);
  std::cout<<",\"changed_times\":";emit(b.times);std::cout<<",\"changed_solutions\":";emit(b.solutions);
  std::cout<<",\"replayed_times\":";emit(replay.times);std::cout<<",\"replayed_solutions\":";emit(replay.solutions);
  std::cout<<",\"second_times\":";emit(next.times);std::cout<<",\"second_solutions\":";emit(next.solutions);
  std::cout<<"}\n";return ok?0:1;
 } catch (const std::exception& e) { std::cerr<<e.what()<<'\n';return 2; }
}
