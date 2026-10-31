// Experimental single-RCR svZeroDSolver worker. One worker owns one instance.
// The upstream C-linkage functions still take C++ standard-library types.
#include <cmath>
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <dlfcn.h>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <sys/resource.h>
#include <unistd.h>
#include <vector>

using Vec=std::vector<double>;
using Names=std::vector<std::string>;
using Init=void(*)(std::string,int&,int&,int&,int&,Names&,Names&);
using SetStep=void(*)(int,double);
using Nodes=void(*)(int,std::string,std::vector<int>&);
using SetParams=void(*)(int,std::string,Vec&);
using SetState=void(*)(int,Vec,Vec);
using GetState=void(*)(int,Vec&);
using Run=void(*)(int,double,Vec&,Vec&,int&);

template<class T> T symbol(void* lib,const char* name) {
  void* p=dlsym(lib,name);if(!p)throw std::runtime_error("symbol");return reinterpret_cast<T>(p);
}

double number(const char* value) {
  char* end=nullptr;double result=std::strtod(value,&end);
  if(end==value||*end!='\0'||!std::isfinite(result))throw std::runtime_error("number");
  return result;
}

void set_limit(int which,rlim_t soft,rlim_t hard) {
  struct rlimit limit{soft,hard};if(setrlimit(which,&limit)!=0)throw std::runtime_error("resource limit");
}

struct TempFile {
  std::string path;
  explicit TempFile(const std::string& data) {
    char name[]="/tmp/heart-svzero-rcr-XXXXXX";int fd=mkstemp(name);
    if(fd<0)throw std::runtime_error("temporary file");
    path=name;
    size_t n=0;while(n<data.size()) { auto written=write(fd,data.data()+n,data.size()-n);
      if(written<=0){close(fd);unlink(path.c_str());throw std::runtime_error("write");}n+=static_cast<size_t>(written); }
    if(close(fd)!=0){unlink(path.c_str());throw std::runtime_error("close");}
  }
  ~TempFile(){if(!path.empty())unlink(path.c_str());}
};

void finite(const Vec& values){for(double v:values)if(!std::isfinite(v))throw std::runtime_error("nonfinite");}

int main(int argc,char** argv) {
 try {
  if(argc!=11)throw std::runtime_error("arguments");
  const double rp=number(argv[2]),rd=number(argv[3]),c=number(argv[4]),pd=number(argv[5]);
  const double initial_pc=number(argv[6]),initial_q=number(argv[7]),initial_dq=number(argv[8]),initial_time=number(argv[9]);
  const double samples_input=number(argv[10]);
  if(rp<=0.||rd<=0.||c<=0.||initial_time<0.||samples_input<2.||samples_input>4096.||std::floor(samples_input)!=samples_input)
    throw std::runtime_error("parameters");
  set_limit(RLIMIT_CPU,90,91);set_limit(RLIMIT_AS,3ULL*1024*1024*1024,3ULL*1024*1024*1024);
  set_limit(RLIMIT_FSIZE,128ULL*1024*1024,128ULL*1024*1024);set_limit(RLIMIT_NOFILE,64,64);set_limit(RLIMIT_CORE,0,0);
  std::ostringstream config;config<<std::setprecision(17)
    <<"{\"simulation_parameters\":{\"coupled_simulation\":true,\"number_of_time_pts\":"<<static_cast<int>(samples_input)
    <<",\"output_all_cycles\":true,\"steady_initial\":false},"
    <<"\"boundary_conditions\":[{\"bc_name\":\"RCR\",\"bc_type\":\"RCR\",\"bc_values\":{\"Rp\":"<<rp
    <<",\"Rd\":"<<rd<<",\"C\":"<<c<<",\"Pd\":"<<pd<<"}}],"
    <<"\"external_solver_coupling_blocks\":[{\"name\":\"RCR_coupling\",\"type\":\"FLOW\",\"location\":\"inlet\","
    <<"\"connected_block\":\"RCR\",\"periodic\":false,\"values\":{\"t\":[0,1],\"Q\":[0,0]}}],"
    <<"\"junctions\":[],\"vessels\":[]}";
  TempFile input(config.str());
  void* lib=dlopen(argv[1],RTLD_NOW|RTLD_LOCAL);if(!lib)throw std::runtime_error("library");
  auto initialize=symbol<Init>(lib,"initialize");auto set_step=symbol<SetStep>(lib,"set_external_step_size");
  auto nodes=symbol<Nodes>(lib,"get_block_node_IDs");auto set_params=symbol<SetParams>(lib,"update_block_params");
  auto set_state=symbol<SetState>(lib,"update_state");auto get_y=symbol<GetState>(lib,"return_y");
  auto get_dot=symbol<GetState>(lib,"return_ydot");auto run=symbol<Run>(lib,"run_simulation");
  int id=-1,pts=0,cycles=0,outputs=0;Names blocks,names;initialize(input.path,id,pts,cycles,outputs,blocks,names);
  if(unlink(input.path.c_str())!=0)throw std::runtime_error("temporary file cleanup");
  input.path.clear();
  if(names.size()!=3||outputs!=static_cast<int>(samples_input))throw std::runtime_error("model shape");
  std::vector<int> ids;nodes(id,"RCR",ids);if(ids.size()!=4||ids[0]!=1||ids[3]!=0)throw std::runtime_error("ports");
  const int fi=ids[1],pi=ids[2];int ci=-1;
  for(size_t i=0;i<names.size();++i)if(names[i]=="pressure_c:RCR")ci=static_cast<int>(i);
  if(fi<0||pi<0||fi>=3||pi>=3||ci<0||fi==pi||fi==ci||pi==ci)throw std::runtime_error("mapping");
  double pc_dot=(initial_q-(initial_pc-pd)/rd)/c;
  Vec committed(3),committed_dot(3);committed[fi]=initial_q;committed[pi]=initial_pc+rp*initial_q;committed[ci]=initial_pc;
  committed_dot[fi]=initial_dq;committed_dot[pi]=pc_dot+rp*initial_dq;committed_dot[ci]=pc_dot;
  finite(committed);finite(committed_dot);set_state(id,committed,committed_dot);
  double time=initial_time;bool pending=false;double candidate_time=0.;Vec candidate(3),candidate_dot(3);
  std::cout<<std::setprecision(17)<<"READY "<<time<<' '<<committed[fi]<<' '<<committed[pi]<<' '<<committed[ci]<<std::endl;
  std::string line;
  while(std::getline(std::cin,line)) {
    if(line.size()>512)throw std::runtime_error("line size");
    std::istringstream command(line);std::string op,extra;command>>op;
    if(op=="TRY" || op=="TRY3") {
      double dt=0.,mid_q=0.,end_q=0.;
      if(!(command>>dt))throw std::runtime_error("trial input");
      if(op=="TRY3" && !(command>>mid_q))throw std::runtime_error("midpoint input");
      if(!(command>>end_q)||(command>>extra)||pending||!std::isfinite(dt)||dt<=0.||!std::isfinite(mid_q)||!std::isfinite(end_q)||!std::isfinite(time+dt)||time+dt<=time)
        throw std::runtime_error("trial input");
      Vec params;
      if(op=="TRY3") {
        double midpoint=time+dt/2.;
        if(outputs%2!=1||midpoint<=time||midpoint>=time+dt)throw std::runtime_error("midpoint grid");
        params={3.,time,midpoint,time+dt,committed[fi],mid_q,end_q};
      } else params={2.,time,time+dt,committed[fi],end_q};
      set_state(id,committed,committed_dot);set_step(id,dt);
      set_params(id,"RCR_coupling",params);Vec times(outputs),values(static_cast<size_t>(outputs)*names.size());int error=0;
      run(id,time,times,values,error);if(error)throw std::runtime_error("solve");finite(times);finite(values);
      get_y(id,candidate);get_dot(id,candidate_dot);finite(candidate);finite(candidate_dot);
      const double scale=std::max(1.,std::abs(time+dt));
      if(std::abs(times.front()-time)>1e-12*scale||std::abs(times.back()-(time+dt))>1e-12*scale)
        throw std::runtime_error("time grid");
      for(int i=1;i<outputs;++i) {
        const double expected=time+dt*static_cast<double>(i)/static_cast<double>(outputs-1);
        if(times[i]<=times[i-1]||std::abs(times[i]-expected)>1e-12*scale)throw std::runtime_error("time grid");
      }
      candidate_time=time+dt;pending=true;set_state(id,committed,committed_dot);
      std::cout<<"TRIAL "<<candidate_time<<' '<<candidate[fi]<<' '<<candidate[pi]<<' '<<candidate[ci]<<std::endl;
    } else if(op=="COMMIT") {
      if(!pending||(command>>extra))throw std::runtime_error("commit");
      set_state(id,candidate,candidate_dot);committed=candidate;committed_dot=candidate_dot;time=candidate_time;pending=false;
      std::cout<<"OK"<<std::endl;
    } else if(op=="REJECT") {
      if(!pending||(command>>extra))throw std::runtime_error("reject");
      pending=false;
      std::cout<<"OK"<<std::endl;
    } else throw std::runtime_error("command");
  }
  return 0;
 } catch(const std::exception& e){std::cerr<<"worker: "<<e.what()<<'\n';return 1;}
}
