// Experimental single-vessel RCR transactional worker; not a security sandbox.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <dlfcn.h>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <sys/resource.h>
#include <unistd.h>
#include <vector>

template <typename T> T symbol(void* lib,const char* name) {
    void* p=dlsym(lib,name);if(!p)throw std::runtime_error("missing native symbol");
    return reinterpret_cast<T>(p);
}
void limit(int kind,rlim_t n,rlim_t hard) {
    rlimit v{n,hard};if(setrlimit(kind,&v)!=0)throw std::runtime_error("resource limit");
}
struct State {std::vector<double> vector;double memory[2];double time,flow,pressure;};

int main(int argc,char** argv) {
 try {
    if(argc!=3 && argc!=4)throw std::runtime_error("arguments");
    double window=0.002;
    if(argc==4) {
        char* end=nullptr;window=std::strtod(argv[3],&end);
        if(end==argv[3]||*end!='\0'||(window!=0.002&&window!=0.001&&window!=0.0005))
            throw std::runtime_error("window size");
    }
    limit(RLIMIT_CPU,60,61);limit(RLIMIT_AS,3ULL<<30,3ULL<<30);
    limit(RLIMIT_FSIZE,16ULL<<20,16ULL<<20);limit(RLIMIT_NOFILE,64,64);limit(RLIMIT_CORE,0,0);
    std::cout.flush();fflush(stdout);int fd=dup(STDOUT_FILENO);
    if(fd<0||dup2(STDERR_FILENO,STDOUT_FILENO)<0)throw std::runtime_error("protocol descriptor");
    FILE* protocol=fdopen(fd,"w");if(!protocol)throw std::runtime_error("protocol stream");
    setvbuf(protocol,nullptr,_IOLBF,0);
    void* lib=dlopen(argv[1],RTLD_NOW|RTLD_LOCAL);if(!lib)throw std::runtime_error("library");
    auto init=symbol<void(*)(const char*,int&,int&,char*)>(lib,"initialize_1d");
    auto setdt=symbol<void(*)(int,double)>(lib,"set_external_step_size_1d");
    auto get=symbol<void(*)(int,double*,int)>(lib,"return_1d_solution");
    auto reset=symbol<void(*)(int,const double*,int)>(lib,"update_1d_solution");
    auto step=symbol<void(*)(int,double,int,char*,double*,double*,double&,char*,int&)>(lib,"run_1d_simulation_step_1d");
    auto gm=symbol<int(*)(int,double*)>(lib,"heart_get_rcr_memory_1d");
    auto sm=symbol<int(*)(int,const double*)>(lib,"heart_set_rcr_memory_1d");
    char neu[]="NEU",trialflag[]="D";int id=-1,size=-1;
    init(argv[2],id,size,neu);if(id<0||size!=102)throw std::runtime_error("fixture size");
    setdt(id,window);
    State committed{std::vector<double>(size),{0.,0.},0.,0.,0.},candidate=committed;
    get(id,committed.vector.data(),size);if(gm(id,committed.memory)!=0)throw std::runtime_error("memory");
    auto valid=[&](const State& s) {
        if(!std::isfinite(s.time)||!std::isfinite(s.flow)||!std::isfinite(s.pressure)||
           !std::isfinite(s.memory[0])||!std::isfinite(s.memory[1]))return false;
        for(int i=0;i<size;i++)if(!std::isfinite(s.vector[i])||(i%2==0&&s.vector[i]<=0.))return false;
        return true;
    };
    if(!valid(committed))throw std::runtime_error("initial state");
    auto restore=[&](const State& s) {
        reset(id,s.vector.data(),size);if(sm(id,s.memory)!=0)throw std::runtime_error("memory restore");
        std::vector<double> v(size);double m[2];get(id,v.data(),size);
        if(gm(id,m)!=0||v!=s.vector||m[0]!=s.memory[0]||m[1]!=s.memory[1])throw std::runtime_error("restore mismatch");
    };
    auto send=[&](const char* kind,const State& s) {
        if(fprintf(protocol,"%s %.17g %.17g %.17g",kind,s.time,s.flow,s.pressure)<0)throw std::runtime_error("protocol write");
        for(double v:s.vector)if(fprintf(protocol," %.17g",v)<0)throw std::runtime_error("protocol write");
        if(fprintf(protocol,"\n")<0||fflush(protocol)!=0)throw std::runtime_error("protocol flush");
    };
    bool pending=false;unsigned committed_windows=0;send("READY",committed);
    char linebuf[130];
    while(std::cin.getline(linebuf,sizeof(linebuf))) {
        std::string line(linebuf);
        if(line.size()>128)throw std::runtime_error("command length");
        std::istringstream in(line);std::string op,extra;in>>op;
        if(op=="TRY") {
            double q;if(!(in>>q)||(in>>extra)||pending||committed_windows>=512||!std::isfinite(q)||std::abs(q)>100.)
                throw std::runtime_error("trial input");
            double params[]={2.,committed.time,committed.time+window,committed.flow,q};
            double pressure=NAN;int status=-999;
            candidate=committed;
            step(id,committed.time,100000,neu,params,candidate.vector.data(),pressure,trialflag,status);
            candidate.time=committed.time+window;candidate.flow=q;candidate.pressure=pressure;
            if(status==0 && gm(id,candidate.memory)==0 && valid(candidate) && std::abs(candidate.vector[1]-q)<=1e-10) {
                restore(committed);pending=true;send("TRIAL",candidate);
            } else {
                restore(committed);if(fprintf(protocol,"FAIL\n")<0||fflush(protocol)!=0)throw std::runtime_error("protocol write");
            }
        } else if(op=="STATE") {
            if(in>>extra)throw std::runtime_error("state input");
            send("STATE",committed);
        } else if(op=="REJECT") {
            if((in>>extra)||!pending)throw std::runtime_error("reject");
            pending=false;
            if(fprintf(protocol,"OK\n")<0||fflush(protocol)!=0)throw std::runtime_error("protocol write");
        } else if(op=="COMMIT") {
            if((in>>extra)||!pending)throw std::runtime_error("commit");
            restore(candidate);committed=candidate;pending=false;++committed_windows;
            if(fprintf(protocol,"OK\n")<0||fflush(protocol)!=0)throw std::runtime_error("protocol write");
        } else throw std::runtime_error("command");
    }
    if(!std::cin.eof())throw std::runtime_error("command length");
    return 0;
 } catch(const std::exception& e) {std::cerr<<"transaction worker: "<<e.what()<<'\n';return 1;}
}
