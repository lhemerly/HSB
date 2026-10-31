// Research-only probe for a patched, process-global upstream interface.
#include <algorithm>
#include <cmath>
#include <dlfcn.h>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

template <typename T> T symbol(void* lib, const char* name) {
    void* ptr=dlsym(lib,name);
    if (!ptr) throw std::runtime_error(std::string("missing symbol: ")+name);
    return reinterpret_cast<T>(ptr);
}
int main(int argc,char** argv) {
    try {
        if(argc!=4) throw std::runtime_error("expected library, input, mode");
        std::string mode=argv[3];
        if(mode!="trials" && mode!="baseline" && mode!="resistance" && mode!="nonconverge")
            throw std::runtime_error("invalid mode");
        void* lib=dlopen(argv[1],RTLD_NOW|RTLD_LOCAL);
        if(!lib) throw std::runtime_error(dlerror());
        auto init=symbol<void (*)(const char*,int&,int&,char*)>(lib,"initialize_1d");
        auto dt=symbol<void (*)(int,double)>(lib,"set_external_step_size_1d");
        auto get=symbol<void (*)(int,double*,int)>(lib,"return_1d_solution");
        auto reset=symbol<void (*)(int,const double*,int)>(lib,"update_1d_solution");
        auto step=symbol<void (*)(int,double,int,char*,double*,double*,double&,char*,int&)>(lib,"run_1d_simulation_step_1d");
        auto gm=symbol<int (*)(int,double*)>(lib,"heart_get_rcr_memory_1d");
        auto sm=symbol<int (*)(int,const double*)>(lib,"heart_set_rcr_memory_1d");
        char neu[]="NEU",done[]="L",trial[]="D";
        int id=-1,size=-1;init(argv[2],id,size,neu);
        if(id<0||size!=102)throw std::runtime_error("bad initialization");
        dt(id,0.002);std::vector<double> saved(size),restored(size),out(size);
        double mem[2]={0.,0.},check[2]={0.,0.};
        if(mode=="resistance") {
            if(gm(id,mem)!=-1||sm(id,mem)!=-1)throw std::runtime_error("unsupported model accepted");
        } else {
            if(gm(id,mem)!=0||gm(id,nullptr)!=-1||sm(id,nullptr)!=-1||gm(-1,check)!=-1)
                throw std::runtime_error("bad memory API checks");
            double invalid[2]={std::numeric_limits<double>::quiet_NaN(),0.};
            if(sm(id,invalid)!=-1)throw std::runtime_error("nonfinite memory accepted");
        }
        auto advance=[&](double t,double q0,double q1,bool accept) {
            double params[]={2.,t,t+0.002,q0,q1},bc=NAN;int status=-999;
            step(id,t,100000,neu,params,out.data(),bc,accept?done:trial,status);
            if(status==0) {
                if(!std::isfinite(bc))throw std::runtime_error("nonfinite boundary");
                for(double v:out)if(!std::isfinite(v))throw std::runtime_error("nonfinite solution");
            }
            return std::pair<int,double>(status,bc);
        };
        if(mode=="nonconverge") {
            auto result=advance(0.,0.,10.,true);
            std::cout<<"SVONED_NONCONVERGE {\"error_code\":"<<result.first<<"}"<<std::endl;
            if(result.first==0)throw std::runtime_error("nonconvergence reported success");
            return 0;
        }
        double flows[]={10.,20.,10.,0.};double t=0.,q=0.;
        for(int i=0;i<4;i++) {
            double saved_mem[2]={0.,0.};
            if(i>0 && mode=="trials") {
                get(id,saved.data(),size);
                if(gm(id,saved_mem)!=0)throw std::runtime_error("snapshot failed");
                for(double proposal:{flows[i],90.}) {
                    auto result=advance(t,q,proposal,false);
                    if(result.first!=0)throw std::runtime_error("trial failed");
                    double altered[2];if(gm(id,altered)!=0)throw std::runtime_error("memory read failed");
                    reset(id,saved.data(),size);
                    if(sm(id,saved_mem)!=0 || gm(id,check)!=0)throw std::runtime_error("restore failed");
                    get(id,restored.data(),size);
                    if(restored!=saved||check[0]!=saved_mem[0]||check[1]!=saved_mem[1])
                        throw std::runtime_error("checkpoint readback mismatch");
                    std::cout<<std::setprecision(17)<<"SVONED_MEMORY {\"step\":"<<i<<",\"proposal\":"<<proposal
                             <<",\"saved\":["<<saved_mem[0]<<","<<saved_mem[1]<<"],\"trial\":["
                             <<altered[0]<<","<<altered[1]<<"],\"restored\":["<<check[0]<<","<<check[1]<<"]}"<<std::endl;
                }
            }
            auto result=advance(t,q,flows[i],true);
            if(result.first!=0)throw std::runtime_error("accepted step failed");
            std::cout<<std::setprecision(17)<<"SVONED_CHECKPOINT {\"index\":"<<i<<",\"boundary\":"<<result.second<<",\"solution\":[";
            for(int j=0;j<size;j++)std::cout<<(j?",":"")<<out[j];
            std::cout<<"]}"<<std::endl;t+=0.002;q=flows[i];
        }
        return 0;
    } catch(const std::exception& e) {std::cerr<<"checkpoint probe error: "<<e.what()<<std::endl;return 1;}
}
