// Numerical evaluation diagnostic for the Olufsen reference pressure law.
#include <cmath>
#include <iomanip>
#include <iostream>
#include <vector>
int main(){
    const double pi=4.0*std::atan(1.0),r=std::sqrt(1.0/pi);
    const double k=(4.0/3.0)*(1e15*std::exp(-20.0*r)+1e9);
    std::vector<double> areas{0.01,0.1,0.5,0.99,1.0,1.01,2.0,10.0,100.0,
        1.0-1e-12,1.0+1e-12,1.0-1e-10,1.0+1e-10,1.0-1e-8,1.0+1e-8};
    double down=1.0,up=1.0;
    for(int i=0;i<20;++i){down=std::nextafter(down,0.0);up=std::nextafter(up,2.0);areas.push_back(down);areas.push_back(up);}
    std::cout<<std::setprecision(17);
    for(double a:areas){
        const double original=k*(1.0-std::sqrt(1.0/a));
        const double stable=k*(((a-1.0)/a)/(1.0+std::sqrt(1.0/a)));
        std::cout<<"PRESSURE_AREA {\"area\":"<<a<<",\"stiffness\":"<<k<<",\"original\":"<<original<<",\"stable\":"<<stable<<"}"<<std::endl;
    }
}
