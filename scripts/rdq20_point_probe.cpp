#include "model_RDQ20_MF.hpp"
#include <cmath>
#include <fstream>
#include <iomanip>
#include <stdexcept>
#include <vector>
int main(int argc,char** argv) {
  if(argc!=4) return 2;
  model_RDQ20_MF model(argv[1]);
  std::ifstream input(argv[2]);std::ofstream output(argv[3]);
  output<<std::setprecision(17);
  unsigned id;double calcium,sl_in,rate,sl_out,dt;
  while(input>>id>>calcium>>sl_in>>rate>>sl_out>>dt) {
    if(id>=20000 || !(calcium>0 && calcium<10 && sl_in>1 && sl_in<4 && sl_out>1 && sl_out<4 && dt>0 && dt<0.1) || !std::isfinite(rate)) return 3;
    std::vector<double> state(20,0.);state[0]=1.;
    model.solve_time_step(state,calcium,sl_in,rate,dt);
    output<<id<<' '<<model.get_active_tension(state,sl_out)<<'\n';
  }
  return input.eof() && output.good()?0:4;
}
