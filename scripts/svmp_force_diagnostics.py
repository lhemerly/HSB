"""Observation-only source instrumentation for the pinned native solver."""
from pathlib import Path

SOLVE='Code/Source/linear_solver/solve.cpp'
INTEGRATOR='Code/Source/solver/Integrator.cpp'

CAPTURE=r'''
  // HEART diagnostic observation only: retain the assembled RHS before scaling.
  const char* heart_env = std::getenv("HEART_FORCE_DIAGNOSTICS");
  bool heart_measure = heart_env && std::string(heart_env) == "1" &&
      lhs.commu.nTasks == 1 && dof == 3 &&
      prec == PreconditionerType::PREC_FSILS &&
      ls.LS_type == LinearSolverType::LS_TYPE_GMRES;
  for (const auto& face : lhs.face) if (face.coupledFlag) heart_measure = false;
  std::vector<double> heart_rhs;
  if (heart_measure) {
    heart_rhs.resize(dof*nNo);
    for (int a=0; a<nNo; ++a) for (int i=0; i<dof; ++i)
      heart_rhs[dof*a+i] = R(i,a);
  }
'''

SCALED=r'''
  std::vector<double> heart_scaled_rhs;
  if (heart_measure) {
    heart_scaled_rhs.resize(dof*nNo);
    for (int a=0; a<nNo; ++a) for (int i=0; i<dof; ++i)
      heart_scaled_rhs[dof*a+i] = R(i,a);
  }
'''

REPORT=r'''
  if (heart_measure) {
    double free_sq=0.0, fixed_sq=0.0, scaled_sq=0.0, free_inf=0.0;
    double linear_sq=0.0, raw_linear_sq=0.0, diagonal_min=std::numeric_limits<double>::max(), diagonal_max=0.0;
    unsigned free_count=0;
    for (int a=0; a<nNo; ++a) for (int i=0; i<dof; ++i) {
      const double b=heart_rhs[dof*a+i];
      const double sb=heart_scaled_rhs[dof*a+i];
      scaled_sq += sb*sb;
      if (Wc(i,a) == 0.0) { fixed_sq += b*b; continue; }
      ++free_count; free_sq += b*b; free_inf=std::max(free_inf,std::fabs(b));
      const double diagonal=1.0/(Wc(i,a)*Wc(i,a));
      diagonal_min=std::min(diagonal_min,diagonal); diagonal_max=std::max(diagonal_max,diagonal);
      double linear=-sb;
      for (int k=lhs.rowPtr(0,a); k<=lhs.rowPtr(1,a); ++k) {
        const int col=lhs.colPtr(k);
        linear += Val(dof*i+0,k)*R(0,col) + Val(dof*i+1,k)*R(1,col) + Val(dof*i+2,k)*R(2,col);
      }
      linear_sq += linear*linear;
      const double raw_linear=linear/Wc(i,a); raw_linear_sq += raw_linear*raw_linear;
    }
    static unsigned heart_call=0;
    std::ofstream heart_file("heart-force-residual.csv",heart_call == 0 ? std::ios::out : std::ios::app);
    if (heart_call == 0) heart_file << "call,free_rhs_l2,free_rhs_inf,constrained_rhs_l2,preconditioned_rhs_l2,linear_residual_l2,unscaled_linear_residual_l2,diagonal_min,diagonal_max,free_dofs,solver_initial_norm,solver_final_norm\n";
    heart_file << std::setprecision(17) << ++heart_call << ',' << std::sqrt(free_sq) << ',' << free_inf << ','
      << std::sqrt(fixed_sq) << ',' << std::sqrt(scaled_sq) << ',' << std::sqrt(linear_sq) << ','
      << std::sqrt(raw_linear_sq) << ',' << diagonal_min << ',' << diagonal_max << ',' << free_count << ','
      << ls.RI.iNorm << ',' << ls.RI.fNorm << '\n';
  }
'''

CORRECTION=r'''
  const char* heart_env = std::getenv("HEART_FORCE_DIAGNOSTICS");
  if (heart_env && std::string(heart_env) == "1" && com_mod.cm.seq() && eq.sym == "ST") {
    double correction_inf=0.0, displacement_inf=0.0;
    for (int a=0; a<com_mod.R.ncols(); ++a) for (int i=0; i<com_mod.R.nrows(); ++i)
      correction_inf=std::max(correction_inf,std::fabs(com_mod.R(i,a)));
    const auto& heart_displacement=solutions_.current.get_displacement();
    for (int a=0; a<heart_displacement.ncols(); ++a) for (int i=eq.s; i<=eq.e; ++i)
      displacement_inf=std::max(displacement_inf,std::fabs(heart_displacement(i,a)));
    static bool heart_header=false;
    std::ofstream heart_file("heart-corrections.csv",heart_header ? std::ios::app : std::ios::out);
    if (!heart_header) heart_file << "step,iteration,dt,beta,correction_inf,delta_displacement_inf,displacement_inf\n";
    heart_header=true;
    heart_file << std::setprecision(17) << com_mod.cTS << ',' << eq.itr << ',' << com_mod.dt << ',' << eq.beta << ','
      << correction_inf << ',' << correction_inf*eq.beta*com_mod.dt*com_mod.dt << ',' << displacement_inf << '\n';
  }
'''


def replace_once(text,old,new):
    assert text.count(old)==1,old[:100]
    return text.replace(old,new)


def instrument(source):
    changed={}
    p=source/SOLVE;old=p.read_text();text=old
    text=replace_once(text,'#include "precond.h"','#include "precond.h"\n#include <algorithm>\n#include <cmath>\n#include <cstdlib>\n#include <fstream>\n#include <iomanip>\n#include <limits>\n#include <string>\n#include <vector>')
    text=replace_once(text,'  // Apply preconditioner.\n',CAPTURE+'\n  // Apply preconditioner.\n')
    text=replace_once(text,"  // Solve for 'R'.\n",SCALED+"\n  // Solve for 'R'.\n")
    text=replace_once(text,'  // Element-wise multiplication.\n',REPORT+'\n  // Element-wise multiplication.\n')
    p.write_text(text);changed[SOLVE]=(old,text)
    p=source/INTEGRATOR;old=p.read_text();text=old
    text=replace_once(text,'#include <iostream>','#include <iostream>\n#include <cmath>\n#include <cstdlib>\n#include <fstream>\n#include <iomanip>')
    text=replace_once(text,'  ls_ns::ls_solve(com_mod, eq, incL_, res_);','  ls_ns::ls_solve(com_mod, eq, incL_, res_);\n'+CORRECTION)
    p.write_text(text);changed[INTEGRATOR]=(old,text)
    return changed
