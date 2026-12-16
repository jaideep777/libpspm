#include <vector>
#include <iostream>
#include <fstream>
#include <cmath>
#include "solver.h"
#include "individual_base.h"
using namespace std;

#define _FISHERY_DT_ (1/12.0)
//#define _IC_AGE1_ONLY_

#include "cod_model.h"

std::vector <double> myseq(double from, double to, int len){
	std::vector<double> x(len);
	for (size_t i=0; i<len; ++i) x[i] = from + i*(to-from)/(len-1);
	return x;
}

int main(){

	Species<PSPMFish> spp;

	SeaEnv E;

	Solver S(SOLVER_IEBT);
	S.control.ode_ifmu_stepsize = _FISHERY_DT_;
	S.control.cohort_insertion_dt = 1;
	S.control.ebt_state_transition_dts = {1};
	S.control.ebt_state_transition_delay = 1;

	S.setEnvironment(&E);
	S.addSpecies({30}, {0.5}, {30.5}, {false}, &spp, 0, -1);
	S.species_vec[0]->set_xb({0.001});
	S.print();

	S.initialize();

	ofstream fout1;
	fout1.open("iebt_fish_u.txt");
	S.species_vec[0]->printCohortVector(fout1);
	fout1.close();

	// for (int i=0; i<50; ++i){
	// 	S.copyCohortsToState();
	// 	S.stepU_iFMU(0, S.state, S.rates, 0.02);
	// 	S.copyStateToCohorts(S.state.begin());
	// 	// S.print();
	// }

	ofstream foutx("iebt_fish_x.txt");

	ofstream fout("iebt_fishmodel_equil.txt");
	ofstream foutp("iebt_fishmodel_communityprops.txt");

	// Time alignment with the discrete R model (simulator.7.R / simulator.8_matprocess_fixed.R):
	// Integer time t here is the start of R year t+1, i.e. it corresponds to R's N[t+1,] and MAT[t+1,]
	// (R row 1 = initial condition = t=0 here). When step_to(t) returns (t >= 1):
	//   - the year's spawning, mortality and growth windows are complete, so ages are integers again
	//     (cohorts born in the simulation sit at age + xb, with xb = 0.001; recruits are now at age 1),
	//   - new cohorts have been inserted, and the once-a-year maturation transition has been applied at t.
	//     R applies maturation at the end of the year when computing MAT[year+1,], so both are post-maturation.
	// The env (ssb, tsb) is stale after step_to (it was computed at the start of the last ODE step, mid-growth),
	// but u0_out(t) below recomputes it at t from the current state. So the ssb/tsb written below are
	// sum(N[t+1,]*W*MAT[t+1,]) and sum(N[t+1,]*W), which equal R's summaries$SSB[t] and summaries$TSB[t]
	// (SSB_e, TSB_e: end of year t). Keep u0_out(t) before any use of the env.
	for (double t=0; t <= 100; t=t+1) {
		S.step_to(t);
		fout << S.current_time << "\t" << S.u0_out(t)[0] << "\t";  // u0_out also recomputes the env at t (see above)
		cout << S.current_time << " " << static_cast<SeaEnv*>(S.env)->ssb/1e9 << " " << S.species_vec[0]->xsize() << "\n";

		// S.print();
		// // cout.flush();
		// cout << "U integral = " << S.state_integral([](int i, double t){return 1;}, t, 0) << "\n";

		// vector<double> breaks = myseq(0,10,201);
		// vector<double> vx = S.getDensitySpecies1D(0, 0, breaks, Spline::QUADRATIC);
		// for (auto x : vx) foutx << x << "\t";
		// foutx << endl;

		// Numbers and maturity by age class, labelled a-1:
		// integrate_wudx_above(.., xlow) sums cohorts with x >= xlow, so above(a) - above(a-0.99999) is MINUS the
		// number of cohorts with x in [a-0.99999, a), hence U_tot is negative (the R script plots -value).
		// That interval holds cohorts born in the simulation at age a-1 (x = a-1+xb, xb = 0.001), so the label is the age.
		// Caveats: only ages 0..28 are written (age 0 is ~empty at integer t); and cohorts from the initial condition
		// sit at exact integer x (or x-eps after growth), so they are dropped or put one class too low. They are
		// all gone by t = 30, so only early-time rows are affected.
		for (double a=1; a<30; a+=1){
			double U_mat = S.integrate_wudx_above([&S](int i, double t){return (S.species_vec[0]->getC(i) == 1)? 1:0;}, 0, {a}, 0)
						- S.integrate_wudx_above([&S](int i, double t){return (S.species_vec[0]->getC(i) == 1)? 1:0;}, 0, {a-0.99999}, 0);
			double U_tot = S.integrate_wudx_above([&S](int i, double t){return 1;}, 0, {a}, 0)
						- S.integrate_wudx_above([&S](int i, double t){return 1;}, 0, {a-0.99999}, 0);
			double mat = (U_mat)/(U_tot+1e-6);
			// cout << "Umat/Utot = " << mat << " at x = " << a << "\n";
			foutp << t << "\t" << a-1 << "\t" << "U_tot\t" << U_tot << "\n";
			foutp << t << "\t" << a-1 << "\t" << "mat\t" << mat << "\n";
		}
		foutp << t << "\t" << "NA" << "\t" << "ssb\t" << static_cast<SeaEnv*>(S.env)->ssb << "\n";
		foutp << t << "\t" << "NA" << "\t" << "tsb\t" << static_cast<SeaEnv*>(S.env)->tsb << "\n";
	}

	fout1.open("iebt_fish_u1.txt");
	S.species_vec[0]->printCohortVector(fout1);
	fout1.close();

	fout.close();
	foutx.close();
	foutp.close();

	// S.print();

	// cout << S.u0_out(S.current_time)[0] << endl; 
	// if (abs(S.u0_out(S.current_time)[0] - 1.30639) < 1e-5) return 0;
	// else return 1;

}

