#include <vector>
#include <iostream>
#include <fstream>
#include <iomanip>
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
	S.species_vec[0]->set_xb({1e-12}); // newborns enter at age ~0. Any larger offset biases weight-at-age, and hence SSB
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
	fout  << setprecision(15);
	foutp << setprecision(15);
	fout << "t\tssb\ttsb\tR\n";

	const int amax = 30;

	// Time alignment with the discrete R model (simulator.7.R / simulator.8_matprocess_fixed.R):
	// Integer time t here is the start of R year t+1, i.e. it corresponds to R's N[t+1,] and MAT[t+1,]
	// (R row 1 = initial condition = t=0 here). When step_to(t) returns (t >= 1):
	//   - the year's spawning, mortality and growth windows are complete, so ages are integers again
	//     (up to rounding error; recruits are now at age 1),
	//   - new cohorts have been inserted, and the once-a-year maturation transition has been applied at t.
	//     R applies maturation at the end of the year when computing MAT[year+1,], so both are post-maturation.
	// The env (ssb, tsb) is stale after step_to (it was computed at the start of the last ODE step, mid-growth),
	// but updateEnv() below recomputes it at t from the current state. So the ssb/tsb written below are
	// sum(N[t+1,]*W*MAT[t+1,]) and sum(N[t+1,]*W), which equal R's summaries$SSB[t] and summaries$TSB[t]
	// (SSB_e, TSB_e: end of year t). Keep updateEnv() before any use of the env.
	for (double t=0; t <= 100; t=t+1) {
		S.step_to(t);
		S.updateEnv(t, S.state.begin(), S.rates.begin());  // recompute the env at t (see above)
		cout << S.current_time << " " << static_cast<SeaEnv*>(S.env)->ssb/1e9 << " " << S.species_vec[0]->xsize() << "\n";

		// S.print();
		// // cout.flush();
		// cout << "U integral = " << S.state_integral([](int i, double t){return 1;}, t, 0) << "\n";

		// vector<double> breaks = myseq(0,10,201);
		// vector<double> vx = S.getDensitySpecies1D(0, 0, breaks, Spline::QUADRATIC);
		// for (auto x : vx) foutx << x << "\t";
		// foutx << endl;

		// Numbers and maturity by age class (1..30). Ages are integers up to rounding error at integer t, hence lround.
		// The last cohort is the boundary cohort (empty at integer t), so it is skipped.
		vector<double> U_tot(amax+1, 0), U_mat(amax+1, 0);
		auto fish = S.species_vec[0];
		for (int i=0; i<fish->xsize()-1; ++i){
			int a = lround(fish->getX(i)[0]);
			if (a < 1 || a > amax) continue;
			U_tot[a] += fish->getU(i);
			if (fish->getC(i) == 1) U_mat[a] += fish->getU(i);
		}
		for (int a=1; a<=amax; ++a){
			double mat = (U_tot[a] > 0)? U_mat[a]/U_tot[a] : 0;
			foutp << t << "\t" << a << "\t" << "U_tot\t" << U_tot[a] << "\n";
			foutp << t << "\t" << a << "\t" << "mat\t" << mat << "\n";
		}

		// Recruits: age-1 numbers at t, i.e. R's N[t+1,1] = summaries$R[t] (for t >= 1; at t=0 this is the IC)
		double ssb = static_cast<SeaEnv*>(S.env)->ssb, tsb = static_cast<SeaEnv*>(S.env)->tsb;
		fout << t << "\t" << ssb << "\t" << tsb << "\t" << U_tot[1] << "\n";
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

