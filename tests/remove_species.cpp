// Tests of Solver::removeSpecies() in all solvers. Returns 1 if any check fails.
#include <vector>
#include <iostream>
#include <cmath>
#include "solver.h"
#include "individual_base.h"
using namespace std;

struct TestEnv : public EnvironmentBase{
	void computeEnv(double t, Solver * S, vector<double>::iterator s, vector<double>::iterator dsdt){ dsdt[0] = 1; }
};

struct Ind : public IndividualBase<1>{
	double u0 = 1;    // initial density
	double cumul = 0; // accumulator
	Ind(double _u0 = 1) : u0(_u0) {}
	void set_size(const array<double,1>& x){}
	double init_density(void * env, double bf){ return u0*(1 + x[0]); }
	array<double,1> growthRate(double t, void * env){ return {0.1}; }
	double mortalityRate(double t, void * env){ return 0.1; }
	double birthRate(double t, void * env){ return 0.1; }
	void init_accumulators(double t, void * env){ cumul = 0; }
	vector<double>::iterator set_accumulators(vector<double>::iterator &it){ cumul = *it++; return it; }
	vector<double>::iterator get_accumulators(vector<double>::iterator &it){ *it++ = cumul; return it; }
	vector<double>::iterator get_accumulatorRates(vector<double>::iterator &it){ *it++ = u0; return it; }
};

int n_failed = 0;
void check(string name, bool ok){
	cerr << (ok? "ok:     " : "FAILED: ") << name << "\n";
	if (!ok) ++n_failed;
}

// x, u and accumulator of all cohorts
vector<double> contents(Species<Ind> * spp){
	vector<double> v;
	for (int i=0; i<spp->xsize(); ++i){
		v.push_back(spp->getX(i)[0]);
		v.push_back(spp->getU(i));
		v.push_back(spp->getCohort(i).cumul);
	}
	return v;
}

bool same(const vector<double> &a, const vector<double> &b){
	if (a.size() != b.size() || a.empty()) return false;
	for (size_t i=0; i<a.size(); ++i) if (!(fabs(a[i]-b[i]) <= 1e-12*(1+fabs(a[i])))) return false; // CM stores log(u), hence the tolerance
	return true;
}

int main(){
	for (auto type : {SOLVER_FMU, SOLVER_IFMU, SOLVER_CM, SOLVER_ICM, SOLVER_ABM, SOLVER_EBT, SOLVER_IEBT}){
		for (string how : {"remove, then delete", "delete, then remove", "remove a list, then delete"}){
			string name = "solver " + to_string(type) + ", " + how + ": ";
			vector<Species<Ind>*> spp;
			for (double u0 : {1, 2, 3, 4}) spp.push_back(new Species<Ind>(Ind(u0)));

			TestEnv E;
			Solver S(type);
			S.control.ode_ifmu_stepsize = 0.05;
			S.control.abm_n0 = 50;
			S.setEnvironment(&E);
			S.addSystemVariables({5});
			for (size_t k=0; k<spp.size(); ++k) S.addSpecies({4+int(k)}, {0}, {10}, {false}, spp[k], 1, 1); // different numbers of cohorts
			S.initialize();
			S.step_to(0.5);

			vector<double> before1 = contents(spp[1]), before3 = contents(spp[3]);
			double sys = S.state[0];

			// remove the first and third species, so that the others move in the state vector
			if (how == "remove, then delete")      for (int k : {0, 2}){ S.removeSpecies(spp[k]); delete spp[k]; }
			else if (how == "delete, then remove") for (int k : {0, 2}){ delete spp[k]; S.removeSpecies(spp[k]); }
			else {
				S.removeSpecies({spp[0], spp[2]});
				delete spp[0]; delete spp[2];
			}

			check(name + "two species remain", S.n_species() == 2 && S.species_vec[0] == spp[1] && S.species_vec[1] == spp[3]);
			check(name + "system variable is kept", S.state[0] == sys && fabs(sys - 5.5) < 1e-6);
			S.copyStateToCohorts(S.state.begin()); // the state vector must hold the values of the remaining species
			check(name + "remaining species are unchanged", same(contents(spp[1]), before1) && same(contents(spp[3]), before3));

			S.step_to(1);
			bool ok = true;
			for (double v : S.state) ok = ok && isfinite(v);
			for (int k : {1, 3}) ok = ok && fabs(spp[k]->getCohort(0).cumul - spp[k]->getCohort(0).u0*1) < 1e-6; // first cohort has existed since t = 0
			check(name + "run continues", ok);

			// removing a species that is not in the solver does nothing
			vector<double> state = S.state;
			Species<Ind> other;
			S.removeSpecies(&other);
			check(name + "unknown species is ignored", S.n_species() == 2 && S.state == state);

			S.removeSpecies({spp[1], spp[3]});
			check(name + "all species can be removed", S.n_species() == 0 && S.state.size() == 1);
			delete spp[1]; delete spp[3];
		}
	}

	cerr << n_failed << " checks failed\n";
	return (n_failed > 0)? 1 : 0;
}
