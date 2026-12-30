// Tests of discrete state transitions in the EBT solvers. Returns 1 if any check fails.
#include <vector>
#include <iostream>
#include <cmath>
#include <sstream>
#include <functional>
#include "solver.h"
#include "individual_base.h"
using namespace std;

struct TestEnv : public EnvironmentBase{
	double time = -1;
	void computeEnv(double t, Solver * S, vector<double>::iterator s, vector<double>::iterator dsdt){ time = t; }
};

// Model settings
int boundary_category = 0; // category of the prototype individual, in which newborns start
double growth = 0, births = 0, p01 = 0.6, p10 = 0;
function<vector<double>(double, double, double)> fractions; // starting fractions as a function of (x, env time, precompute time). All start in 0 if empty
double max_size_seen, env_time_seen, precompute_time_seen;

template <size_t CAT>
struct Ind : public IndividualBase<1,CAT>{
	double t_pre = -1;
	size_t my_cat = 99;
	void set_size(const array<double,1>& x){}
	double init_density(void * env, double bf){ return 1; }
	void preCompute(double t, void * env){ t_pre = t; }
	array<double,1> growthRate(double t, void * env){ return {growth}; }
	double mortalityRate(double t, void * env){ return 0; }
	double birthRate(double t, void * env){ return births; }
	vector<double> init_category(double t, void * env){
		if (!fractions) return IndividualBase<1,CAT>::init_category(t, env); // default
		return fractions(this->x[0], static_cast<TestEnv*>(env)->time, t_pre);
	}
	void set_category(size_t q){ my_cat = q; }
	vector<vector<double>> get_transition_matrix(double t, void * env){
		max_size_seen = max(max_size_seen, this->x[0]);
		env_time_seen = static_cast<TestEnv*>(env)->time;
		precompute_time_seen = t_pre;
		return {{1-p01, p01}, {p10, 1-p10}};
	}
};
using Model = Ind<2>;

int n_failed = 0;
void check(string name, bool ok){
	cerr << (ok? "ok:     " : "FAILED: ") << name << "\n";
	if (!ok) ++n_failed;
}
void check_near(string name, double value, double expected, double tol = 1e-10){
	check(name + ": " + to_string(value) + " (expected " + to_string(expected) + ")", fabs(value-expected) < tol);
}
template <class F>
void check_throws(string name, F f){
	bool thrown = false;
	try{ f(); } catch(runtime_error &e){ thrown = true; }
	check(name, thrown);
}

Model prototype(){
	Model m;
	m.q = boundary_category;
	return m;
}

struct Sim{
	Species<Model> spp;
	TestEnv E;
	Solver S;
	Sim(vector<double> dts, double delay, double insertion_dt = 1e20, double t0 = 0, PSPM_SolverType type = SOLVER_IEBT) : spp(prototype()), S(type){
		max_size_seen = -1;
		S.control.ode_ifmu_stepsize = 0.05;
		S.control.cohort_insertion_dt = insertion_dt;
		S.control.ebt_state_transition_dts = dts;
		S.control.ebt_state_transition_delay = delay;
		S.setEnvironment(&E);
		S.addSpecies({4}, {0}, {10}, {false}, &spp, 0, -1);
		S.initialize(t0);
	}
	// total density in category q (any category if q < 0), of internal cohorts with x > xmin
	double total(int q, double xmin = -1){
		double u = 0;
		for (int i=0; i<spp.xsize()-1; ++i) if ((q < 0 || spp.getC(i) == q) && spp.getX(i)[0] > xmin) u += spp.getU(i);
		return u;
	}
	double fraction0(){ return total(0)/total(-1); }
};

double max_diff(const vector<vector<double>> &A, const vector<vector<double>> &B){
	double d = 0;
	for (int i=0; i<A.size(); ++i) for (int j=0; j<A.size(); ++j) d = max(d, fabs(A[i][j]-B[i][j]));
	return d;
}

int main(){
	using Mat = vector<vector<double>>;

	// --- P^dt ---
	map<string, Mat> matrices = {
		{"irreversible",   {{0.4,0.6},{0,1}}},
		{"certain",        {{0,1},{0,1}}},
		{"almost certain", {{1e-12,1-1e-12},{0,1}}},
		{"reversible",     {{0.9,0.1},{0.3,0.7}}},
		{"identity",       {{1,0},{0,1}}},
		{"3 categories",   {{0.7,0.2,0.1},{0.1,0.8,0.1},{0.05,0.15,0.8}}},
		{"all to last",    {{0,0,1},{0,0,1},{0,0,1}}},
		{"equal eigenvalues", {{0.5,0.3,0.2},{0,0.5,0.5},{0,0,1}}}
	};
	for (auto& m : matrices){
		for (int n : {2, 4, 10}){
			auto R = transition_matrix_power(m.second, 1.0/n);
			check_near("P^(1/" + to_string(n) + ")^" + to_string(n) + " = P, " + m.first, max_diff(transition_matrix_power(R, n), m.second), 0);
		}
	}
	check_near("P^0.25, two categories", transition_matrix_power(matrices["irreversible"], 0.25)[0][1], 1-pow(0.4, 0.25));
	check_near("P^2.5, two categories",  transition_matrix_power(matrices["irreversible"], 2.5)[0][1], 1-pow(0.4, 2.5));
	check("P^1 = P exactly", transition_matrix_power(matrices["3 categories"], 1+1e-13) == matrices["3 categories"]);
	check_near("P^0 = I", max_diff(transition_matrix_power(matrices["3 categories"], 0), {{1,0,0},{0,1,0},{0,0,1}}), 0);
	check_throws("throws: negative eigenvalue", []{ transition_matrix_power({{0.4,0.6},{0.7,0.3}}, 0.5); });
	check_throws("throws: no fractional power", []{ transition_matrix_power({{0,1,0},{0,0,1},{0,0,1}}, 0.5); });
	check_throws("throws: one stage per year",  []{ transition_matrix_power({{0.5,0.5,0},{0,0.5,0.5},{0,0,1}}, 0.5); });
	check_near("same matrix, whole interval", transition_matrix_power({{0.5,0.5,0},{0,0.5,0.5},{0,0,1}}, 2)[0][2], 0.25);

	// --- results do not depend on the interval ---
	for (auto type : {SOLVER_IEBT, SOLVER_EBT}){
		for (double dt : {0.25, 0.5, 1.0, 2.0, 4.0}){
			Sim s({dt}, dt, 1e20, 0, type);
			s.S.step_to(4);
			check_near("fraction in category 0 after 4 years, interval " + to_string(dt), s.fraction0(), pow(0.4, 4));
			check_near("total density", s.total(-1), 10);
		}
	}

	// --- first interval is the delay, counted from t0 ---
	for (double delay : {0.0, 0.25, 1.0, 1.75}){
		Sim s({1}, delay);
		s.S.step_to(delay+0.1);
		check_near("after first transition, delay " + to_string(delay), s.fraction0(), pow(0.4, delay));
	}
	{
		Sim s({0.25, 0.75}, 0.5); // transitions at 0.5, 0.75, 1.5, 1.75, ...
		s.S.step_to(0.6);
		check_near("unequal intervals, first transition",  s.fraction0(), pow(0.4, 0.5));
		s.S.step_to(1.6);
		check_near("unequal intervals, third transition",  s.fraction0(), pow(0.4, 1.5));
	}
	for (auto type : {SOLVER_IEBT, SOLVER_EBT}){
		for (double t0 : {-10.0, -0.5, 0.0, 10.0}){
			Sim s({1}, 0.25, 0.25, t0, type);
			s.S.step_to(t0+0.5);
			check_near("first transition, t0 = " + to_string(t0), s.total(0, 1)/s.total(-1, 1), pow(0.4, 0.25));
			s.S.step_to(t0+1.5);
			check_near("second transition, t0 = " + to_string(t0), s.total(0, 1)/s.total(-1, 1), pow(0.4, 1.25));
		}
	}

	// --- initialize() is required, and restored runs do not need it ---
	for (auto type : {SOLVER_FMU, SOLVER_IFMU, SOLVER_CM, SOLVER_ICM, SOLVER_ABM, SOLVER_EBT, SOLVER_IEBT}){
		Species<Ind<1>> spp; TestEnv E; Solver S(type);
		S.setEnvironment(&E);
		S.addSpecies({4}, {0}, {10}, {false}, &spp, 0, -1);
		check_throws("throws: step_to() without initialize(), solver " + to_string(type), [&]{ S.step_to(1); });
		stringstream ss;
		check_throws("throws: save() without initialize()", [&]{ S.save(ss); });
		bool ok = true;
		try{ S.initialize(); S.step_to(0.1); } catch(...){ ok = false; }
		check("runs after initialize()", ok);
	}
	for (auto type : {SOLVER_IEBT, SOLVER_EBT}){
		births = 0.1; growth = 1;
		Sim a({1}, 0.75, 0.5, 0, type), b({1}, 0.75, 0.5, 0, type);
		a.S.step_to(2); b.S.step_to(2);

		// restoring must not reset the schedule
		stringstream ss;
		ss.precision(17);
		b.S.save(ss);
		Species<Model> spp; TestEnv E; Solver S(type);
		S.control = b.S.control;
		S.setEnvironment(&E);
		S.restore(ss, {&spp});
		a.S.step_to(4); S.step_to(4);
		double d = (a.S.state.size() == S.state.size())? 0 : 1e20;
		for (int i=0; i<a.S.state.size() && d < 1; ++i) d = max(d, fabs(a.S.state[i]-S.state[i]));
		check_near("restored run continues with the saved schedule", d, 0, 1e-5);
		births = 0; growth = 0;
	}

	// --- starting categories ---
	{
		Sim s({1}, 1);
		check_near("by default, all start in category 0", s.fraction0(), 1);
		fractions = [](double, double, double) -> vector<double>{ return {0,1}; };
		births = 1;
		Sim s1({1e20}, 1e20, 1);
		check_near("all initial cohorts start in category 1", s1.total(1), 10);
		s1.S.step_to(1);
		check("newborns start in category 0, whatever the category of their parents", s1.total(0) > 9);
		check_near("initial cohorts stay in category 1", s1.total(1), 10);
		bool ok = true;
		for (int i=0; i<s1.spp.xsize(); ++i) if (s1.spp.getC(i) == 1) ok = ok && s1.spp.getCohort(i).my_cat == 1;
		check("the model's set_category is called", ok);
		births = 0;
		fractions = nullptr;
		boundary_category = 1;
		Sim s2({1}, 1);
		check_near("by default, all start in the category of the prototype", s2.total(1), 10);
		boundary_category = 0;
	}
	for (auto type : {SOLVER_IEBT, SOLVER_EBT}){
		fractions = [](double x, double tenv, double tpre) -> vector<double>{ if (x < 2.5) return {1,0}; if (x > 7.5) return {0,1}; return {0.3,0.7}; };
		Sim s({1}, 1, 1e20, 0, type); // initial cohorts at 1.25, 3.75, 6.25, 8.75, each with density 2.5
		check_near("fractions of initial cohorts, category 0", s.total(0), 2.5*(1+0.3+0.3));
		check_near("fractions of initial cohorts, category 1", s.total(1), 2.5*(1+0.7+0.7));
		check_near("largest cohort is only in category 1", s.total(0, 7.5), 0);
		s.S.initialize(0);
		check_near("initialize() does not apply the transition matrix", s.total(0), 2.5*1.6);
		s.S.step_to(1);
		check_near("first transition", s.total(0), 2.5*1.6*0.4);
	}
	for (auto type : {SOLVER_IEBT, SOLVER_EBT}){
		births = 0.1; growth = 1;
		fractions = [](double, double, double) -> vector<double>{ return {0.25,0.75}; };
		for (int qb : {0, 1}){
			boundary_category = qb;
			Sim s({1e20}, 1e20, 1, 0, type);
			s.S.step_to(1); // 10 individuals with 0.1 births each, for 1 year
			int n = 0; double u = 0;
			bool ok = true;
			for (int i=0; i<s.spp.xsize()-1; ++i) if (s.spp.getX(i)[0] < 1.01){ ++n; u += s.spp.getU(i); ok = ok && s.spp.getC(i) == qb; }
			check("newborns form a single cohort", n == 1 && u > 0.9);
			check("newborns start in the category of the prototype, " + to_string(qb), ok);
			check("new boundary cohort is empty, last, and in the same category", s.spp.getU(s.spp.xsize()-1) == 0 && s.spp.getC(s.spp.xsize()-1) == qb);
			check_near("initial cohorts are split by init_category", s.total(0, 1.01)/s.total(-1, 1.01), 0.25);
		}
		boundary_category = 0; births = 0; growth = 0;
	}
	for (vector<double> f : vector<vector<double>>{{1}, {0.5,0.6}, {-0.5,1.5}, {NAN,1}}){
		fractions = [f](double, double, double){ return f; };
		check_throws("throws: invalid fractions", []{ Sim s({1}, 1); });
	}
	fractions = nullptr;

	// --- boundary cohort is skipped, and newborns are exposed since birth ---
	for (auto type : {SOLVER_IEBT, SOLVER_EBT}){
		births = 0.1; growth = 1;
		Sim s({1}, 0.5, 1, 0, type);
		s.S.step_to(0.75);
		check("size passed to model is a real size", max_size_seen < 9.3);
		check("boundary cohort stays last, in the newborn category", s.spp.getC(s.spp.xsize()-1) == 0);
		births = 0; growth = 0;
	}
	{
		births = 0.1;
		Sim s({1}, 1, 0.25); // newborn cohorts inserted at 0.25, 0.5, 0.75, 1 were opened at 0, 0.25, 0.5, 0.75
		s.S.step_to(1);
		for (int k=0; k<4; ++k){
			double u0 = 0, u = 0;
			// the first 4 internal cohorts are the initial ones, followed by the newborn cohorts, and the split ones in the same order
			u0 = s.spp.getU(4+k);
			u  = u0 + s.spp.getU(8+4+k);
			check_near("newborn cohort " + to_string(k) + " exposed since birth", u0/u, pow(0.4, 1-0.25*k));
			check_near("both parts keep the birth time", max(fabs(s.spp.getCohort(4+k).birth_time - 0.25*k), fabs(s.spp.getCohort(8+4+k).birth_time - 0.25*k)), 0);
		}
		births = 0;
	}
	{
		Sim s({1}, 1, 1e20, -3);
		p10 = 0.2; // reversible, so that cohorts are split repeatedly
		s.S.step_to(-0.5);
		bool ok = s.spp.xsize()-1 == 16; // 4 cohorts, split at -2 and -1
		for (int i=0; i<s.spp.xsize()-1; ++i) ok = ok && s.spp.getCohort(i).birth_time == -3;
		check("birth time is kept through repeated transitions", ok);
		p10 = 0;
	}

	// --- environment and precomputed variables are up to date ---
	{
		Sim s({1}, 1);
		s.S.step_to(1);
		check_near("env time at transition", env_time_seen, 1);
		check_near("precompute time at transition", precompute_time_seen, 1);
	}

	// --- other solvers ---
	for (auto type : {SOLVER_FMU, SOLVER_IFMU, SOLVER_CM, SOLVER_ICM, SOLVER_ABM}){
		check_throws("throws: solver " + to_string(type) + " with categories", [type]{ Sim s({1}, 1, 1e20, 0, type); });
		Species<Ind<1>> spp; TestEnv E; Solver S(type);
		S.setEnvironment(&E);
		bool ok = true;
		try{ S.addSpecies({4}, {0}, {10}, {false}, &spp, 0, -1); } catch(...){ ok = false; }
		check("one category is still accepted", ok);
	}

	cerr << n_failed << " checks failed\n";
	return (n_failed > 0)? 1 : 0;
}
