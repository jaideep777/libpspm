#include <iostream>
#include <cmath>
#include <environment_base.h>
#include <individual_base.h>
using namespace std;

class SeaEnv;

const int DIM = 1, CAT = 2;

// Seasonal process windows, as phase within the year: phase = t - floor(t) in [0,1)
const double maturation_window_start = 0.00, maturation_window_end = 0.25;
const double spawning_window_start   = 0.25, spawning_window_end   = 0.50;
const double mortality_window_start  = 0.50, mortality_window_end  = 0.75;
const double growth_window_start     = 0.75, growth_window_end     = 1.00;

// Windows are resolved exactly only if a whole number of steps fits in each (all windows are 1/4 year long)
constexpr double steps_per_window = 0.25/(_FISHERY_DT_);
constexpr long n_steps_per_window = long(steps_per_window + 0.5);
static_assert(n_steps_per_window >= 1 && 
              steps_per_window - n_steps_per_window < 1e-9 && n_steps_per_window - steps_per_window < 1e-9,
              "_FISHERY_DT_ must divide the seasonal window length (1/4 year) exactly");

// Is the step starting at t inside the window [start, end)? 
// Rates are evaluated at the start of each step, so with half-open windows every step falls in exactly one window. 
// t accumulates rounding errors, so step starts are matched to window edges with a tolerance (a small fraction of dt).
inline bool in_window(double t, double start, double end){
	const double tol = 1e-3*(_FISHERY_DT_);
	double phase = t - floor(t + tol);  // in [-tol, 1-tol)
	return (phase >= start - tol) && (phase < end - tol);
}


struct FishParams {
	// biology
	double theta = 8.10e-6; // kg/cm 
	double zeta  = 3.01; 
	
	double amax = 30;

	std::vector<double> ma = {0,  0.0000,  0.0000,  0.0002,  0.0029,  0.0565,  0.3240,  0.6361,  0.8451,  0.9473,  0.9838,  0.9944,  0.9964,  1.0000,  1.0000,  1.0000, 1.0000,  1.0000,  
		                          1.0000,  1.0000,  1.0000,  1.0000,  1.0000,  1.0000,  1.0000,  1.0000,  1.0000,  1.0000,  1.0000,  1.0000,  1.0000};   // maturation probability with age
	std::vector<double> mai = {0, 1.48936, 0.61272, 0.36018, 0.26108, 0.22300, 0.20447, 0.20000, 0.20000, 0.20000, 0.20000, 0.20000, 0.20000, 0.20000, 0.20000, 0.20000, 0.20000, 0.20000,
								  0.20000, 0.20000, 0.20000, 0.20000, 0.20000, 0.20000, 0.20000, 0.20000, 0.20000, 0.20000, 0.20000, 0.20000, 0.20000}; // mortality rate of immature indivuduals
	std::vector<double> mam = {0, 1.48936, 0.61272, 0.36018, 0.26108, 0.22300, 0.20447, 0.20000, 0.20000, 0.20000, 0.20000, 0.20000, 0.20000, 0.20000, 0.20000, 0.20000, 0.20000, 0.20000,
								  0.20000, 0.20000, 0.20000, 0.20000, 0.20000, 0.20000, 0.20000, 0.20000, 0.20000, 0.20000, 0.20000, 0.20000, 0.20000}; // mortality rate of mature indivuduals

	double l8 = 196;
	double kappa = 0.0555;
	double a0 = -0.937;

	double r0 = 21.77072;		// recruitment rate per kg SSB 
	double Bhalf = 365426284;	// Half saturation constant of recruitment

	// fishing
	// NOTE: "q" is the maturity category in this code. Catchability (q in the R code) belongs to the effort model, which is not implemented.
	double h = 0;               // harvest proportion [0,1): fraction of fully selected fish caught per year in the absence of natural mortality
	double sel_LF50 = 61.4806;  // length at 50% selectivity (cm)
	double sel_SF = 0.1222;     // steepness of selectivity (cm-1)

	// debug
	int flag = 0;
};


class Fish{

	public:
	FishParams par;
	
	// state variables
	double age = 1;		// age in years
	double length;  // length in cm

	// physiological variables
	double weight;	// weight in kg

	public:
	void set_age(double _a){
		age = _a;

		// in an explicity age-length model, this will go.
		length = par.l8*(1-exp(-par.kappa*(age-par.a0)));
		set_length(length);	
	}

	void set_length(double s){
		length = s;
		weight = par.theta*pow(length, par.zeta);  // Eq. 2
	}
	
	// Ages are integers outside the growth window, but only up to rounding error (e.g. a-eps after growth), hence lround
	double maturation_rate(){
		int a  = lround(age);
		// return (par.ma[a] == 1)? 1 : (par.ma[a+1]-par.ma[a])/(1 - par.ma[a]);
		return (par.ma[a-1] == 1)? 1e20 : (par.ma[a]-par.ma[a-1])/(1 - par.ma[a-1]);
	}
	
	double naturalMortalityRate(bool isMature){
		int a  = lround(age);
		double rate;
		if (isMature) rate = (a > par.amax)? 1e20 : par.mam[a]; // FIXME: use inf
		else          rate = (a > par.amax)? 1e20 : par.mai[a]; // FIXME: use inf
		
		return rate;
	}

	// Fishing mortality at age (yr-1): F(a) = Fmax * S(L(a)), with Fmax = -log(1-h) and logistic selectivity S
	double fishingMortalityRate(){
		int a = lround(age);
		if (a < 1 || a > par.amax) return 0; // Newborns are not fished: F(0) = 0 must be set explicitly, because S(L(0)) ~ 0.002
		double F_max = -log(1 - par.h);
		return F_max / (1 + exp(-par.sel_SF*(length - par.sel_LF50)));
	}

};



class PSPMFish : public IndividualBase<DIM, CAT>, public Fish{
	public:
	double init_density(void * _env, double bf){
#ifdef _IC_AGE1_ONLY_
	return (fabs(x[0] - 1) < 1e-6)? 5.0e8 : 0;
#else
	return 5.0e8/x[0];
#endif
	}

	// "size" is age in this model
	void set_size(const array<double,DIM>& x){
		Fish::set_age(x[0]);
	}

	// age-growth rate is always 1
	array<double,DIM> growthRate(double t, void * env){
		bool growth_window = in_window(t, growth_window_start, growth_window_end); 
		double growth_rate = (growth_window)? 4 : 0;
		return {growth_rate};
	}

	double mortalityRate(double t, void * env){
		// Age cap applies at all times (no plus group): fish that grow past amax are removed immediately,
		// so they don't survive into the next maturation/spawning windows.
		// lround, because after growth the age can be a+1-eps.
		if (lround(age) > par.amax) return 1e20;

		bool mortality_window = in_window(t, mortality_window_start, mortality_window_end); 
		double mort_rate = (mortality_window)? Fish::naturalMortalityRate(q) + Fish::fishingMortalityRate() : 0;  // Z = M + F

		double dt = _FISHERY_DT_;
		double rate_corrected = (exp(mort_rate*4*dt)-1) / dt;

		return rate_corrected;
	}

	// Catch rate (kg yr-1 per fish alive at the start of the step)
	// In a step of the mortality window, a fraction 1-exp(-Z*4*dt) of the cohort dies, and a fraction F/Z of these deaths is catch. 
	// Applied to the numbers at the start of each step, these add up to the Baranov catch, F/Z*(1-exp(-Z))*N*W, over the window.
	double catchRate(double t){
		if (!in_window(t, mortality_window_start, mortality_window_end)) return 0;
		double F = Fish::fishingMortalityRate();
		if (F <= 0) return 0;
		double Z = Fish::naturalMortalityRate(q) + F;
		double dt = _FISHERY_DT_;
		return F/Z * (1-exp(-Z*4*dt))/dt * weight;
	}

	double birthRate(double t, void * _env);

	// Fractions {immature, mature} of initial cohorts, from the maturity ogive. This is the same as MAT[1,]<-mat in the R model.
	// Newborns start in the category of the prototype fish (q = 0, immature).
	std::vector<double> init_category(double t, void * _env){
		int a = lround(age);
		double mature = (a <= par.amax)? par.ma[a] : 1;
		return {1-mature, mature};
	}

	void set_category(size_t _q){
	}

	std::vector<std::vector<double>> get_transition_matrix(double t, void * _env){
		bool maturation_window = in_window(t, maturation_window_start, maturation_window_end); 
		double p = (maturation_window)? Fish::maturation_rate() : 0; // No scaling up here because this is applied once per year
		p = (p > 1)? 1 : p; // cap at 1
		return {{1-p, p}, {0.0, 1.0}};
		// return {{0.8, 0.2}, {0.0, 1.0}};
	}

};

class SeaEnv : public EnvironmentBase{
	public:
	double ssb = 0, tsb = 0;
	double catch_rate = 0;  // kg yr-1

	void computeEnv(double t, Solver * S, vector<double>::iterator s, vector<double>::iterator dsdt){
		auto lambda_ssb = [S](int i, double t){
			auto f = static_cast<Species<PSPMFish>*>(S->species_vec[0])->getCohort(i);
			PSPMFish * fish = static_cast<PSPMFish*>(&f);
			return fish->q * fish->weight;
		};
		ssb = S->state_integral(lambda_ssb, t, 0);

		auto lambda_tsb = [S](int i, double t){
			auto f = static_cast<Species<PSPMFish>*>(S->species_vec[0])->getCohort(i);
			PSPMFish * fish = static_cast<PSPMFish*>(&f);
			return fish->weight;
		};
		tsb = S->state_integral(lambda_tsb, t, 0);

		auto lambda_catch = [S](int i, double t){
			auto f = static_cast<Species<PSPMFish>*>(S->species_vec[0])->getCohort(i);
			return static_cast<PSPMFish*>(&f)->catchRate(t);
		};
		catch_rate = S->state_integral(lambda_catch, t, 0);

		// Cumulative catch C (kg) is system variable 0, if the driver has added it: S.addSystemVariables({0}). Yield of year k is C(k+1)-C(k).
		// The solver steps it with the mean of the rates at the start and end of the step. The catch rate is zero before and (because windows are  
		// half-open) at the end of the mortality window, so over the window this is the sum of (rate at step start)*dt, as catchRate() needs. 
		if (S->n_statevars_system > 0) dsdt[0] = catch_rate;
	}

};


double PSPMFish::birthRate(double t, void * _env){
	bool spawning_window = in_window(t, spawning_window_start, spawning_window_end); 
	auto env = static_cast<SeaEnv*>(_env);
	double birth_rate_annualized = q*par.r0*weight / (1 + env->ssb/par.Bhalf);
	return (spawning_window)? birth_rate_annualized*4 : 0;
	// return 0;
}
