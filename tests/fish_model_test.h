#include <iostream>
#include <cmath>
#include <environment_base.h>
#include <individual_base.h>
using namespace std;



class SeaEnv : public EnvironmentBase{
	public:
	void computeEnv(double t, Solver * S, vector<double>::iterator s, vector<double>::iterator dsdt){
	}

};

const int DIM = 1, CAT = 2;

class Fish : public IndividualBase<DIM, CAT>{
	public:
	double init_density(void * _env, double bf){
		return 1.0/x[0];
	}

	void set_size(const array<double,DIM>& x){
	}

	array<double,DIM> growthRate(double t, void * env){
		return {1};
	}
	double mortalityRate(double t, void * env){
		return 0.5;
	}
	double birthRate(double t, void * env){
		return 0.5;
	}

	std::vector<double> init_category(double t, void * _env){
		return {1, 0};
	}

	void set_category(size_t _q){
	}

	std::vector<std::vector<double>> get_transition_matrix(double t, void * _env){
		return {{0.8, 0.2}, {0.0, 1.0}}; // per unit time; scaled by dt in the solver
	}

};

