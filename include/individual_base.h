#ifndef  PSPM_PSPM_INDIVIDUAL_BASE_H_
#define  PSPM_PSPM_INDIVIDUAL_BASE_H_

#include <iostream>
#include <vector>
#include <array>
#include <string>

#include "io_utils.h"

template<size_t dim = 1, size_t cat = 1>
class IndividualBase{
	public:

	// Since we cant force users to manage x, these variables are managed by Cohort.
	// But it is defined here becuase it is templated and Cohort doesnt have access to `dim`
	std::array<double, dim> x;   // Continuous states
	int q = 0;                   // Categorical state (defaults to 0)
	// ---

	public:
	size_t state_size = dim;
	size_t n_cat = cat;
	std::vector<std::string> varnames;
	
	// essential functions which must be defined by user
	virtual void set_size(const std::array <double, dim>& _x) = 0; // Note that user-supplied Ind::set_size() is not guaranteed to set x.
	virtual double init_density(void * _env, double bf) = 0; 
	virtual std::array<double,dim> growthRate(double t, void * _env) = 0;
	virtual double mortalityRate(double t, void * _env) = 0;
	virtual double birthRate(double t, void * _env) = 0;

	// optional functions which can be defined by user through overloads
	virtual ~IndividualBase(){
	}
	
	virtual void preCompute(double t, void * _env){
	}

	virtual double establishmentProbability(double t, void  * _env){
		return 1;
	};

	// Functions related to additional state variables
	virtual void init_accumulators(double t, void * _env){}

	virtual std::vector<double>::iterator set_accumulators(std::vector<double>::iterator &it){
		return it;
	}
	virtual std::vector<double>::iterator get_accumulators(std::vector<double>::iterator &it){
		return it;
	}
	virtual std::vector<double>::iterator get_accumulatorRates(std::vector<double>::iterator &it){
		return it;
	} 

	// Functions related to discrete states

	// Fraction of the initial population (at t0) in each category, at the size of this cohort. Must have one element per category, and sum to 1.
	// Initial cohorts are split into one cohort per category accordingly (init_density gives the density summed over categories). 
	// By default, all are in the category of the prototype individual from which the species is constructed.
	// This is not used for newborns. They always start in the category of the prototype individual.
	virtual std::vector<double> init_category(double t, void * _env){
		std::vector<double> fractions(n_cat, 0.0);
		fractions[q] = 1;
		return fractions;
	}

	virtual void set_category(size_t _q){
	}

	// P[i][j] = probability of going from category i to j over one unit of time (e.g. annual probability, if time is in years).
	// The solver converts it to the interval dt since the last transition, as P^dt (see transition_matrix.h), so models should  
	// not account for dt here. For fractional dt, not every P can be converted. If P cannot, the solver throws an error.
	virtual std::vector<std::vector<double>> get_transition_matrix(double t, void * _env){
		std::vector<std::vector<double>> matrix(n_cat, std::vector<double>(n_cat, 0.0));
		for (size_t i = 0; i < n_cat; ++i) matrix[i][i] = 1.0;
		return matrix;
	}

	// printing
	virtual void print(std::ostream &out = std::cout) {}

	virtual void save(std::ostream& fout){}
	virtual void restore(std::istream& fin){}

};


#endif


