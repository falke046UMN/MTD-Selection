#include <iostream>
#include <iomanip>
#include <bits/stdc++.h>
#include <bitset>
#include <cmath>
#include <algorithm>
#include <array>
#include <fstream>
#include <omp.h>
#include <boost/math/distributions/beta.hpp>
using namespace std;
using boost::math::ibeta;

#ifndef D1
#define D1 5 //Change at compile with -D e.g. -D D1=4
#endif
#ifndef D2
#define D2 1 //Change at compile with -D e.g. -D D2=4
#endif
#ifndef MAX_COHORTS
#define MAX_COHORTS 10 //Change at compile with -D e.g. -D MAX_COHORTS=10
#endif
#ifndef STOP_EARLY
#define STOP_EARLY true //Change at compile with -D e.g. -D STOP_EARLY=false
#endif
#define DT D1*D2
#if defined(__linux__)
#define OS 1
#else
#define OS 0
#endif

const array<int, 31> over_tox = {3, 3, 3, 3, 3, 4, 4, 5, 5, 5, 6, 6, 7, 7, 8, 8, 8, 9, 9, 9, 10, 10, 11, 11, 11, 12, 12, 12, 13, 13, 14};

// Support Functions

int betabin_multi_choice(int decision, array<int, DT> y, array<int, DT> n, int d, float q_lower, float q_upper, bool max_d1, bool max_d2){
  if(decision == 1) {
    if(!max_d1 && !max_d2){
      float prop1 = ibeta(1 + y[d+1],  1 + n[d+1]  - y[d+1],  q_upper) - ibeta(1 + y[d+1],  1 + n[d+1]  - y[d+1],  q_lower);
      float prop2 = ibeta(1 + y[d+D1], 1 + n[d+D1] - y[d+D1], q_upper) - ibeta(1 + y[d+D1], 1 + n[d+D1] - y[d+D1], q_lower);
      return (prop1 == prop2) ? 100*(d+D1)+(d+1) : ((prop1 > prop2) ? d+1 : d+D1);
    }
    return d + (max_d1 ? 0 : 1) + (max_d2 ? 0 : D1);
  }
  if(decision == -1){
    bool min_d1 = d % D1 == 0;
    bool min_d2 = d / D1 == 0;
    if(!min_d1 && !min_d2){
      float prop1 = ibeta(1 + y[d-1],  1 + n[d-1]  - y[d-1],  q_upper) - ibeta(1 + y[d-1],  1 + n[d-1]  - y[d-1],  q_lower);
      float prop2 = ibeta(1 + y[d-D1], 1 + n[d-D1] - y[d-D1], q_upper) - ibeta(1 + y[d-D1], 1 + n[d-D1] - y[d-D1], q_lower);
      return (prop1 == prop2) ? 100*(d-D1)+(d-1) : ((prop1 > prop2) ? d-1 : d-D1);
   }
    return d - (min_d1 ? 0 : 1) - (min_d2 ? 0 : D1);
  }
  return d;
}

float lee_cheung_skeleton(int index, float indif_interval, float phi, int D){
  int prior_mtd = ((D+1) / 2) - 1;
  if(index > prior_mtd) return exp(log(phi + indif_interval) * log(lee_cheung_skeleton(index - 1, indif_interval, phi, D)) / log(phi - indif_interval));
  if(index < prior_mtd) return exp(log(phi - indif_interval) * log(lee_cheung_skeleton(index + 1, indif_interval, phi, D)) / log(phi + indif_interval));
  return phi;
}

float lee_cheung_multi_skeleton(int index, float indif_interval, float phi, int D){
  int prior_mtd = ((D+1) / 2) - 1;
  if(index > prior_mtd) return 1 - exp(log((1 - phi - indif_interval)/sqrt(1 - phi)) * log(1 - lee_cheung_skeleton(index - 1, indif_interval, phi, D)) / log((1 - phi + indif_interval)/sqrt(1 - phi)));
  if(index < prior_mtd) return 1 - exp(log((1 - phi + indif_interval)/sqrt(1 - phi)) * log(1 - lee_cheung_skeleton(index + 1, indif_interval, phi, D)) / log((1 - phi - indif_interval)/sqrt(1 - phi)));
  return 1 - sqrt(1 - phi);
}

bool at_max_d1(array<int, DT> y, array<int, DT> n, int d){
  if(d % D1 == D1 - 1) return true;
  for(int index = d % D1 + 1; index / D1 <= d / D1; index += D1){
    if(y[index]  >= over_tox[n[index]]) return true;
  }
  return false;
}

bool at_max_d2(array<int, DT> y, array<int, DT> n, int d){
  if(D2 == 1 || d / D1 == D2 - 1) return true;
  for(int index = D1*(d / D1) + D1; index <= d + D1; index++){
    if(y[index] >= over_tox[n[index]]) return true;
  }
  return false;
}

bool tox_check(array<int, DT> y, array<int, DT> n, int d, int d_new){
  return y[d] >= over_tox[n[d]] && d_new % 100 % D1 >= d % D1 && d_new  % 100 / D1 >= d / D1;
}

int tox_deescalate(array<int, DT> y, array<int, DT> n, int d){
    if((d % D1 > 0)  && (d / D1 > 0))  return 100*(d-D1)+(d-1);
    if((d % D1 == 0) && (d / D1 > 0))  return d-D1;
    if((d % D1 > 0)  && (d / D1 == 0)) return d-1;
    return STOP_EARLY ? -1 : 0;
}

// Decision Functions

int boin_decision(array<int, DT> y, array<int, DT> n, int d, bool max_d1, bool max_d2, vector<float> parameters){
  float frac = (float)y[d]/n[d];
  return (frac <= parameters[0] && !max_d1) ? d+1 : (frac >= parameters[1] && d != 0) ? d-1 : d;
}

int multi_boin_decision(array<int, DT> y, array<int, DT> n, int d, bool max_d1, bool max_d2, vector<float> parameters){
  int decision = boin_decision(y, n, d, max_d1, max_d2, parameters) - d;
  return betabin_multi_choice(decision, y, n, d, 0.18, 0.42, max_d1, max_d2);
}

int keyboard_decision(array<int, DT> y, array<int, DT> n, int d, bool max_d1, bool max_d2, vector<float> parameters){
  array<float, 9> keys;
  int alpha = 1 + y[d];
  int beta = 1 + n[d] - y[d];
  int max_key;

  for(int k = 0; k < 9; k++){
    keys[k] = ibeta(alpha, beta, 0.15 + 0.1*k) - ibeta(alpha, beta, 0.05 + 0.1*k);
  }

  max_key = distance(keys.begin(),max_element(keys.begin(), keys.end()));
  return (max_key < 2 && !max_d1) ? d+1 : (max_key > 2 && d != 0) ? d-1 : d;
}

int multi_keyboard_decision(array<int, DT> y, array<int, DT> n, int d, bool max_d1, bool max_d2, vector<float> parameters){
  int decision = keyboard_decision(y, n, d, max_d1, max_d2, parameters) - d;
  return betabin_multi_choice(decision, y, n, d, 0.25, 0.35, max_d1, max_d2);
}

int crm_decision(array<int, DT> y, array<int, DT> n, int d, bool max_d1, bool max_d2, vector<float> parameters) {
  array<float, DT> s;
  for(int si = 0; si < DT; si++){s[si] = parameters[si];}
  const float phi = 0.3;
  const float curve = parameters[DT];

  string cell;
  float theta_mean = 0;
  array<float, DT> p;
  int decision;
  const int thread_num = omp_get_thread_num();
  const string data_file = string("temp/data") + to_string(thread_num) + string(".json");
  const string out_file = string("temp/mcmc") + to_string(thread_num) + string(".csv");
    const string command = ((OS == 0)? string("stan_files\\") : string("stan_files/")) + ((curve < 0)? (string("crm_power") + ((OS==0)? string(".exe") : string(".out"))): (string("crm_logistic") + ((OS==0)? string(".exe") : string(".out")))) + string(" method=sample num_samples=5000 num_warmup=5000 output file=")+ out_file + string(" refresh=0 data file=") + data_file + ((OS == 0)? string(" > NUL") : string(" > /dev/null"));

  ofstream json (data_file);
  json << "{\n\"D\" : " << DT << ",\n\"y\" : [";
  for(int i = 0; i < DT; i++){json << y[i]; if(i < DT-1){json << ",";}}
  json << "],\n\"n\" : [";
  for(int i = 0; i < DT; i++){json << n[i]; if(i < DT-1){json << ",";}}
  json << "],\n\"d\" : [";
  for(int i = 0; i < DT; i++){json << s[i]; if(i < DT-1){json << ",";}}
  json << "]\n}";
  json.close();

  system(command.c_str());

  fstream mcmc;
  mcmc.open(out_file, ios::in);
  mcmc.seekg(ios::beg);
  for(int i = 0; i < 53 - 1; i++){
    mcmc.ignore(numeric_limits<streamsize>::max(),'\n');
  }
  for(int j = 0; j < 5000; j++){
    getline(mcmc, cell, ',');
    getline(mcmc, cell, ',');
    getline(mcmc, cell, ',');
    getline(mcmc, cell, ',');
    getline(mcmc, cell, ',');
    getline(mcmc, cell, ',');
    getline(mcmc, cell, ',');
    getline(mcmc, cell, '\n');
    theta_mean += stof(cell);
  }
  theta_mean = theta_mean/5000;
  if(curve < 0){
    for(int pi = 0; pi < DT; pi++){
      p[pi] = fabs(pow(s[pi],exp(theta_mean)) - phi);
    }
  } else {
    for(int pi = 0; pi < DT; pi++){
      p[pi] = fabs(exp(-3 + exp(theta_mean) * s[pi])/(1+ exp(-3 + exp(theta_mean) * s[pi])) - phi);
    }
  }
  decision = distance(p.begin(),min_element(p.begin(), p.end()));
  return (decision > d && !max_d1) ? d+1 : (decision < d && d != 0) ? d-1: d;
}

int multi_crm_decision(array<int, DT> y, array<int, DT> n, int d, bool max_d1, bool max_d2, vector<float> parameters) {
  array<float, DT> d1;
  array<float, DT> d2;
  for(int i = 0; i < DT; i++){
    d1[i] = parameters[i];
    d2[i] = parameters[i+DT];
  }
  const float phi = 0.3;
  const float curve = parameters[2*DT];

  string cell;
  float alpha_mean = 0;
  float beta_mean = 0;
  array<float, DT> p;
  int decision;
  const int thread_num = omp_get_thread_num();
  const string data_file = string("temp/data") + to_string(thread_num) + string(".json");
  const string out_file = string("temp/mcmc") + to_string(thread_num) + string(".csv");
  const string command = ((OS == 0)? string("stan_files\\") : string("stan_files/")) + ((curve < 0)? (string("multi_crm_power") + ((OS==0)? string(".exe") : string(".out"))): (string("multi_crm_logistic") + ((OS==0)? string(".exe") : string(".out")))) + string(" method=sample num_samples=5000 num_warmup=5000 output file=")+ out_file + string(" refresh=0 data file=") + data_file + ((OS == 0)? string(" > NUL") : string(" > /dev/null"));

  ofstream json (data_file);
  json << "{\n\"D\" : " << DT << ",\n\"y\" : [";
  for(int i = 0; i < DT; i++){json << y[i]; if(i < DT-1){json << ",";}}
  json << "],\n\"n\" : [";
  for(int i = 0; i < DT; i++){json << n[i]; if(i < DT-1){json << ",";}}
  json << "],\n\"d1\" : [";
  for(int i = 0; i < DT; i++){json << d1[i]; if(i < DT-1){json << ",";}}
  json << "],\n\"d2\" : [";
  for(int i = 0; i < DT; i++){json << d2[i]; if(i < DT-1){json << ",";}}
  json << "]\n}";
  json.close();

  system(command.c_str());

  fstream mcmc;
  mcmc.open(out_file, ios::in);
  mcmc.seekg(ios::beg);
  for(int i = 0; i < 53 - 1; i++){
    mcmc.ignore(numeric_limits<streamsize>::max(),'\n');
  }
  for(int j = 0; j < 5000; j++){
    getline(mcmc, cell, ',');
    getline(mcmc, cell, ',');
    getline(mcmc, cell, ',');
    getline(mcmc, cell, ',');
    getline(mcmc, cell, ',');
    getline(mcmc, cell, ',');
    getline(mcmc, cell, ',');
    getline(mcmc, cell, ',');
    alpha_mean += stof(cell);
    getline(mcmc, cell, '\n');
    beta_mean += stof(cell);
  }
  alpha_mean = alpha_mean/5000;
  beta_mean = beta_mean/5000;
  
  vector<int> candidates = {d,d-1,d-D1, d-D1-1};
  if(!max_d1){
    candidates.push_back(d+1);
    candidates.push_back(d-D1+1);
  }
  if(!max_d2){
    candidates.push_back(d+D1);
    candidates.push_back(d+D1-1);
  }
  for(int pi = 0; pi < DT; pi++){
    if(find(begin(candidates), end(candidates), pi) < end(candidates)){
      p[pi] = (curve < 0) ? fabs(1 - pow(1-d1[pi],alpha_mean)*pow(1-d2[pi],beta_mean) - phi) : fabs(1/(1+1/exp(exp(alpha_mean)*d1[pi]+exp(beta_mean)*d2[pi])) - phi);
    } else {
	    p[pi] = 2;
    }
  }

  return distance(p.begin(),min_element(p.begin(), p.end()));
}

// Primary Functions

int sim(function<int(array<int, DT>, array<int, DT>, int, int, int, vector<float>)> decision, const char* decison_name, vector<float> parameters) {
  string output_file;
  vector< array<int, DT> > y_data, y_dataN;
  vector< array<int, DT> > n_data, n_dataN;
  vector<double> m_data, m_dataN;
  vector<int> d_data, d_dataN;

  y_data.push_back({0});
  n_data.push_back({0});
  m_data.push_back(1);
  d_data.push_back(0);

  for(int cohort = 1; cohort <= MAX_COHORTS; cohort++){
    cout << "cohort " << cohort << endl;
    y_dataN.resize(y_data.size()*4*2, {0});
    n_dataN.resize(n_data.size()*4*2, {0});
    m_dataN.resize(m_data.size()*4*2, 0);
    d_dataN.resize(d_data.size()*4*2, 0);

    #pragma omp parallel for
    for(int i = 0; i < y_data.size(); i++) {
      for(int y_new = 0; y_new < 4; y_new++){
        array<int, DT> y = y_data[i];
        array<int, DT> n = n_data[i];
        double m = m_data[i];
        int d = d_data[i];
        bool max_d1 = at_max_d1(y, n, d);
        bool max_d2 = at_max_d2(y, n, d);

        y[d] += y_new;
        n[d] += 3;
        m *= (y_new == 1 || y_new == 2) ? 3 : 1;
        if(cohort < MAX_COHORTS){
          int d_new = decision(y, n, d, max_d1, max_d2, parameters);
          d = tox_check(y, n, d, d_new) ? tox_deescalate(y, n, d) : d_new;
        }
        y_dataN.at(i*4 + y_new) = y;
        n_dataN.at(i*4 + y_new) = n;
        m_dataN.at(i*4 + y_new) = ((d > 99)? m/2 : m);
        d_dataN.at(i*4 + y_new) = d % 100;
        if(d > 99){
          y_dataN.at(y_data.size()*4 + i*4 + y_new) = y;
          n_dataN.at(y_data.size()*4 + i*4 + y_new) = n;
          m_dataN.at(y_data.size()*4 + i*4 + y_new) = m/2;
          d_dataN.at(y_data.size()*4 + i*4 + y_new) = d / 100;
        }
      }
    }
    y_data.clear();
    n_data.clear();
    m_data.clear();
    d_data.clear();

    for(int i = 0; i < y_dataN.size(); i++) {
      if(n_dataN[i][0] == 0 || d_dataN[i] < 0) continue;
      int i_match = -1;
      bool match = false;
      while(!match && ++i_match < y_data.size()){
        match = (y_dataN[i] == y_data[i_match]) && (n_dataN[i] == n_data[i_match]) && ((cohort < MAX_COHORTS) ? (d_dataN[i] == d_data[i_match]) : true);
      }
      if(match){
        m_data[i_match] += m_dataN[i];
      } else {
        y_data.push_back(y_dataN[i]);
        n_data.push_back(n_dataN[i]);
        m_data.push_back(m_dataN[i]);
        d_data.push_back(d_dataN[i]);
      }
    }
    y_dataN.clear();
    n_dataN.clear();
    m_dataN.clear();
    d_dataN.clear();

    if(cohort == MAX_COHORTS || cohort == 8 || cohort == 10 || cohort == 15){
      output_file = string("output/Distributions/dist_") + string(decison_name) + string("_d") + to_string(D1) + string("-") + to_string(D2) + string("_n") + to_string(cohort*3) + string(".txt");
      ofstream output (output_file);
      output << std::setprecision(20);
      for(int j = 0; j < DT; j++) output << "y" << j+1 << ",";
      for(int j = 0; j < DT; j++) output << "n" << j+1 << ",";
      output << "mult" << endl; 
      for(int i = 0; i < y_data.size(); i++){
        for(int j = 0; j < DT; j++) output << y_data[i][j] << ",";
        for(int j = 0; j < DT; j++) output << n_data[i][j] << ",";
        output << m_data[i] << endl;
      }
      output.close();
    }
  }
  return 0;
}

int main(int argc, char *argv[]) {
  
  if(argv[1] == string("boin")){
    const float phi = 0.30;
    const float phi1 = 0.18;
    const float phi2 = 0.42;
    const float lambda1 = log((1-phi1)/(1-phi))/log(phi/phi1*(1-phi1)/(1-phi));
    const float lambda2 = log((1-phi)/(1-phi2))/log(phi2/phi*(1-phi)/(1-phi2));
    vector<float> parameters;
    parameters.push_back(lambda1);
    parameters.push_back(lambda2);
    sim(boin_decision, "boin", parameters);
  }

  if(argv[1] == string("keyboard")) {
    const vector<float> parameters;
    sim(keyboard_decision, "keyboard", parameters);
  }

  if(argv[1] == string("crm_power")) {
    vector<float> parameters;
    for(int i = 0; i < D1; i++) parameters.push_back(lee_cheung_skeleton(i, (D1 < 5) ? 0.05 : 0.04, 0.3, D1));
    parameters.push_back(-1.0); // -1 indicates power model

    sim(crm_decision, "crm_power", parameters);
  }

  if(argv[1] == string("crm_logistic")) {
    vector<float> parameters;
    for(int i = 0; i < D1; i++) parameters.push_back(lee_cheung_skeleton(i, 0.06, 0.3, D1));
    parameters.push_back(1.0); // 1 indicates logistic model

    sim(crm_decision, "crm_logistic", parameters);
  }


  if(argv[1] == string("multi_boin")) {
    const float phi = 0.30;
    const float phi1 = 0.18;
    const float phi2 = 0.42;
    const float lambda1 = log((1-phi1)/(1-phi))/log(phi/phi1*(1-phi1)/(1-phi));
    const float lambda2 = log((1-phi)/(1-phi2))/log(phi2/phi*(1-phi)/(1-phi2));
    vector<float> parameters;
    parameters.push_back(lambda1);
    parameters.push_back(lambda2);
    sim(multi_boin_decision, "multi_boin", parameters);
  }

  if(argv[1] == string("multi_keyboard")) {
    const vector<float> parameters;
    sim(multi_keyboard_decision, "multi_keyboard", parameters);
  }

  if(argv[1] == string("multi_crm_power")) {
    const float indif_interval1 = (D1 == 4) ? 0.08 : (D1 == 5) ? 0.06 : 0.06;
    const float indif_interval2 = (D1 == 4) ? 0.10 : (D1 == 5) ? 0.10 : 0.08;
    vector<float> d1;
    vector<float> d2;
    for(int i = 0; i < D1; i++) d1.push_back(lee_cheung_multi_skeleton(i, indif_interval1, 0.3, D1));
    for(int i = 0; i < D2; i++) d2.push_back(lee_cheung_multi_skeleton(i, indif_interval2, 0.3, D2));
    vector<float> parameters;
    for(float d2i:d2) for(float d1i:d1) parameters.push_back(d1i);
    for(float d2i:d2) for(float d1i:d1) parameters.push_back(d2i);
	  parameters.push_back(-1);
    sim(multi_crm_decision, "multi_crm_power", parameters);
  }

  if(argv[1] == string("multi_crm_logistic")) {
    const vector<float> d1 = {0.05, 0.1, 0.2, 0.3, 0.5};
    const vector<float> d2 = {0.1, 0.3, 0.6};
    vector<float> parameters;
    for(float d2i:d2) for(float d1i:d1) parameters.push_back(d1i);
    for(float d2i:d2) for(float d1i:d1) parameters.push_back(d2i);
	  parameters.push_back(1);
    sim(multi_crm_decision, "multi_crm_logistic", parameters);
  }
  
  if(argv[1] == string("crm_power_calibrate")) {
    vector<float> parameters;
    for(float indif = 0.01; indif < 0.24; indif += 0.01){
      cout << "Indifference interval: " << indif << endl;
      parameters.clear();
      for(int i = 0; i < D1; i++) parameters.push_back(lee_cheung_skeleton(i, indif, 0.3, D1));
      parameters.push_back(-1.0); // -1 indicates power model
      const string dist_name = string("crm_power_calibrate_indif") + to_string(indif);
      sim(crm_decision, dist_name.c_str(), parameters);
    }
  }
    
  if(argv[1] == string("multi_crm_power_calibrate")) {
    vector<float> d1;
    vector<float> d2;
    vector<float> parameters;
    for(float indif1 = 0.04; indif1 < 0.12; indif1 += 0.02){
    for(float indif2 = 0.04; indif2 < 0.12; indif2 += 0.02){
      cout << "indif1 " << indif1 << " indif2 " << indif2 << endl;
      d1.clear();
      d2.clear();
      parameters.clear();
      for(int i = 0; i < D1; i++) d1.push_back(lee_cheung_multi_skeleton(i, indif1, 0.3, D1));
      for(int i = 0; i < D2; i++) d2.push_back(lee_cheung_multi_skeleton(i, indif2, 0.3, D2));
      for(float d2i:d2) for(float d1i:d1) parameters.push_back(d1i);
      for(float d2i:d2) for(float d1i:d1) parameters.push_back(d2i);
      parameters.push_back(-1);

      const string dist_name = string("multi_crm_power_calibrate_indif1") + to_string(indif1) + string("_indif2") + to_string(indif2);
      sim(multi_crm_decision, dist_name.c_str(), parameters);
    }
    }
  }
  
  return 0;
}

