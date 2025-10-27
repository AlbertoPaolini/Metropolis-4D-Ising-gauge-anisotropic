#include <iostream>
#include <cmath>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include<vector>
#include <fstream>
#include <unordered_map>
#include <filesystem>
#include <cstdlib>
#include <ctime>
#include <random>
#include <thread>
//#include <omp.h>
//#include <chrono>

#define Ns 8
#define Nz 8
#define Nt 8 
#define ITERATIONS 2000000

using namespace std;

double Random_01();
void lattice4_creation(vector< vector<int> > &lattice, vector< vector<int> > &map_nn);
void Metropolis_huge_change(vector< vector<int> > &lattice, vector< vector<int> > &map_nn, double betaS, double betaT, double &E);
void lattice4Random_creation(vector< vector<int> > &lattice, vector< vector<int> > &map_nn);
void test_map(vector< vector<int> > &lattice, vector< vector<int> > &map_nn);
int sum4_all_plaquettes (vector< vector<int> > &lattice, vector< vector<int> > &map_nn);
void Metropolis_Partial(vector< vector<int> > &lattice, vector< vector<int> > &map_nn, int start, int end, double betaS, double betaT, double &E);
double Polyakov(vector< vector<int> > &lattice, vector< vector<int> > &map_nn);
