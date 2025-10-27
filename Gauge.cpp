#include "Gauge_header.h"
using namespace std;

void LatticeSimulation(double betaS, double betaT, string choose, int number ){

  vector< vector<int> > lattice;
  vector< vector<int> > map_nn;
  int lattice_size;

  if(choose=="R"){
      lattice4Random_creation(lattice, map_nn);
      lattice_size=lattice.size();
  }

  else{
      lattice4_creation(lattice, map_nn);
      lattice_size=lattice.size();
  }

  
  ofstream temporary_file;
  temporary_file.open("energy_data"+to_string(number)+".txt");
  temporary_file<<"#--------------------Beta spatial "<<betaS<<" Beta time "<<betaT<<"--------------------"<<endl;

  ofstream polyakov_file;
  polyakov_file.open("polyakov_data"+to_string(number)+".txt");
  polyakov_file<<"#--------------------Beta spatial "<<betaS<<" Beta time "<<betaT<<"--------------------"<<endl;

  double E = sum4_all_plaquettes(lattice, map_nn);
  for(int iteration = 1; iteration <= ITERATIONS; iteration++){

    Metropolis_Partial(lattice,map_nn,0,lattice_size, betaS, betaT, E);
    for(int j=0; j<5; j++){
      Metropolis_huge_change(lattice,map_nn, betaS, betaT, E);
    }

    if(iteration%1000==0){
      temporary_file<<iteration<<" "<<E/(double)( 6*lattice.size() )<<" "<<betaS<<" "<<betaT<<endl;
      polyakov_file<<iteration<<" "<< Polyakov(lattice, map_nn) <<" "<<betaS<<" "<<betaT<<endl;
    }
    
  
  }
  temporary_file.close();
  polyakov_file.close();

}


int main(){
  int removeFile=remove("thermalization.txt");
  
  string choose;
  cout<<"Would you like a random initial lattice (R) o the frozen one (F) ?"<<endl;
  cin>>choose;
  
  double Beta_S[4];

  cout<<"Insert the 4 values of Beta_s you are interested for:"<<endl;
  for(int i=0; i<4; i++){
    cin>>Beta_S[i];
  }
      
  double Beta_T[4];
  cout<<"Insert the 4 values of Beta_t you are interested for:"<<endl;
  for(int i=0; i<4; i++){
    cin>>Beta_T[i];
  }
  
  thread t1(LatticeSimulation, Beta_S[0], Beta_T[0], choose, 1);
  thread t2(LatticeSimulation, Beta_S[1], Beta_T[1], choose, 2);
  thread t3(LatticeSimulation, Beta_S[2], Beta_T[2], choose, 3);
  thread t4(LatticeSimulation, Beta_S[3], Beta_T[3], choose, 4);
  t1.join();
  t2.join();
  t3.join();
  t4.join();

  
}
