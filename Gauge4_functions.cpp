#include "Gauge_header.h"

double Random_01() {
    thread_local static mt19937_64 rng(random_device{}());
    thread_local static uniform_real_distribution<double> dist(0.0, 1.0);
    return dist(rng);
}

/***************************************************************************************************************************/

int Random_int(int a, int b) {

    thread_local static mt19937_64 rng(random_device{}());
    uniform_int_distribution<int> dist(a, b);
    return dist(rng);
}

/***************************************************************************************************************************/

int Indexposition(int x, int y, int z, int t){
  return ( (x+Ns) %Ns ) * Ns * Nz * Nt + ( (y+Ns) %Ns ) * Nz * Nt + ( (z+Nz) %Nz ) * Nt + ( (t+Nt) %Nt );
}

/***************************************************************************************************************************/

void printProgressBar(int current, int total, int barWidth = 50) {
    float progress = (float)current / total;
    int pos = barWidth * progress;

    cout << "[";
    for (int i = 0; i < barWidth; ++i) {
        if (i < pos) cout << "=";
        else if (i == pos) cout << ">";
        else cout << " ";
    }
    cout << "] " << int(progress * 100.0) << " %\r"; // \r per sovrascrivere la linea
    cout.flush();
}

/***************************************************************************************************************************/

void Get_Position(int index, vector< int > &coordinate){
    coordinate[0] = ( index / ( Ns * Nz * Nt) ) % Ns;
    coordinate[1] = ( index / ( Nz * Nt) ) % Ns;
    coordinate[2] = ( index / ( Nt) ) % Nz;
    coordinate[3] = ( index ) % Nt;
}
/***************************************************************************************************************************/

// THIS FUNCTION INIZIALIZE THE LATTICE IN THE FROZEN CONFIGURATION, I.E. WITH ALL THE LINKS +1
void lattice4_creation(vector< vector<int> > &lattice, vector< vector<int> > &map_nn){ 
  
  int nn;

  for(int i=0; i<Ns; i++){
    for(int j=0; j<Ns; j++){
        for(int k=0; k<Nz; k++){
            for(int l=0; l<Nt; l++){
              vector<int> element;
              element.push_back(1); // This is the link along the direction 0 from the site of coordinate (i,j,k,l)
              element.push_back(1); // This is the link along the direction 1 from the site of coordinate (i,j,k,l)
              element.push_back(1); // This is the link along the direction 2 from the site of coordinate (i,j,k,l)
              element.push_back(1); // This is the link along the direction 3 from the site of coordinate (i,j,k,l)
              
              element.push_back(1); // This is the link along the direction 0 from the site of coordinate (i,j,k,l)
              element.push_back(1); // This is the link along the direction 1 from the site of coordinate (i,j,k,l)
              element.push_back(1); // This is the link along the direction 2 from the site of coordinate (i,j,k,l)
              element.push_back(1); // This is the link along the direction 3 from the site of coordinate (i,j,k,l)

              lattice.push_back(element);

              // Here we initialize a matrix of vector that contain the position of the near-neighbours of each site
              vector<int> nn_position;
              nn = Indexposition( i +1, j, k, l );
              nn_position.push_back(nn);
              nn = Indexposition( i, j +1, k, l );
              nn_position.push_back(nn);
              nn = Indexposition( i, j, k +1, l );
              nn_position.push_back(nn);
              nn = Indexposition( i, j, k, l +1 ); 
              nn_position.push_back(nn);

              nn = Indexposition( i -1, j, k, l );
              nn_position.push_back(nn);
              nn = Indexposition( i, j -1, k, l );
              nn_position.push_back(nn);
              nn = Indexposition( i, j, k -1, l );
              nn_position.push_back(nn);
              nn = Indexposition( i, j, k, l -1 );
              nn_position.push_back(nn);

              map_nn.push_back(nn_position);

            }
        }
    }
  }


}

/***************************************************************************************************************************/

//THIS FUNCTION INIZIALIZE THE LATTICE IN A RANDOM CONFIGURATION
void lattice4Random_creation(vector< vector<int> > &lattice, vector< vector<int> > &map_nn){
    
  int nn;
  int spin[2]={1,-1}, random;

  for(int i=0; i<Ns; i++){
    for(int j=0; j<Ns; j++){
        for(int k=0; k<Nz; k++){
            for(int l=0; l<Nt; l++){
              vector<int> element; 

                random=Random_int(0,1);
                element.push_back(spin[random]); // This is the link along the direction 0 from the site of coordinate (i,j,k,l)
                random=Random_int(0,1);
                element.push_back(spin[random]); // This is the link along the direction 1 from the site of coordinate (i,j,k,l)
                random=Random_int(0,1);
                element.push_back(spin[random]); // This is the link along the direction 2 from the site of coordinate (i,j,k,l)
                random=Random_int(0,1);
                element.push_back(spin[random]); // This is the link along the direction 3 from the site of coordinate (i,j,k,l)

                element.push_back(1);
                element.push_back(1);
                element.push_back(1);
                element.push_back(1);

                lattice.push_back(element);

                // Here we initialize a matrix of vector that contain the position of the near-neighbours of each site
                vector<int> nn_position;
                nn = Indexposition( i +1, j, k, l );
                nn_position.push_back(nn);
                nn = Indexposition( i, j +1, k, l );
                nn_position.push_back(nn);
                nn = Indexposition( i, j, k +1, l );
                nn_position.push_back(nn);
                nn = Indexposition( i, j, k, l +1 );
                nn_position.push_back(nn);

                nn = Indexposition( i -1, j, k, l );
                nn_position.push_back(nn);
                nn = Indexposition( i, j -1, k, l );
                nn_position.push_back(nn);
                nn = Indexposition( i, j, k -1, l );
                nn_position.push_back(nn);
                nn = Indexposition( i, j, k, l -1 );
                nn_position.push_back(nn);

                map_nn.push_back(nn_position);

            }
        }
    }
  }
  

  for(int i=0; i<lattice.size(); i++){
    for(int direction = 0; direction < 4; direction ++){
      lattice[map_nn[i][direction]][4 + direction] = lattice[i][direction];
    }
  }

}

/***************************************************************************************************************************/

// THIS FUNCTION SUM ALL THE PLAQUETTES
int sum4_all_plaquettes (vector< vector<int> > &lattice, vector< vector<int> > &map_nn){
  
  int sum=0;
  
  for(int i = 0; i<lattice.size(); i++){
    for(int mu = 0; mu<4; mu++){
      for(int nu = mu +1; nu<4; nu++){
        sum += lattice[i][mu] * lattice[i][nu] * lattice[map_nn[i][nu]][mu] * lattice[map_nn[i][mu]][nu];
      }
    }
  }
  return sum;

}

/***************************************************************************************************************************/

// THIS FUNCTION SUM ALL THE PLAQUETTES
double sum4_all_plaquettes_WithBeta (vector< vector<int> > &lattice, vector< vector<int> > &map_nn, double BetaS, double BetaT){
  
  double sum=0;
  
  for(int i = 0; i<lattice.size(); i++){
    for(int mu = 0; mu<4; mu++){
      for(int nu = mu +1; nu<4; nu++){
        if(mu == 3 || nu == 3)
          sum += BetaT * lattice[i][mu] * lattice[i][nu] * lattice[map_nn[i][nu]][mu] * lattice[map_nn[i][mu]][nu];
        else
          sum += BetaS * lattice[i][mu] * lattice[i][nu] * lattice[map_nn[i][nu]][mu] * lattice[map_nn[i][mu]][nu];
      }
    }
  }
  return sum;

}

/***************************************************************************************************************************/

void Metropolis_Step(vector< vector<int> > &lattice, vector< vector<int> > &map_nn, int i, int mu, double betaS, double betaT, double &deltaE, double &Elementary){

  for(int nu = 0; nu<4; nu++){
    if( mu != nu){
      double elementary_plaquette = lattice[i][nu] * lattice[map_nn[i][nu]][mu] * lattice[map_nn[i][mu]][nu];
      elementary_plaquette += lattice[i][4 + nu] * lattice[map_nn[i][mu]][4 + nu] * lattice[ map_nn[i][4 + nu] ][mu];
      if(nu == 3 || mu == 3){
        Elementary += 2.0 * elementary_plaquette * lattice[i][mu];
        elementary_plaquette *= 2.0 * betaT * lattice[i][mu];
      }
      else{
        Elementary += 2.0 * elementary_plaquette * lattice[i][mu];
        elementary_plaquette *= 2.0 * betaS * lattice[i][mu];
      }
      deltaE += elementary_plaquette;
    }
  }

}

/***************************************************************************************************************************/

void Metropolis_Partial(vector< vector<int> > &lattice, vector< vector<int> > &map_nn, int start, int end, double betaS, double betaT, double &E){  
  
  for(int i=0; i<end; i++){

    for(int direction = 0; direction<4; direction++){
      double deltaE = 0;
      double Elementary = 0;
      Metropolis_Step(lattice, map_nn, i, direction, betaS, betaT, deltaE, Elementary);
      if(Random_01() < exp(-deltaE)){
        lattice[i][direction] *= -1;
        lattice[map_nn[i][direction]][4+direction] *= -1;
        E -= Elementary;
      }
    }

  }

}


/***************************************************************************************************************************/

void Metropolis_huge_change(vector< vector<int> > &lattice, vector< vector<int> > &map_nn, double betaS, double betaT, double &E){
  
  int positions[5];
  int lattice_size=lattice.size();
  for(int i=0; i<5; i++){
    positions[i] = Random_int(0, lattice_size-1);
  }

  double Elementary = 0;

  double E_in = sum4_all_plaquettes_WithBeta (lattice, map_nn, betaS, betaT);
  
  for(int mu=0; mu<4; mu++){

    for(int i=0; i<5; i++){
      lattice[positions[i]][mu] *=-1;
      lattice[ map_nn[positions[i]][mu] ][4+mu] *= -1;
    }
    
    
    double E_fin = sum4_all_plaquettes_WithBeta (lattice, map_nn, betaS, betaT);
    double deltaE = E_fin - E_in;
    
    if( Random_01() < exp(deltaE)){
      E_in = E_fin;
    }
    else{

      for(int i=0; i<5; i++){
        lattice[positions[i]][mu] *=-1;
        lattice[ map_nn[positions[i]][mu] ][4+mu] *= -1;
      }
    }
  
  }
  
  E = sum4_all_plaquettes(lattice, map_nn);

}

/***************************************************************************************************************************/

double Polyakov(vector< vector<int> > &lattice, vector< vector<int> > &map_nn){
  int lattice_size = lattice.size();
  int normalization = 0;
  double Average_Polyakov = 0;
  //#pragma omp parallel for reduction(+:Average_Polyakov, normalization) collapse(2)
  for(int x=0; x<Ns; x++){
    for(int y=0; y<Ns; y++){
        for(int z=0; z<Nz; z++){
            double Polyakov_loop = 1.0;
            for(int t=0; t<Nt; t++){
              int position = Indexposition(x, y, z, t);
              Polyakov_loop *= lattice[position][3];
            }
            Average_Polyakov += Polyakov_loop;
            normalization++;
        }
    }
  }

  return Average_Polyakov / (double) normalization;

}

