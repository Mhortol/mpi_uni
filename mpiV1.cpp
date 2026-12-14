#include <iostream>
#include <cmath>
#include <time.h>
#include <sys/time.h>
//#include <omp.h>
#include <stdio.h>
#include <mpi.h>

//#define THREAD_NUMBER 4

using namespace std;

//===== Globalus kintamieji ===================================================

int numDP = 5000;               // Vietoviu skaicius (demand points, max 10000)
int numPF = 5;                  // Esanciu objektu skaicius (preexisting facilities)
int numCL = 55;                 // Kandidatu naujiems objektams skaicius (candidate locations)
int numX  = 3;                  // Nauju objektu skaicius

double **demandPoints;          // Geografiniai duomenys
double **distanceMatrix;            // Masyvas atstumu matricai saugoti

//int *X = new int[numX];         // Naujas sprendinys
int *bestX = new int[numX];     // Geriausias rastas sprendinys
double u, bestU;                // Naujo sprendinio ir geriausio sprendinio naudingumas (utility)

//===== Funkciju prototipai ===================================================

double getTime();
void loadDemandPoints();
double HaversineDistance(double lat1, double lon1, double lat2, double lon2);
double HaversineDistance(int i, int j);
double evaluateSolution(int* X);
int increaseX(int* X, int index, int maxindex);

int factorial(int n, int end);
int factorial(int n);
int permutations(int n, int r);

//=============================================================================

int main(int argc, char *argv[]) {
    int id, numProcs;
    double t_start;
    MPI_Init(&argc, &argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &id);
    MPI_Comm_size(MPI_COMM_WORLD, &numProcs);

    int chunk1 = numDP / numProcs;
    double **localDemandPoints = new double*[chunk1];
    
    if (id == 0)
    {
        loadDemandPoints();             // Duomenu nuskaitymas is failo
        MPI_Scatter(demandPoints, numDP, MPI_DOUBLE, localDemandPoints, chunk1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
        t_start = MPI_Wtime();   // Algoritmo vykdymo pradzios laikas
    }
    //----- Atstumu matricos skaiciavimas -------------------------------------
    double **localDistanceMatrix = new double*[chunk1];
    MPI_Barrier(MPI_COMM_WORLD);

    for (int i = 0; i < chunk1; i++)
    {
        printf("%f %f %f", localDemandPoints[i][0], localDemandPoints[i][1], localDemandPoints[i][2]);
    }

    int *R;

    //printf("%d %d %d\n", chunk, numProcs, id);

    //#pragma omp parallel private(id)
    //{
        //id = omp_get_thread_num();
        for (int i = 0/*id*/; i < numDP; i += 1/*numProcs*/) {
                distanceMatrix[i] = new double[i+1];
                for (int j=0; j<=i; j++) {
                        distanceMatrix[i][j] = HaversineDistance(demandPoints[i][0], demandPoints[i][1], demandPoints[j][0], demandPoints[j][1]);
                    }
        }
    //}
    double t_matrix = MPI_Wtime();//getTime();

//    MPI_Barrier(MPI_COMM_WORLD);

    if (id == 0)
    cout << "Matricos skaiciavimo trukme: " << t_matrix - t_start << endl;

    //----- Pradines naujo ir geriausio sprendiniu reiksmes -------------------
    int chunk = permutations(numCL, numX) / numProcs;

    int solutions[numX];

    //#pragma omp parallel private(id, u, bestU)
    //{
        int X[numX], bestyX[numX];
        //id = omp_get_thread_num();
        for (int i=0; i<numX; i++) {    // Pradines naujo ir geriausio sprendiniu koordinates: [0,1,2,.>                X[i] = i;
                bestyX[i] = i;
        }
    u = evaluateSolution(X);        // Naujo sprendinio naudingumas (utility)
    bestU = u;                      // Geriausio sprendinio sprendinio naudingumas
    int I = 1;
    //----- Visų galimų sprendinių perrinkimas --------------------------------
    while (increaseX(X, numX-1, numCL) == true) {
        I++;
        if (I < chunk * id) continue;
        if (I == chunk * (id + 1)) break;
//        if (id == 3) printf("%d %d %d\n", X[0], X[1], X[2]);
        u = evaluateSolution(X);
        if (u > bestU) {
            bestU = u;
            for (int i=0; i<numX; i++) bestyX[i] = X[i];
        }
    }

        for (int i=0; i<numX; i++) {
                solutions[i] = bestyX[i];
        }
    //}

    if (id == 0) {
        R = new int[numProcs*numX];
    }

    MPI_Barrier(MPI_COMM_WORLD);
    MPI_Gather(solutions, numX, MPI_INT, R, numX, MPI_INT, 0, MPI_COMM_WORLD);

    if (id == 0) {
        for (int i = 0; i < numProcs; i++) {
            int x[numX];
            for (int j = 0; j < numX; j++) {
                x[j] = R[i * numX + j];
            }

            u = evaluateSolution(x);
            if (u > bestU) {
                bestU = u;
                for (int j = 0; j < numX; j++) bestX[j] = x[j];
            }
        }

    //----- Rezultatu spausdinimas --------------------------------------------
        double t_finish = MPI_Wtime();//getTime();     // Skaiciavimu pabaigos laikas
        cout << "Sprendinio paieskos trukme: " << t_finish - t_matrix << endl;
        cout << "Algoritmo vykdymo trukme: " << t_finish - t_start << endl;
        cout << "Geriausias sprendinys: ";
        for (int i=0; i<numX; i++) cout << bestX[i] << " ";
        cout << "(" << bestU << " procentai rinkos)" << endl;
    }

    MPI_Finalize();
}

//===== Funkciju implementacijos (siu funkciju LYGIAGRETINTI NEREIKIA) ========

void loadDemandPoints() {
        FILE *f;
        f = fopen("demandPoints.dat", "r");
        demandPoints = new double*[numDP];
        for (int i=0; i<numDP; i++) {
                demandPoints[i] = new double[3];
                fscanf(f, "%lf%lf%lf", &demandPoints[i][0], &demandPoints[i][1], &demandPoints[i][2]);
                //printf("%f, %f, %f\n", demandPoints[i][0], demandPoints[i][1], demandPoints[i][2]);
        }
        fclose(f);
}

//=============================================================================

double HaversineDistance(double lat1, double lon1, double lat2, double lon2) {
        double dlat = fabs(lat1 - lat2);
        double dlon = fabs(lon1 - lon2);
        double aa = pow((sin((double)dlat/(double)2*0.01745)),2) + cos(lat1*0.01745) *
               cos(lat2*0.01745) * pow((sin((double)dlon/(double)2*0.01745)),2);
        double c = 2 * atan2(sqrt(aa), sqrt(1-aa));
        double d = 6371 * c;
        return d;
}

double HaversineDistance(int i, int j) {
        if (i >= j)     return distanceMatrix[i][j];
        else return distanceMatrix[j][i];
}

//=============================================================================

double getTime() {
   struct timeval laikas;
   gettimeofday(&laikas, NULL);
   double rez = (double)laikas.tv_sec+(double)laikas.tv_usec/1000000;
   return rez;
}

//=============================================================================

double evaluateSolution(int *X) {
        double U = 0;
    double totalU = 0;
        int bestPF;
        int bestX;
        double d;
        for (int i=0; i<numDP; i++) {
        totalU += demandPoints[i][2];
                bestPF = 1e5;
                for (int j=0; j<numPF; j++) {
                        d = HaversineDistance(i, j);
                        if (d < bestPF) bestPF = d;
                }
                bestX = 1e5;
                for (int j=0; j<numX; j++) {
                        d = HaversineDistance(i, X[j]);
                        if (d < bestX) bestX = d;
                }
                if (bestX < bestPF) U += demandPoints[i][2];
                else if (bestX == bestPF) U += 0.3*demandPoints[i][2];
        }
        return U/totalU*100;
}

//=============================================================================

int increaseX(int *X, int index, int maxindex) {
        if (X[index]+1 < maxindex-(numX-index-1)) {
                X[index]++;
        }
        else {
                if ((index == 0 ) && (X[index]+1 == maxindex-(numX-index-1))) {
                        return 0;
                }
                else {
                        if (increaseX(X, index-1, maxindex)) X[index] = X[index-1]+1;
                        else return 0;
                }
        }
        return 1;
}
//============================================================================

int factorial(int n, int end)
{
    int f = 1;
    for (int i=n; i>=1; i--)
    {
        if (i == end) break;
        f *= i;
        //if (i == end) break;
    }
    return f;
}

int factorial(int n)
{
    return factorial(n, 1);
}

int permutations(int n, int r)
{
    int result;
    int difference = n - r;
    result = factorial(n, difference);
    result = result / factorial(r);
    return result;
}
