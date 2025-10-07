#include <stdio.h>
#include <stdlib.h>
#include <math.h>

// Definim variables globals necessàries
const int N = 50;
const double a = 0.0;
const double b = 1.0;
const int itermax = 10000;
const double tol = 1e-6;
const double h = 1.0 / (N + 1);

// Definim totes les funcions involucrades al sistema a partir de x
double function_p(double x){ return 1.0; }
double function_q(double x){ return 0.1; }
double function_r(double x){ return 1.0; }
double function_f(double x){ return 0.0; }

// Definim una funció per tal de calcular el valor de x_i a partir de i
double get_x(int i){ return i * h; }

// Definim les funcions que ens permetran calcular els valors de les cel·les de la matriu A del sistema
double get_alpha(int i){ 
    return ( (function_p(get_x(i)) / pow(h,2)) - (function_q(get_x(i))/(2*h)) ); 
}
double get_beta(int i){
    return ( function_r(get_x(i)) - ((2*function_p(get_x(i)))/(pow(h,2))) );
}
double get_gamma(int i){ 
    return ( (function_p(get_x(i)) / pow(h,2)) + (function_q(get_x(i))/(2*h)) ); 
}

// Funció per calcular la norma sub-2 d'un vector
double sub2_norm(double *v){
    double norm = 0.0;
    for(int i = 0; i < N; i++){
        norm += pow(v[i], 2);
    }
    norm = sqrt(norm);

    return norm;
}

// Definim les funcions associades a cada un dels mètodes iteratius
void jacobi(double *diag_sup, double *diag, double *diag_inf, double *ind){
    double *y = (double *) calloc(N, sizeof(double));
    double *previous_y = (double *) calloc(N, sizeof(double));
    double error = 1.0;
    double sum;
    double previous_norm = 0;
    double current_norm = 0;

    int k = 0;
    // (k >= itermax || error < tol) && error != 0.0
    while((k < itermax && error >= tol) || error == 0.0){
        printf("ITERATION %d\n",k);

        for(int i = 0; i < N; i++){
            previous_y[i] = y[i];
        }
        previous_norm = sub2_norm(previous_y);
        for(int i = 0; i < N; i++){
            sum = 0.0;
            if(i > 0){
                sum += diag_inf[i] * previous_y[i-1];
            }
            if(i < (N - 1)){
                sum += diag_sup[i] * previous_y[i+1];
            }
            y[i] = (1.0 / diag[i]) * (ind[i] - sum);
        }
        current_norm = sub2_norm(y);
        error = fabs(current_norm - previous_norm);
        printf("%lf\n",previous_norm);
        printf("%lf\n",current_norm);
        printf("Error: %lf\n",error);
        k++;

        printf("\n");
    }

    printf("Solution found!\n");
    for(int i = 0; i < N ; i++){
        printf("y_%d: %lf\n",(i+1),y[i]);
    }

    free(y);
    free(previous_y);
}
void gauss_seidel(double *diag_sup, double *diag, double *diag_inf, double *ind){
    double *y = (double *) calloc(N, sizeof(double));
    double error = 1.0;
    double sum;
    double previous_norm = 0;
    double current_norm = 0;

    int k = 0;
    // (k >= itermax || error < tol) && error != 0.0
    while((k < itermax && error >= tol) || error == 0.0){
        printf("ITERATION %d\n",k);
        previous_norm = sub2_norm(y);
        for(int i = 0; i < N; i++){
            sum = 0.0;
            if(i > 0){
                sum += diag_inf[i] * y[i-1];
            }
            if(i < (N - 1)){
                sum += diag_sup[i] * y[i+1];
            }
            y[i] = (1.0 / diag[i]) * (ind[i] - sum);
        }
        current_norm = sub2_norm(y);
        error = fabs(current_norm - previous_norm);
        printf("%lf\n",previous_norm);
        printf("%lf\n",current_norm);
        printf("Error: %lf\n",error);
        k++;

        printf("\n");
    }

    printf("Solution found!\n");
    for(int i = 0; i < N ; i++){
        printf("y_%d: %lf\n",(i+1),y[i]);
    }

    free(y);
}
int SOR(double *diag_sup, double *diag, double *diag_inf, double *ind, double omega){
    double *y = (double *) calloc(N, sizeof(double));
    double error = 1.0;
    double sum;
    double previous_norm = 0;
    double current_norm = 0;
    
    int k = 0;
    // (k >= itermax || error < tol) && error != 0.0
    while((k < itermax && error >= tol) || error == 0.0){
        previous_norm = sub2_norm(y);
        for(int i = 0; i < N; i++){
            sum = 0.0;
            if(i > 0){
                sum += diag_inf[i] * y[i-1];
            }
            if(i < (N - 1)){
                sum += diag_sup[i] * y[i+1];
            }
            sum += diag[i] * y[i];
            y[i] += omega * ((1/diag[i]) * (ind[i] - sum) );
        }
        current_norm = sub2_norm(y);
        error = fabs(current_norm - previous_norm);
        k++;
    }

    printf("SOR: Solution found in iteration %d\n",k);
    for(int i = 0; i < N ; i++){
         printf("y_%d: %lf\n",(i+1),y[i]);
    }

    free(y);
    return k;
}

double find_optimal_omega_SOR(double *diag_sup, double *diag, double *diag_inf, double *ind){
    double optimal_omega;
    int optimal_iterations = itermax;
    for(double omega = 0.001; omega < 2; omega += 0.001){
        int iterations = SOR(diag_sup,diag,diag_inf,ind,omega);
        if(iterations < optimal_iterations){
            optimal_omega = omega;
            optimal_iterations = iterations;
            printf("Our new optimal omega is %lf, since it took us %d iterations.\n",optimal_omega,optimal_iterations);
        }
    }
    printf("Definitive optimal omega found: %lf, with iterations %d.\n",optimal_omega,optimal_iterations);
    return optimal_omega;
}

void initialize_diags(double *diag_sup, double *diag, double *diag_inf){
    for(int i = 0; i < N; i++){
        diag_inf[i] = get_alpha(get_x(i+1)); 
        diag_sup[i] = get_gamma(get_x(i+1));
        diag[i] = get_beta(get_x(i+1));
    }
}

void initialize_b(double *diag_sup, double *diag_inf, double *ind){
    for(int i = 0; i < N; i++){
        ind[i] = function_f(get_x(i+1));
    }
    ind[0] -= (diag_inf[0] * a);
    ind[N-1] -= (diag_sup[N-1] * b);
}

int main(void){
    double *diag_sup = (double *) malloc (N * sizeof(double));
    double *diag = (double *) malloc (N * sizeof(double));
    double *diag_inf = (double *) malloc (N * sizeof(double));

    double *ind = (double *) malloc (N * sizeof(double));

    initialize_diags(diag_sup, diag, diag_inf);
    initialize_b(diag_sup,diag_inf,ind);

    int choice = 0;
    while(choice != 5){
        while(choice != 1 && choice != 2 && choice != 3 && choice != 4 && choice != 5){
            printf("Welcome to this implementation of many iterative methods.\n");
            printf("Which method would you like to use?\n");
            printf("1. Jacobi\n");
            printf("2. Gauss-Seidel\n");
            printf("3. SOR\n");
            printf("4. Find optimal omega (SOR)\n");
            printf("5. Exit\n");
            printf("Choose an option: ");
            scanf("%d", &choice);
        }
        
        switch (choice) {
            case 1:
            jacobi(diag_sup,diag,diag_inf,ind);
            choice = -1;
            break;
            case 2:
            gauss_seidel(diag_sup,diag,diag_inf,ind);  
            choice = -1;
            break;
            case 3:
            SOR(diag_sup,diag,diag_inf,ind,1.9);
            choice = -1;
            break;
            case 4:
            find_optimal_omega_SOR(diag_sup,diag,diag_inf,ind);
            choice = -1;
            break;
        }
    }

    free(diag_sup);
    free(diag);
    free(diag_inf);
    free(ind);

    return 0;
}