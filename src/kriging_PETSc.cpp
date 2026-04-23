#include <petscvec.h>
#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <sstream>

/* In this version of my experiments I use my own implementation of Krylov methods. The difference with the other version is going to be when I want to use PETSc 
I think PETSc solvers can solve larger problems faster than my algorithm but I don't know how fast and if there is a huge difference in terms of resources used and
accuracy.
 */

using namespace std;

// Variogram models
enum VariogramType { SPHERICAL, EXPONENTIAL, GAUSSIAN, LINEAR, SINE_CARDINAL, PENTA_SPHERICAL};


vector<double> var_val;
vector<double> h_lag;
vector<double> X1, Y1, Elev1, Time_vec1;

vector<vector<vector<double> > > source_data;
vector<vector<double> > grid_to_simulate;

vector<double> SpaceTime_Var_Par;

vector<double> x_global_vec, y_global_vec, t_global_vec, z_global_vec, x_SIM, y_SIM, Uncertainty_SIM;
void sgs_okplus_spacetime_(double h_, int pos_vec, int thread_id, vector<vector<vector<double> > > K_in, vector<vector<double> > k_in);
double sgs_okplus_spacetime(int pos_vec, int thread_id, vector<vector<double> > K_in, vector<double> k_in);
vector<double> conjugateGradient(const vector<vector<double>> &A, const vector<double> &b, double tol = 1e-6, int maxIter = 1000);

double mean_value(double *x, int nx);

double standard_deviation(double *x, double mx, int nx);

double min_value(double *x, int nx);

double max_value(double *x, int nx);

void variogram_calcule(double h_, int pos_vec);

double evalFnc_(vector<double> chrom1, double &h_in);

vector<vector<double> > Preparing_Cov_Mat(vector<double> x_Vicinity, vector<double> y_Vicinity, vector<double> t_Vicinity);

vector<double> Preparing_K_o_Mat_1(vector<double> x_Vicinity, vector<double> y_Vicinity, vector<double> t_Vicinity, double x_o, double y_o, double t_o);

double Modele_Spherique(double h_, double C0, double C, double Ra)
{
    // Modele de variogramme spherique
    if(h_ > Ra)
    {
        return C;
    }else{
        return C0 + (C)*(1.5*(h_/Ra) - 0.5*(h_/Ra)*(h_/Ra)*(h_/Ra));
    }
}

double Modele_Gaussien(double h_, double C0, double C, double Ra)
{
    return C0 + (C)*(1 - exp(-3*(h_/Ra)*(h_/Ra)));
}

double Modele_Exponentiel(double h_, double C0, double C, double Ra)
{
    return C0 + (C)*(1 - exp(-3*(h_/Ra)));
}

double Modele_SinusCardinal(double h_, double C0, double C, double Ra)
{
    return C0 + (C)*(1 - sin(h_/Ra)/(h_/Ra));
}

double Modele_PentaSpherique(double h_, double C0, double C, double Ra)
{
    // Modele de variogramme spherique
    if(h_ > Ra)
    {
        return C;
    }else{
        return C0 + (C)*(1.875*(h_/Ra) - 1.25*((h_/Ra)*(h_/Ra)*(h_/Ra)) + 0.375*((h_/Ra)*(h_/Ra)*(h_/Ra)*(h_/Ra)*(h_/Ra)));
    }

}

vector<vector<double> > Preparing_Cov_Mat(vector<double> x_Vicinity, vector<double> y_Vicinity, vector<double> t_Vicinity)
{
    //Building the model corresponding to the component currently active on the window

    //QString Cov_Mat_Str = "", k_o = "";
    //cout<<"SIZE OF X_VIC = "<<x_Vicinity.size()<<endl;
    vector<vector<double> > Cov_Mat;
    //To load the data inside the previous string what we should do is to switch on the value of the model's type
    double nugget_VAL = SpaceTime_Var_Par[0];
    
    double sill_VAL = SpaceTime_Var_Par[3];
    double range_VAL = SpaceTime_Var_Par[1];
    int model_TYPE = SpaceTime_Var_Par[2];


    switch (model_TYPE) {
    case 0:
    {
        //Spherical model
        for(int i = 0; i < x_Vicinity.size(); i++)
        {
            vector<double> temp_Vec;
            for(int j = 0; j < x_Vicinity.size(); j++)
            {

                double temp_DIST = sqrt( ((x_Vicinity[i] - x_Vicinity[j])*(x_Vicinity[i] - x_Vicinity[j])) +
                                         ((y_Vicinity[i] - y_Vicinity[j])*(y_Vicinity[i] - y_Vicinity[j])) +
                                         ((t_Vicinity[i] - t_Vicinity[j])*(t_Vicinity[i] - t_Vicinity[j])) );
                temp_Vec.push_back(Modele_Spherique(temp_DIST, nugget_VAL, sill_VAL, range_VAL));
                //cout<<"Cov_Mat[i][j] = "<<temp_Vec[j]<<endl;
                //Cov_Mat_Str += QString::number(Modele_Spherique(temp_DIST, nugget_VAL, sill_VAL, range_VAL),'f', 12) + ";" ;
            }
            temp_Vec.push_back(1.0);//\n";// + QString::number(Time_Vicinity[i],'f', 12) + ";" + QString::number((Time_Vicinity[i] * Time_Vicinity[i]),'f', 12) + "\n";
            Cov_Mat.push_back(temp_Vec);
            //cout<<"\n";
        }
        vector<double> temp_Vec;
        for(int j = 0; j < x_Vicinity.size(); j++)
        {
            temp_Vec.push_back(1.0);
        }
        temp_Vec.push_back(0);
        Cov_Mat.push_back(temp_Vec);

        //cout<<"Cov_Mat[0][1] = "<<Cov_Mat[0][1]<<endl;
    }
        break;
    case 2:
    {
        //Exponential model
        for(int i = 0; i < x_Vicinity.size(); i++)
        {
            vector<double> temp_Vec;
            for(int j = 0; j < x_Vicinity.size(); j++)
            {

                double temp_DIST = sqrt( ((x_Vicinity[i] - x_Vicinity[j])*(x_Vicinity[i] - x_Vicinity[j])) +
                                         ((y_Vicinity[i] - y_Vicinity[j])*(y_Vicinity[i] - y_Vicinity[j])) +
                                         ((t_Vicinity[i] - t_Vicinity[j])*(t_Vicinity[i] - t_Vicinity[j])) );
                temp_Vec.push_back(Modele_Gaussien(temp_DIST, nugget_VAL, sill_VAL, range_VAL));
                //cout<<"Cov_Mat[i][j] = "<<temp_Vec[j]<<endl;
                //Cov_Mat_Str += QString::number(Modele_Spherique(temp_DIST, nugget_VAL, sill_VAL, range_VAL),'f', 12) + ";" ;
            }
            temp_Vec.push_back(1.0);//\n";// + QString::number(Time_Vicinity[i],'f', 12) + ";" + QString::number((Time_Vicinity[i] * Time_Vicinity[i]),'f', 12) + "\n";
            Cov_Mat.push_back(temp_Vec);
            //cout<<"\n";
        }
        vector<double> temp_Vec;
        for(int j = 0; j < x_Vicinity.size(); j++)
        {
            temp_Vec.push_back(1.0);
        }
        temp_Vec.push_back(0);
        Cov_Mat.push_back(temp_Vec);

        //cout<<"Cov_Mat[0][1] = "<<Cov_Mat[0][1]<<endl;
    }
        break;
    case 1:
    {
        //Gaussian model
        //Exponential model
        for(int i = 0; i < x_Vicinity.size(); i++)
        {
            vector<double> temp_Vec;
            for(int j = 0; j < x_Vicinity.size(); j++)
            {

                double temp_DIST = sqrt( ((x_Vicinity[i] - x_Vicinity[j])*(x_Vicinity[i] - x_Vicinity[j])) +
                                         ((y_Vicinity[i] - y_Vicinity[j])*(y_Vicinity[i] - y_Vicinity[j])) +
                                         ((t_Vicinity[i] - t_Vicinity[j])*(t_Vicinity[i] - t_Vicinity[j])) );
                temp_Vec.push_back(Modele_Exponentiel(temp_DIST, nugget_VAL, sill_VAL, range_VAL));
                //Cov_Mat_Str += QString::number(Modele_Spherique(temp_DIST, nugget_VAL, sill_VAL, range_VAL),'f', 12) + ";" ;
            }
            temp_Vec.push_back(1.0);//\n";// + QString::number(Time_Vicinity[i],'f', 12) + ";" + QString::number((Time_Vicinity[i] * Time_Vicinity[i]),'f', 12) + "\n";
            Cov_Mat.push_back(temp_Vec);
        }
        vector<double> temp_Vec;
        for(int j = 0; j < x_Vicinity.size(); j++)
        {
            temp_Vec.push_back(1.0);
        }
        temp_Vec.push_back(0);
        Cov_Mat.push_back(temp_Vec);
    }
        break;
    case 4:
    {
        //Gaussian model
        //Exponential model
        for(int i = 0; i < x_Vicinity.size(); i++)
        {
            vector<double> temp_Vec;
            for(int j = 0; j < x_Vicinity.size(); j++)
            {

                double temp_DIST = sqrt( ((x_Vicinity[i] - x_Vicinity[j])*(x_Vicinity[i] - x_Vicinity[j])) +
                                         ((y_Vicinity[i] - y_Vicinity[j])*(y_Vicinity[i] - y_Vicinity[j])) +
                                         ((t_Vicinity[i] - t_Vicinity[j])*(t_Vicinity[i] - t_Vicinity[j])) );
                temp_Vec.push_back(Modele_SinusCardinal(temp_DIST, nugget_VAL, sill_VAL, range_VAL));
                //Cov_Mat_Str += QString::number(Modele_Spherique(temp_DIST, nugget_VAL, sill_VAL, range_VAL),'f', 12) + ";" ;
            }
            temp_Vec.push_back(1.0);//\n";// + QString::number(Time_Vicinity[i],'f', 12) + ";" + QString::number((Time_Vicinity[i] * Time_Vicinity[i]),'f', 12) + "\n";
            Cov_Mat.push_back(temp_Vec);
        }
        vector<double> temp_Vec;
        for(int j = 0; j < x_Vicinity.size(); j++)
        {
            temp_Vec.push_back(1.0);
        }
        temp_Vec.push_back(0);
        Cov_Mat.push_back(temp_Vec);
    }
        break;
    case 5:
    {
        //Gaussian model
        //Exponential model
        for(int i = 0; i < x_Vicinity.size(); i++)
        {
            vector<double> temp_Vec;
            for(int j = 0; j < x_Vicinity.size(); j++)
            {

                double temp_DIST = sqrt( ((x_Vicinity[i] - x_Vicinity[j])*(x_Vicinity[i] - x_Vicinity[j])) +
                                         ((y_Vicinity[i] - y_Vicinity[j])*(y_Vicinity[i] - y_Vicinity[j])) +
                                         ((t_Vicinity[i] - t_Vicinity[j])*(t_Vicinity[i] - t_Vicinity[j])) );
                temp_Vec.push_back(Modele_PentaSpherique(temp_DIST, nugget_VAL, sill_VAL, range_VAL));
                //Cov_Mat_Str += QString::number(Modele_Spherique(temp_DIST, nugget_VAL, sill_VAL, range_VAL),'f', 12) + ";" ;
            }
            temp_Vec.push_back(1.0);//\n";// + QString::number(Time_Vicinity[i],'f', 12) + ";" + QString::number((Time_Vicinity[i] * Time_Vicinity[i]),'f', 12) + "\n";
            Cov_Mat.push_back(temp_Vec);
        }
        vector<double> temp_Vec;
        for(int j = 0; j < x_Vicinity.size(); j++)
        {
            temp_Vec.push_back(1.0);
        }
        temp_Vec.push_back(0);
        Cov_Mat.push_back(temp_Vec);
    }
        break;
    default:
    {
        //Gaussian model
        //Exponential model
        for(int i = 0; i < x_Vicinity.size(); i++)
        {
            vector<double> temp_Vec;
            for(int j = 0; j < x_Vicinity.size(); j++)
            {

                double temp_DIST = sqrt( ((x_Vicinity[i] - x_Vicinity[j])*(x_Vicinity[i] - x_Vicinity[j])) +
                                         ((y_Vicinity[i] - y_Vicinity[j])*(y_Vicinity[i] - y_Vicinity[j])) +
                                         ((t_Vicinity[i] - t_Vicinity[j])*(t_Vicinity[i] - t_Vicinity[j])) );
                temp_Vec.push_back(Modele_PentaSpherique(temp_DIST, nugget_VAL, sill_VAL, range_VAL));
                //Cov_Mat_Str += QString::number(Modele_Spherique(temp_DIST, nugget_VAL, sill_VAL, range_VAL),'f', 12) + ";" ;
            }
            temp_Vec.push_back(1.0);//\n";// + QString::number(Time_Vicinity[i],'f', 12) + ";" + QString::number((Time_Vicinity[i] * Time_Vicinity[i]),'f', 12) + "\n";
            Cov_Mat.push_back(temp_Vec);
        }
        vector<double> temp_Vec;
        for(int j = 0; j < x_Vicinity.size(); j++)
        {
            temp_Vec.push_back(1.0);
        }
        temp_Vec.push_back(0);
        Cov_Mat.push_back(temp_Vec);
    }
        break;
    }

    return Cov_Mat;
}

vector<double> Preparing_K_o_Mat_1(vector<double> x_Vicinity, vector<double> y_Vicinity, vector<double> t_Vicinity, double x_o, double y_o, double t_o)
{
    //cout<<"SIZE OF X_VIC = "<<x_Vicinity.size()<<endl;
    //Building the model corresponding to the component currently active on the window
    vector<double> k_o;

    double nugget_VAL = SpaceTime_Var_Par[0];
    if(nugget_VAL < 0)
        nugget_VAL = 0.0;
    double sill_VAL = SpaceTime_Var_Par[3];
    double range_VAL = SpaceTime_Var_Par[1];
    int model_TYPE = int(SpaceTime_Var_Par[2]);

    switch (model_TYPE) {
    case 0:
    {
        //Spherical model
        for(int i = 0; i < x_Vicinity.size(); i++)
        {

            double temp_DIST = sqrt( ((x_Vicinity[i] - x_o)*(x_Vicinity[i] - x_o)) +
                                     ((y_Vicinity[i] - y_o)*(y_Vicinity[i] - y_o)) +
                                     ((t_Vicinity[i] - t_o)*(t_Vicinity[i] - t_o)) );
            k_o.push_back(Modele_PentaSpherique(temp_DIST, nugget_VAL, sill_VAL, range_VAL)) ;
        }
        k_o.push_back(1.0);// + QString::number(t_o,'f', 12) + ";" + QString::number(t_o*t_o,'f', 12) + "\n";

    }
        break;
    case 2:
    {
        //Exponential model
        for(int i = 0; i < x_Vicinity.size(); i++)
        {

            double temp_DIST = sqrt( ((x_Vicinity[i] - x_o)*(x_Vicinity[i] - x_o)) +
                                     ((y_Vicinity[i] - y_o)*(y_Vicinity[i] - y_o)) +
                                     ((t_Vicinity[i] - t_o)*(t_Vicinity[i] - t_o)) );
            k_o.push_back(Modele_Gaussien(temp_DIST, nugget_VAL, sill_VAL, range_VAL)) ;
        }
        k_o.push_back(1.0);// + QString::number(t_o,'f', 12) + ";" + QString::number(t_o*t_o,'f', 12) + "\n";

    }
        break;
    case 1:
    {
        //Gaussian model
        //Exponential model
        for(int i = 0; i < x_Vicinity.size(); i++)
        {

            double temp_DIST = sqrt( ((x_Vicinity[i] - x_o)*(x_Vicinity[i] - x_o)) +
                                     ((y_Vicinity[i] - y_o)*(y_Vicinity[i] - y_o)) +
                                     ((t_Vicinity[i] - t_o)*(t_Vicinity[i] - t_o)) );
            k_o.push_back(Modele_Exponentiel(temp_DIST, nugget_VAL, sill_VAL, range_VAL)) ;
        }
        k_o.push_back(1.0);// + QString::number(t_o,'f', 12) + ";" + QString::number(t_o*t_o,'f', 12) + "\n";

    }
        break;
    case 4:
    {
        //Gaussian model
        //Exponential model
        for(int i = 0; i < x_Vicinity.size(); i++)
        {

            double temp_DIST = sqrt( ((x_Vicinity[i] - x_o)*(x_Vicinity[i] - x_o)) +
                                     ((y_Vicinity[i] - y_o)*(y_Vicinity[i] - y_o)) +
                                     ((t_Vicinity[i] - t_o)*(t_Vicinity[i] - t_o)) );
            k_o.push_back(Modele_SinusCardinal(temp_DIST, nugget_VAL, sill_VAL, range_VAL)) ;
        }
        k_o.push_back(1.0);// + QString::number(t_o,'f', 12) + ";" + QString::number(t_o*t_o,'f', 12) + "\n";

    }
        break;
    case 5:
    {
        //Gaussian model
        //Exponential model
        for(int i = 0; i < x_Vicinity.size(); i++)
        {

            double temp_DIST = sqrt( ((x_Vicinity[i] - x_o)*(x_Vicinity[i] - x_o)) +
                                     ((y_Vicinity[i] - y_o)*(y_Vicinity[i] - y_o)) +
                                     ((t_Vicinity[i] - t_o)*(t_Vicinity[i] - t_o)) );
            k_o.push_back(Modele_PentaSpherique(temp_DIST, nugget_VAL, sill_VAL, range_VAL)) ;
        }
        k_o.push_back(1.0);// + QString::number(t_o,'f', 12) + ";" + QString::number(t_o*t_o,'f', 12) + "\n";

    }
        break;
    default:
    {
        //Gaussian model
        //Exponential model
        for(int i = 0; i < x_Vicinity.size(); i++)
        {

            double temp_DIST = sqrt( ((x_Vicinity[i] - x_o)*(x_Vicinity[i] - x_o)) +
                                     ((y_Vicinity[i] - y_o)*(y_Vicinity[i] - y_o)) +
                                     ((t_Vicinity[i] - t_o)*(t_Vicinity[i] - t_o)) );
            k_o.push_back(Modele_PentaSpherique(temp_DIST, nugget_VAL, sill_VAL, range_VAL)) ;
        }
        k_o.push_back(1.0);// + QString::number(t_o,'f', 12) + ";" + QString::number(t_o*t_o,'f', 12) + "\n";

    }
        break;
    }

    return k_o;
}

void readVector1(std::ifstream& in, std::vector<int>& vec) {
    size_t size_ = 0;
    // 1. Read the size header first
    in.read(reinterpret_cast<char*>(&size_), sizeof(size_));
    // 2. Resize the vector to match the read size
    vec.resize(size_);
    // 3. Read the data directly into the vector's buffer
    in.read(reinterpret_cast<char*>(vec.data()), size_ * sizeof(int));
}

void readVector(std::ifstream& in, std::vector<double>& vec) {
    size_t size_ = 0;
    // 1. Read the size header first
    in.read(reinterpret_cast<char*>(&size_), sizeof(size_));
    // 2. Resize the vector to match the read size
    vec.resize(size_);
    // 3. Read the data directly into the vector's buffer
    in.read(reinterpret_cast<char*>(vec.data()), size_ * sizeof(double));
}

void writeVector(std::ofstream& out, const std::vector<int>& vec) {
    size_t size_ = vec.size();
    // 1. Write the size of the vector as a header
    out.write(reinterpret_cast<const char*>(&size_), sizeof(size_));
    // 2. Write the actual data buffer
    out.write(reinterpret_cast<const char*>(vec.data()), size_ * sizeof(int));
}

const double pi =  3.141592653589793;
const double factPi =  57.295779513082323;

double IWD_3D(double *x_vc, double *y_vc, double *t_vc, double *z_vc, int n_x, double x_o, double y_o, double t_o, double &sigma_idw)
{
    double out_ = 0.0;
    double sum_out = 0.0, sum_det_out = 0.0;
    for(int i = 0; i < n_x; i++)
    {
        double d = sqrt( pow(x_vc[i] - x_o, 2) + pow(y_vc[i] - y_o, 2) +
                         pow(t_vc[i] - t_o, 2) ); // Distance to the simulation node

        if(d == 0)
        {
            out_ = z_vc[i];
            break;
        }
        sum_out += pow(1.0/d, 1.5)*z_vc[i];
        sum_det_out += pow(1.0/d, 1.5);

        out_ = sum_out/sum_det_out ;
    }
    sigma_idw = sum_det_out;

    return out_;
}


// Function to calculate the cumulative distribution function (CDF) of the standard normal distribution
double normalCDF(double z) {
    return 0.5 * (1.0 + erf(z / sqrt(2.0)));
}

// Function to calculate the z-score for a given confidence level
double getZScore(double confidence_level) {
    // Calculate the alpha (1 - confidence_level)
    double alpha = 1.0 - confidence_level;

    // Find z_alpha/2 (the z-score corresponding to the upper tail of the normal distribution)
    double z_alpha_2 = sqrt(2) * erfcl(alpha); // Using complementary error function inverse (erfcinv)
    return z_alpha_2;
}

// Function to calculate the credible interval for a given posterior mean and variance
vector<double> calculateCredibleInterval(double posterior_mean, double posterior_variance, double confidence_level) {
    // Compute the standard deviation from the variance
    double posterior_stddev = sqrt(posterior_variance);
    vector<double> out_VEC(2);

    // Calculate the z-score for the given confidence level
    double z_alpha_2 = getZScore(confidence_level);

    // Compute the credible interval (posterior mean ± z * posterior standard deviation)
    double lower_bound = posterior_mean - z_alpha_2 * posterior_stddev;
    double upper_bound = posterior_mean + z_alpha_2 * posterior_stddev;

    // Output the result
    //cout << "Credible Interval (" << confidence_level * 100 << "%): ["
    //         << lower_bound << ", " << upper_bound << "]" << endl;

    out_VEC[0] = lower_bound; out_VEC[1] = upper_bound;

    return out_VEC;
}


// Function to perform matrix-vector multiplication
vector<double> matVecMult(const vector<vector<double>> &A, const vector<double> &x) {
    int n = x.size();
    vector<double> result(n, 0.0);
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            result[i] += A[i][j] * x[j];
        }
    }
    return result;
}

// Function to compute dot product of two vectors
double dotProduct(const vector<double> &v1, const vector<double> &v2) {
    double sum = 0.0;
    for (size_t i = 0; i < v1.size(); i++) {
        sum += v1[i] * v2[i];
    }
    return sum;
}

// Function to perform vector subtraction
vector<double> vecSubtract(const vector<double> &v1, const vector<double> &v2) {
    vector<double> result(v1.size());
    for (size_t i = 0; i < v1.size(); i++) {
        result[i] = v1[i] - v2[i];
    }
    return result;
}

// Function to perform vector addition
vector<double> vecAdd(const vector<double> &v1, const vector<double> &v2, double alpha) {
    vector<double> result(v1.size());
    for (size_t i = 0; i < v1.size(); i++) {
        result[i] = v1[i] + alpha * v2[i];
    }
    return result;
}

// Function to scale a vector by a scalar
vector<double> scalarMult(double alpha, const vector<double> &v) {
    vector<double> result(v.size());
    for (size_t i = 0; i < v.size(); i++) {
        result[i] = alpha * v[i];
    }
    return result;
}

// Conjugate Gradient Method for solving Ax = b
vector<double> conjugateGradient(const vector<vector<double>> &A, const vector<double> &b, double tol, int maxIter) {
    int n = b.size();
    vector<double> x(n, 0.0); // Initial guess x = 0
    vector<double> r = b; // Initial residual r = b - Ax (Ax = 0 initially)
    vector<double> p = r; // Initial search direction
    double rsold = dotProduct(r, r);

    for (int i = 0; i < maxIter; i++) {
        vector<double> Ap = matVecMult(A, p);
        double alpha = rsold / dotProduct(p, Ap);
        x = vecAdd(x, p, alpha);
        r = vecSubtract(r, scalarMult(alpha, Ap));
        double rsnew = dotProduct(r, r);

        if (sqrt(rsnew) < tol) {
            break;
        }
        p = vecAdd(r, p, rsnew / rsold);
        rsold = rsnew;
    }
    return x;
}


const double EPSILON = 1e-10;  // Tolerance for small singular values

// Function to compute the transpose of a matrix
std::vector<std::vector<double>> transpose(const std::vector<std::vector<double>> &A) {
    int rows = A.size(), cols = A[0].size();
    std::vector<std::vector<double>> At(cols, std::vector<double>(rows, 0));
    for (int i = 0; i < rows; ++i)
        for (int j = 0; j < cols; ++j)
            At[j][i] = A[i][j];
    return At;
}

// Function to perform matrix multiplication
std::vector<std::vector<double>> multiply(const std::vector<std::vector<double>> &A, const std::vector<std::vector<double>> &B) {
    int rows = A.size(), cols = B[0].size(), inner = B.size();
    std::vector<std::vector<double>> C(rows, std::vector<double>(cols, 0));
    for (int i = 0; i < rows; ++i)
        for (int j = 0; j < cols; ++j)
            for (int k = 0; k < inner; ++k)
                C[i][j] += A[i][k] * B[k][j];
    return C;
}

// Function to compute the SVD of a 3x3 matrix using Jacobi method (simplified for symmetric A^T A)
void svd(const std::vector<std::vector<double>> &A, std::vector<std::vector<double>> &U, std::vector<std::vector<double>> &S, std::vector<std::vector<double>> &V) {
    int n = A.size();
    U = A;  // Initialize U as A

    // Initialize S as an identity matrix
    S.assign(n, std::vector<double>(n, 0));

    // Compute A^T * A
    std::vector<std::vector<double>> At = transpose(A);
    std::vector<std::vector<double>> AtA = multiply(At, A);

    // Compute eigenvalues of A^T A (approximate singular values squared)
    std::vector<double> sigma(n, 0);
    for (int i = 0; i < n; ++i)
        sigma[i] = AtA[i][i];  // Approximate by diagonal elements

    // Sort singular values (not implemented in full Jacobi method for simplicity)
    for (int i = 0; i < n; ++i)
        S[i][i] = std::sqrt(sigma[i]);

    // Compute approximate V matrix (not full eigenvector computation)
    V.assign(n, std::vector<double>(n, 0));
    for (int i = 0; i < n; ++i)
        V[i][i] = 1;  // Identity approximation
}

// Function to solve Ax = b using SVD
std::vector<double> solveSVD(const std::vector<std::vector<double>> &A, const std::vector<double> &b) {
    int n = A.size();

    // Compute SVD
    std::vector<std::vector<double>> U, S, V;
    svd(A, U, S, V);

    // Compute U^T * b
    std::vector<std::vector<double>> Ut = transpose(U);
    std::vector<std::vector<double>> Utb = multiply(Ut, {b});

    // Compute S⁻¹ * (U^T * b)
    std::vector<std::vector<double>> Sinv(n, std::vector<double>(n, 0));
    for (int i = 0; i < n; ++i)
        if (S[i][i] > EPSILON)
            Sinv[i][i] = 1.0 / S[i][i];

    std::vector<std::vector<double>> SinvUtb = multiply(Sinv, Utb);

    // Compute x = V * (S⁻¹ * U^T * b)
    std::vector<std::vector<double>> xMat = multiply(V, SinvUtb);

    // Convert result matrix to vector
    std::vector<double> x(n, 0);
    for (int i = 0; i < n; ++i)
        x[i] = xMat[i][0];

    return x;
}


// Mock function for Kriging calculation at a single point
double compute_kriging(double *variogram_par, double target_x, double target_y, double target_t) {
    // 1. Construct matrix A (n+1 x n+1) and vector b (n+1)
    
    
    
    // 2. Solve A * lambda = b
    // 3. Return weighted sum of known values
    return 1.23; // Placeholder result
}

int main(int argc, char **args) {
    PetscFunctionBeginUser;
    PetscCall(PetscInitialize(&argc, &args, NULL, NULL));
    MPI_Comm comm = PETSC_COMM_WORLD;
    PetscMPIInt rank, size;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &size);
    
    std::vector<PetscScalar> x1;
    std::vector<PetscScalar> y1;
    std::vector<PetscScalar> z1;
    std::vector<PetscScalar> time_vec1;


    std::string filename_ = "data.csv";
    std::vector<PetscScalar> x_data, y_data, z_data;
    PetscInt local_n = 0;
    PetscInt global_n = 0;

    const std::string filename = "data.bin";


        const std::string file_sim = "sim_grid.bin";
        std::ifstream inFile2(file_sim, std::ios::binary);
        if (inFile2.is_open()) {
            readVector(inFile2, x_SIM);
            //cout<<"DONE WITH THIS::: X.size() = "<<x_SIM.size()<<endl;
            readVector(inFile2, y_SIM);
            inFile2.close();
        }
        Uncertainty_SIM.resize(x_SIM.size());


        // 2. Read Vector back from Binary File
        

        cout<<"BEFORE::: SIZE OF VEC IS = "<<X1.size()<<endl;

        std::ifstream inFile(filename, std::ios::binary);

        if (inFile.is_open()) {
            readVector(inFile, x_global_vec);
            //cout<<"DONE WITH THIS::: X.size() = "<<x_global_vec.size()<<endl;
            readVector(inFile, y_global_vec);
            readVector(inFile, z_global_vec);
            readVector(inFile, t_global_vec);
            inFile.close();
        }

        if (inFile.is_open()) {
            readVector(inFile, x1);
            //cout<<"DONE WITH THIS::: X.size() = "<<x1.size()<<endl;
            readVector(inFile, y1);
            readVector(inFile, z1);
            readVector(inFile, time_vec1);
            inFile.close();
        }

        

        //cout<<"AFTER::: SIZE OF VEC IS = "<<x_global_vec.size()<<endl;
        //cout<<"FIRST POINT::: x = "<<x_global_vec[0] << " - y = " <<y_global_vec[0] << " - z = "<<z_global_vec[0]<<" - t = "<<t_global_vec[0]<<endl;
        global_n = x_global_vec.size();

    // 1. Read CSV on master (rank 0)
    /*
    if (rank == 0) {
    
        const std::string filename = "data.bin";


        const std::string file_sim = "sim_grid.bin";
        std::ifstream inFile2(file_sim, std::ios::binary);
        if (inFile2.is_open()) {
            readVector(inFile2, x_SIM);
            cout<<"DONE WITH THIS::: X.size() = "<<x_SIM.size()<<endl;
            readVector(inFile2, y_SIM);
            inFile2.close();
        }
        Uncertainty_SIM.resize(x_SIM.size());


        // 2. Read Vector back from Binary File
        

        cout<<"BEFORE::: SIZE OF VEC IS = "<<X1.size()<<endl;

        std::ifstream inFile(filename, std::ios::binary);
    
        if (inFile.is_open()) {
            readVector(inFile, x1);
            cout<<"DONE WITH THIS::: X.size() = "<<x1.size()<<endl;
            readVector(inFile, y1);
            readVector(inFile, z1);
            readVector(inFile, time_vec1);
            inFile.close();
        }

        if (inFile.is_open()) {
            readVector(inFile, x_global_vec);
            cout<<"DONE WITH THIS::: X.size() = "<<x1.size()<<endl;
            readVector(inFile, y_global_vec);
            readVector(inFile, z_global_vec);
            readVector(inFile, t_global_vec);
            inFile.close();
        }

        cout<<"AFTER::: SIZE OF VEC IS = "<<X1.size()<<endl;
        cout<<"FIRST POINT::: x = "<<x1[0] << " - y = " <<y1[0] << " - z = "<<z1[0]<<" - t = "<<time_vec1[0]<<endl;
        global_n = x1.size();
    } 

    // 2. Broadcast total number of rows
    MPI_Bcast(&global_n, 1, MPIU_INT, 0, comm);
    MPI_Bcast(x_global_vec.data(), x_global_vec.size() * sizeof(double), MPI_BYTE, 0, MPI_COMM_WORLD);
    MPI_Bcast(x_SIM.data(), x_SIM.size() * sizeof(double), MPI_BYTE, 0, MPI_COMM_WORLD);
    MPI_Bcast(y_global_vec.data(), y_global_vec.size() * sizeof(double), MPI_BYTE, 0, MPI_COMM_WORLD);
    MPI_Bcast(y_SIM.data(), y_SIM.size() * sizeof(double), MPI_BYTE, 0, MPI_COMM_WORLD);
    MPI_Bcast(z_global_vec.data(), z_global_vec.size() * sizeof(double), MPI_BYTE, 0, MPI_COMM_WORLD);
    MPI_Bcast(t_global_vec.data(), t_global_vec.size() * sizeof(double), MPI_BYTE, 0, MPI_COMM_WORLD); // This will cost in terms of communication so I want to be able to measure this cost */
    MPI_Barrier(MPI_COMM_WORLD);

    cout<<"AFTER 2::: SIZE OF VEC IS = "<<global_n<<endl;

    // 3. Create PETSc Vectors
    Vec X, Y, Z, Time_vec;
    VecCreate(comm, &X);
    VecSetSizes(X, PETSC_DECIDE, global_n);
    VecSetFromOptions(X);
    VecDuplicate(X, &Y);
    VecDuplicate(X, &Z);
    VecDuplicate(X, &Time_vec);

    // 4. Distribute data and populate vectors
    // This example uses a simple approach: rank 0 reads all, 
    // then sets values for all. For better performance with massive files,
    // use MPI-IO to read in parallel.
    if (rank == 0) {
        for (PetscInt i = 0; i < global_n; i++) {
            VecSetValues(X, 1, &i, &x_global_vec[i], INSERT_VALUES);
            VecSetValues(Y, 1, &i, &y_global_vec[i], INSERT_VALUES);
            VecSetValues(Z, 1, &i, &z_global_vec[i], INSERT_VALUES);
            VecSetValues(Time_vec, 1, &i, &t_global_vec[i], INSERT_VALUES);
        }
    }

    // 5. Assemble vectors
    VecAssemblyBegin(X); VecAssemblyEnd(X);
    VecAssemblyBegin(Y); VecAssemblyEnd(Y);
    VecAssemblyBegin(Z); VecAssemblyEnd(Z);
    VecAssemblyBegin(Time_vec); VecAssemblyEnd(Time_vec);
    

    //cout<<"AFTER 5::: SIZE OF VEC IS = "<<global_n<<endl;
    

    // 6: View vectors
    //VecView(X, PETSC_VIEWER_STDOUT_WORLD);
    /* This block bellow can be looked-up for performance since we have models for broadcasting */
    //if (rank == 0) { /* Initialize points... */ }
    
    
    //cout<<"AFTER 6::: SIZE OF VEC IS = "<<global_n<<endl;
    

    /* STEP 1: LAG DISTANCE RESOLUTION */
    double Mx = mean_value(x_global_vec.data(), x_global_vec.size()),
            My = mean_value(y_global_vec.data(), y_global_vec.size()),
            Mz = mean_value(z_global_vec.data(), z_global_vec.size()),
            Sx = standard_deviation(x_global_vec.data(), Mx, x_global_vec.size()),
            Sy = standard_deviation(y_global_vec.data(), My, y_global_vec.size()),
            Sz = standard_deviation(z_global_vec.data(), Mz, z_global_vec.size());


    for(int i = 0; i < x_global_vec.size(); i++)
    {
        x_global_vec[i] = (x_global_vec[i] - Mx)/Sx;
        y_global_vec[i] = (y_global_vec[i] - My)/Sy;
        //z_global_vec[i] = (z_global_vec[i] - Mz)/Sz;
    }

    
    /* Using the variogram parameters to make the kriging matrix */
    vector<double> modele_parametre(3);
    VariogramType final_type;
    if(rank == 0)
    { 
        std::ifstream outFile("out.bin", std::ios::binary);
        
        if (outFile.is_open()) {
            // Example for Vector 1 (int)
            //size_t size1 = X.size();
            outFile.read(reinterpret_cast<char*>(&final_type), sizeof(VariogramType));
            outFile.read(reinterpret_cast<char*>(modele_parametre.data()), 3 * sizeof(double));

            outFile.close();
        } 
    }
    MPI_Bcast(modele_parametre.data(), 3 * sizeof(double), MPI_BYTE, 0, MPI_COMM_WORLD);
    MPI_Bcast(&final_type, sizeof(VariogramType), MPI_BYTE, 0, MPI_COMM_WORLD);
    MPI_Barrier(MPI_COMM_WORLD);

    SpaceTime_Var_Par.resize(4);
    SpaceTime_Var_Par[0] = modele_parametre[0]; // Nugget
    SpaceTime_Var_Par[3] = modele_parametre[1]; // Sill
    SpaceTime_Var_Par[1] = modele_parametre[2]; // Ranged
    SpaceTime_Var_Par[2] = int(final_type); // Type
    //cout<<"Variogram parameters = "<<SpaceTime_Var_Par[0]<<" "<<SpaceTime_Var_Par[1]<<" "<<SpaceTime_Var_Par[2]<<" "<<SpaceTime_Var_Par[3]<<endl;
    // On recuppere le variogramme experimental du fichier
    /*
    FILE *input_1_ag = fopen("", "rb");
    VariogramType type_vario;
    fread(&type_vario, sizeof(VariogramType), 1, input_1_ag);

    double modele_parameter_ag[3];
    fread(&modele_parameter_ag, sizeof(double), 3, input_1_ag);
    fclose(input_1_ag); */
    //cout<<"AFTER 7::: SIZE OF VEC IS = "<<global_n<<endl;
    //vector<vector<double> > Cov_Mat_Str = Preparing_Cov_Mat(x_global_vec, y_global_vec, t_global_vec); // OK WE ARE HAVING A PROBLEM HERE 

    // Distribute 10 points across available processes
    int points_per_rank = x_SIM.size() / size;
    int start = rank * points_per_rank;
    int end = (rank == size - 1) ? x_SIM.size() : start + points_per_rank;
    //cout<<"end is "<<end<<endl; 

    /*int n = x_SIM.size();
    int points_per_rank = n / size;
    int start = rank * points_per_rank;
    int end = (rank == size - 1) ? n : start + points_per_rank;
    int local_count = end - start; */

    // 1. Allocate only what you need
    /*std::vector<double> local_results(local_count); 

    for (int i = 0; i < local_count; i++) {
        //local_results[i] = 1.0; // Use local index 0 to local_count
        vector<double> k_o = Preparing_K_o_Mat_1(x_global_vec, y_global_vec, t_global_vec, x_SIM[i], y_SIM[i], 2008.0); // time_grid_seasonal[i]); // OK WE ARE HAVING A PROBLEM HERE 

        //local_results[i - start] = 1.0; //compute_kriging((double)i, (double)i);
        local_results[i] = sgs_okplus_spacetime(i, i, Cov_Mat_Str, k_o);
    } */

    // 2. Prepare Gather parameters (only root needs these populated)
    /*std::vector<int> counts(size, 0); 
    std::vector<int> displacements(size, 0);
    if (rank == 0) {
        for (int i = 0; i < size; i++) {
            int r_start = i * points_per_rank;
            int r_end = (i == size - 1) ? n : r_start + points_per_rank;
            counts[i] = r_end - r_start;
            displacements[i] = r_start;
        }
    }

    // 3. Use Gatherv to handle unequal chunks
    std::vector<double> results(rank == 0 ? n : 0);
    
    MPI_Gatherv(local_results.data(), local_count, MPI_DOUBLE,
                results.data(), counts.data(), displacements.data(), 
                MPI_DOUBLE, 0, MPI_COMM_WORLD); */
    //MPI_Barrier(MPI_COMM_WORLD); 
    //cout<<"AFTER 9::: SIZE OF VEC IS = "<<global_n<<endl;           
    
    vector<double> local_results(x_SIM.size()), results(x_SIM.size());
    for (int i = start; i < end; i++) {
        vector<vector<double> > Cov_Mat_Str = Preparing_Cov_Mat(x_global_vec, y_global_vec, t_global_vec); // OK WE ARE HAVING A PROBLEM HERE 

        // Example coordinates for target points
        vector<double> k_o = Preparing_K_o_Mat_1(x_global_vec, y_global_vec, t_global_vec, x_SIM[i], y_SIM[i], 2008.0); // time_grid_seasonal[i]); // OK WE ARE HAVING A PROBLEM HERE 

        //local_results[i - start] = 1.0; //compute_kriging((double)i, (double)i);
        local_results[i - start] = sgs_okplus_spacetime(i - start, i, Cov_Mat_Str, k_o);
    }
    MPI_Barrier(MPI_COMM_WORLD); 
    //cout<<"AFTER 8::: SIZE OF VEC IS = "<<global_n<<endl;
    // Collect all results to Rank 0
    MPI_Gather(local_results.data(), points_per_rank, MPI_DOUBLE, 
               results.data(), points_per_rank, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    MPI_Barrier(MPI_COMM_WORLD); 

    std::ofstream outFile("out_GRID.bin", std::ios::binary);
    
    /* if (rank == 0) {
        for (int i = 0; i < x_SIM.size(); i++) {
            cout<<"Point : "<<i<< "| Estimate: "<<results[i]<<endl;
        } */
        
        

    if (outFile.is_open()) {
        // Example for Vector 1 (int)
        size_t size1 = x_SIM.size();
        outFile.write(reinterpret_cast<const char*>(&size1), sizeof(size1));
        outFile.write(reinterpret_cast<const char*>(&x_SIM[0]), size1 * sizeof(double));

        // Example for Vector 2 (float)
        outFile.write(reinterpret_cast<const char*>(&size1), sizeof(size1));
        outFile.write(reinterpret_cast<const char*>(&y_SIM[0]), size1 * sizeof(double));

        // Example for Vector 3 (double)
        outFile.write(reinterpret_cast<const char*>(&size1), sizeof(size1));
        outFile.write(reinterpret_cast<const char*>(&results[0]), size1 * sizeof(double));

        outFile.close();
    }
    }
    cout<<"AFTER 10::: SIZE OF VEC IS = "<<global_n<<endl;
    

    // 6. Cleanup
    VecDestroy(&X);
    VecDestroy(&Y);
    VecDestroy(&Z);
    PetscFinalize();
    return 0;
}


double evalFnc_(vector<double> chrom1, double &h_in)
{
    //Same as the previous but using the covariogram instead of the variogram
    double Co = chrom1[0] ;
    double C = chrom1[1];
    double Ra = chrom1[2] ;
    //Eval function
    /* Switch on model type to compute value of variogram */
    int indxMdl = int(chrom1[3]) ;

    switch (indxMdl) {
    case 0:
    {
        // Gauss-Markov
        return (1.0 + (h_in/Ra) -
                (0.5*(h_in/Ra)*(h_in/Ra)))*
                   exp(-3.0f*(h_in/Ra))*(Co -C) + C ;
    }
    break;
    case 1:
    {
        // Penta-Sperical
        if( h_in <= Ra )
        {
            return  ( -15.0/8.0*(h_in/Ra) +
                    5.0/4.0*(h_in/Ra)*(h_in/Ra)*(h_in/Ra) -
                    3.0/8.0*(h_in/Ra)*(h_in/Ra)*(h_in/Ra)*(h_in/Ra)*(h_in/Ra))*(Co- C) + C  ;
        }else{
            return C ;
        }

    }
    break;
    case 2:
    {
        //Spheric model
        if( h_in <= Ra )
        {
            return ( 1.5f*(h_in/Ra) - 0.5f*(h_in/Ra)*(h_in/Ra)*(h_in/Ra) )*(C - Co) + Co  ;
        }else{
            return C ;
        }
    }
    break;
    case 3:
    {
        //Exponential model
        return  (exp(-3.0f*(h_in/Ra)))*(Co - C) + C;
    }
    break;
    case 5:
    {
        //Gaussian model
        return  (exp(-3.0f*(h_in/Ra)*(h_in/Ra)))*(Co - C) + C ;
    }
    break;
    case 6:
    {
        //Gauss-Markov Covariance model
        return  Co*(1 + ((h_in)/Ra) - 0.5*(((h_in)/Ra))*(((h_in)/Ra)) )*(exp(-3.0f*(h_in/Ra))) ;
    }
    break;

    default:
        break;
    }
}


double mean_value(double *x, int nx)
{
    double out_ = 0.0;
    // Used to compute the sample mean
    for(int i = 0; i < nx; i++)
    {
        out_ += x[i]/nx;
    }

    return out_;
}

double standard_deviation(double *x, double mx, int nx)
{
    // Used to compute the sample variance
    double out_ = 0.0;
    for(int i = 0; i < nx; i++)
    {
        out_ += pow(x[i] - mx, 2) / (nx-1);
    }

    return sqrt(out_);
}

double min_value(double *x, int nx)
{
    // Used to compute the min value of a vector (a huge one)
    double out_ = x[0];
    for(int i = 0; i < nx; i++)
    {
        if(out_ < x[i])
            out_ = x[i];
    }

    return out_;
}

double max_value(double *x, int nx)
{
    // Used to compute the max value of a vector (a huge one)
    double out_ = x[0];
    for(int i = 0; i < nx; i++)
    {
        if(out_ > x[i])
            out_ = x[i];
    }

    return out_;
}

/*

void sgs_okplus_spacetime_(double h_, int pos_vec, int thread_id, vector<vector<vector<double> > > K_in, vector<vector<double> > k_in)
{
    // Solve Ax = b using SVD
    //qDebug()<<"0:: FIN MON FRERE!!!!!!!!";
    vector<vector<double> > kriging_Coef(K_in.size());
    for(int i = 0; i < kriging_Coef.size(); i++)
    {
        kriging_Coef[i] =  conjugateGradient(K_in[i], k_in[i]);
    }
    //qDebug()<<"0::1 FIN MON FRERE!!!!!!!!";
    //qDebug()<<"sX = "<<kriging_Coef;

    //READING THE FIRST ROW IN THE COVARIANCE MATRIX

    //Variance of kriging
    // double krig_Variance = -K_in[0][0];
    vector<double> krig_Variance(K_in.size());
    for(int i = 0; i < K_in.size(); i++)
    {
        krig_Variance[i] = -kriging_Coef[i][ kriging_Coef[i].size()-1 ];
        for(int j = 0; j < kriging_Coef[i].size() - 1; j++)
        {
            krig_Variance[i] += kriging_Coef[i][j]*k_in[i][j];
        }
    }

    vector<vector<double> > Lambda_Vec(K_in.size());
    //double sum_Coeff = 0.0;
    for(int i = 0; i < Lambda_Vec.size(); i++)
    {
        Lambda_Vec[i].resize(kriging_Coef[i].size()-1);
        for(int j = 0; j < Lambda_Vec[i].size(); j++)
        {
            Lambda_Vec[i][j] = kriging_Coef[i][j];
        }
        //sum_Coeff += kriging_Coef[i];
    }


    vector<double> Prior_Mean(K_in.size());
    //QVector<double> z_loca = List_z_local[pos_vec];
    for(int i = 0; i < Prior_Mean.size(); i++)
    {
        Prior_Mean[i] = 0.0;
        for(int j = 0; j < Lambda_Vec[i].size(); j++)
        {
            Prior_Mean[i] += Lambda_Vec[i][j]*z_global_vec[i][j];
        }

    }
    //cout<<" :::: Posterior here "<<thread_id<<" is : "<<Prior_Mean<<" ||| Post-Variance is :  "<< krig_Variance  <<endl;

    double post_variance = 0.0;
    for(int i = 0; i < krig_Variance.size(); i++)
    {
        post_variance += 1.0/krig_Variance[i];
    }
    post_variance = 1.0/post_variance;


    double post_mean = 0.0;
    for(int i = 0; i < krig_Variance.size(); i++)
    {
        post_mean += Prior_Mean[i]/krig_Variance[i];
    }
    post_mean = post_mean*post_variance ;

    //qDebug()<<"variance de krigeage est egale a = "<<post_variance<<" and the posterior mean is = "<<post_mean;
    // POsterior parametres
    grid_to_simulate[pos_vec][2] = post_mean;


    //sortByOrder("crescent", Sample_IN_Sv.data(), Sample_IN_Sv.size());
    //z_simulate[pos_vec] =(minOf(Sample_IN_Sv.data(), Sample_IN_Sv.size()) +maxOf(Sample_IN_Sv.data(), Sample_IN_Sv.size()))/2 ; // post_mean;
    //z_simulate[pos_vec] = Sample_IN_Sv[int(Sample_IN_Sv.size()/2)] ; // post_mean;
    if(isnan(post_mean))
    {
        grid_to_simulate[pos_vec][2] = 0; //z_IN2[k];
    }

}

*/
double sgs_okplus_spacetime(int pos_vec, int thread_id, vector<vector<double> > K_in, vector<double> k_in)
{
    // Solve Ax = b using SVD
    //qDebug()<<"0:: FIN MON FRERE!!!!!!!!";
    vector<double> kriging_Coef;
    kriging_Coef =  conjugateGradient(K_in, k_in);
    
    //qDebug()<<"0::1 FIN MON FRERE!!!!!!!!";
    //qDebug()<<"sX = "<<kriging_Coef;

    //READING THE FIRST ROW IN THE COVARIANCE MATRIX

    //Variance of kriging
    // double krig_Variance = -K_in[0][0];
    double krig_Variance;
    krig_Variance = -kriging_Coef[ kriging_Coef.size()-1 ];
        for(int j = 0; j < kriging_Coef.size() - 1; j++)
        {
            krig_Variance += kriging_Coef[j]*k_in[j];
        }

    vector<double> Lambda_Vec(kriging_Coef.size() - 1);
    //double sum_Coeff = 0.0;
    for(int i = 0; i < Lambda_Vec.size(); i++)
    {
        Lambda_Vec[i] = kriging_Coef[i];
        //sum_Coeff += kriging_Coef[i];
    }


    double Prior_Mean = 0.0;
    //QVector<double> z_loca = List_z_local[pos_vec];
    for(int i = 0; i < Lambda_Vec.size(); i++)
    {
        Prior_Mean += Lambda_Vec[i]*z_global_vec[i];
    }
    //cout<<" :::: Posterior here "<<thread_id<<" is : "<<Prior_Mean<<" ||| Post-Variance is :  "<< krig_Variance  <<endl;

    double post_variance = 0.0;
    post_variance += (1.0 +  1.0/krig_Variance);
    post_variance = 1.0/post_variance;


    double post_mean = 0.0;
    post_mean += (Prior_Mean/krig_Variance) + (rand());
    post_mean = post_mean*post_variance ;

//qDebug()<<"variance de krigeage est egale a = "<<post_variance<<" and the posterior mean is = "<<post_mean;
    // POsterior parametres
    Uncertainty_SIM[pos_vec] = post_variance ; //post_mean;


    //sortByOrder("crescent", Sample_IN_Sv.data(), Sample_IN_Sv.size());
    //z_simulate[pos_vec] =(minOf(Sample_IN_Sv.data(), Sample_IN_Sv.size()) +maxOf(Sample_IN_Sv.data(), Sample_IN_Sv.size()))/2 ; // post_mean;
    //z_simulate[pos_vec] = Sample_IN_Sv[int(Sample_IN_Sv.size()/2)] ; // post_mean;
    if(isnan(post_mean))
    {
        return 0; //z_IN2[k];
    }else{
        return Prior_Mean;
    }

}
