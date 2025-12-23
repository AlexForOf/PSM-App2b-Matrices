#include <iostream>
#include <vector>
#include <cmath>
#include <iomanip>

using namespace std;

using Matrix = vector<vector<double>>;

void printMatrix(const Matrix &m, const string &name = "Matrix")
{
    if (!name.empty())
    {
        cout << "--- " << name << " ---" << endl;
    }

    for (const auto &row : m)
    {
        for (double val : row)
        {
            if (abs(val) < 1e-9)
                val = 0.0;

            cout << setw(12) << fixed << setprecision(5) << val;
        }
        cout << endl;
    }
    cout << endl;
}

Matrix createAugmentedMatrix(const Matrix &A)
{
    int n = A.size();
    Matrix augmented(n, vector<double>(2 * n, 0.0));

    for (int i = 0; i < n; ++i)
    {
        for (int j = 0; j < n; ++j)
        {
            augmented[i][j] = A[i][j];
        }
    }

    for (int i = 0; i < n; ++i)
    {
        augmented[i][i + n] = 1.0;
    }

    return augmented;
}

Matrix inverseMatrix(const Matrix &A)
{

    int n = A.size();
    auto augmented = createAugmentedMatrix(A);

    for (int k = 0; k < n; ++k)
    {
        double pivotRow = k;
        double maxVal = augmented[k][k];

        for (int i = k; i < n; ++i)
        {
            if (abs(augmented[i][k]) > maxVal)
            {
                maxVal = abs(augmented[i][k]);
                pivotRow = i;
            }
        }

        if (maxVal < 1e-9)
        {
            throw runtime_error("Matrix is Singular (cannot be inverted).");
        }

        swap(augmented[k], augmented[pivotRow]);

        double pivotValue = augmented[k][k];

        for (int i = 0; i < n * 2; ++i)
        {
            augmented[k][i] /= pivotValue;
        }

        for (int i = 0; i < n; ++i)
        {
            if (i == k)
                continue;

            double factor = augmented[i][k];

            for (int j = 0; j < n * 2; ++j)
            {
                augmented[i][j] = augmented[i][j] - (factor * augmented[k][j]);
            }
        }
    }

    Matrix inverse(n, vector<double>(n));
    for (int i = 0; i < n; i++)
    {
        for (int j = 0; j < n; j++)
        {
            inverse[i][j] = augmented[i][j + n];
        }
    }

    return inverse;
}

Matrix multiplyMatrices(const Matrix &A, const Matrix &B)
{
    int n = A.size();
    Matrix result(n, vector<double>(n, 0.0));
    for (int i = 0; i < n; ++i)
    {
        for (int j = 0; j < n; ++j)
        {
            double sum = 0.0;
            for (int k = 0; k < n; ++k)
            {
                sum += A[i][k] * B[k][j];
            }
            result[i][j] = sum;
        }
    }

    return result;
}

bool isIdentity(const Matrix &A, double tol = 1e-9)
{
    int n = A.size();
    for (int i = 0; i < n; ++i)
    {
        for (int j = 0; j < n; ++j)
        {
            if (i == j && abs(A[i][j] - 1.0) > tol)
            {
                return false;
            }

            if (i != j && abs(A[i][j]) > tol)
            {
                return false;
            }
        }
    }

    return true;
}

int main()
{
    Matrix A = {
        {4.0, 1.0, 2.0, -3.0},
        {-3.0, 3.0, -1.0, 4.0},
        {-1.0, 2.0, 5.0, 1.0},
        {5.0, 4.0, 3.0, -1.0}};

    cout << "--- 1. Input Matrix A ---" << endl;
    printMatrix(A);

    try
    {
        cout << "\n--- 2. Calculated Inverse A^-1 ---" << endl;
        Matrix A_inv = inverseMatrix(A);

        printMatrix(A_inv, "Inverse");

        cout << "\n--- 3. Verification (A * A^-1) ---" << endl;
        Matrix result = multiplyMatrices(A, A_inv);
        printMatrix(result, "Multiplied");

        if (isIdentity(result))
        {
            cout << "\n[SUCCESS] The result is the Identity Matrix." << endl;
        }
        else
        {
            cout << "\n[WARNING] Verification failed. Result is not Identity." << endl;
        }
    }
    catch (const exception &e)
    {
        cerr << "\n[ERROR] " << e.what() << endl;
    }
    cout << "\nPress Enter to exit...";
    cin.ignore();
    cin.get();
    return 0;
}