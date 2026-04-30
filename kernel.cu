//[aluthged@eildev3 thinclient_drives]$ nvcc -o simple2 simple2.cu -I/path/to/cudss/include -L/path/to/cudss/lib -lcusolver -lcusparse -lcudss -arch=sm_70
//[aluthged@eildev3 thinclient_drives]$ ./simple3
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>
#include <cuda_runtime.h>
#include "cudss.h"
#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <sstream>
#include <cassert>
#include <chrono>
#include <limits.h>

/*
    a system of linear algebraic equations with a sparse matrix:
                                Ax = b,
    where:
        A is the sparse input matrix,
        b is the (dense) right-hand side vector (or a matrix),
        x is the (dense) solution vector (or a matrix).

        free(csr_offsets_h); \
        free(csr_columns_h); \
        free(csr_values_h); \
        free(b_values_h); \
*/

double pi = 3.141592654;

#define CUDSS_EXAMPLE_FREE \
    do { \
        cudaFree(csr_offsets_d); \
        cudaFree(csr_columns_d); \
        cudaFree(csr_values_d); \
        cudaFree(x_values_d); \
        cudaFree(b_values_d); \
        cudaFree(values_new_d);\
        free(x_values_h); \
    } while(0);

#define CUDA_CALL_AND_CHECK(call, msg) \
    do { \
        cuda_error = call; \
        if (cuda_error != cudaSuccess) { \
            printf("Example FAILED: CUDA API returned error = %d, details: " #msg "\n", cuda_error); \
            CUDSS_EXAMPLE_FREE; \
            return -1; \
        } \
    } while(0);

#define CUDSS_CALL_AND_CHECK(call, status, msg) \
    do { \
        status = call; \
        if (status != CUDSS_STATUS_SUCCESS) { \
            printf("Example FAILED: CUDSS call ended unsuccessfully with status = %d, details: " #msg "\n", status); \
            CUDSS_EXAMPLE_FREE; \
            return -2; \
        } \
    } while(0);

int ReadbigY(std::vector<double>& oneDArray, const std::string& filename) {
    // Open the file
    std::ifstream file(filename);

    // Check if the file is open
    if (!file.is_open()) {
        std::cerr << "Error opening file: " << filename << std::endl;
        return 1;
    }

    // Read each line from the file
    std::string line;
    int lineNum = 0;
    while (std::getline(file, line)) {
        ++lineNum;

        // Create a stringstream to parse the line
        std::stringstream ss(line);

        // Read the first number in the line
        double num;
        if (ss >> num) {
            oneDArray.push_back(num);
        }
        else {
            std::cerr << "Error in line " << lineNum << ": Empty line or invalid format in file." << std::endl;
            return 1;
        }

        // Read the rest of the numbers separated by commas
        char comma;
        while (ss >> comma >> num) {
            oneDArray.push_back(num);

            // Check for a comma, and ignore it
            if (comma != ',') {
                std::cerr << "Error in line " << lineNum << ": Invalid format in file." << std::endl;
                return 1;
            }
        }
    }

    // Close the file
    file.close();

    return 0;
}

int ReadbigY_int(std::vector<int>& oneDArray, const std::string& filename) {
    // Open the file
    std::ifstream file(filename);

    // Check if the file is open
    if (!file.is_open()) {
        std::cerr << "Error opening file: " << filename << std::endl;
        return 1;
    }

    // Read each line from the file
    std::string line;
    int lineNum = 0;
    while (std::getline(file, line)) {
        ++lineNum;

        // Create a stringstream to parse the line
        std::stringstream ss(line);

        // Read the first number in the line
        double num;
        if (ss >> num) {
            oneDArray.push_back(num);
        }
        else {
            std::cerr << "Error in line " << lineNum << ": Empty line or invalid format in file." << std::endl;
            return 1;
        }

        // Read the rest of the numbers separated by commas
        char comma;
        while (ss >> comma >> num) {
            oneDArray.push_back(num);

            // Check for a comma, and ignore it
            if (comma != ',') {
                std::cerr << "Error in line " << lineNum << ": Invalid format in file." << std::endl;
                return 1;
            }
        }
    }

    // Close the file
    file.close();

    return 0;
}

//This code is used to read the csv file and store the results in a two dimensional array.
void matrixRead(const std::string& filename, std::vector<double>& dataArray) {
    std::ifstream inputFile; // Replace with the actual file path
    inputFile.open(filename);
    std::string line;

    while (std::getline(inputFile, line)) {
        std::istringstream ss(line);
        std::string cell;

        while (std::getline(ss, cell, ',')) {
            dataArray.push_back(std::stod(cell));
        }
    }
    inputFile.close(); // Close the file when done
}

typedef struct
{
    int Af, At, Bf, Bt, Cf, Ct;
    double Z1, h1, Z0, h0, remain1, remain0;
    int tau1, tau0, start, head1, head0;
    double T11, T12, T13, T21, T22, T23, T31, T32, T33;
    double iT11, iT12, iT13, iT21, iT22, iT23, iT31, iT32, iT33;
    double Ik1, Im1, Ik2, Im2, Ik0, Im0;
}
TX_value;

__global__ void TxLinePre(int Tx_size, TX_value* Tx, double* I2)
{
    int idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx < Tx_size)
    {
        double Ik0 = Tx[idx].Ik0;
        double Ik1 = Tx[idx].Ik1;
        double Ik2 = Tx[idx].Ik2;
        double Im0 = Tx[idx].Im0;
        double Im1 = Tx[idx].Im1;
        double Im2 = Tx[idx].Im2;

        double Ia1 = Tx[idx].T11 * Ik1 + Tx[idx].T12 * Ik2 + Tx[idx].T13 * Ik0;
        double Ia2 = Tx[idx].T11 * Im1 + Tx[idx].T12 * Im2 + Tx[idx].T13 * Im0;
        double Ib1 = Tx[idx].T21 * Ik1 + Tx[idx].T22 * Ik2 + Tx[idx].T23 * Ik0;
        double Ib2 = Tx[idx].T21 * Im1 + Tx[idx].T22 * Im2 + Tx[idx].T23 * Im0;
        double Ic1 = Tx[idx].T31 * Ik1 + Tx[idx].T32 * Ik2 + Tx[idx].T33 * Ik0;
        double Ic2 = Tx[idx].T31 * Im1 + Tx[idx].T32 * Im2 + Tx[idx].T33 * Im0;

        int Afrm = Tx[idx].Af;
        int Ato = Tx[idx].At;
        int Bfrm = Tx[idx].Bf;
        int Bto = Tx[idx].Bt;
        int Cfrm = Tx[idx].Cf;
        int Cto = Tx[idx].Ct;
        atomicAdd(&I2[Afrm], -Ia1);
        atomicAdd(&I2[Ato], -Ia2);
        atomicAdd(&I2[Bfrm], -Ib1);
        atomicAdd(&I2[Bto], -Ib2);
        atomicAdd(&I2[Cfrm], -Ic1);
        atomicAdd(&I2[Cto], -Ic2);
    }
    __syncthreads();
}

__global__ void TxLinePost(int Tx_size, TX_value* Tx, double dt, double* V, double* hCur)
{
    int idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx < Tx_size)
    {
        int Af = Tx[idx].Af;
        int At = Tx[idx].At;
        double Va1 = V[Af];
        double Va2 = V[At];
        int Bf = Tx[idx].Bf;
        int Bt = Tx[idx].Bt;
        double Vb1 = V[Bf];
        double Vb2 = V[Bt];
        int Cf = Tx[idx].Cf;
        int Ct = Tx[idx].Ct;
        double Vc1 = V[Cf];
        double Vc2 = V[Ct];

        double Vp1 = Tx[idx].iT11 * Va1 + Tx[idx].iT12 * Vb1 + Tx[idx].iT13 * Vc1;
        double Vp2 = Tx[idx].iT11 * Va2 + Tx[idx].iT12 * Vb2 + Tx[idx].iT13 * Vc2;
        double Vn1 = Tx[idx].iT21 * Va1 + Tx[idx].iT22 * Vb1 + Tx[idx].iT23 * Vc1;
        double Vn2 = Tx[idx].iT21 * Va2 + Tx[idx].iT22 * Vb2 + Tx[idx].iT23 * Vc2;
        double V01 = Tx[idx].iT31 * Va1 + Tx[idx].iT32 * Vb1 + Tx[idx].iT33 * Vc1;
        double V02 = Tx[idx].iT31 * Va2 + Tx[idx].iT32 * Vb2 + Tx[idx].iT33 * Vc2;

        double Z1 = Tx[idx].Z1;
        double Z0 = Tx[idx].Z0;
        double h1 = Tx[idx].h1;
        double h0 = Tx[idx].h0;

        double Ik1 = Tx[idx].Ik1;
        double Im1 = Tx[idx].Im1;
        double ik1 = Vp1 / Z1 + Ik1;
        double im1 = Vp2 / Z1 + Im1;
        double Ik1p = ((1 + h1) / 2) * ((-1 / Z1) * Vp2 - h1 * im1) + ((1 - h1) / 2) * ((-1 / Z1) * Vp1 - h1 * ik1);
        double Im1p = ((1 + h1) / 2) * ((-1 / Z1) * Vp1 - h1 * ik1) + ((1 - h1) / 2) * ((-1 / Z1) * Vp2 - h1 * im1);

        double Ik2 = Tx[idx].Ik2;
        double Im2 = Tx[idx].Im2;
        double ik2 = Vn1 / Z1 + Ik2;
        double im2 = Vn2 / Z1 + Im2;
        double Ik2p = ((1 + h1) / 2) * ((-1 / Z1) * Vn2 - h1 * im2) + ((1 - h1) / 2) * ((-1 / Z1) * Vn1 - h1 * ik2);
        double Im2p = ((1 + h1) / 2) * ((-1 / Z1) * Vn1 - h1 * ik2) + ((1 - h1) / 2) * ((-1 / Z1) * Vn2 - h1 * im2);

        double Ik0 = Tx[idx].Ik0;
        double Im0 = Tx[idx].Im0;
        double ik0 = V01 / Z0 + Ik0;
        double im0 = V02 / Z0 + Im0;
        double Ik0p = ((1 + h0) / 2) * ((-1 / Z0) * V02 - h0 * im0) + ((1 - h0) / 2) * ((-1 / Z0) * V01 - h0 * ik0);
        double Im0p = ((1 + h0) / 2) * ((-1 / Z0) * V01 - h0 * ik0) + ((1 - h0) / 2) * ((-1 / Z0) * V02 - h0 * im0);

        int st = Tx[idx].start;
        int sp = Tx[idx].tau1;
        int s0 = Tx[idx].tau0;
        double remain1 = Tx[idx].remain1;
        double remain0 = Tx[idx].remain0;

        Tx[idx].Ik1 = hCur[st + 1 * sp - 2] + remain1 * (hCur[st + 1 * sp - 1] - hCur[st + 1 * sp - 2]);
        Tx[idx].Ik2 = hCur[st + 3 * sp - 2] + remain1 * (hCur[st + 3 * sp - 1] - hCur[st + 3 * sp - 2]);
        Tx[idx].Ik0 = hCur[st + 4 * sp + s0 - 2] + remain0 * (hCur[st + 4 * sp + s0 - 1] - hCur[st + 4 * sp + s0 - 2]);
        Tx[idx].Im1 = hCur[st + 2 * sp - 2] + remain1 * (hCur[st + 2 * sp - 1] - hCur[st + 2 * sp - 2]);
        Tx[idx].Im2 = hCur[st + 4 * sp - 2] + remain1 * (hCur[st + 4 * sp - 1] - hCur[st + 4 * sp - 2]);
        Tx[idx].Im0 = hCur[st + 4 * sp + 2 * s0 - 2] + remain0 * (hCur[st + 4 * sp + 2 * s0 - 1] - hCur[st + 4 * sp + 2 * s0 - 2]);

        for (int a = 1; a < sp; a++) {
            hCur[st + sp - a] = hCur[st + sp - a - 1];
            hCur[st + 2 * sp - a] = hCur[st + 2 * sp - a - 1];
            hCur[st + 3 * sp - a] = hCur[st + 3 * sp - a - 1];
            hCur[st + 4 * sp - a] = hCur[st + 4 * sp - a - 1];
        }

        for (int a = 1; a < s0; a++) {
            hCur[st + 4 * sp + s0 - a] = hCur[st + 4 * sp + s0 - a - 1];
            hCur[st + 4 * sp + 2 * s0 - a] = hCur[st + 4 * sp + 2 * s0 - a - 1];
        }

        //int head1 = Tx[idx].head1;
        //int head0 = Tx[idx].head0;

        //// --- Retrieve delayed (interpolated) values ---
        //int pos1a = (head1 - 2 + sp) % sp;
        //int pos1b = (head1 - 1 + sp) % sp;
        //int pos0a = (head0 - 2 + s0) % s0;
        //int pos0b = (head0 - 1 + s0) % s0;

        //Tx[idx].Ik1 = hCur[st + pos1a] + remain1 * (hCur[st + pos1b] - hCur[st + pos1a]);
        //Tx[idx].Im1 = hCur[st + sp + pos1a] + remain1 * (hCur[st + sp + pos1b] - hCur[st + sp + pos1a]);
        //Tx[idx].Ik2 = hCur[st + 2 * sp + pos1a] + remain1 * (hCur[st + 2 * sp + pos1b] - hCur[st + 2 * sp + pos1a]);
        //Tx[idx].Im2 = hCur[st + 3 * sp + pos1a] + remain1 * (hCur[st + 3 * sp + pos1b] - hCur[st + 3 * sp + pos1a]);
        //Tx[idx].Ik0 = hCur[st + 4 * sp + pos0a] + remain0 * (hCur[st + 4 * sp + pos0b] - hCur[st + 4 * sp + pos0a]);
        //Tx[idx].Im0 = hCur[st + 4 * sp + s0 + pos0a] + remain0 * (hCur[st + 4 * sp + s0 + pos0b] - hCur[st + 4 * sp + s0 + pos0a]);

        //// --- Store new values at circular head position ---
        //hCur[st + head1] = Ik1p;
        //hCur[st + sp + head1] = Im1p;
        //hCur[st + 2 * sp + head1] = Ik2p;
        //hCur[st + 3 * sp + head1] = Im2p;
        //hCur[st + 4 * sp + head0] = Ik0p;
        //hCur[st + 4 * sp + s0 + head0] = Im0p;

        //// --- Advance circular indices ---
        //Tx[idx].head1 = (head1 + 1) % sp;
        //Tx[idx].head0 = (head0 + 1) % s0;

        hCur[st] = Ik1p;
        hCur[st + sp] = Im1p;
        hCur[st + sp * 2] = Ik2p;
        hCur[st + sp * 3] = Im2p;
        hCur[st + sp * 4] = Ik0p;
        hCur[st + sp * 4 + s0] = Im0p;
    }
    __syncthreads();
}

extern "C" void txRead(std::vector<TX_value>& tx, const std::string& filename_tx)
{
    std::vector<double> Z0;
    matrixRead(filename_tx, Z0);
    int count = 33;
    int numElements = Z0.size() / count;
    tx.resize(numElements);
    for (int i = 0; i < numElements; i++) {
        tx[i].Af = Z0[count * i] - 1; tx[i].Bf = Z0[count * i + 1] - 1; tx[i].Cf = Z0[count * i + 2] - 1; tx[i].At = Z0[count * i + 3] - 1; tx[i].Bt = Z0[count * i + 4] - 1; tx[i].Ct = Z0[count * i + 5] - 1;
        tx[i].Z1 = Z0[count * i + 6]; tx[i].h1 = Z0[count * i + 7]; tx[i].Z0 = Z0[count * i + 8]; tx[i].h0 = Z0[count * i + 9];
        tx[i].tau1 = Z0[count * i + 10]; tx[i].tau0 = Z0[count * i + 11]; tx[i].start = Z0[count * i + 12];
        tx[i].T11 = Z0[count * i + 13]; tx[i].T12 = Z0[count * i + 14]; tx[i].T13 = Z0[count * i + 15]; tx[i].T21 = Z0[count * i + 16]; tx[i].T22 = Z0[count * i + 17]; tx[i].T23 = Z0[count * i + 18]; tx[i].T31 = Z0[count * i + 19]; tx[i].T32 = Z0[count * i + 20]; tx[i].T33 = Z0[count * i + 21];
        tx[i].iT11 = Z0[count * i + 22]; tx[i].iT12 = Z0[count * i + 23]; tx[i].iT13 = Z0[count * i + 24]; tx[i].iT21 = Z0[count * i + 25]; tx[i].iT22 = Z0[count * i + 26]; tx[i].iT23 = Z0[count * i + 27]; tx[i].iT31 = Z0[count * i + 28]; tx[i].iT32 = Z0[count * i + 29]; tx[i].iT33 = Z0[count * i + 30];
        tx[i].Ik1 = 0; tx[i].Im1 = 0; tx[i].Ik2 = 0; tx[i].Im2 = 0; tx[i].Ik0 = 0; tx[i].Im0 = 0;
        tx[i].remain0 = Z0[count * i + 32]; tx[i].remain1 = Z0[count * i + 31]; tx[i].head1 = 0; tx[i].head0 = 0;
    }
}

typedef struct
{
    int A1, A2, B1, B2, C1, C2;
    double zLR11, zLR12, zLR13, zLR21, zLR22, zLR23, zLR31, zLR32, zLR33;
    double gLR11, gLR12, gLR13, gLR21, gLR22, gLR23, gLR31, gLR32, gLR33;
    double gC11, gC12, gC13, gC21, gC22, gC23, gC31, gC32, gC33;
    double I1A, I2A, I1B, I2B, I1C, I2C, IlA, IlB, IlC;
    double i1A, i2A, i1B, i2B, i1C, i2C, ilA, ilB, ilC;
}
PI_TX;

void tx2read(std::vector<PI_TX>& Tx2, const std::string& filename_Z)
{
    std::vector<double> Z0;
    matrixRead(filename_Z, Z0);
    int count = 33;
    int numElements = Z0.size() / count;
    Tx2.resize(numElements);
    for (int i = 0; i < numElements; i++) {
        Tx2[i].A1 = Z0[count * i] - 1;   Tx2[i].B1 = Z0[count * i + 1] - 1;
        Tx2[i].C1 = Z0[count * i + 2] - 1; Tx2[i].A2 = Z0[count * i + 3] - 1;
        Tx2[i].B2 = Z0[count * i + 4] - 1; Tx2[i].C2 = Z0[count * i + 5] - 1;
        Tx2[i].zLR11 = Z0[count * i + 6]; Tx2[i].zLR12 = Z0[count * i + 7]; Tx2[i].zLR13 = Z0[count * i + 8];
        Tx2[i].zLR21 = Z0[count * i + 9]; Tx2[i].zLR22 = Z0[count * i + 10]; Tx2[i].zLR23 = Z0[count * i + 11];
        Tx2[i].zLR31 = Z0[count * i + 12]; Tx2[i].zLR32 = Z0[count * i + 13]; Tx2[i].zLR33 = Z0[count * i + 14];
        Tx2[i].gLR11 = Z0[count * i + 15]; Tx2[i].gLR12 = Z0[count * i + 16]; Tx2[i].gLR13 = Z0[count * i + 17];
        Tx2[i].gLR21 = Z0[count * i + 18]; Tx2[i].gLR22 = Z0[count * i + 19]; Tx2[i].gLR23 = Z0[count * i + 20];
        Tx2[i].gLR31 = Z0[count * i + 21]; Tx2[i].gLR32 = Z0[count * i + 22]; Tx2[i].gLR33 = Z0[count * i + 23];
        Tx2[i].gC11 = Z0[count * i + 24]; Tx2[i].gC12 = Z0[count * i + 25]; Tx2[i].gC13 = Z0[count * i + 26];
        Tx2[i].gC21 = Z0[count * i + 27]; Tx2[i].gC22 = Z0[count * i + 28]; Tx2[i].gC23 = Z0[count * i + 29];
        Tx2[i].gC31 = Z0[count * i + 30]; Tx2[i].gC32 = Z0[count * i + 31]; Tx2[i].gC33 = Z0[count * i + 32];
        Tx2[i].I1A = 0; Tx2[i].I2A = 0; Tx2[i].I1B = 0; Tx2[i].I2B = 0; Tx2[i].I1C = 0; Tx2[i].I2C = 0; Tx2[i].IlA = 0; Tx2[i].IlB = 0; Tx2[i].IlC = 0;
        Tx2[i].i1A = 0; Tx2[i].i1A = 0; Tx2[i].i1B = 0; Tx2[i].i2B = 0; Tx2[i].i1C = 0; Tx2[i].i2C = 0; Tx2[i].ilA = 0; Tx2[i].ilB = 0; Tx2[i].ilC = 0;
    }
}

__global__ void PreTX(int J1_size, PI_TX* J1, double dt, double* I2, double* V)
{
    int idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx < J1_size)
    {
        int A1 = J1[idx].A1;
        int B1 = J1[idx].B1;
        int C1 = J1[idx].C1;
        int A2 = J1[idx].A2;
        int B2 = J1[idx].B2;
        int C2 = J1[idx].C2;
        J1[idx].I1A = -(J1[idx].gC11 * V[A1] + J1[idx].gC12 * V[B1] + J1[idx].gC13 * V[C1]) - J1[idx].i1A;
        J1[idx].I1B = -(J1[idx].gC21 * V[A1] + J1[idx].gC22 * V[B1] + J1[idx].gC23 * V[C1]) - J1[idx].i1B;
        J1[idx].I1C = -(J1[idx].gC31 * V[A1] + J1[idx].gC32 * V[B1] + J1[idx].gC33 * V[C1]) - J1[idx].i1C;
        J1[idx].I2A = -(J1[idx].gC11 * V[A2] + J1[idx].gC12 * V[B2] + J1[idx].gC13 * V[C2]) - J1[idx].i2A;
        J1[idx].I2B = -(J1[idx].gC21 * V[A2] + J1[idx].gC22 * V[B2] + J1[idx].gC23 * V[C2]) - J1[idx].i2B;
        J1[idx].I2C = -(J1[idx].gC31 * V[A2] + J1[idx].gC32 * V[B2] + J1[idx].gC33 * V[C2]) - J1[idx].i2C;
        J1[idx].IlA = (J1[idx].gLR11 * (V[A1] - V[A2]) + J1[idx].gLR12 * (V[B1] - V[B2]) + J1[idx].gLR13 * (V[C1] - V[C2])) + (J1[idx].zLR11 * J1[idx].ilA + J1[idx].zLR12 * J1[idx].ilB + J1[idx].zLR13 * J1[idx].ilC);
        J1[idx].IlB = (J1[idx].gLR21 * (V[A1] - V[A2]) + J1[idx].gLR22 * (V[B1] - V[B2]) + J1[idx].gLR23 * (V[C1] - V[C2])) + (J1[idx].zLR21 * J1[idx].ilA + J1[idx].zLR22 * J1[idx].ilB + J1[idx].zLR23 * J1[idx].ilC);
        J1[idx].IlC = (J1[idx].gLR31 * (V[A1] - V[A2]) + J1[idx].gLR32 * (V[B1] - V[B2]) + J1[idx].gLR33 * (V[C1] - V[C2])) + (J1[idx].zLR31 * J1[idx].ilA + J1[idx].zLR32 * J1[idx].ilB + J1[idx].zLR33 * J1[idx].ilC);
        double IA1 = -J1[idx].I1A - J1[idx].IlA;
        double IA2 = -J1[idx].I2A + J1[idx].IlA;
        double IB1 = -J1[idx].I1B - J1[idx].IlB;
        double IB2 = -J1[idx].I2B + J1[idx].IlB;
        double IC1 = -J1[idx].I1C - J1[idx].IlC;
        double IC2 = -J1[idx].I2C + J1[idx].IlC;
        atomicAdd(&I2[A1], IA1);
        atomicAdd(&I2[B1], IB1);
        atomicAdd(&I2[C1], IC1);
        atomicAdd(&I2[A2], IA2);
        atomicAdd(&I2[B2], IB2);
        atomicAdd(&I2[C2], IC2);
    }
    __syncthreads();
}

__global__ void PostTX(int J1_size, PI_TX* J1, double dt, double* I2, double* V)
{
    int idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx < J1_size)
    {
        int A1 = J1[idx].A1;
        int B1 = J1[idx].B1;
        int C1 = J1[idx].C1;
        int A2 = J1[idx].A2;
        int B2 = J1[idx].B2;
        int C2 = J1[idx].C2;
        J1[idx].i1A = (J1[idx].gC11 * V[A1] + J1[idx].gC12 * V[B1] + J1[idx].gC13 * V[C1]) + J1[idx].I1A;
        J1[idx].i1B = (J1[idx].gC21 * V[A1] + J1[idx].gC22 * V[B1] + J1[idx].gC23 * V[C1]) + J1[idx].I1B;
        J1[idx].i1C = (J1[idx].gC31 * V[A1] + J1[idx].gC32 * V[B1] + J1[idx].gC33 * V[C1]) + J1[idx].I1C;
        J1[idx].i2A = (J1[idx].gC11 * V[A2] + J1[idx].gC12 * V[B2] + J1[idx].gC13 * V[C2]) + J1[idx].I2A;
        J1[idx].i2B = (J1[idx].gC21 * V[A2] + J1[idx].gC22 * V[B2] + J1[idx].gC23 * V[C2]) + J1[idx].I2B;
        J1[idx].i2C = (J1[idx].gC31 * V[A2] + J1[idx].gC32 * V[B2] + J1[idx].gC33 * V[C2]) + J1[idx].I2C;
        J1[idx].ilA = (J1[idx].gLR11 * (V[A1] - V[A2]) + J1[idx].gLR12 * (V[B1] - V[B2]) + J1[idx].gLR13 * (V[C1] - V[C2])) + J1[idx].IlA;
        J1[idx].ilB = (J1[idx].gLR21 * (V[A1] - V[A2]) + J1[idx].gLR22 * (V[B1] - V[B2]) + J1[idx].gLR23 * (V[C1] - V[C2])) + J1[idx].IlB;
        J1[idx].ilC = (J1[idx].gLR31 * (V[A1] - V[A2]) + J1[idx].gLR32 * (V[B1] - V[B2]) + J1[idx].gLR33 * (V[C1] - V[C2])) + J1[idx].IlC;
    }
    __syncthreads();
}

typedef struct
{
    int a, A, b, B, c, C;
    double S11, S12, S21, S22;
    double S11_1, S12_1, S21_1, S22_1;
    double Iha, IhA, Ihb, IhB, Ihc, IhC;
}
TR;

__global__ void PreTrans(int trans_size, TR* trans, double dt, double* I2, double* V)
{
    int idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx < trans_size)
    {
        int a = trans[idx].a;
        int b = trans[idx].b;
        int c = trans[idx].c;
        int A = trans[idx].A;
        int B = trans[idx].B;
        int C = trans[idx].C;
        double S11 = trans[idx].S11;
        double S12 = trans[idx].S12;
        double S21 = trans[idx].S21;
        double S22 = trans[idx].S22;
        double V1, V2, V3, V4, V5, V6, iha, ihb, ihc, ihA, ihB, ihC, Io1, Io2, Io3, Io4, Io5, Io6;
        // if (a == 57 && A == 54) {
        V1 = V[a];
        V3 = V[b];
        V5 = V[c];
        //}
        /*
        else {
            V1 = V[a]-V[b];
            V3 = V[b]-V[c];
            V5 = V[c]-V[a];
        }
            */
        V2 = V[A];
        V4 = V[B];
        V6 = V[C];

        iha = S11 * V1 + S12 * V2 + trans[idx].Iha;
        ihb = S11 * V3 + S12 * V4 + trans[idx].Ihb;
        ihc = S11 * V5 + S12 * V6 + trans[idx].Ihc;
        ihA = S21 * V1 + S22 * V2 + trans[idx].IhA;
        ihB = S21 * V3 + S22 * V4 + trans[idx].IhB;
        ihC = S21 * V5 + S22 * V6 + trans[idx].IhC;

        double S11_1 = trans[idx].S11_1;
        double S12_1 = trans[idx].S12_1;
        double S21_1 = trans[idx].S21_1;
        double S22_1 = trans[idx].S22_1;

        Io1 = S11 * V1 + S12 * V2 + S11_1 * iha + S12_1 * ihA;
        Io2 = S11 * V3 + S12 * V4 + S11_1 * ihb + S12_1 * ihB;
        Io3 = S11 * V5 + S12 * V6 + S11_1 * ihc + S12_1 * ihC;
        Io4 = S21 * V1 + S22 * V2 + S21_1 * iha + S22_1 * ihA;
        Io5 = S21 * V3 + S22 * V4 + S21_1 * ihb + S22_1 * ihB;
        Io6 = S21 * V5 + S22 * V6 + S21_1 * ihc + S22_1 * ihC;
        trans[idx].Iha = Io1;
        trans[idx].Ihb = Io2;
        trans[idx].Ihc = Io3;
        trans[idx].IhA = Io4;
        trans[idx].IhB = Io5;
        trans[idx].IhC = Io6;

        //if (a == 57 && A == 54) {
         //   Io1 = trans[idx].Iha;
           // Io2 = trans[idx].Ihb;
            //Io3 = trans[idx].Ihc;
        /*}
        else {
            Io1 = trans[idx].Iha-trans[idx].Ihc;
            Io2 = trans[idx].Ihb-trans[idx].Iha;
            Io3 = trans[idx].Ihc-trans[idx].Ihb;
        }
        */
        atomicAdd(&I2[a], -Io1);
        atomicAdd(&I2[b], -Io2);
        atomicAdd(&I2[c], -Io3);
        atomicAdd(&I2[A], -Io4);
        atomicAdd(&I2[B], -Io5);
        atomicAdd(&I2[C], -Io6);

    }
    __syncthreads();
}

typedef struct
{
    int nde, typ;
    double Z;
    double Ih;
}
Lde;

__global__ void PreLoad(int Load_size, Lde* Load, double dt, double* I2, double* V)
{
    int idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx < Load_size)
    {
        int n = Load[idx].nde;
        double z = Load[idx].Z;
        double Ihz;
        if (Load[idx].typ == 73) {
            Ihz = 0.9047619048 * (Load[idx].Ih + 0.09523809524 * z * V[n] / (dt)) - 0.09523809524 * z / (dt)*V[n];
        }
        else if (Load[idx].typ == 1) {
            Ihz = Load[idx].Ih + V[n] * dt / (2 * z) + V[n] * dt / (2 * z);
        }
        else if (Load[idx].typ == 3) {
            Ihz = -(Load[idx].Ih + V[n] * (2 * z) / dt) - V[n] * (2 * z) / dt;
        }
        atomicAdd(&I2[n], -Ihz);
        Load[idx].Ih = Ihz;
    }
    __syncthreads();
}

typedef struct
{
    int nde;
    double amp, arg, fre;
}
volt;

__global__ void Votlages(int svolt_size, int n, volt* svolt, double t, double* I2)
{
    int idx1 = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx1 < n)
    {
        I2[idx1] = 0;
    }
    __syncthreads();
    int idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx < svolt_size)
    {
        double vx = svolt[idx].amp * sin(svolt[idx].fre * t + svolt[idx].arg);
        I2[svolt[idx].nde] = vx;
    }
    __syncthreads();
}

__global__ void TxInterface(double* TxI, int n, double* I2)
{
    int idx1 = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx1 < n)
    {
        atomicAdd(&I2[idx1], TxI[idx1]);
    }
    __syncthreads();
}

void loadCurrents(std::vector<Lde>& J1, const std::string& filename) {
    std::vector<double>J0;
    matrixRead(filename, J0);
    int numElements = J0.size() / 3;
    J1.resize(numElements);
    for (int i = 0; i < numElements; i++) {
        J1[i].nde = J0[3 * i] - 1;
        J1[i].Z = J0[3 * i + 1];
        J1[i].typ = J0[3 * i + 2];
        J1[i].Ih = 0;
    }
}

void sourceVoltage(std::vector<volt>& J1, const std::string& filename) {
    std::vector<double>J0;
    matrixRead(filename, J0);
    int numElements = J0.size() / 4;
    J1.resize(numElements);
    for (int i = 0; i < numElements; i++) {
        J1[i].nde = J0[4 * i] - 1;
        J1[i].amp = J0[4 * i + 1];
        J1[i].arg = J0[4 * i + 2];
        J1[i].fre = J0[4 * i + 3];
    }
}

void transformerRead(std::vector<TR>& J1, const std::string& filename) {
    std::vector<double>J0;
    matrixRead(filename, J0);
    int count = 10;
    int numElements = J0.size() / count;
    J1.resize(numElements);
    for (int i = 0; i < numElements; i++) {
        J1[i].a = J0[count * i] - 3;
        J1[i].b = J0[count * i] - 2;
        J1[i].c = J0[count * i] - 1;
        J1[i].A = J0[count * i + 1] - 3;
        J1[i].B = J0[count * i + 1] - 2;
        J1[i].C = J0[count * i + 1] - 1;
        J1[i].S11 = J0[count * i + 2]; J1[i].S12 = J0[count * i + 3]; J1[i].S21 = J0[count * i + 4]; J1[i].S22 = J0[count * i + 5];
        J1[i].S11_1 = J0[count * i + 6]; J1[i].S12_1 = J0[count * i + 7]; J1[i].S21_1 = J0[count * i + 8]; J1[i].S22_1 = J0[count * i + 9];
        J1[i].Iha = 0; J1[i].IhA = 0; J1[i].Ihb = 0; J1[i].IhB = 0; J1[i].Ihc = 0; J1[i].IhC = 0;
    }
}

typedef struct
{
    int tra_a, tra_b, tra_c, PCC_a, PCC_b, PCC_c, nnzP;
    double res, Pin, Pout, rated, Pref, Kp, Ti, dPpu, delta, teta, w, yt, Vd, MI, diagA, diagB, diagC, diagDCp, diagDCn, G1, G3, G5;
}
con;

void ConverterConstruction(std::vector<con>& J1, const std::string& filename) {
    std::vector<double>J0;
    matrixRead(filename, J0);
    int count = 23;
    int numElements = J0.size() / count;
    J1.resize(numElements);
    for (int i = 0; i < numElements; i++) {
        J1[i].tra_a = J0[count * i] - 1;
        J1[i].tra_b = J0[count * i + 1] - 1;
        J1[i].tra_c = J0[count * i + 2] - 1;
        J1[i].PCC_a = J0[count * i + 3] - 1;
        J1[i].PCC_b = J0[count * i + 4] - 1;
        J1[i].PCC_c = J0[count * i + 5] - 1;
        J1[i].nnzP = J0[count * i + 11] - 1;
        J1[i].res = J0[count * i + 12];
        J1[i].Pin = 0; J1[i].Pout = 0;
        J1[i].rated = J0[count * i + 13]; J1[i].Pref = J0[count * i + 14];
        J1[i].Kp = J0[count * i + 15]; J1[i].Ti = J0[count * i + 16];
        J1[i].dPpu = 0; J1[i].delta = 0; J1[i].teta = 0; J1[i].w = 0; J1[i].yt = 0; J1[i].Vd = 0;
        J1[i].MI = J0[count * i + 17];
        J1[i].diagA = J0[count * i + 18]; J1[i].diagB = J0[count * i + 19]; J1[i].diagC = J0[count * i + 20];
        J1[i].diagDCp = J0[count * i + 21]; J1[i].diagDCn = J0[count * i + 22];
        J1[i].G1 = 0.01; J1[i].G3 = 0.01; J1[i].G5 = 0.01;
    }
}

__global__ void ConverterOff(int off_convt_nos, con* convt, double* nnz_values)
{
    int idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx < off_convt_nos) {
        double G = 2e-6;
        double diagA = convt[idx].diagA + 2 * G;
        double diagB = convt[idx].diagB + 2 * G;
        double diagC = convt[idx].diagC + 2 * G;
        double diagDCp = convt[idx].diagDCp + 3 * G;
        double diagDCn = convt[idx].diagDCn + 3 * G;
        double Go[11] = { diagA, -G, -G, diagB, -G, -G, diagC, -G, -G, diagDCp, diagDCn };
        int nnzP = convt[idx].nnzP;
        for (int i = 0; i < 11; i++) {
            nnz_values[nnzP + i] = Go[i];
        }
    }
}

__global__ void Converter(int convt_size, con* convt, double t, double* V, double dt, double* nnz_values, int* d_flag)
{
    int idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx < convt_size) {
        double P = ((V[convt[idx].tra_a] - V[convt[idx].PCC_a]) * (V[convt[idx].tra_a] - V[convt[idx].PCC_a])
            + (V[convt[idx].tra_b] - V[convt[idx].PCC_b]) * (V[convt[idx].tra_b] - V[convt[idx].PCC_b]) +
            (V[convt[idx].tra_c] - V[convt[idx].PCC_c]) * (V[convt[idx].tra_c] - V[convt[idx].PCC_c]))
            / convt[idx].res;
        double Pout = dt / (dt + 0.02) * (P + convt[idx].Pin) + convt[idx].Pout * (0.02 - dt) / (0.02 + dt);
        convt[idx].Pout = Pout; convt[idx].Pin = P;
        double Ppu = Pout / convt[idx].rated;
        double dPpu = convt[idx].Pref - Ppu;
        double Kp = convt[idx].Kp;
        double Ti = convt[idx].Ti;
        double delta1 = (Kp + dt / (2 * Ti)) * dPpu + (dt / (2 * Ti) - Kp) * convt[idx].dPpu + convt[idx].delta;
        double delta;
        if (delta1 > 100) {
            delta = 100;
        }
        else if (delta1 < -100) {
            delta = -100;
        }
        else {
            delta = delta1;
        }
        convt[idx].delta = delta; convt[idx].dPpu = dPpu;
        double Va = V[convt[idx].PCC_a];
        double Vb = V[convt[idx].PCC_b];
        double Vc = V[convt[idx].PCC_c];
        double teta = convt[idx].teta;
        double Vq = (2 / 3) * (Va * cos(teta) + Vb * cos(teta - 2.094395102393195) + Vc * cos(teta + 2.094395102393195));
        double Vd = (2 / 3) * (Va * sin(teta) + Vb * sin(teta - 2.094395102393195) + Vc * sin(teta + 2.094395102393195));
        double angle = atan(Vq / Vd);
        double yt1 = (50 + dt * 900 / 2) * angle + (dt * 900 / 2 - 50) * convt[idx].Vd + convt[idx].yt; //.Vd = angle
        double yt;
        if (yt1 > 1.570796327) {
            yt = 1.570796327;
        }
        else if (yt1 < -1.570796327) {
            yt = -1.570796327;
        }
        else {
            yt = yt1;
        }
        convt[idx].Vd = angle; convt[idx].yt = yt;
        double w = 376.9911184307752 + yt;
        if (w > 452.3893421) {
            w = 452.3893421;
        }
        else if (w < 301.5928947) {
            w = 301.5928947;
        }
        teta = (dt / 2) * w + (dt / 2) * convt[idx].w + teta;
        if (teta > 6.283185307179586 || teta < -6.283185307179586) {
            convt[idx].teta = 0;
        }
        else {
            convt[idx].teta = teta;
        }
        convt[idx].w = w;
        double MI = convt[idx].MI;
        double Vref_A = MI * sin(teta + delta);
        double Vref_B = MI * sin(teta + delta - 2.094395102393195);
        double Vref_C = MI * sin(teta + delta + 2.094395102393195);
        double carrier = 0.663145 * asin(sin(12566.37061435917 * t)); //0.636619772367581 *
        double Gon = 0.01;
        double Goff = 2e-6;

        double G1, G2, G3, G4, G5, G6;
        if (Vref_A > carrier) {
            G1 = Gon;
            G4 = Goff;
        }
        else {
            G1 = Goff;
            G4 = Gon;
        }
        if (Vref_B > carrier) {
            G3 = Gon;
            G6 = Goff;
        }
        else {
            G3 = Goff;
            G6 = Gon;
        }
        if (Vref_C > carrier) {
            G5 = Gon;
            G2 = Goff;
        }
        else {
            G5 = Goff;
            G2 = Gon;
        }

        if (G1 == convt[idx].G1 && G3 == convt[idx].G3 && G5 == convt[idx].G5) {
            atomicOr(d_flag, 0);   // mark that *some* thread saw a change
        }
        else {
            double diagA = convt[idx].diagA + G1 + G4;
            double diagB = convt[idx].diagB + G3 + G6;
            double diagC = convt[idx].diagC + G5 + G2;
            double diagDCp = convt[idx].diagDCp + G1 + G3 + G5;
            double diagDCn = convt[idx].diagDCn + G2 + G4 + G6;
            double G[11] = { diagA, -G1, -G4, diagB, -G3, -G6, diagC, -G5, -G2, diagDCp, diagDCn };
            int nnzP = convt[idx].nnzP;
            for (int i = 0; i < 11; i++) {
                nnz_values[nnzP + i] = G[i];
            }
            convt[idx].G1 = G1;
            convt[idx].G3 = G3;
            convt[idx].G5 = G5;
            atomicOr(d_flag, 1);   // mark that *some* thread saw a change
        }
    }
}

int FLAG0;

int* csr_offsets_h = NULL;
int* csr_columns_h = NULL;
double* csr_values_h = NULL;
double* csr_values_post = NULL;
double* x_values_h = NULL, * b_values_h = NULL;
int h_flag;

int* csr_offsets_d = NULL;
int* csr_columns_d = NULL;
int* d_flag;
double* csr_values_d = NULL;
double* csr_values_post_d = NULL;
double* x_values_d = NULL, * b_values_d = NULL;
double* values_new_d = NULL;

int n = 1612;
double dt = 20e-6;
int nrhs = 1;
int a = 0;

std::vector<Lde> Load;
std::vector<volt> sV;
std::vector<TR> trans;
std::vector<TX_value> Tx;
// std::vector<PI_TX> Tx2;
std::vector<double> Y_p;//, Y_post;
std::vector<int> iY_p;// Row pointers (1-based indexing)
std::vector<int> jY_p;// Column indices (1-based indexing)
std::vector<double>I2(n, 0.0);
std::vector<double> hCur(28, 0);
std::vector<con> converter;

cudaError_t cuda_error = cudaSuccess;
cudssStatus_t status = CUDSS_STATUS_SUCCESS;

cudaStream_t stream, streamM, stream1, stream2;
cudssHandle_t handle;
cudssConfig_t solverConfig;
cudssData_t solverData;

/* Create matrix objects for the right-hand side b and solution x (as dense matrices). */
cudssMatrix_t x, b;

cudssMatrix_t A;
cudssMatrixType_t mtype = CUDSS_MTYPE_SPD;
cudssMatrixViewType_t mview = CUDSS_MVIEW_UPPER;
cudssIndexBase_t base = CUDSS_BASE_ZERO;

TR* dev_trans;
TX_value* dev_Tx;
double* dev_hCur;
Lde* dev_Load;
volt* dev_sV;
con* dev_converter;
// PI_TX *dev_Tx2;

int sV1, Load1, trans1, Tx11, Concon;
// int Tx21 = ((Tx2.size() + 63) / 64);

double* dev_TxI;

extern "C" int program(double t, int flag, double* hTxI, double* hTxV) {

    if (flag == 0) {

        loadCurrents(Load, "Load.txt");
        sourceVoltage(sV, "Source_voltage.txt");
        transformerRead(trans, "transformer.txt");
        txRead(Tx, "Tx.txt");
        // tx2read(Tx2,"Tx2.txt");
        ConverterConstruction(converter, "converter.txt");

        ReadbigY(Y_p, "Y_p.txt");
        //ReadbigY(Y_post,"Y_post.txt");
        ReadbigY_int(iY_p, "iY_p.txt");
        ReadbigY_int(jY_p, "jY_p.txt");

        int nnz = Y_p.size();

        /* Allocate host memory for the sparse input matrix A, right-hand side x and solution b*/

        csr_offsets_h = (int*)malloc((n + 1) * sizeof(int));
        csr_columns_h = (int*)malloc(nnz * sizeof(int));
        csr_values_h = (double*)malloc(nnz * sizeof(double));
        //csr_values_post = (double*)malloc(nnz * sizeof(double));
        x_values_h = (double*)malloc(nrhs * n * sizeof(double));
        b_values_h = (double*)malloc(nrhs * n * sizeof(double));

        if (!csr_offsets_h || !csr_columns_h || !csr_values_h ||
            !x_values_h || !b_values_h /*|| !csr_values_post*/) {
            printf("Error: host memory allocation failed\n");
            return -1;
        }

        /* Initialize host memory for A and b */
        csr_offsets_h = iY_p.data();
        csr_columns_h = jY_p.data();
        csr_values_h = Y_p.data();
        //csr_values_post = Y_post.data(); 

        /* Allocate device memory for A, x and b */
        CUDA_CALL_AND_CHECK(cudaMalloc(&csr_offsets_d, (n + 1) * sizeof(int)),
            "cudaMalloc for csr_offsets");
        CUDA_CALL_AND_CHECK(cudaMalloc(&csr_columns_d, nnz * sizeof(int)),
            "cudaMalloc for csr_columns");
        CUDA_CALL_AND_CHECK(cudaMalloc(&csr_values_d, nnz * sizeof(double)),
            "cudaMalloc for csr_values");
        CUDA_CALL_AND_CHECK(cudaMalloc(&csr_values_post_d, nnz * sizeof(double)),
            "cudaMalloc for csr switiching values");
        //CUDA_CALL_AND_CHECK(cudaMalloc(&csr_values_post_d, nnz * sizeof(double)),
        //    "cudaMalloc for csr_values");
        CUDA_CALL_AND_CHECK(cudaMalloc(&b_values_d, nrhs * n * sizeof(double)),
            "cudaMalloc for b_values");
        CUDA_CALL_AND_CHECK(cudaMalloc(&x_values_d, nrhs * n * sizeof(double)),
            "cudaMalloc for x_values");
        CUDA_CALL_AND_CHECK(cudaMalloc((void**)&values_new_d, n * sizeof(double)),
            "cudaMalloc for new_values");

        /* Copy host memory to device for A and b */
        CUDA_CALL_AND_CHECK(cudaMemcpy(csr_offsets_d, csr_offsets_h, (n + 1) * sizeof(int),
            cudaMemcpyHostToDevice), "cudaMemcpy for csr_offsets");
        CUDA_CALL_AND_CHECK(cudaMemcpy(csr_columns_d, csr_columns_h, nnz * sizeof(int),
            cudaMemcpyHostToDevice), "cudaMemcpy for csr_columns");
        CUDA_CALL_AND_CHECK(cudaMemcpy(csr_values_d, csr_values_h, nnz * sizeof(double),
            cudaMemcpyHostToDevice), "cudaMemcpy for csr_values");
        CUDA_CALL_AND_CHECK(cudaMemcpy(csr_values_post_d, csr_values_h, nnz * sizeof(double),
            cudaMemcpyHostToDevice), "cudaMemcpy for csr_values");
        CUDA_CALL_AND_CHECK(cudaMemcpy(b_values_d, b_values_h, nrhs * n * sizeof(double),
            cudaMemcpyHostToDevice), "cudaMemcpy for b_values");
        CUDA_CALL_AND_CHECK(cudaMemcpy(values_new_d, &I2[0], n * sizeof(double),
            cudaMemcpyHostToDevice), "cudaMemcpy for new_values");

        /* Create a CUDA stream */
        CUDA_CALL_AND_CHECK(cudaStreamCreate(&stream), "cudaStreamCreate");
        CUDA_CALL_AND_CHECK(cudaStreamCreate(&streamM), "cudaStreamCreate for memory copy");
        CUDA_CALL_AND_CHECK(cudaStreamCreate(&stream1), "cudaStreamCreate");
        CUDA_CALL_AND_CHECK(cudaStreamCreate(&stream2), "cudaStreamCreate for memory copy");

        /* Creating the cuDSS library handle */
        CUDSS_CALL_AND_CHECK(cudssCreate(&handle), status, "cudssCreate");

        /* (optional) Setting the custom stream for the library handle */
        CUDSS_CALL_AND_CHECK(cudssSetStream(handle, stream), status, "cudssSetStream");

        /* Creating cuDSS solver configuration and data objects */
        CUDSS_CALL_AND_CHECK(cudssConfigCreate(&solverConfig), status, "cudssConfigCreate");
        CUDSS_CALL_AND_CHECK(cudssDataCreate(handle, &solverData), status, "cudssDataCreate");

        int64_t nrows = n, ncols = n;
        int ldb = ncols, ldx = nrows;
        CUDSS_CALL_AND_CHECK(cudssMatrixCreateDn(&b, ncols, nrhs, ldb, NULL, CUDA_R_64F, CUDSS_LAYOUT_COL_MAJOR), status, "cudssMatrixCreateDn for b");
        CUDSS_CALL_AND_CHECK(cudssMatrixCreateDn(&x, nrows, nrhs, ldx, x_values_d, CUDA_R_64F, CUDSS_LAYOUT_COL_MAJOR), status, "cudssMatrixCreateDn for x");

        /* Create a matrix object for the sparse input matrix. */
        CUDSS_CALL_AND_CHECK(cudssMatrixCreateCsr(&A, nrows, ncols, nnz, csr_offsets_d, NULL, csr_columns_d, csr_values_d, CUDA_R_32I, CUDA_R_64F, mtype, mview, base), status, "cudssMatrixCreateCsr");

        /*Additional meomory managment for parallization*/
        cudaMalloc((void**)&dev_sV, sV.size() * sizeof(volt));
        cudaMemcpy(dev_sV, &sV[0], sV.size() * sizeof(volt), cudaMemcpyHostToDevice);

        cudaMalloc((void**)&dev_Load, Load.size() * sizeof(Lde));
        cudaMemcpy(dev_Load, &Load[0], Load.size() * sizeof(Lde), cudaMemcpyHostToDevice);

        cudaMalloc((void**)&dev_trans, trans.size() * sizeof(TR));
        cudaMemcpy(dev_trans, &trans[0], trans.size() * sizeof(TR), cudaMemcpyHostToDevice);

        cudaMalloc((void**)&dev_Tx, Tx.size() * sizeof(TX_value));
        cudaMemcpy(dev_Tx, &Tx[0], Tx.size() * sizeof(TX_value), cudaMemcpyHostToDevice);
        cudaMalloc((void**)&dev_hCur, hCur.size() * sizeof(double));
        cudaMemcpy(dev_hCur, &hCur[0], hCur.size() * sizeof(double), cudaMemcpyHostToDevice);

        cudaMalloc((void**)&dev_converter, converter.size() * sizeof(con));
        cudaMemcpy(dev_converter, &converter[0], converter.size() * sizeof(con), cudaMemcpyHostToDevice);

        // cudaMalloc((void**)&dev_Tx2,Tx2.size()*sizeof(PI_TX));
        // cudaMemcpy(dev_Tx2,&Tx2[0],Tx2.size()*sizeof(PI_TX),cudaMemcpyHostToDevice);

        sV1 = ((sV.size() + 63) / 64);
        Load1 = ((Load.size() + 63) / 64);
        trans1 = ((trans.size() + 63) / 64);
        Tx11 = ((Tx.size() + 63) / 64);
        // int Tx21 = ((Tx2.size() + 63) / 64);
        Concon = ((converter.size() + 63) / 64);

        /* Symbolic factorization */
        CUDSS_CALL_AND_CHECK(cudssExecute(handle, CUDSS_PHASE_ANALYSIS, solverConfig, solverData, A, x, b), status, "cudssExecute for analysis");
        /* Factorization */
        CUDSS_CALL_AND_CHECK(cudssExecute(handle, CUDSS_PHASE_FACTORIZATION, solverConfig, solverData, A, NULL, NULL), status, "cudssExecute for factor");

        /*Current and Voltages to be updated*/
        cudaMalloc((void**)&dev_TxI, 6 * sizeof(double));
        h_flag = 0;
        cudaMalloc((void**)&d_flag, sizeof(int));
        cudaMemcpy(d_flag,&h_flag, sizeof(int), cudaMemcpyHostToDevice);
        FLAG0 = 0;
    }
    dim3 blockSize(64);
    dim3 gridSizesV(sV1);
    dim3 gridSizeLoad(Load1);
    dim3 gridSizetrans(trans1);
    dim3 gridSizeTx(Tx11);
    dim3 gridSizeConcon(Concon);
    // dim3 gridSizeTx2((Tx2.size() + blockSize.x - 1) / blockSize.x);
    if (flag == 1 || flag == 0) {
        Votlages << <gridSizesV, blockSize >> > (sV.size(), n, dev_sV, t, values_new_d);

        cudaMemcpyAsync(dev_TxI, &hTxI[0], 6 * sizeof(double), cudaMemcpyHostToDevice, streamM);
        /* Transmission line interfacing */
        TxInterface << <1, 6, 0, streamM >> > (dev_TxI, 6, values_new_d); // Interfacing step
        
        Converter << <gridSizeConcon, blockSize,0, stream  >> > (converter.size(), dev_converter, t, x_values_d, dt, csr_values_post_d,d_flag);
        cudaMemcpyAsync(&h_flag, d_flag, sizeof(int), cudaMemcpyDeviceToHost,stream);
        //if (t > 8) {
        //    ConverterOff << <gridSizeConcon, blockSize, 0, stream >> > (61, dev_converter, csr_values_post_d);
        //}
        PreLoad << <gridSizeLoad, blockSize, 0, stream >> > (Load.size(), dev_Load, dt, values_new_d, x_values_d);
        PreTrans << <gridSizetrans, blockSize, 0, stream >> > (trans.size(), dev_trans, dt, values_new_d, x_values_d);
        TxLinePre << <gridSizeTx, blockSize, 0, stream >> > (Tx.size(), dev_Tx, values_new_d);
        // PreTX<<<gridSizeTx2, blockSize>>>(Tx2.size(), dev_Tx2, dt, values_new_d, x_values_d);

        /* Factorization */
        if (h_flag == 1) {
            cudssMatrixSetCsrPointers(A, csr_offsets_d, NULL, csr_columns_d, csr_values_post_d);
            auto startTime = std::chrono::high_resolution_clock::now();
            CUDSS_CALL_AND_CHECK(cudssExecute(handle, CUDSS_PHASE_FACTORIZATION, solverConfig, solverData, A, NULL, NULL), status, "cudssExecute for factor");
            auto endTime = std::chrono::high_resolution_clock::now();
            auto duration = std::chrono::duration_cast<std::chrono::microseconds>(endTime - startTime);
            std::cout << "Time to factor: " << duration.count() << " micro-seconds" << std::endl;
            h_flag = 0;
            cudaMemcpy(d_flag, &h_flag, sizeof(int), cudaMemcpyHostToDevice);
        }
        
        CUDSS_CALL_AND_CHECK(cudssMatrixSetValues(b, values_new_d), status, "cudssMatrixSetValues for b");
        auto startTime = std::chrono::high_resolution_clock::now();
        /* Solving */
        CUDSS_CALL_AND_CHECK(cudssExecute(handle, CUDSS_PHASE_SOLVE, solverConfig, solverData, A, x, b), status, "cudssExecute for solve");
        auto endTime = std::chrono::high_resolution_clock::now();
        auto duration = std::chrono::duration_cast<std::chrono::microseconds>(endTime - startTime);
        std::cout << "Time to solve fwd/bwd: " << duration.count() << " micro-seconds" << std::endl;

        cudaMemcpy(hTxV, &x_values_d[0], 6 * sizeof(double), cudaMemcpyDeviceToHost);

        // PostTX<<<gridSizeTx2,  blockSize>>>(Tx2.size(), dev_Tx2, dt, values_new_d, x_values_d);
        TxLinePost << <gridSizeTx, blockSize>> > (Tx.size(), dev_Tx, dt, x_values_d, dev_hCur);
    }
    if (flag == 2) {
        /* Destroying opaque objects, matrix wrappers and the cuDSS library handle */
        CUDSS_CALL_AND_CHECK(cudssMatrixDestroy(A), status, "cudssMatrixDestroy for A");
        CUDSS_CALL_AND_CHECK(cudssMatrixDestroy(b), status, "cudssMatrixDestroy for b");
        CUDSS_CALL_AND_CHECK(cudssMatrixDestroy(x), status, "cudssMatrixDestroy for x");
        CUDSS_CALL_AND_CHECK(cudssDataDestroy(handle, solverData), status, "cudssDataDestroy");
        CUDSS_CALL_AND_CHECK(cudssConfigDestroy(solverConfig), status, "cudssConfigDestroy");
        CUDSS_CALL_AND_CHECK(cudssDestroy(handle), status, "cudssHandleDestroy");
        CUDA_CALL_AND_CHECK(cudaStreamSynchronize(stream), "cudaStreamSynchronize");
        CUDA_CALL_AND_CHECK(cudaStreamSynchronize(streamM), "cudaStreamSynchronize");
        CUDSS_EXAMPLE_FREE;
        //std::ofstream outputFile("Factorization Count.txt");
        //outputFile << "Number of factorizations: " << a << std::endl;
        //outputFile.close();
    }
    return 0;
}

//int main() {
//    double t = 0;
//    int flag = 0;
//    double Tmax = 50000;
//    double hTxI[6] = { 0,0,0,0,0,0 };
//    double hTxV[6] = { 0,0,0,0,0,0 };
//    program(t, flag, hTxI, hTxV);
//    printf("\n VOLTAGE at iteraion %d\n", 0);
//    for (int i = 0; i < 6; i++) {
//        printf("V[%d] = %1.4f\n", i, hTxV[i]);
//    }
//    flag = 1;
//    int a = 1;
//    auto startTime = std::chrono::high_resolution_clock::now();
//    //std::ofstream outputFile("Voltage.txt");
//    while (t <= Tmax * dt) {
//        auto startTime = std::chrono::high_resolution_clock::now();
//        program(t, flag, hTxI, hTxV);
//        auto endTime = std::chrono::high_resolution_clock::now();
//        auto duration = std::chrono::duration_cast<std::chrono::microseconds>(endTime - startTime);
//        std::cout << "Time taken: " << duration.count() << " micro-seconds" << std::endl;
//        //for (int i = 0; i < 6; i++)
//        //{
//        //    outputFile << hTxV[i] << " , ";
//        //}
//        //outputFile << std::endl;
//        t = t + dt;
//        printf("\n VOLTAGE at iteraion %d\n", a);
//        a++;
//        for (int i = 0; i < 6; i++) {
//            printf("V[%d] = %1.4f\n", i, hTxV[i]);
//        }
//    }
//    flag = 2;
//    program(t, flag, hTxI, hTxV);
//    //outputFile.close();
//    auto endTime = std::chrono::high_resolution_clock::now();
//    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(endTime - startTime);
//    std::cout << "Time taken: " << duration.count() << " milli-seconds" << std::endl;
//}