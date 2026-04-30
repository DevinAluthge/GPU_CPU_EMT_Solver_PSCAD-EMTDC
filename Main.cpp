#include <stdio.h>
#include <iostream>
#include <fstream>
#include <chrono>
#include <vector>
#include <omp.h>
#include <SDKDDKVer.h>
#include <tchar.h>
#include <stdlib.h>
#include <math.h>

#include "CoSimulation/EmtCoSim.h"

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

void TxLinePostCPU(int Tx_size, TX_value* Tx, double dt, double* V, double* hCur)
{
#pragma omp parallel for
    for (int idx = 0; idx < Tx_size; idx++)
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

        //for (int a = 1; a < sp; a++) {
        //    hCur[st + sp - a] = hCur[st + sp - a - 1];
        //    hCur[st + 2 * sp - a] = hCur[st + 2 * sp - a - 1];
        //    hCur[st + 3 * sp - a] = hCur[st + 3 * sp - a - 1];
        //    hCur[st + 4 * sp - a] = hCur[st + 4 * sp - a - 1];
        //}

        //for (int a = 1; a < s0; a++) {
        //    hCur[st + 4 * sp + s0 - a] = hCur[st + 4 * sp + s0 - a - 1];
        //    hCur[st + 4 * sp + 2 * s0 - a] = hCur[st + 4 * sp + 2 * s0 - a - 1];
        //}

        if (sp > 1) {
            memmove(&hCur[st + 1], &hCur[st], (sp - 1) * sizeof(double));
            memmove(&hCur[st + sp + 1], &hCur[st + sp], (sp - 1) * sizeof(double));
            memmove(&hCur[st + 2 * sp + 1], &hCur[st + 2 * sp], (sp - 1) * sizeof(double));
            memmove(&hCur[st + 3 * sp + 1], &hCur[st + 3 * sp], (sp - 1) * sizeof(double));
        }

        // Shift the two segments related to tau0 (s0,0 elements each, backward by 1)
        if (s0 > 1) {
            memmove(&hCur[st + 4 * sp + 1], &hCur[st + 4 * sp], (s0 - 1) * sizeof(double));
            memmove(&hCur[st + 4 * sp + s0 + 1], &hCur[st + 4 * sp + s0], (s0 - 1) * sizeof(double));
        }

        hCur[st] = Ik1p;
        hCur[st + sp] = Im1p;
        hCur[st + sp * 2] = Ik2p;
        hCur[st + sp * 3] = Im2p;
        hCur[st + sp * 4] = Ik0p;
        hCur[st + sp * 4 + s0] = Im0p;
    }
}

void TxLinePreCPU(int Tx_size, TX_value* Tx, double* I2)
{
#pragma omp parallel for
    for (int c = 0; c < 15; c++)
    {
        I2[c] = 0;
    }
#pragma omp parallel for
    for (int idx = 0; idx < Tx_size; idx++)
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

        #pragma omp atomic
                I2[Afrm] -= Ia1;
        #pragma omp atomic
                I2[Ato] -= Ia2;
        #pragma omp atomic
                I2[Bfrm] -= Ib1;
        #pragma omp atomic
                I2[Bto] -= Ib2;
        #pragma omp atomic
                I2[Cfrm] -= Ic1;
        #pragma omp atomic
                I2[Cto] -= Ic2;
    }
}

extern "C" int program(double t, int flag, double* hTxI, double* hTxV);
extern "C" void txRead(std::vector<TX_value>& tx, const std::string& filename_tx);

int main (int argc, char* argv[]) {

    // Ensure this has the arguments that it needs to start
    // This should be launched either with:
    // 
    // 1. Client ID
    // 2. Host Name
    // 3. Port Number
    // 4. Communication Fabric Path
    // 5. Run Duration
    //
    // OR
    //
    // 1. Configuration Path
    // 2. Run Duration
    // 
    double run_time = 0.0;

    if (argc == 6)
    {
        int client_id = atoi(argv[1]);
        char* host_name = argv[2];
        int port = atoi(argv[3]);
        char* communication_fabric = argv[4];
        run_time = atof(argv[5]);

        EmtdcCosimulation_InitializeCosimulation(communication_fabric, host_name, port, client_id);
    }
    else if (argc == 3)
    {
        EmtdcCosimulation_InitializeCosimulationCfg(argv[1]);
        run_time = atof(argv[2]);
    }
    else
        return 2; // Improper arguments

    // Get the channel
    EmtdcCosimulation_Channel* channel = EmtdcCosimulation_FindChannel(1);
    if (channel == nullptr)
        return 3; // Channel not found

    int flag = 0;
    double dt = 20e-6;
    double t = 0;
    double hTxI[15], hTxV[15], GPU_I[6], GPU_V[6], I[9], V[9];
    for (int i = 0; i < 15; ++i)
    {
        hTxI[i] = 0;
        hTxV[i] = 0;
    }
    std::vector<TX_value> Tx_link;
    txRead(Tx_link, "TxLink.txt");
    int Tx_size_link = Tx_link.size();
    std::vector<double> hCPU(316, 0); // need to see the amount here 

    TxLinePreCPU(Tx_size_link, Tx_link.data(), hTxI);
    // Send the currents to PSCAD : Here
    std::memcpy(GPU_I, hTxI, 6 * sizeof(double));
    std::memcpy(I, &hTxI[6], 9 * sizeof(double));

    program(t, flag, GPU_I, GPU_V);
    std::memcpy(&hTxV[0], GPU_V, 6 * sizeof(double));
    TxLinePostCPU(Tx_size_link, Tx_link.data(), dt, hTxV, hCPU.data());

    flag = 1;
    while (t <= run_time) {
        TxLinePreCPU(Tx_size_link, Tx_link.data(), hTxI);
        // Send the currents to PSCAD : Here
        std::memcpy(GPU_I, hTxI, 6 * sizeof(double));
        std::memcpy(I, &hTxI[6], 9 * sizeof(double));
        for (int i = 0; i < 9; i++)
        {
            channel->SetValue(channel, I[i], i);
        }
        channel->Send(channel, t);

        program(t, flag, GPU_I, GPU_V);
        std::memcpy(&hTxV[0], GPU_V, 6 * sizeof(double));
        // Add the voltages from PSCAD : Here
        //if (t <= run_time)
        //{
          for (int i = 0; i < 9; i++)
          {
             V[i] = channel->GetValue(channel, t, i);
          }
        //}
        std::memcpy(&hTxV[6], V, 9 * sizeof(double));
        TxLinePostCPU(Tx_size_link, Tx_link.data(), dt, hTxV, hCPU.data());
        t = t + dt;
    }
    flag = 2;
    TxLinePreCPU(Tx_size_link, Tx_link.data(), hTxI);
    // Send the currents to PSCAD : Here
    std::memcpy(GPU_I, hTxI, 6 * sizeof(double));
    std::memcpy(I, &hTxI[6], 9 * sizeof(double));

    program(t, flag, GPU_I, GPU_V);
    std::memcpy(&hTxV[0], GPU_V, 6 * sizeof(double));

    std::memcpy(&hTxV[6], V, 9 * sizeof(double));
    TxLinePostCPU(Tx_size_link, Tx_link.data(), dt, hTxV, hCPU.data());

    EmtdcCosimulation_FinalizeCosimulation();

    return 0;
}