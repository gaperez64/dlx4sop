// From https://github.com/mjsutcliffe99/ABSTRACTS
// circuits/random_fixed_q20/rfq_q20_d21_sigInf_s1.qasm
//
// MIT License
//
// Copyright (c) 2026 Matthew Sutcliffe
//
// Permission is hereby granted, free of charge, to any person obtaining a copy
// of this software and associated documentation files (the "Software"), to deal
// in the Software without restriction, including without limitation the rights
// to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
// copies of the Software, and to permit persons to whom the Software is
// furnished to do so, subject to the following conditions:
//
// The above copyright notice and this permission notice shall be included in all
// copies or substantial portions of the Software.
//
// THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
// IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
// FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
// AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
// LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
// OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
// SOFTWARE.

OPENQASM 2.0;
include "qelib1.inc";
qreg q[20];
t q[2];
s q[15];
cx q[15], q[12];
cx q[3], q[16];
s q[12];
s q[0];
rx(0.5*pi) q[8];
rx(0.5*pi) q[7];
rx(0.5*pi) q[3];
cx q[0], q[1];
t q[17];
rx(0.5*pi) q[13];
rx(0.5*pi) q[16];
t q[14];
cx q[17], q[7];
s q[7];
cx q[9], q[0];
s q[17];
cx q[3], q[6];
rx(0.5*pi) q[9];
s q[10];
cx q[16], q[13];
rx(0.5*pi) q[6];
s q[18];
cx q[15], q[17];
s q[1];
s q[12];
s q[5];
s q[11];
s q[16];
t q[5];
rx(0.5*pi) q[12];
s q[0];
s q[9];
rx(0.5*pi) q[19];
rx(0.5*pi) q[12];
rx(0.5*pi) q[5];
rx(0.5*pi) q[0];
cx q[17], q[18];
s q[18];
s q[8];
rx(0.5*pi) q[19];
cx q[0], q[13];
cx q[16], q[4];
rx(0.5*pi) q[17];
t q[1];
s q[11];
rx(0.5*pi) q[6];
cx q[13], q[16];
cx q[13], q[11];
rx(0.5*pi) q[19];
s q[19];
t q[7];
rx(0.5*pi) q[17];
rx(0.5*pi) q[2];
cx q[8], q[1];
cx q[2], q[3];
cx q[14], q[0];
cx q[8], q[7];
s q[19];
t q[9];
t q[5];
s q[5];
rx(0.5*pi) q[9];
s q[10];
s q[3];
s q[12];
s q[6];
s q[8];
cx q[16], q[6];
cx q[13], q[0];
s q[5];
s q[16];
rx(0.5*pi) q[17];
cx q[16], q[14];
t q[0];
s q[18];
cx q[13], q[1];
rx(0.5*pi) q[4];
cx q[1], q[10];
s q[2];
s q[9];
rx(0.5*pi) q[13];
rx(0.5*pi) q[4];
s q[1];
rx(0.5*pi) q[6];
cx q[18], q[14];
s q[19];
rx(0.5*pi) q[12];
t q[3];
t q[13];
rx(0.5*pi) q[15];
t q[12];
s q[15];
cx q[9], q[0];
s q[10];
cx q[18], q[4];
s q[6];
s q[3];
cx q[17], q[11];
cx q[17], q[15];
cx q[17], q[7];
rx(0.5*pi) q[8];
s q[10];
t q[7];
cx q[19], q[15];
s q[17];
cx q[10], q[1];
s q[12];
cx q[4], q[5];
s q[19];
rx(0.5*pi) q[12];
cx q[11], q[9];
rx(0.5*pi) q[3];
s q[8];
cx q[0], q[1];
s q[3];
cx q[1], q[7];
s q[18];
s q[3];
s q[7];
s q[12];
cx q[17], q[9];
rx(0.5*pi) q[15];
s q[6];
rx(0.5*pi) q[1];
t q[9];
rx(0.5*pi) q[10];
s q[10];
s q[2];
cx q[19], q[14];
s q[6];
cx q[17], q[15];
rx(0.5*pi) q[8];
s q[7];
s q[8];
t q[14];
rx(0.5*pi) q[7];
s q[9];
s q[5];
s q[18];
cx q[9], q[7];
s q[17];
rx(0.5*pi) q[19];
s q[7];
s q[8];
rx(0.5*pi) q[2];
rx(0.5*pi) q[0];
rx(0.5*pi) q[9];
cx q[11], q[16];
s q[4];
t q[10];
t q[4];
