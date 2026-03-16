#!/usr/bin/env python3
"""Matrix decompositions — LU and QR."""
import math

def lu_decompose(A):
    n = len(A); L = [[0]*n for _ in range(n)]; U = [row[:] for row in A]
    for i in range(n): L[i][i] = 1
    for k in range(n):
        for i in range(k+1, n):
            L[i][k] = U[i][k] / U[k][k]
            for j in range(k, n): U[i][j] -= L[i][k] * U[k][j]
    return L, U

def qr_decompose(A):
    m, n = len(A), len(A[0])
    Q = [[0]*n for _ in range(m)]; R = [[0]*n for _ in range(n)]
    cols = [[A[i][j] for i in range(m)] for j in range(n)]
    ortho = []
    for j in range(n):
        v = list(cols[j])
        for k in range(j):
            R[k][j] = sum(ortho[k][i]*cols[j][i] for i in range(m))
            v = [v[i]-R[k][j]*ortho[k][i] for i in range(m)]
        R[j][j] = math.sqrt(sum(x*x for x in v))
        ortho.append([x/R[j][j] for x in v])
    for i in range(m):
        for j in range(n): Q[i][j] = ortho[j][i]
    return Q, R

def main():
    A = [[2,1],[4,3]]
    L, U = lu_decompose(A); print(f"L={L}, U={U}")
    Q, R = qr_decompose([[1,1],[1,-1],[0,1]]); print(f"R={R}")

if __name__ == "__main__": main()
