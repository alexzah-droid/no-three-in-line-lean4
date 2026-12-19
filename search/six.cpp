// Reference verifier adapted from Appendix A of Thomas Prellberg,
// "A discrete wavefront construction for the no-three-in-line problem",
// https://arxiv.org/abs/2612.12629v1
// Licensed under CC BY 4.0: https://creativecommons.org/licenses/by/4.0/
// Note: whitespace, indentation, and line breaks are reformatted relative to
// the arXiv TeX source; the C++ token sequence and program output are
// identical to Appendix A of arXiv:2612.12629v1.

#include <algorithm>
#include <cstdio>
#include <cstdlib>
using namespace std;
using I = long long;
constexpr I Q = 32768, M = 6 * Q;
constexpr I h[6][6] = {
    {0, 27, 28, 23, 22, 19},
    {27, 31, 14, 12, 12, 21},
    {28, 14, 5, 8, 10, 15},
    {23, 12, 8, 7, 8, 12},
    {22, 12, 10, 8, 7, 10},
    {19, 21, 15, 12, 10, 9}
};

I ray(I X, I Y, I d, I a, I N, int r, int s) {
    if (r) X = M - X - d;
    if (s) Y = M - Y - d;
    I b = a + 1, cx = r ? 0 : M, cy = s ? 0 : M;
    I w = N * (cx - X - d) + (s ? b : a) * (cy - Y - d);
    I start = X + 2 * N * max(0LL, w) / (N * N + b * b), sum = 0;
    for (I i = start / Q; i < 6; i++) {
        I L = max(start, i * Q), R = (i + 1) * Q, old = 0;
        for (I j = Y / Q; j <= 6; j++) {
            I v = j == 6 ? 0 : h[r ? 5 - i : i][s ? 5 - j : j], c = v - old;
            old = v;
            I cut = j == Y / Q ? L : c > 0 ? X + N * (j * Q - Y - d) / b
                                           : a ? X + d + (N * (j * Q - Y) + a - 1) / a : M;
            sum += c * (R - clamp(cut, L, R));
        }
    }
    return sum;
}

I boxes[12], peak = 0;
void test(I x, I y, I d, int k) {
    if (x > y) return;
    boxes[k]++;
    I N = 16LL << k, v = 0;
    for (int t = 0; t < 2; t++)
        for (int s = 0; s < 2; s++)
            for (I a = 0; a < N; a++) {
                I X = t ? y : x, Y = t ? x : y;
                I z = min(31 * M, ray(X, Y, d, a, N, 0, s) + ray(X, Y, d, a, N, 1, 1 - s));
                v += z * z;
            }
    if (v <= 328 * M * M * N) {
        peak = max(peak, (v + N - 1) / N);
        return;
    }
    if (k == 11) exit(1);
    for (int j = 0; j < 4; j++)
        test(x + d / 2 * (j % 2), y + d / 2 * (j / 2), d / 2, k + 1);
}

int main() {
    for (int i = 0; i < 6; i++)
        for (int j = i; j < 6; j++)
            test(i * Q, j * Q, Q, 0);
    for (I v : boxes) printf("%lld ", v);
    printf("\nPASS %lld / %lld\n", peak, 100 * M * M);
}
