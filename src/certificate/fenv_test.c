#include <stdio.h>
#include <fenv.h>
#pragma STDC FENV_ACCESS ON
int main(void) {
    volatile double one = 1.0, three = 3.0, a = 0.1, b = 0.7;
    double d, u, d2, u2;
    fesetround(FE_DOWNWARD);
    d = one / three;
    d2 = a * b + one;
    fesetround(FE_UPWARD);
    u = one / three;
    u2 = a * b + one;
    fesetround(FE_TONEAREST);
    printf("down %.20g\nup   %.20g\nok=%d ok2=%d\n", d, u, d < u, d2 < u2);
    return !(d < u && d2 < u2);
}
