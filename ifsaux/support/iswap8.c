#include <string.h>

static const char * T = "abcd";
static const int dTle = 0x64636261;
static const int dTbe = 0x61626364;

void iswap_ (char * a, const char * b, int * _t, int * _n)
{
  int * dT = (int *)T;
  int t = *_t;
  int n = *_n;
  int i, j;

  if (*dT == dTle)
    {
      for (i = 0; i < n; i++)
        for (j = 0; j < t / 2; j++)
          {
            char c = b[i*t+j]; /* a and b may be the same */
            a[i*t+j] = b[i*t+t-j-1];
            a[i*t+t-j-1] = c;
          }
    }
  else
    {
      size_t nbytes = t * n;
      memcpy (a, b, nbytes);
    }

}
