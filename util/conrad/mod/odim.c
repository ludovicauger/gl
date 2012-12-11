#ifdef USE_ODIM
#include "odim.h"

unsigned char * my_compress(varfl * buf, int n, int * ncomp)
{
  int nchar = n*sizeof(varfl);
  unsigned char * CompDataBuff = malloc(compressBound(nchar));
  unsigned long DestBuffSize = compressBound(nchar);
  int i, j;
  unsigned char * tempo = calloc(nchar,sizeof(unsigned char));
  for (i = 0; i < nchar/sizeof(varfl); ++i) {
    unsigned char * p = (unsigned char *)(&buf[i]);
    for (j = 0; j < sizeof(varfl); ++j) {
      tempo[i*sizeof(varfl)+j] = p[j];
    }
  }
  if (compress(CompDataBuff, &DestBuffSize,
		tempo, nchar) != Z_OK) {
    free(tempo);
    return NULL;
  }
  free(tempo);
  *ncomp = DestBuffSize;
  return CompDataBuff;
}

varfl * my_decompress(unsigned char * buf, unsigned long n, int * ndecomp)
{
  unsigned char * UnCompDataBuff = malloc(*ndecomp);
  unsigned long DestBuffSize = *ndecomp;
  if (uncompress(UnCompDataBuff, &DestBuffSize, buf, n) != Z_OK) {
    return NULL;
  }
  return (varfl *)UnCompDataBuff;
}

char * set_fuseau(char * nouveau)
{
  if (!nouveau) return nouveau;
  {
    char * ancien = getenv("TZ");
    if (ancien) ancien -= strlen("TZ=");
    putenv(nouveau);
    tzset();
    return ancien;
  }
}
#endif
