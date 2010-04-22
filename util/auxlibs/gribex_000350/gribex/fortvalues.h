#ifndef FORTVALUES_H
#define FORTVALUES_H

#include "fortint.h"

#define BYTE  0xFF & (fortint)

void mvbytes(char *, fortint * , int );
void rtbytes(fortint *, char * , int );

#endif /* End of FORTVALUES_H */
