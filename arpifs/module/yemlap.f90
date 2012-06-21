MODULE YEMLAP


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------
!*    Constants related to the Laplace space

!  NCPL2M :  number of complex Laplace coefficient for m given (local)
!  NCPL2MG:  number of complex Laplace coefficient for m given (global)
!  NCPL4M :  number of real    Laplace coefficient for m given (local)
!  NCPL4MG:  number of real    Laplace coefficient for m given (global)
!  NCPLM  :  number of complex real/imag. Laplace coefficient for m given
!            (half of NCPL2M)
INTEGER_M,ALLOCATABLE:: NCPL2M(:)
INTEGER_M,ALLOCATABLE:: NCPL4M(:)
INTEGER_M,ALLOCATABLE:: NCPL2MG(:)
INTEGER_M,ALLOCATABLE:: NCPL4MG(:)
INTEGER_M,ALLOCATABLE:: NCPLM(:)
!  NCPL2N :  number of complex Laplace coefficient for n given
!  NCPL4N :  number of real    Laplace coefficient for n given
!  NCPLN  :  number of complex real/imag. coefficient for n given
!            (half of NCPL2N)
INTEGER_M,ALLOCATABLE:: NCPL2N(:)
INTEGER_M,ALLOCATABLE:: NCPL4N(:)
INTEGER_M,ALLOCATABLE:: NCPLN(:)
!  RLEPDIN:  eigen-values of the Laplace operator
!  RLEPINN:  eigen-values of its inverse
REAL_B,ALLOCATABLE:: RLEPDIN(:)
REAL_B,ALLOCATABLE:: RLEPINN(:)
!  RLEPDIM:  eigen-values of the Laplace operator
!  RLEPINM:  eigen-values of its inverse
REAL_B,ALLOCATABLE:: RLEPDIM(:)
REAL_B,ALLOCATABLE:: RLEPINM(:)
!  NESM0 : address (local) in a spectral array of (n, m=0)
!  NESM0G: address (global) in a spectral array of (n, m=0)
!  NESRN : number of real (and imaginary) Laplace coefficients
!          for n given and m different from 0
!  NESPZERO: global adresses in the (global-dimensioned) spectral arrays
!            of those coefficients which are always zero, id est:
!            m = 0 - coefficients 3 and 4 for every quadruplet (1,2,3,4)
!            n = 0 - coefficients 2 and 4 for every quadruplet (1,2,3,4)
INTEGER_M,ALLOCATABLE:: NESM0(:)
INTEGER_M,ALLOCATABLE:: NESRN(:)
INTEGER_M,ALLOCATABLE:: NESPZERO(:)
INTEGER_M,ALLOCATABLE:: NESM0G(:)

!  NPME  : address for the Laplace operator and its inverse
INTEGER_M,ALLOCATABLE:: NPME(:)
!  NPNE  : address for the Laplace operator and its inverse
INTEGER_M,ALLOCATABLE:: NPNE(:)
!  MVALUE: wavenumber M for the given spectral coefficient
INTEGER_M,ALLOCATABLE:: MVALUE(:)



!        POINTER STATEMENTS

!AB   POINTER (MCPL2M,NCPL2M)  ,(MCPL4M,NCPL4M)  ,(MCPLM,NCPLM)
!AB   POINTER (MCPL2N,NCPL2N)  ,(MCPL4N,NCPL4N)  ,(MCPLN,NCPLN)
!AB   POINTER (MLEPDIN,RLEPDIN),(MLEPINN,RLEPINN)
!AB   POINTER (MLEPDIM,RLEPDIM),(MLEPINM,RLEPINM)
!AB   POINTER (MESM0,NESM0)    ,(MESRN,NESRN)
!AB   POINTER (MNPME,NPME)     ,(MNPNE,NPNE)

!     ------------------------------------------------------------------
END MODULE YEMLAP
