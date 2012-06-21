MODULE YOMLAP


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------
!*    Constants related to the Laplace space

!  NLSCM :  number of complex symmetric Laplace coefficient for m given
!  NLACM :     "   "  complex anti------    "        "        "     "
!  NLCM  :  number of complex Laplace coefficient for m given
!  NLSCM(0:NSMAX),NLACM(0:NSMAX),NLCM(0:NSMAX)
!  NLSCN :  number of complex symmetric Laplace coefficient for n given
!  NLACN :     "   "  complex anti------    "        "        "     "
!  NLCN  :  number of complex Laplace coefficient for n given
!  NLSCN(0:NSMAX),NLACN(0:NSMAX),NLCN(0:NSMAX)
!  RLAPDI(-1:NSMAX+2) :  eigen-values of the Laplace operator
!  RLAPIN(-1:NSMAX+2) :  eigen-values of its inverse
!  RCAPDI(0:NCMAX)    :  same as RLAPDI and RLAPIN but on
!  RCAPIN(0:NCMAX)    :   the geographic sphere (truncation NCMAX)
!  RTAPDI(0:NTMAX)    :  same as RLAPDI and RLAPIN
!  RTAPIN(0:NTMAX)    :        but for NTMAX
!  RLGRIDFAC(0:NSMAX) :  Linear grid smoothing factor function of n
!  REPSNM : eps(n,m) used in the Legendre transforms
!  REPSNM((NSMAX+1)*(NSMAX+2)/2+(NTMAX+2-NSMAX)*(NSMAX+1))
!  RN(-1:NTMAX+3)     : real(n) used in the Legendre transforms
!  NLTN(-1:NTMAX+2)   : NTMAX+2-n used in the Legendre transforms

!  NASN0(0:NSMAX) : address in a spectral array of (n, m=0)
!  NASM0(0:NSMAX) : address in a spectral array of (m, n=m)
!  NASM0G(0:NSMAX): address in a global version of spectral array of (m, n=m)
!  NASRN(0:NSMAX) : number of real (and imaginary) Laplace coefficients
!         for n given and m different from 0
!  NACM0(0:NCMAX) : same as  NASM0 but for the geographic sphere (NCMAX)
!  NATM0(0:NTMAX) : same as NASM0 but for NTMAX
!  NATLM0(0:NTLMAX) : same as NASM0 but for NTLMAX
!  NVALUE(NTPEC2) : n value for each NSPEC2 spectral coeffient
!  NCVALUE(NTPEC2): n value for each NCPEC2 spectral coeffient
!  NTVALUE(NTPEC2): n value for each NTPEC2 spectral coeffient
!  NSTREL(NSPEC2) : position of spectral coeffient in T-arrays
!  MYMS(0:NUMP)   : actual wave numbers handled by this processor
!  NSPINDX(NSEFRE): Index relationship between spectral control
!                    variables and spectral state variables
!  NSPINDXG       : Global version of NSPINDX
!  NVAINDX        : Relationship between control space and spectral spa.
!  NSPZERO(0:NSMAX): Index for the imaginary m=0 values
!  NSE0(0:NSMAX) : Index array, used for example in Helmholtz operator and
!                  horizontal diffusion operator, to find the first element
!                  of the non-zero diagonals of these operators for each
!                  zonal wave number m.
!  NSPNSUM(0:NSMAX): Spectral coeffients up to and incl. a total wavenumber
!  NLCMTC(0:NTCMAX) : number of complex Laplace coefficient for m given,
!           for transmission coefficients.
!  NATCM0(0:NTCMAX) : address in a spectral array of (m, n=m) corresponding
!           to truncation NTCMAX (transmission coefficients).
!  NLTCN(-1:NTCMAX+2): address array for Legendre polynomials.
!  NTCINDX          : index relationship between spectral control variables
!                     and spectral state variables for transmission
!                     coefficients.

INTEGER_M,ALLOCATABLE:: NLSCM(:)
INTEGER_M,ALLOCATABLE:: NLACM(:)
INTEGER_M,ALLOCATABLE:: NLCM(:)
INTEGER_M,ALLOCATABLE:: NLSCN(:)
INTEGER_M,ALLOCATABLE:: NLACN(:)
INTEGER_M,ALLOCATABLE:: NLCN(:)
INTEGER_M,ALLOCATABLE:: NLTN(:)
INTEGER_M,ALLOCATABLE:: NASN0(:)
INTEGER_M,ALLOCATABLE:: NASM0(:)
INTEGER_M,ALLOCATABLE:: NASM0G(:)
INTEGER_M,ALLOCATABLE:: NASRN(:)
INTEGER_M,ALLOCATABLE:: NACM0(:)
INTEGER_M,ALLOCATABLE:: NATM0(:)
INTEGER_M,ALLOCATABLE:: NATLM0(:)
INTEGER_M,ALLOCATABLE:: NVALUE(:)
INTEGER_M,ALLOCATABLE:: NCVALUE(:)
INTEGER_M,ALLOCATABLE:: NTVALUE(:)
INTEGER_M,ALLOCATABLE:: NSTREL(:)
INTEGER_M,ALLOCATABLE:: MYMS(:)
INTEGER_M,ALLOCATABLE:: NSPINDX(:)
INTEGER_M,ALLOCATABLE:: NSPINDXG(:)
INTEGER_M,ALLOCATABLE:: NVAINDX(:)
INTEGER_M,ALLOCATABLE:: NSPZERO(:)
INTEGER_M,ALLOCATABLE:: NSE0(:)
INTEGER_M,ALLOCATABLE:: NSPNSUM(:)
INTEGER_M,ALLOCATABLE:: NLCMTC(:)
INTEGER_M,ALLOCATABLE:: NATCM0(:)
INTEGER_M,ALLOCATABLE:: NLTCN(:)
INTEGER_M,ALLOCATABLE:: NTCINDX(:)
REAL_B,ALLOCATABLE:: RLAPDI(:)
REAL_B,ALLOCATABLE:: RLAPIN(:)
REAL_B,ALLOCATABLE:: RCAPDI(:)
REAL_B,ALLOCATABLE:: RCAPIN(:)
REAL_B,ALLOCATABLE:: RTAPDI(:)
REAL_B,ALLOCATABLE:: RTAPIN(:)
REAL_B,ALLOCATABLE:: RLGRIDFAC(:)
REAL_B,ALLOCATABLE:: REPSNM(:)
REAL_B,ALLOCATABLE:: RN(:)




!     ------------------------------------------------------------------
END MODULE YOMLAP
