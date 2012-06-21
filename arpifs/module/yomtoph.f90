MODULE YOMTOPH


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!*
!     ------------------------------------------------------------------
!     Top limits of parametrization call
!     we have one by parameterization,
!              ETXXXX : Top pressure
!              NTXXXX : Corresponding level in standard atmosphere

!       ETQSAT,ETDIFU,ETCOEF,ETDRAG,ETCVIM,ETPLUI,ETRADI,ETNEBU
!       ETOZON,ETDRME,ETCOEFE
!       NTQSAT,NTDIFU,NTCOEF,NTDRAG,NTCVIM,NTPLUI,NTRADI,NTNEBU
!       NTOZON,NTDRME,NTCOEFE

!     Constants for Mesospheric drag parameterization

!       XDRMUK  : Mesospheric drag coefficient for U and V
!       XDRMUP  : Bottom pressure for U and V
!       XDRMTK  : Mesospheric drag coefficient for T
!       XDRMTP  : Bottom pressure for T

!       RMESOU(NFLEV)  : Vertical mesospheric drag profil for U and V
!       RMESOT(NFLEV)  : Vertical mesospheric drag profil for T


REAL_B,ALLOCATABLE:: RMESOU(:)
REAL_B,ALLOCATABLE:: RMESOT(:)

INTEGER_M :: NTQSAT
INTEGER_M :: NTDIFU
INTEGER_M :: NTCOEF
INTEGER_M :: NTDRAG
INTEGER_M :: NTCVIM
INTEGER_M :: NTPLUI
INTEGER_M :: NTRADI
INTEGER_M :: NTNEBU
INTEGER_M :: NTOZON
INTEGER_M :: NTDRME
INTEGER_M :: NTCOEFE
REAL_B :: ETQSAT
REAL_B :: ETDIFU
REAL_B :: ETCOEF
REAL_B :: ETDRAG
REAL_B :: ETCVIM
REAL_B :: ETPLUI
REAL_B :: ETRADI
REAL_B :: ETNEBU
REAL_B :: ETOZON
REAL_B :: ETDRME
REAL_B :: ETCOEFE
REAL_B :: XDRMUK
REAL_B :: XDRMUP
REAL_B :: XDRMTK
REAL_B :: XDRMTP




!     ------------------------------------------------------------------
END MODULE YOMTOPH
