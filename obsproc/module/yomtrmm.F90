MODULE YOMTRMM

#include "tsmbkind.h"

USE PARTRMM


IMPLICIT NONE



!*     YOMTRMM - VARIOUS TRMM PARAMETERS/ARRAYS

!          E. GERARD       ECMWF     12/05/1999


!     NAME            TYPE          MEANING
!     ----            ----          -------
!     NMXTMLI            I      MAX NUMBER OF TRMM LINES IN 1 ORBIT
!     NMXTMEL            I      MAX NUMBER OF ELEMENTS IN 1 SCAN

!     NTRMMSKI           I      NUMBER OF POINTS TO SKIP ALONG/ACROSS

!     LTRMMTHI           L      TRMM THINNING SWITCH

!     LTRMMLMA           L      TRMM LINE MASK
!     LTRMMEMA           L      TRMM ELEMENT MASK  

INTEGER_M :: NMXTMLI
INTEGER_M :: NMXTMEL
INTEGER_M :: NTRMMSKI

LOGICAL LTRMMTHI
LOGICAL LTRMMLMA(JPMXTMLI)
LOGICAL LTRMMEMA(JPMXTMEL)


!-----------------------------------------------------------------------

END MODULE YOMTRMM
