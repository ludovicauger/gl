MODULE COMBUFRN

#include "tsmbkind.h"

USE PARBUFR


IMPLICIT NONE



!*     COMBUFRN - EXPECTED EXPANDED BUFR FORMAT FOR DIFFERENT
!                       REPORT TYPE (NUMERIC TYPE)

!          D. VASILJEVIC   ECMWF     19/9/94


!     NAME            TYPE          MEANING
!     ----            ----          -------
!     NBDESCR()         I      EXPANDED BUFR DESCRIPTORS


INTEGER_M :: NBDESCR(JPMXBEL,JPMXBST,JPMXBOT)

!-----------------------------------------------------------------------

END MODULE COMBUFRN
