MODULE COMBUFRN

USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE PARBUFR


IMPLICIT NONE



!*     COMBUFRN - EXPECTED EXPANDED BUFR FORMAT FOR DIFFERENT
!                       REPORT TYPE (NUMERIC TYPE)

!          D. VASILJEVIC   ECMWF     19/9/94


!     NAME            TYPE          MEANING
!     ----            ----          -------
!     NBDESCR()         I      EXPANDED BUFR DESCRIPTORS


INTEGER(KIND=JPIM) :: NBDESCR(JPMXBEL,JPMXBST,JPMXBOT)

!-----------------------------------------------------------------------

END MODULE COMBUFRN
