MODULE COMBUFRC

USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE PARBUFR


IMPLICIT NONE



!*     COMBUFRC - EXPECTED EXPANDED BUFR FORMAT FOR DIFFERENT
!                       REPORT TYPE (CHARACTER TYPE)

!          D. VASILJEVIC   ECMWF     19/9/94


!     NAME            TYPE          MEANING
!     ----            ----          -------
!     CBNAMES()       C*64     EXPANDED BUFR NAMES
!     CBUNITS()       C*24     EXPANDED BUFR UNITS


CHARACTER*64 CBNAMES(JPMXBEL,JPMXBST,JPMXBOT)
CHARACTER*24 CBUNITS(JPMXBEL,JPMXBST,JPMXBOT)

!-----------------------------------------------------------------------

END MODULE COMBUFRC
