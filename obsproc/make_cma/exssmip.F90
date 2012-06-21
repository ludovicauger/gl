SUBROUTINE EXSSMIP(PVALUES,KDIM1 ,KDIM2,KN,&
                   &KLAT   ,PLAT  ,KLON ,PLON,KTOSUR,PTOSUR,&
                   &KVERSG ,PVERSG,&
                   &KBRT1  ,PBRT1 ,KBRT2,PBRT2,&
                   &KTIMQ  ,PTIMQ ,KY   ,KYEAR,KMO  ,KMONTH,&
                   &KDA    ,KDAY  ,KHO  ,KHOUR,KMI  ,KMIN  ,&
                   &KSE    ,KSEC                            )

!**** SUBROUTINE EXSSMIP - GET SSMI EXTRA POINT PARAMETERS

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        SSMI EXTRA POINT PARAMETERS

!**   INTERFACE
!     ---------

!        CALL EXSSMIP(PVALUES,KDIM1 ,KDIM2,
!                     KLAT   ,PLAT  ,KLON ,PLON,KTOSUR,PTOSUR,
!                     KVERSG ,PVERSG,
!                     KBRT1  ,PBRT1 ,KBRT2,PBRT2,
!                     KTIMQ  ,PTIMQ ,KY   ,KYEAR,KMO  ,KMONTH,
!                     KDA    ,KDAY  ,KHO  ,KHOUR,KMI  ,KMIN  ,
!                     KSE    ,KSEC                            )
!     WHERE:
!            PVALUES = BUFR VALUES ARRAY
!            KDIM1   = DIMENSION 1
!            KDIM2   = DIMENSION 2
!            KN      = SET NO.
!            KLAT    = LAT POSITION
!            PLAT    = LAT
!            KLON    = LON POSITION
!            PLON    = LON
!            KTOSUR  = TYPE OF SURFACE POSITION
!            PTOSUR  = TYPE OF SURFACE
!            KVERSG  = VERTICAL SIGNIFICANCE POSITION
!            PVERSG  = VERTICAL SIGNIFICANCE
!            KBRT1   = BRIGHTNESS TEMPERATURE 1 POSITION
!            PBRT1   = BRIGHTNESS TEMPERATURE 1
!            KBRT2   = BRIGHTNESS TEMPERATURE 2 POSITION
!            PBRT2   = BRIGHTNESS TEMPERATURE 2
!            KTIMQ   = TIME QUALIFIER POSITION
!            PTIMQ   = TIME QUALIFIER
!            KY      = YEAR POSITION
!            KYEAR   = YEAR
!            KMO     = MONTH POSITION
!            KMONTH  = MONTH
!            KDA     = DAY POSITION
!            KDAY    = DAY
!            KHO     = HOUR POSITION
!            KHOUR   = HOUR
!            KMI     = MINUTE POSITION
!            KMIN    = MINUTE
!            KSE     = SECONDE POSITION
!            KSEC    = SECONDE

!        EXSSMIP IS CALLED BY SUBROUTINE SSMISIN

!     METHOD
!     ------

!        THE SSMI EXTRA POINT PARAMETERS ARE EXTRACTED.


!     EXTERNALS
!     ---------

!        NONE

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,&
            &R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,&
            &RUPMLIM  ,RDWMLIM  ,EPSMAC
USE YOMIOD   , ONLY : NOUT


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM) :: KBRT1
INTEGER(KIND=JPIM) :: KBRT2
INTEGER(KIND=JPIM) :: KDA
INTEGER(KIND=JPIM) :: KDAY
INTEGER(KIND=JPIM) :: KDIM1
INTEGER(KIND=JPIM) :: KDIM2
INTEGER(KIND=JPIM) :: KHO
INTEGER(KIND=JPIM) :: KHOUR
INTEGER(KIND=JPIM) :: KLAT
INTEGER(KIND=JPIM) :: KLON
INTEGER(KIND=JPIM) :: KMI
INTEGER(KIND=JPIM) :: KMIN
INTEGER(KIND=JPIM) :: KMO
INTEGER(KIND=JPIM) :: KMONTH
INTEGER(KIND=JPIM) :: KN
INTEGER(KIND=JPIM) :: KSE
INTEGER(KIND=JPIM) :: KSEC
INTEGER(KIND=JPIM) :: KTIMQ
INTEGER(KIND=JPIM) :: KTOSUR
INTEGER(KIND=JPIM) :: KVERSG
INTEGER(KIND=JPIM) :: KY
INTEGER(KIND=JPIM) :: KYEAR

!     DUMMY REAL SCALARS
REAL(KIND=JPRB) :: PBRT1
REAL(KIND=JPRB) :: PBRT2
REAL(KIND=JPRB) :: PLAT
REAL(KIND=JPRB) :: PLON
REAL(KIND=JPRB) :: PTIMQ
REAL(KIND=JPRB) :: PTOSUR
REAL(KIND=JPRB) :: PVERSG

REAL(KIND=JPRB) ::PVALUES(KDIM1,KDIM2)

!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: KBP, KVAL, KVAR

!     LOCAL REAL SCALARS
REAL(KIND=JPRB) :: PCONF, PDD, PFF, PTARG






!-----------------------------------------------------------------------

#include "stmfun.h"
!*
!-----------------------------------------------------------------------

!        1.             SSMI EXTRA POINT PARAMETERS
!                       ---------------------------

IF(.NOT.(PVALUES(KLAT   ,KN) >= RDWMLIM.AND.&
         &PVALUES(KLAT   ,KN) <= RUPMLIM     )) THEN
  PLAT   = PVALUES(KLAT   ,KN)
ENDIF
IF(.NOT.(PVALUES(KLON   ,KN) >= RDWMLIM.AND.&
         &PVALUES(KLON   ,KN) <= RUPMLIM     )) THEN
  PLON   = PVALUES(KLON   ,KN)
ENDIF
IF(.NOT.(PVALUES(KTOSUR ,KN) >= RDWMLIM.AND.&
         &PVALUES(KTOSUR ,KN) <= RUPMLIM     )) THEN
  PTOSUR = PVALUES(KTOSUR ,KN)
ENDIF
IF(.NOT.(PVALUES(KVERSG ,KN) >= RDWMLIM.AND.&
         &PVALUES(KVERSG ,KN) <= RUPMLIM     )) THEN
  PVERSG = PVALUES(KVERSG ,KN)
ENDIF
IF(.NOT.(PVALUES(KBRT1  ,KN) >= RDWMLIM.AND.&
         &PVALUES(KBRT1  ,KN) <= RUPMLIM     )) THEN
  PBRT1  = PVALUES(KBRT1  ,KN)
ENDIF
IF(.NOT.(PVALUES(KBRT2  ,KN) >= RDWMLIM.AND.&
         &PVALUES(KBRT2  ,KN) <= RUPMLIM     )) THEN
  PBRT2  = PVALUES(KBRT2  ,KN)
ENDIF
IF(.NOT.(PVALUES(KTIMQ  ,KN) >= RDWMLIM.AND.&
         &PVALUES(KTIMQ  ,KN) <= RUPMLIM     )) THEN
  PTIMQ  = PVALUES(KTIMQ  ,KN)
ENDIF
IF(.NOT.(PVALUES(KY     ,KN) >= RDWMLIM.AND.&
         &PVALUES(KY     ,KN) <= RUPMLIM     )) THEN
  KYEAR  = INT(PVALUES(KY    ,KN))
!       KYEAR  = MOD(KYEAR,100)
  IF(KYEAR < 1000)    THEN
    WRITE(NOUT,'(''0EXSSMIP; 4 DIGIT YEAR IS EXPECTED'')')
    CALL ABOR1('SUBROUTINE EXSSMIP')
  ENDIF
ENDIF
IF(.NOT.(PVALUES(KMO    ,KN) >= RDWMLIM.AND.&
         &PVALUES(KMO    ,KN) <= RUPMLIM     )) THEN
  KMONTH = INT(PVALUES(KMO   ,KN))
ENDIF
IF(.NOT.(PVALUES(KDA    ,KN) >= RDWMLIM.AND.&
         &PVALUES(KDA    ,KN) <= RUPMLIM     )) THEN
  KDAY   = INT(PVALUES(KDA   ,KN))
ENDIF
IF(.NOT.(PVALUES(KHO    ,KN) >= RDWMLIM.AND.&
         &PVALUES(KHO    ,KN) <= RUPMLIM     )) THEN
  KHOUR  = INT(PVALUES(KHO   ,KN))
ENDIF
IF(.NOT.(PVALUES(KMI    ,KN) >= RDWMLIM.AND.&
         &PVALUES(KMI    ,KN) <= RUPMLIM     )) THEN
  KMIN   = INT(PVALUES(KMI   ,KN))
ENDIF
IF(.NOT.(PVALUES(KSE    ,KN) >= RDWMLIM.AND.&
         &PVALUES(KSE    ,KN) <= RUPMLIM     )) THEN
  KSEC   = INT(PVALUES(KSE   ,KN))
ENDIF
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

RETURN
END SUBROUTINE EXSSMIP
