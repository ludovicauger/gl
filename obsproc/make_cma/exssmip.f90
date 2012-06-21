      SUBROUTINE EXSSMIP(PVALUES,KDIM1 ,KDIM2,KN,
     &                   KLAT   ,PLAT  ,KLON ,PLON,KTOSUR,PTOSUR,
     &                   KVERSG ,PVERSG,
     &                   KBRT1  ,PBRT1 ,KBRT2,PBRT2,
     &                   KTIMQ  ,PTIMQ ,KY   ,KYEAR,KMO  ,KMONTH,
     &                   KDA    ,KDAY  ,KHO  ,KHOUR,KMI  ,KMIN  ,
     &                   KSE    ,KSEC                            )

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


      USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,
     &            R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,
     &            RUPMLIM  ,RDWMLIM  ,EPSMAC
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"
      REAL
     & PVALUES(KDIM1,KDIM2)

!-----------------------------------------------------------------------

#include "stmfun.h"
!*
!-----------------------------------------------------------------------

!        1.             SSMI EXTRA POINT PARAMETERS
!                       ---------------------------

      IF(.NOT.(PVALUES(KLAT   ,KN).GE.RDWMLIM.AND.
     &         PVALUES(KLAT   ,KN).LE.RUPMLIM     )) THEN
        PLAT   = PVALUES(KLAT   ,KN)
      ENDIF
      IF(.NOT.(PVALUES(KLON   ,KN).GE.RDWMLIM.AND.
     &         PVALUES(KLON   ,KN).LE.RUPMLIM     )) THEN
        PLON   = PVALUES(KLON   ,KN)
      ENDIF
      IF(.NOT.(PVALUES(KTOSUR ,KN).GE.RDWMLIM.AND.
     &         PVALUES(KTOSUR ,KN).LE.RUPMLIM     )) THEN
        PTOSUR = PVALUES(KTOSUR ,KN)
      ENDIF
      IF(.NOT.(PVALUES(KVERSG ,KN).GE.RDWMLIM.AND.
     &         PVALUES(KVERSG ,KN).LE.RUPMLIM     )) THEN
        PVERSG = PVALUES(KVERSG ,KN)
      ENDIF
      IF(.NOT.(PVALUES(KBRT1  ,KN).GE.RDWMLIM.AND.
     &         PVALUES(KBRT1  ,KN).LE.RUPMLIM     )) THEN
        PBRT1  = PVALUES(KBRT1  ,KN)
      ENDIF
      IF(.NOT.(PVALUES(KBRT2  ,KN).GE.RDWMLIM.AND.
     &         PVALUES(KBRT2  ,KN).LE.RUPMLIM     )) THEN
        PBRT2  = PVALUES(KBRT2  ,KN)
      ENDIF
      IF(.NOT.(PVALUES(KTIMQ  ,KN).GE.RDWMLIM.AND.
     &         PVALUES(KTIMQ  ,KN).LE.RUPMLIM     )) THEN
        PTIMQ  = PVALUES(KTIMQ  ,KN)
      ENDIF
      IF(.NOT.(PVALUES(KY     ,KN).GE.RDWMLIM.AND.
     &         PVALUES(KY     ,KN).LE.RUPMLIM     )) THEN
        KYEAR  = INT(PVALUES(KY    ,KN))
!       KYEAR  = MOD(KYEAR,100)
        IF(KYEAR.LT.1000)    THEN
          WRITE(NOUT,'(''0EXSSMIP; 4 DIGIT YEAR IS EXPECTED'')')
          CALL ENDRUN
        ENDIF
      ENDIF
      IF(.NOT.(PVALUES(KMO    ,KN).GE.RDWMLIM.AND.
     &         PVALUES(KMO    ,KN).LE.RUPMLIM     )) THEN
        KMONTH = INT(PVALUES(KMO   ,KN))
      ENDIF
      IF(.NOT.(PVALUES(KDA    ,KN).GE.RDWMLIM.AND.
     &         PVALUES(KDA    ,KN).LE.RUPMLIM     )) THEN
        KDAY   = INT(PVALUES(KDA   ,KN))
      ENDIF
      IF(.NOT.(PVALUES(KHO    ,KN).GE.RDWMLIM.AND.
     &         PVALUES(KHO    ,KN).LE.RUPMLIM     )) THEN
        KHOUR  = INT(PVALUES(KHO   ,KN))
      ENDIF
      IF(.NOT.(PVALUES(KMI    ,KN).GE.RDWMLIM.AND.
     &         PVALUES(KMI    ,KN).LE.RUPMLIM     )) THEN
        KMIN   = INT(PVALUES(KMI   ,KN))
      ENDIF
      IF(.NOT.(PVALUES(KSE    ,KN).GE.RDWMLIM.AND.
     &         PVALUES(KSE    ,KN).LE.RUPMLIM     )) THEN
        KSEC   = INT(PVALUES(KSE   ,KN))
      ENDIF
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

      RETURN
      END SUBROUTINE EXSSMIP
