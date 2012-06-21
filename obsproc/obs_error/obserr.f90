      SUBROUTINE OBSERR(KVAR,KOBTYP,KSQOBTYP,KCDTYP,KSQCDTYP,PLAT,PLON,
     &                  PRES1,PRES2, 
     &                  POBSERR                                        )

!****  SUBROUTINE OBSERR - RETRIEVE OBSERVATION ERROR

!         D. VASILJEVIC     ECMWF    21/10/94

!      PURPOSE
!      -------

!        RETRIEVE OBSERVATION ERROR

!**   INTERFACE
!     ---------

!        CALL OBSERR(KVAR,KOBTYP,KSQOBTYP,KCDTYP,KSQCDTYP,PLAT,PLON,
!                    PRES1,PRES2, 
!                    POBSERR                                        )
!     WHERE:
!           KVAR     = OBS. VARIABLE NUMBER
!           KOBTYP   = OBS. TYPE
!           KSQOBTYP = OBS. TYPE SQ. NO.
!           KCDTYP   = CODE TYPE
!           KSQCDTYP = CODE TYPE SQ. NO.
!           PLAT     = LATITUDE
!           PLON     = LONGITUDE
!           PRES1    = PRESSURE (VERTICAL REF. 1)
!           PRES2    = PRESSURE (VERTICAL REF. 2)
!           POBSERR  = OBS. ERROR

!         OBSERR IS CALLED BY SUBROUTINES

!     METHOD
!     ------

!        THE OBSERVATION ERROR IS ASSIGNED DEPENDING ON THE OBSERVATION
!     TYPE, ITS VERTICAL POSITION.

!     EXTERNALS
!     ---------

!        FIXERR - INTERPOLATE OBSERVATION ERROR IN VERTICAL
!        ENDRUN - ABORT

!**   MODIFICATIONS
!     -------------

!-----------------------------------------------------------------------


      USE YOMNUMC  , ONLY : RMDI
      USE YOMOERR  , ONLY : OEWIND   ,OETEMP   ,OEHEIG
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMCOCTP , ONLY : NTEMP    ,NPILOT
      USE YOMERR   , ONLY : LHEAREAD
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"
!*

!        0.       PRESET
!                 ------


!*          0.1   MISSING IND. FOR OBS. ERROR

      ZERROR = RMDI

!*          0.2   GEOGRAPHICAL AREA TO AREA 1

      IAREA  =   1

!*          0.3   GEOGRAPHICAL AREA 1 LAT/LON LIMITS

      ZLATA11  =  80.
      ZLATA12  =  30.
      ZLONA11  = -50.
      ZLONA12  =-170.

      ZLATA13  =  70.
      ZLATA14  =  45.
      ZLONA13  = -30.
      ZLONA14  =  20.

!*          0.3   GEOGRAPHICAL AREA 3 LAT/LON LIMITS

      ZLATA31  =  10.
      ZLATA32  = -60.
      ZLONA31  = -30.
      ZLONA32  = -90.

      ZLATA33  =  30.
      ZLATA34  = -40.
      ZLONA33  =  60.
      ZLONA34  = -20.
!*
!-----------------------------------------------------------------------


!        1.       WIND ERRORS
!                 -----------

      IF(KVAR.EQ.NVNUMB( 1).OR.
     &   KVAR.EQ.NVNUMB( 2).OR.
     &   KVAR.EQ.NVNUMB(56).OR.
     &   KVAR.EQ.NVNUMB(57)    ) THEN

!*          1.1   INTERPOLATE WIND ERRORS

        CALL FIXERR(OEWIND,IAREA,KSQOBTYP,KSQCDTYP,
     &   PRES1,PRES2,ZERROR)
!*
!-----------------------------------------------------------------------


!        2.       HEIGHT ERRORS
!                 -------------

      ELSEIF(KVAR.EQ.NVNUMB( 3))                       THEN

!*          2.1   FIND OUT AREA

        IF(LHEAREAD)                                      THEN

!*          2.1.1 ERRORS DEPENDENT ON AREA


!*          2.1.1.1 TEMP/PILOT

          IF(KOBTYP.EQ.NTEMP .OR.
     &     KOBTYP.EQ.NPILOT    )            THEN
            IAREA = 2
!              IF(PLAT.LE.  80..AND.
!    1            PLAT.GE.  30..AND.
!    2            PLON.LE. -50..AND.
!    3            PLON.GE.-170.    )               THEN
            IF(PLAT.LE.ZLATA11.AND.
     &       PLAT.GE.ZLATA12.AND.
     &       PLON.LE.ZLONA11.AND.
     &       PLON.GE.ZLONA12     )            THEN
              IAREA = 1
!              ELSE IF(PLAT.LE.  70..AND.
!    1                 PLAT.GE.  45..AND.
!    2                 PLON.GE. -30..AND.
!    3                 PLON.LE.  20.     )         THEN
            ELSEIF(PLAT.LE.ZLATA13.AND.
     &       PLAT.GE.ZLATA14.AND.
     &       PLON.GE.ZLONA13.AND.
     &       PLON.LE.ZLONA14     )       THEN
              IAREA = 1
!              ELSE IF(PLAT.LE.  10..AND.
!    1                 PLAT.GE. -60..AND.
!    2                 PLON.LE. -30..AND.
!    3                 PLON.GE. -90.     .OR.
!    4                 PLAT.LE.  30..AND.
!    5                 PLAT.GE. -40..AND.
!    6                 PLON.LE.  60..AND.
!    7                 PLON.GE. -20.         )     THEN
            ELSEIF((PLAT.LE.ZLATA31.AND.
     &       PLAT.GE.ZLATA32.AND.
     &       PLON.LE.ZLONA31.AND.
     &       PLON.GE.ZLONA32     ).OR.
     &       (PLAT.LE.ZLATA33.AND.
     &       PLAT.GE.ZLATA34.AND.
     &       PLON.LE.ZLONA33.AND.
     &       PLON.GE.ZLONA34     )    ) THEN
              IAREA = 3
            ENDIF

!*          2.1.1.2 OTHERS

          ELSE
            IAREA = 1
          ENDIF

!*          2.1.2 ERRORS NOT DEPENDENT ON AREA

        ELSE
          IAREA = 1
        ENDIF

!*          2.2   INTERPOLATE HEIGHT ERRORS

        CALL FIXERR(OEHEIG,IAREA,KSQOBTYP,KSQCDTYP,
     &   PRES1,PRES2,ZERROR)
!*
!-----------------------------------------------------------------------


!        3.       TEMPERATURE ERRORS
!                 ------------------

      ELSEIF(KVAR.EQ.NVNUMB( 8).OR.
     &        KVAR.EQ.NVNUMB(10)    )                    THEN

!*          3.2   INTERPOLATE TEMPERATURE ERRORS

        CALL FIXERR(OETEMP,IAREA,KSQOBTYP,KSQCDTYP,
     &   PRES1,PRES2,ZERROR)
!*
!-----------------------------------------------------------------------


!        4.       UNKNOWN TYPE OF ERROR
!                 ---------------------

      ELSE
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBSERR'')')
        WRITE(NOUT,'('' INVALID ERROR TYPE'')')
        WRITE(NOUT,'('' OBSERVATION TYPE = '',I10)') KOBTYP
        WRITE(NOUT,'('' CODE TYPE        = '',I10)') KCDTYP
        WRITE(NOUT,'('' VARIABLE NUMBER  = '',I10)') KVAR
        CALL ENDRUN
      ENDIF
!*
!-----------------------------------------------------------------------

!        5.       ASSIGN OBS. ERROR
!                 -----------------

      POBSERR = ZERROR
!*
!-----------------------------------------------------------------------

!        6.       RETURN
!                 ------

      RETURN
      END SUBROUTINE OBSERR
