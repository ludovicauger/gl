      SUBROUTINE THIOERR(KOBTYP,KSQOBTYP,KCDTYP,KSQCDTYP,PLAT,PLON,
     &                   PRES1,PRES2,CDERROR,
     &                   POBSERR                                   )

!****  SUBROUTINE THIOERR - THICKNESS OBSERVATION ERROR

!         D. VASILJEVIC     ECMWF    21/10/94

!      PURPOSE
!      -------

!        RETRIEVE THICKNESS OBSERVATION ERROR

!**   INTERFACE
!     ---------

!        CALL THIOERR(KOBTYP,KSQOBTYP,KCDTYP,KSQCDTYP,PLAT,PLON,
!                     PRES1,PRES2,CDERROR,
!                     POBSERR                                   )
!     WHERE:
!           KOBTYP   = OBS. TYPE
!           KSQOBTYP = OBS. TYPE SQ. NO.
!           KCDTYP   = CODE TYPE
!           KSQCDTYP = CODE TYPE SQ. NO.
!           PLAT     = LATITUDE
!           PLON     = LONGITUDE
!           PRES1    = PRESSURE (VERTICAL REF. 1)
!           PRES2    = PRESSURE (VERTICAL REF. 2)
!           CDERROR  = ERROR TYPE
!           POBSERR  = OBS. ERROR

!         THIOERR IS CALLED BY SUBROUTINE THICPWC

!     METHOD
!     ------

!        THE OBSERVATION ERROR IS ASSIGNED DEPENDING ON THE OBSERVATION
!     TYPE, ITS VERTICAL POSITION.

!     EXTERNALS
!     ---------

!        ENDRUN - ABORT

!**   MODIFICATIONS
!     -------------

!-----------------------------------------------------------------------


      USE YOMNUMC  , ONLY : RMDI
      USE YOMOERR  , ONLY : OECLETH  ,OECLOTH  ,OEMICTH
      USE YOMLVLY  , ONLY : NOTHLAY  ,TTHLAY   ,BTHLAY
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"
      CHARACTER*(*)
     & CDERROR
!*
!-----------------------------------------------------------------------

!        0.       PRESET
!                 ------


!*          0.1   MISSING IND. FOR OBS. ERROR

      POBSERR= RMDI

!*          0.2   GEOGRAPHICAL AREA TO AREA 1

      IAREA  =   1
!*
!-----------------------------------------------------------------------


!        1.       THICKNESS ERRORS
!                 ----------------


!*          1.1   FIND OUT LAYER

      DO JLY = 1 , NOTHLAY
        IF(PRES1.EQ.TTHLAY(JLY).AND.
     &   PRES2.EQ.BTHLAY(JLY)     )      THEN
          ILY = JLY
          GO TO 120
        ENDIF
      ENDDO

!*          1.1.1 LAYER NOT FOUND

      WRITE(NOUT,'(''0ERROR IN SUBROUTINE THIOERR; WANTED LAYER NOT'',
     &             '' FOUND'')')
      CALL ENDRUN

!*          1.2   ASSIGN ERROR

 120  CONTINUE

!*          1.2.1 CLEAR ERROR

      IF(CDERROR.EQ.'CLEAR')       THEN
        POBSERR = OECLETH(ILY,IAREA,KSQCDTYP,KSQOBTYP)

!*          1.2.2 CLOUDY ERROR

      ELSEIF(CDERROR.EQ.'CLOUDY') THEN
        POBSERR = OECLOTH(ILY,IAREA,KSQCDTYP,KSQOBTYP)

!*          1.2.3 MICROWAVE ERROR

      ELSEIF(CDERROR.EQ.'MICWAV') THEN
        POBSERR = OEMICTH(ILY,IAREA,KSQCDTYP,KSQOBTYP)

!*          1.2.4 NOT KNOWN TYPE

      ELSE
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE THIOERR'')')
        WRITE(NOUT,'('' ERROR TYPE NOT KNOWN: '',A)')   CDERROR
        CALL ENDRUN
      ENDIF
!*
!-----------------------------------------------------------------------

!        2.       RETURN
!                 ------

      RETURN
      END SUBROUTINE THIOERR
