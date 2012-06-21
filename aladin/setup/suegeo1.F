      SUBROUTINE SUEGEO1

!**** *SUEGEO1*  - Initialize geometry parameters

!     Purpose.
!     --------
!           Initialize geometry and biperiodicisation keys (first part)

!**   Interface.
!     ----------
!        *CALL* *SUEGEO1

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        COMMON YEMGEO

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        EGGX   -  initialize ALADIN geometry

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!        Sylvie Malardel and Andras Horanyi *COMPAS/GMAP MICECO*

!     Modifications.
!     --------------
!        Original : 92-02-24

!        Radmila Bubnova 92-07-04: Separation of horizontal and
!                                  vertical parts.
!        Radmila Bubnova 92-09-24: Set up biperiodicisation keys
!        Radmila Bubnova 95-02-03: Some corrections and cleaning
!        Modified  95-06-01 :  F90
!        Radmila Bubnova 96-02-08: New geometrical comdeck yemgsl
!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NDGLG    ,NDGSAG   ,NDGENG   ,NDLON    ,
     &            NMSMAX
      USE YOMGEM   , ONLY : NLOENG   ,NMENG    ,NSTTYP   ,NHTYP    ,
     &            RMUCEN   ,RLOCEN   ,RSTRET   ,R4JP     ,RC2P1    ,
     &            RC2M1    ,RCOR0    ,RCOR1    ,TEQREF   ,RNLGINC
      USE YEMGEO   , ONLY : NROTEQ   ,NSOTRP   ,NGIV0    ,ERPK     ,
     &            ELONR    ,ELATR    ,ELON1    ,ELAT1    ,ELON2    ,
     &            ELAT2    ,ELON0    ,ELAT0    ,ELX      ,ELY      ,
     &            EBETA    ,LMAP     ,LBIPX    ,LBIPY
      USE YOMCT0   , ONLY : LFPART2  ,LRPLANE  ,LOUTPUT
      USE YOMLUN   , ONLY : NULOUT   ,NULNAM   ,NULERR
      USE YOMCST   , ONLY : RPI
      USE YOMARG   , ONLY : NARGS    ,UGEMU    ,UBETA

      IMPLICIT LOGICAL (L)

#include "namgem.h"
#include "nemgeo.h"

!     ------------------------------------------------------------------

!*       1.    SET THE DEFAULT VALUES AND MODIFY THEM
!              ---------------------------------------


      LMAP  =.TRUE.
      NROTEQ= 0
      NSOTRP= 0
      NGIV0 = 0
      ERPK  = 1.
      ELONR = 0.
      ELATR = 0.
      EBETA = 0.
      ELON1 =-10.32313683
      ELAT1 = 24.28385931
      ELON2 = 44.06090882
      ELAT2 = 59.28475399
      ELON0 = 10.
      ELAT0 = 60.
      ELX   = 5448300.
      ELY   = 5448300.
      LBIPX = .TRUE.
      LBIPY = .TRUE.

      CALL POSNAM(NULNAM,'NEMGEO')
      READ(NULNAM,NEMGEO)

!       1.1 OVERWRITE DEFAULT/NAME LIST VALUES WITH COMMAND LINE ARGUMENTS


      IF (NARGS.NE.0.OR.LFPART2) THEN
        IF (NROTEQ.NE.INT(UGEMU(1))) THEN
          NROTEQ=INT(UGEMU(1))
          WRITE(NULERR,*) 'NROTEQ  OVERWRITTEN BY COMMAND LINE'
        ENDIF
        IF (NSOTRP.NE.INT(UGEMU(11))) THEN
          NSOTRP=INT(UGEMU(11))
          WRITE(NULERR,*) 'NSOTRP  OVERWRITTEN BY COMMAND LINE'
        ENDIF
        IF (NGIV0.NE.INT(UGEMU(12))) THEN
          NGIV0=INT(UGEMU(12))
          WRITE(NULERR,*) 'NGIV0  OVERWRITTEN BY COMMAND LINE'
        ENDIF
        IF (ERPK.NE.UGEMU(10)) THEN
          ERPK=UGEMU(10)
          WRITE(NULERR,*) 'ERPK  OVERWRITTEN BY COMMAND LINE'
        ENDIF
        IF (ELONR.NE.(180/RPI*UGEMU(2))) THEN
          ELONR=180/RPI*UGEMU(2)
          WRITE(NULERR,*) 'ELONR OVERWRITTEN BY COMMAND LINE'
        ENDIF
        IF (ELATR.NE.(180/RPI*UGEMU(3))) THEN
          ELATR=180/RPI*UGEMU(3)
          WRITE(NULERR,*) 'ELATR OVERWRITTEN BY COMMAND LINE'
        ENDIF
        IF (ELON1.NE.(180/RPI*UGEMU(4))) THEN
          ELON1=180/RPI*UGEMU(4)
          WRITE(NULERR,*) 'ELON1 OVERWRITTEN BY COMMAND LINE'
        ENDIF
        IF (ELAT1.NE.(180/RPI*UGEMU(5))) THEN
          ELAT1=180/RPI*UGEMU(5)
          WRITE(NULERR,*) 'ELAT1 OVERWRITTEN BY COMMAND LINE'
        ENDIF
        IF (ELON2.NE.(180/RPI*UGEMU(6))) THEN
          ELON2=180/RPI*UGEMU(6)
          WRITE(NULERR,*) 'ELON2 OVERWRITTEN BY COMMAND LINE'
        ENDIF
        IF (ELAT2.NE.(180/RPI*UGEMU(7))) THEN
          ELAT2=180/RPI*UGEMU(7)
          WRITE(NULERR,*) 'ELAT2 OVERWRITTEN BY COMMAND LINE'
        ENDIF
        IF (ELON0.NE.(180/RPI*UGEMU(8))) THEN
          ELON0=180/RPI*UGEMU(8)
          WRITE(NULERR,*) 'ELON0 OVERWRITTEN BY COMMAND LINE'
        ENDIF
        IF (ELAT0.NE.(180/RPI*UGEMU(9))) THEN
          ELAT0=180/RPI*UGEMU(9)
          WRITE(NULERR,*) 'ELAT0 OVERWRITTEN BY COMMAND LINE'
        ENDIF
        IF (ELX.NE.(180/RPI*UGEMU(15))) THEN
          ELX=180/RPI*UGEMU(15)
          WRITE(NULERR,*) 'ELX OVERWRITTEN BY COMMAND LINE'
        ENDIF
        IF (ELY.NE.(180/RPI*UGEMU(16))) THEN
          ELY=180/RPI*UGEMU(16)
          WRITE(NULERR,*) 'ELY OVERWRITTEN BY COMMAND LINE'
        ENDIF
        IF (EBETA.NE.(180/RPI*UBETA)) THEN
          EBETA=180/RPI*UBETA
          WRITE(NULERR,*) 'EBETA OVERWRITTEN BY COMMAND LINE'
        ENDIF
      ENDIF

      IF(LRPLANE.AND.ERPK.LT.0.) THEN
        WRITE(NULOUT,*) 'You cannot require plane geometry together'
        WRITE(NULOUT,*) 'with lat-lon spherical system. Correct    '
        WRITE(NULOUT,*) 'LRPLANE to false or give different ERPK ! '
        CALL ABOR1
      ENDIF

      TEQREF = 760.

      CALL POSNAM(NULNAM,'NAMGEM')
      READ(NULNAM,NAMGEM)

!     ------------------------------------------------------------------

!*       2.   Initialize NLOENG AND NMENG
!             -------------------------


      DO JGL=NDGSAG,NDGENG
        NLOENG(JGL)=NDLON
        NMENG (JGL)=NMSMAX
      ENDDO 

      IF (LOUTPUT) THEN
        WRITE(UNIT=NULOUT,FMT='(''(JGL,NLOENG,NMENG) '')')
        WRITE(UNIT=NULOUT,FMT='(8(1X,''('',I4,I4,I4,'')''))')
     &   (JGL,NLOENG(JGL),NMENG(JGL),JGL=NDGSAG,NDGENG)
      ENDIF

!     ------------------------------------------------------------------

!*       4.   Initialize part of YOMGC and YEMGEO for Arpege-Aladin
!             -----------------------------------------------------
 
      IF (LOUTPUT) THEN
        WRITE(NULOUT,'('' GEOMETRICAL DIRECTIVES IN ALADIN: '')')
        WRITE(NULOUT,'('' LMAP   = '',L2)') LMAP
        WRITE(NULOUT,'('' NROTEQ = '',I4,'' NSOTRP = '',I4,'' NGIV0 = ''
     &   ,I4,'' ERPK = '',F4.1)') NROTEQ,NSOTRP,NGIV0,ERPK
        WRITE(NULOUT,'('' ELONR = '',F15.8,'' ELATR = '',F15.8)') ELONR,
     &   ELATR
        WRITE(NULOUT,'('' EBETA = '',F15.8)') EBETA
        WRITE(NULOUT,'('' ELON1 = '',F15.8,'' ELAT1 = '',F15.8)') ELON1,
     &   ELAT1
        WRITE(NULOUT,'('' ELON2 = '',F15.8,'' ELAT2 = '',F15.8)') ELON2,
     &   ELAT2
        WRITE(NULOUT,'('' ELON0 = '',F15.8,'' ELAT0 = '',F15.8)') ELON0,
     &   ELAT0
      ENDIF

!     ---------------------------------------------------------------------

!*       5.    Fail-save variables of YOMGEM, YOMGC not used in Aladin
!              -------------------------------------------------------



      RMUCEN = 1.
      RLOCEN = 0.
      RSTRET = 1.
      NSTTYP = 1
      NHTYP  = 0
      R4JP   = REAL(NDGLG)/RPI
      RC2P1  = 2.
      RC2M1  = 0.

      RCOR0  = 0.
      RCOR1  = 0.
      IF (LOUTPUT) THEN
        WRITE(NULOUT,'('' FAILE - SAFE VARIABLES IN ALADIN: '')')
        WRITE(NULOUT,'('' RMUCEN= '',E13.7,'' RLOCEN= '',E13.7,
     &   '' RSTRET = '',E13.7,'' NSTTYP = '',I4,'' NHTYP = '',I4)')
     &   RMUCEN, RLOCEN, RSTRET, NSTTYP, NHTYP
        WRITE(NULOUT,'('' R4JP  = '',E13.7,'' RC2P1 = '',E13.7,
     &   '' RC2M1  = '',E13.7)') R4JP, RC2P1, RC2M1
        WRITE(NULOUT,'('' RCOR0 = '',E13.7,'' RCOR1 = '',E13.7)') RCOR0,
     &   RCOR1
        WRITE(NULOUT,'('' TEQREF = '',E13.7)') TEQREF
      ENDIF


!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUEGEO1
