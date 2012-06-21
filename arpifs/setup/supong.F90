SUBROUTINE SUPONG

!**** *SUPONG*  - Initialize sponge and academic experiment reference
!                          
!     Purpose.
!     --------
!           Initialize YOMPONG, the common that controls the
!           sponge and academic experiment reference.



!**   Interface.
!     ----------
!        *CALL* *SUPONG

!        Explicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        None


!     Reference.
!     ----------
!        ARPEGE/ALADIN DOCUMENTATION

!     Author.
!     -------
!        Radmila Bubnova

!     Modifications.
!     --------------
!        Original : 96-02-13
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMPONG  , ONLY : LEPONGE,REPONCO,REPONTP,REPONBT,RWIDTH,&
                      &RAGNESI,RBRVAF,RNTOK,&
                      &REPONGF,REPONGH,RV00,RU00,RT00,RSV00
USE YEMGEO   , ONLY : EDELY
USE YOMDIM   , ONLY : NFLEVG
USE YOMLUN   , ONLY : NULNAM,NULOUT
USE YOMCST   , ONLY : RPI,RD,RG,RCPD
USE YOMGEM   , ONLY : VP00
USE YOMDYN   , ONLY : SITR, TSTEP, SIDPHI


IMPLICIT NONE


#include "nampong.h"

!*   Local arrays

REAL_B :: ZPHIH(0:NFLEVG)  ,ZPHIF(NFLEVG)
INTEGER_M :: JLEV
REAL_B :: ZCOFF, ZGEOP1, ZGEOP2, ZARG

!     ------------------------------------------------------------------
!*    1. Set default values
!        ------------------

LEPONGE = .FALSE.
REPONCO = 0.7_JPRB
REPONTP = 20000._JPRB
REPONBT = 10000._JPRB
RWIDTH  = 5._JPRB * EDELY
RAGNESI = 1._JPRB
RV00    = 8._JPRB
RU00    = 0._JPRB
RT00    = 300._JPRB
RSV00   = 0._JPRB

!     ------------------------------------------------------------------
!*    2. Modify default value and print the final one
!        --------------------------------------------

CALL POSNAM(NULNAM,'NAMPONG')
READ(NULNAM,NAMPONG)

RBRVAF  = SQRT(RG**2/RCPD*RT00)

WRITE(UNIT=NULOUT,FMT='(''LEPONGE = '',L2,'' REPONCO = '',&
  &E10.5,'' REPONTP = '',E10.1,'' REPONBT = '',E10.1)')&
  &LEPONGE,REPONCO,REPONTP,REPONBT
WRITE(UNIT=NULOUT,FMT='(''RWIDTH = '',E10.1,'' RAGNESI = '',&
  &E10.1,'' RU00    = '',E10.5,'' RV00    = '',E10.5,&
  &'' RT00  = '',E10.5)')&
  &RWIDTH,RAGNESI,RU00,RV00,RT00
WRITE(UNIT=NULOUT,FMT='(''RBRVAF = '',E10.1)') RBRVAF
!     ------------------------------------------------------------------

!*       3.    SPONGE COEFFICIENTS
!              -------------------

IF ( LEPONGE ) THEN

  ALLOCATE(REPONGF(NFLEVG))
  ALLOCATE(REPONGH(0:NFLEVG))
  WRITE(NULOUT,9990) 'REPONGF',SIZE(REPONGF),SHAPE(REPONGF)
  WRITE(NULOUT,9990) 'REPONGH',SIZE(REPONGH),SHAPE(REPONGH)

  ZPHIH(NFLEVG) = _ZERO_

  DO JLEV = NFLEVG,1,-1
    ZPHIH(JLEV-1) = ZPHIH(JLEV) + SIDPHI(JLEV)/RG
    ZPHIF(JLEV)   = ZPHIH(JLEV) + SIDPHI(JLEV)/(2*RG)

  ENDDO

  ZCOFF = REPONCO*RWIDTH/RV00
  WRITE(NULOUT,*) 'TIME SCALE OF ABSORPTION : ',ZCOFF

  REPONGH(0)     = 1._JPRB
  DO JLEV = 1, NFLEVG
    ZGEOP1=ZPHIF(JLEV)
    ZGEOP2=ZPHIH(JLEV)
    IF(ZGEOP1 >= REPONTP) THEN
      REPONGF(JLEV)=_ZERO_
    ELSEIF(ZGEOP1 <= REPONBT) THEN
      REPONGF(JLEV)=_ONE_
    ELSE
      ZARG=RPI*(REPONTP-ZGEOP1)/(_TWO_*(REPONTP-REPONBT))
      REPONGF(JLEV)=ZCOFF*TAN(ZARG)/(TSTEP+ZCOFF*TAN(ZARG))
    ENDIF
    IF(ZGEOP2 >= REPONTP) THEN
      REPONGH(JLEV)=_ZERO_
    ELSEIF(ZGEOP2 <= REPONBT) THEN
      REPONGH(JLEV)=_ONE_
    ELSE
      ZARG=RPI*(REPONTP-ZGEOP2)/(_TWO_*(REPONTP-REPONBT))
      REPONGH(JLEV)=ZCOFF*TAN(ZARG)/(TSTEP+ZCOFF*TAN(ZARG))
    ENDIF
    REPONGF(JLEV)=_ONE_ - REPONGF(JLEV)
    REPONGH(JLEV)=_ONE_ - REPONGH(JLEV)
  ENDDO

  WRITE(NULOUT,*) 'ABSORBANT COEFFICIENTS FULL AND HALF LEVELS : '
  DO JLEV = 1, NFLEVG
    WRITE(NULOUT,301) ZPHIF(JLEV),REPONGF(JLEV),REPONGH(JLEV)
  ENDDO

ENDIF

RNTOK=-RPI*RV00*RBRVAF*RAGNESI*RAGNESI*VP00/(4._JPRB*RD*SITR)
WRITE(NULOUT,*) 'NORMALIZATION RNTOK    : ',RNTOK

9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
301 FORMAT(3F18.4)

RETURN
END SUBROUTINE SUPONG
