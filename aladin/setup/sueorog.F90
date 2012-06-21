SUBROUTINE SUEOROG(PSPOR)

!**** *SUEOROG*  - Routine to initialize the grid-point orography fields.

!     Purpose.
!     --------
!           Initialize the grid-point orography fields of the model.

!**   Interface.
!     ----------
!        *CALL* *SUEOROG(.....)*

!        Explicit arguments :
!        --------------------
!               PSPOR  - spectral orography field

!        Implicit arguments :
!        --------------------
!                 none
!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        ESPEREE
!        EREESPE
!        EPRFI1B
!        EUVVD
!        EUPDSPB

!     Reference.
!     ----------
!        ARPEGE/ALADIN  documentation


!     Author.
!     -------
!        V. Ducrocq   *CNRM/GMAP* METEO-FRANCE

!     Modifications.
!     --------------
!        Original : 92-07-16
!        R. Bubnova : 95-02-06 Second Orography Derivatives
!        C. Fischer : 98-01-07 Change size of ZGPOR(M) if LMESSP
!      R. El Khatib : 98-04-28 Reorganisation
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NSPEC2   ,NUMP
USE YEMDIM   , ONLY : NDGLSUR
USE YOMCT0   , ONLY : LNHDYN   ,LMESSP
USE YOMGEM   , ONLY : NBDYSZ   ,NGPTOT
USE YOMLAP   , ONLY : MYMS
USE YOMGC    , ONLY : OROG     ,OROGL    ,OROGM    ,OROGLL   ,&
            &OROGMM   ,OROGLM


IMPLICIT NONE


REAL_B, INTENT(IN) :: PSPOR(NSPEC2)

REAL_B :: ZSPDIV(1,NSPEC2), ZSPVOR(1,NSPEC2), ZSPEC0(1,NSPEC2)
REAL_B :: ZSPDXX(1,NSPEC2), ZSPDYY(1,NSPEC2), ZSPOR (1,NSPEC2)
REAL_B :: ZFFTU(2,NDGLSUR), ZFFTV(2,NDGLSUR)
REAL_B :: ZFFTT(2,NDGLSUR), ZFFTD(2,NDGLSUR)
REAL_B, ALLOCATABLE :: ZGPOR(:), ZGPORL(:), ZGPORM(:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IM, JMLOC

!     LOCAL REAL SCALARS
REAL_B :: ZU, ZV


INTERFACE
#include "eprfi1b.h"
#include "eupdspb.h"
END INTERFACE

!     ------------------------------------------------------------------


IF (LMESSP) THEN


  ZSPEC0(:,:)=_ZERO_
  ZSPOR (1,1:NSPEC2)=PSPOR(1:NSPEC2)
  ALLOCATE(ZGPOR (NGPTOT))
  ALLOCATE(ZGPORL(NGPTOT))
  ALLOCATE(ZGPORM(NGPTOT))

!*       1.1    INITIALIZE GRIDPOINT OROGRAPHY.
!               -------------------------------

  CALL ESPEREE(1,1,PSPOR,ZGPOR) ; OROG(1:NGPTOT) = ZGPOR

!*       1.2    INITIALIZE GRIDPOINT 1ST ORDER DERIVATIVES OF OROGRAPHY
!               -------------------------------------------------------

  DO JMLOC=1,NUMP
    IM=MYMS(JMLOC)
    ZFFTU(:,:)=_ZERO_ ; ZFFTV(:,:)=_ZERO_ ; ZFFTT(:,:)=_ZERO_ ; ZFFTD(:,:)= &
     &_ZERO_
    CALL EPRFI1B(IM,ZFFTU,1,2,ZSPEC0,1,1)
    CALL EPRFI1B(IM,ZFFTV,1,2,ZSPOR,1,1)
    CALL EOROGGRAD(1,IM,JMLOC,1,ZFFTU,ZFFTV,ZFFTT,ZFFTD,ZU,ZV,.FALSE.)
    CALL EUPDSPB(IM,1,1,ZFFTT,1,2,ZSPVOR)
    CALL EUPDSPB(IM,1,1,ZFFTD,1,2,ZSPDIV)
  ENDDO
  CALL ESPEREE(1,1,ZSPVOR,ZGPORL) ; OROGL(1:NGPTOT) = ZGPORL
  CALL ESPEREE(1,1,ZSPDIV,ZGPORM) ; OROGM(1:NGPTOT) = ZGPORM

!*       1.3    INITIALIZE GRIDPOINT 2ND ORDER DERIVATIVES OF OROGRAPHY
!               -------------------------------------------------------

  IF (LNHDYN) THEN

    CALL EREESPE(1,1,ZSPVOR,ZGPORL)
    DO JMLOC=1,NUMP
      IM=MYMS(JMLOC)
      ZFFTU(:,:)=_ZERO_ ; ZFFTV(:,:)=_ZERO_ ; ZFFTT(:,:)=_ZERO_ ; ZFFTD(:,:)= &
       &_ZERO_
      CALL EPRFI1B(IM,ZFFTU,1,2,ZSPEC0,1,1)
      CALL EPRFI1B(IM,ZFFTV,1,2,ZSPVOR,1,1)
      CALL EOROGGRAD(1,IM,JMLOC,1,ZFFTU,ZFFTV,ZFFTT,ZFFTD,ZU,ZV,.FALSE.)
      CALL EUPDSPB(IM,1,1,ZFFTT,1,2,ZSPDXX)
    ENDDO
    CALL ESPEREE(1,1,ZSPDXX,ZGPORL) ; OROGLL(1:NGPTOT) = ZGPORL

    CALL EREESPE(1,1,ZSPDIV,ZGPORM)
    DO JMLOC=1,NUMP
      IM=MYMS(JMLOC)
      ZFFTU(:,:)=_ZERO_ ; ZFFTV(:,:)=_ZERO_ ; ZFFTT(:,:)=_ZERO_ ; ZFFTD(:,:)= &
       &_ZERO_
      CALL EPRFI1B(IM,ZFFTU,1,2,ZSPEC0,1,1)
      CALL EPRFI1B(IM,ZFFTV,1,2,ZSPDIV,1,1)
      CALL EOROGGRAD(1,IM,JMLOC,1,ZFFTU,ZFFTV,ZFFTT,ZFFTD,ZU,ZV,.FALSE.)
      CALL EUPDSPB(IM,1,1,ZFFTT,1,2,ZSPDXX)
      CALL EUPDSPB(IM,1,1,ZFFTD,1,2,ZSPDYY)
    ENDDO
    CALL ESPEREE(1,1,ZSPDXX,ZGPORL) ; OROGLM(1:NGPTOT) = ZGPORL
    CALL ESPEREE(1,1,ZSPDYY,ZGPORM) ; OROGMM(1:NGPTOT) = ZGPORM

  ENDIF


ELSE


  ZSPEC0(:,:)=_ZERO_
  ZSPOR (1,1:NSPEC2)=PSPOR(1:NSPEC2)
  ALLOCATE(ZGPOR (NBDYSZ))
  ALLOCATE(ZGPORL(NBDYSZ))
  ALLOCATE(ZGPORM(NBDYSZ))

!*       2.1    INITIALIZE GRIDPOINT OROGRAPHY.
!               -------------------------------

  CALL ESPEREE(1,1,PSPOR,ZGPOR) ; OROG(1:NBDYSZ) = ZGPOR

!*       2.2    INITIALIZE GRIDPOINT 1ST ORDER DERIVATIVES OF OROGRAPHY
!               -------------------------------------------------------

  DO JMLOC=1,NUMP
    IM=MYMS(JMLOC)
    ZFFTU(:,:)=_ZERO_ ; ZFFTV(:,:)=_ZERO_ ; ZFFTT(:,:)=_ZERO_ ; ZFFTD(:,:)= &
     &_ZERO_
    CALL EPRFI1B(IM,ZFFTU,1,2,ZSPEC0,1,1)
    CALL EPRFI1B(IM,ZFFTV,1,2,ZSPOR,1,1)
    CALL EOROGGRAD(1,IM,JMLOC,1,ZFFTU,ZFFTV,ZFFTT,ZFFTD,ZU,ZV,.FALSE.)
    CALL EUPDSPB(IM,1,1,ZFFTT,1,2,ZSPVOR)
    CALL EUPDSPB(IM,1,1,ZFFTD,1,2,ZSPDIV)
  ENDDO
  CALL ESPEREE(1,1,ZSPVOR,ZGPORL) ; OROGL(1:NBDYSZ) = ZGPORL
  CALL ESPEREE(1,1,ZSPDIV,ZGPORM) ; OROGM(1:NBDYSZ) = ZGPORM

!*       2.3    INITIALIZE GRIDPOINT 2ND ORDER DERIVATIVES OF OROGRAPHY
!               -------------------------------------------------------

  IF (LNHDYN) THEN

    CALL EREESPE(1,1,ZSPVOR,ZGPORL)
    DO JMLOC=1,NUMP
      IM=MYMS(JMLOC)
      ZFFTU(:,:)=_ZERO_ ; ZFFTV(:,:)=_ZERO_ ; ZFFTT(:,:)=_ZERO_ ; ZFFTD(:,:)= &
       &_ZERO_
      CALL EPRFI1B(IM,ZFFTU,1,2,ZSPEC0,1,1)
      CALL EPRFI1B(IM,ZFFTV,1,2,ZSPVOR,1,1)
      CALL EOROGGRAD(1,IM,JMLOC,1,ZFFTU,ZFFTV,ZFFTT,ZFFTD,ZU,ZV,.FALSE.)
      CALL EUPDSPB(IM,1,1,ZFFTT,1,2,ZSPDXX)
    ENDDO
    CALL ESPEREE(1,1,ZSPDXX,ZGPORL) ; OROGLL(1:NBDYSZ) = ZGPORL

    CALL EREESPE(1,1,ZSPDIV,ZGPORM)
    DO JMLOC=1,NUMP
      IM=MYMS(JMLOC)
      ZFFTU(:,:)=_ZERO_ ; ZFFTV(:,:)=_ZERO_ ; ZFFTT(:,:)=_ZERO_ ; ZFFTD(:,:)= &
       &_ZERO_
      CALL EPRFI1B(IM,ZFFTU,1,2,ZSPEC0,1,1)
      CALL EPRFI1B(IM,ZFFTV,1,2,ZSPDIV,1,1)
      CALL EOROGGRAD(1,IM,JMLOC,1,ZFFTU,ZFFTV,ZFFTT,ZFFTD,ZU,ZV,.FALSE.)
      CALL EUPDSPB(IM,1,1,ZFFTT,1,2,ZSPDXX)
      CALL EUPDSPB(IM,1,1,ZFFTD,1,2,ZSPDYY)
    ENDDO
    CALL ESPEREE(1,1,ZSPDXX,ZGPORL) ; OROGLM(1:NBDYSZ) = ZGPORL
    CALL ESPEREE(1,1,ZSPDYY,ZGPORM) ; OROGMM(1:NBDYSZ) = ZGPORM

  ENDIF


ENDIF


!*       3.    FINISH
!              ------

DEALLOCATE(ZGPOR )
DEALLOCATE(ZGPORL)
DEALLOCATE(ZGPORM)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SUEOROG
