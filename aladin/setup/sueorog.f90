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

!        ESPEREESM/DM
!        EREESPESM/DM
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

      USE YOMDIM   , ONLY : NSPEC2   ,NUMP
      USE YEMDIM   , ONLY : NDGLSUR
      USE YOMCT0   , ONLY : LNHDYN   ,LMESSP
      USE YOMGEM   , ONLY : NBDYSZ   ,NGPTOT
      USE YOMLAP   , ONLY : MYMS
      USE YOMGC    , ONLY : OROG     ,OROGL    ,OROGM    ,OROGLL   ,
     &            OROGMM   ,OROGLM

      IMPLICIT LOGICAL (L)

      REAL, INTENT(IN) :: PSPOR(NSPEC2)

      REAL ZSPDIV(1,NSPEC2), ZSPVOR(1,NSPEC2), ZSPEC0(1,NSPEC2)
      REAL ZSPDXX(1,NSPEC2), ZSPDYY(1,NSPEC2), ZSPOR (1,NSPEC2)
      REAL ZFFTU(NDGLSUR,2), ZFFTV(NDGLSUR,2)
      REAL ZFFTT(NDGLSUR,2), ZFFTD(NDGLSUR,2)
      REAL, ALLOCATABLE :: ZGPOR(:), ZGPORL(:), ZGPORM(:)

      INTERFACE
#include "eprfi1b.h"
#include "eupdspb.h"
      END INTERFACE

!     ------------------------------------------------------------------


      IF (LMESSP) THEN


        ZSPEC0(:,:)=0.
        ZSPOR (1,1:NSPEC2)=PSPOR(1:NSPEC2)
        ALLOCATE(ZGPOR (NGPTOT))
        ALLOCATE(ZGPORL(NGPTOT))
        ALLOCATE(ZGPORM(NGPTOT))

!*       1.1    INITIALIZE GRIDPOINT OROGRAPHY.
!               -------------------------------

        CALL ESPEREEDM(1,1,PSPOR,ZGPOR) ; OROG(1:NGPTOT) = ZGPOR

!*       1.2    INITIALIZE GRIDPOINT 1ST ORDER DERIVATIVES OF OROGRAPHY
!               -------------------------------------------------------

        DO JMLOC=1,NUMP
          IM=MYMS(JMLOC)
          ZFFTU(:,:)=0. ; ZFFTV(:,:)=0. ; ZFFTT(:,:)=0. ; ZFFTD(:,:)=0.
          CALL EPRFI1B(IM,ZFFTU,ZSPEC0,1,1)
          CALL EPRFI1B(IM,ZFFTV,ZSPOR,1,1)
          CALL EUVVD(1,IM,JMLOC,1,ZFFTU,ZFFTV,ZFFTT,ZFFTD,ZU,ZV,.FALSE.)
          CALL EUPDSPB(IM,1,1,ZFFTT,ZSPVOR)
          CALL EUPDSPB(IM,1,1,ZFFTD,ZSPDIV)
        ENDDO
        CALL ESPEREEDM(1,1,ZSPVOR,ZGPORL) ; OROGL(1:NGPTOT) = ZGPORL
        CALL ESPEREEDM(1,1,ZSPDIV,ZGPORM) ; OROGM(1:NGPTOT) = ZGPORM

!*       1.3    INITIALIZE GRIDPOINT 2ND ORDER DERIVATIVES OF OROGRAPHY
!               -------------------------------------------------------

        IF (LNHDYN) THEN

          CALL EREESPEDM(1,1,ZSPVOR,ZGPORL)
          DO JMLOC=1,NUMP
            IM=MYMS(JMLOC)
            ZFFTU(:,:)=0. ; ZFFTV(:,:)=0. ; ZFFTT(:,:)=0. ; ZFFTD(:,:)=0.
            CALL EPRFI1B(IM,ZFFTU,ZSPEC0,1,1)
            CALL EPRFI1B(IM,ZFFTV,ZSPVOR,1,1)
            CALL EUVVD(1,IM,JMLOC,1,ZFFTU,ZFFTV,ZFFTT,ZFFTD,ZU,ZV,
     &       .FALSE.)
            CALL EUPDSPB(IM,1,1,ZFFTT,ZSPDXX)
          ENDDO
          CALL ESPEREEDM(1,1,ZSPDXX,ZGPORL) ; OROGLL(1:NGPTOT) = ZGPORL

          CALL EREESPEDM(1,1,ZSPDIV,ZGPORM)
          DO JMLOC=1,NUMP
            IM=MYMS(JMLOC)
            ZFFTU(:,:)=0. ; ZFFTV(:,:)=0. ; ZFFTT(:,:)=0. ; ZFFTD(:,:)=0.
            CALL EPRFI1B(IM,ZFFTU,ZSPEC0,1,1)
            CALL EPRFI1B(IM,ZFFTV,ZSPDIV,1,1)
            CALL EUVVD(1,IM,JMLOC,1,ZFFTU,ZFFTV,ZFFTT,ZFFTD,ZU,ZV,
     &       .FALSE.)
            CALL EUPDSPB(IM,1,1,ZFFTT,ZSPDXX)
            CALL EUPDSPB(IM,1,1,ZFFTD,ZSPDYY)
          ENDDO
          CALL ESPEREEDM(1,1,ZSPDXX,ZGPORL) ; OROGLM(1:NGPTOT) = ZGPORL 
          CALL ESPEREEDM(1,1,ZSPDYY,ZGPORM) ; OROGMM(1:NGPTOT) = ZGPORM

        ENDIF


      ELSE


        ZSPEC0(:,:)=0.
        ZSPOR (1,1:NSPEC2)=PSPOR(1:NSPEC2)
        ALLOCATE(ZGPOR (NBDYSZ))
        ALLOCATE(ZGPORL(NBDYSZ))
        ALLOCATE(ZGPORM(NBDYSZ))

!*       2.1    INITIALIZE GRIDPOINT OROGRAPHY.
!               -------------------------------

        CALL ESPEREESM(1,1,PSPOR,ZGPOR) ; OROG(1:NBDYSZ) = ZGPOR

!*       2.2    INITIALIZE GRIDPOINT 1ST ORDER DERIVATIVES OF OROGRAPHY
!               -------------------------------------------------------

        DO JMLOC=1,NUMP
          IM=MYMS(JMLOC)
          ZFFTU(:,:)=0. ; ZFFTV(:,:)=0. ; ZFFTT(:,:)=0. ; ZFFTD(:,:)=0.
          CALL EPRFI1B(IM,ZFFTU,ZSPEC0,1,1)
          CALL EPRFI1B(IM,ZFFTV,ZSPOR,1,1)
          CALL EUVVD(1,IM,JMLOC,1,ZFFTU,ZFFTV,ZFFTT,ZFFTD,ZU,ZV,.FALSE.)
          CALL EUPDSPB(IM,1,1,ZFFTT,ZSPVOR)
          CALL EUPDSPB(IM,1,1,ZFFTD,ZSPDIV)
        ENDDO
        CALL ESPEREESM(1,1,ZSPVOR,ZGPORL) ; OROGL(1:NBDYSZ) = ZGPORL
        CALL ESPEREESM(1,1,ZSPDIV,ZGPORM) ; OROGM(1:NBDYSZ) = ZGPORM

!*       2.3    INITIALIZE GRIDPOINT 2ND ORDER DERIVATIVES OF OROGRAPHY
!               -------------------------------------------------------

        IF (LNHDYN) THEN

          CALL EREESPESM(1,1,ZSPVOR,ZGPORL)
          DO JMLOC=1,NUMP
            IM=MYMS(JMLOC)
            ZFFTU(:,:)=0. ; ZFFTV(:,:)=0. ; ZFFTT(:,:)=0. ; ZFFTD(:,:)=0.
            CALL EPRFI1B(IM,ZFFTU,ZSPEC0,1,1)
            CALL EPRFI1B(IM,ZFFTV,ZSPVOR,1,1)
            CALL EUVVD(1,IM,JMLOC,1,ZFFTU,ZFFTV,ZFFTT,ZFFTD,ZU,ZV,
     &       .FALSE.)
            CALL EUPDSPB(IM,1,1,ZFFTT,ZSPDXX)
          ENDDO
          CALL ESPEREESM(1,1,ZSPDXX,ZGPORL) ; OROGLL(1:NBDYSZ) = ZGPORL

          CALL EREESPESM(1,1,ZSPDIV,ZGPORM)
          DO JMLOC=1,NUMP
            IM=MYMS(JMLOC)
            ZFFTU(:,:)=0. ; ZFFTV(:,:)=0. ; ZFFTT(:,:)=0. ; ZFFTD(:,:)=0.
            CALL EPRFI1B(IM,ZFFTU,ZSPEC0,1,1)
            CALL EPRFI1B(IM,ZFFTV,ZSPDIV,1,1)
            CALL EUVVD(1,IM,JMLOC,1,ZFFTU,ZFFTV,ZFFTT,ZFFTD,ZU,ZV,
     &       .FALSE.)
            CALL EUPDSPB(IM,1,1,ZFFTT,ZSPDXX)
            CALL EUPDSPB(IM,1,1,ZFFTD,ZSPDYY)
          ENDDO
          CALL ESPEREESM(1,1,ZSPDXX,ZGPORL) ; OROGLM(1:NBDYSZ) = ZGPORL 
          CALL ESPEREESM(1,1,ZSPDYY,ZGPORM) ; OROGMM(1:NBDYSZ) = ZGPORM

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
