!option! -O nomove
SUBROUTINE SUEHDF(LDSLHD)

!**** *SUEHDF*   - Initialize horizontal diffusion for the dynamics
!                  in the Aladin geometry.
!     Purpose.
!     --------


!**   Interface.
!     ----------
!        *CALL* *SUEHDF

!        Explicit arguments :
!        --------------------
!          LDSLHD:  - semi-Lagrangian diffusion activated (I)

!        Implicit arguments :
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
!        I. Ihasz CNRM/GMAP MICECO

!     Modifications.
!     --------------
!        Original     : 92-11-13
!        P. Le Moigne : 94-05-03 Change definition of constants
!                       HDIR(...), now times.
!        R. Bubnova   : 95-02-04 Consistency with ARPEGE (in vertical),
!                                NH variables and cleaning.
!        A. Horanyi   : 96-02-01 A. Horanyi, reordering of spectral arrays
!        Modified : 98-11-21 R. El Khatib
!         - set BACK NCPLM, NPME as global adresses
!        L. Gerard & D. Banciu: 98-11-30:
!            RPRESCR additional critical level for enhanced diffusion
!        M. Szczech 01-03-15 thermodynamical ozone
!        R. El Khatib : 01-08-07 Pruning options
!        F. Vana      : 03-08-25 new vertical profile of diffusion
!        G. Radnoti    : 03-09-23 GFL introduction
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        F. Vana and K. YESSAD: diffusion for SLHD + cleanings.
!        K. Yessad: (jul 2004) bound the increase of hor diffusion
!         in the upper stratosphere; ZPKDV renamed into Z_PDILEV for
!         consistency with suhdf.F90.
!        F. Vana      : 29-Oct-2004 cleaning + new setup of HD
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG   ,NMSMAX   ,NSMAX    ,NUMP     ,LSPT
USE YOMDYN   , ONLY : REXPDH   ,HRDIRVOR ,HRDIRDIV ,HRDIRT    ,&
 & HRDIRQ    ,HRDIRO3   ,HRDIRPD   ,HRDIRVD   ,HRDIRSP   ,&
 & FRANDH   ,SLEVDH   ,SLEVDH3  ,&
 & SDRED    ,REXPDHS  ,HRDSRVOR ,HRDSRDIV  ,HRDSRVD ,SLEVDHS
USE YEMDYN   , ONLY : RDIVORE  ,RDIDIVE  ,RDITE    , RDIGFLE    ,&
 & RDIPDE   ,RDIVDE   ,RDISPE   ,RDSVORE  ,RDSDIVE, RDSVDE
USE YOMLAP   , ONLY : MYMS
USE YEMLAP   , ONLY : NCPLM    ,NPME
USE YOMCT0   , ONLY : LNHDYN
USE YOMGEM   , ONLY : VP00
USE YOMSTA   , ONLY : STPRE
USE YOMLUN   , ONLY : NULOUT
USE YOM_YGFL , ONLY : YQ       ,YO3

!     ------------------------------------------------------------------

IMPLICIT NONE

LOGICAL,INTENT(IN) :: LDSLHD

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IM, IN, JLEV, JMLOC, JN

REAL(KIND=JPRB) :: ZEPS, ZP1DH, ZPKDH, ZPRESCR, Z_PDILEV, ZP1DHS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

! * FUNCTIONS:
#include "fchdif.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUEHDF',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    INITIALIZE HORIZONTAL DIFFUSION.
!              --------------------------------

IF(ALLOCATED(RDIGFLE)) RDIGFLE(:,:,:) = 0.0_JPRB

! * 1.1: 3D variables.

IF(NFLEVG == 1) THEN

  ! * 2D model (SLHD scheme not implemented, computation of RDI[X] only).

!ocl noeval, nopreex
  DO JMLOC=1,NUMP
    IM=MYMS(JMLOC)
    #ifdef SX4
!cdir NOVECTOR
    #endif
    DO JN  =0,NCPLM(IM)-1
      IN=NPME(IM)+JN

      ! * vorticity:
      RDIVORE(1,IN)=BDISPE(IM,JN,REXPDH)*HRDIRVOR

      ! * divergence:
      RDIDIVE(1,IN)=BDISPE(IM,JN,REXPDH)*HRDIRDIV

      ! * temperature:
      IF (LSPT) THEN
        RDITE(1,IN)=BDISPE(IM,JN,REXPDH)*HRDIRT
      ENDIF

      ! -- GFL variables:

      ! * specific humidity:
      IF (YQ%LSP) THEN
        RDIGFLE(1,IN,YQ%MPSP)=BDISPE(IM,JN,REXPDH)*HRDIRQ
      ENDIF

      ! * ozone:
      IF (YO3%LSP) THEN
        RDIGFLE(1,IN,YO3%MPSP)=BDISPE(IM,JN,REXPDH)*HRDIRO3
      ENDIF

      ! * other GFL variables: they are currently not diffused.

      ! -- end of GFL variables:

      ! * NH pressure departure variable:
      IF(LNHDYN) THEN
        RDIPDE(1,IN)=BDISPE(IM,JN,REXPDH)*HRDIRPD
      ENDIF

      ! * NH vertical divergence variable:
      IF(LNHDYN) THEN
        RDIVDE(1,IN)=BDISPE(IM,JN,REXPDH)*HRDIRVD
      ENDIF

    ENDDO
  ENDDO

ELSE

  ! * 3D model:

  ! * Computation of RDI[X]:

  ZEPS=1.E-6_JPRB
  ZP1DH=MAX(2.0_JPRB*ZEPS,SLEVDH*VP00)
  ZPRESCR=0.0_JPRB

  DO JLEV=1,NFLEVG

    DO JMLOC=1,NUMP
      IM=MYMS(JMLOC)

      #ifdef SX4
!cdir NOVECTOR
      #else
!ocl noeval, nopreex
      #endif
      DO JN=0,NCPLM(IM)-1

        IN=NPME(IM)+JN
        ZPKDH=BDISPE(IM,JN,REXPDH)

        IF(STPRE(JLEV) >= ZP1DH) THEN
          !* Low layer (below SLEVDH) :
          Z_PDILEV=1.0_JPRB
        ELSE
          !* High layer (above SLEVDH) :
          Z_PDILEV=ZP1DH/STPRE(JLEV)
          Z_PDILEV=MIN(Z_PDILEV,1.0_JPRB/SLEVDH3)
        ENDIF

        ! * Diffusion reduction in case of SLHD:
        IF (LDSLHD) THEN
          ZPKDH=ZPKDH*(Z_PDILEV - SDRED)
        ELSE
          ZPKDH=ZPKDH*Z_PDILEV
        ENDIF

        ! * vorticity:
        RDIVORE(JLEV,IN)=ZPKDH*HRDIRVOR

        ! * divergence:
        RDIDIVE(JLEV,IN)=ZPKDH*HRDIRDIV

        ! * temperature:
        IF (LSPT) THEN
          RDITE(JLEV,IN)=ZPKDH*HRDIRT
        ENDIF

        ! -- GFL variables:

        ! * specific humidity:
        IF (YQ%LSP) THEN
          RDIGFLE(JLEV,IN,YQ%MPSP)=ZPKDH*HRDIRQ
        ENDIF

        ! * ozone:
        IF (YO3%LSP) THEN
          RDIGFLE(JLEV,IN,YO3%MPSP)=ZPKDH*HRDIRO3
        ENDIF

        ! * other GFL variables: they are currently not diffused.

        ! -- end of GFL variables:

        ! * NH pressure departure variable:
        IF(LNHDYN) THEN
          RDIPDE(JLEV,IN)=ZPKDH*HRDIRPD
        ENDIF

        ! * NH vertical divergence variable:
        IF(LNHDYN) THEN
          RDIVDE(JLEV,IN)=ZPKDH*HRDIRVD
        ENDIF

      ENDDO
    ENDDO
  ENDDO

  ! * Computation of RDS[X]:

  IF (LDSLHD) THEN

    ZEPS=1.E-6_JPRB
    ZP1DHS=MAX(2.0_JPRB*ZEPS,SLEVDHS*VP00)
    ZPRESCR=0.0_JPRB

    DO JLEV=1,NFLEVG

      DO JMLOC=1,NUMP
        IM=MYMS(JMLOC)

        #ifdef SX4
!cdir NOVECTOR
        #else
!ocl noeval, nopreex
        #endif
        DO JN=0,NCPLM(IM)-1

          IN=NPME(IM)+JN
          ZPKDH=BDISPE(IM,JN,REXPDHS)

          IF(STPRE(JLEV) >= ZP1DHS) THEN
            !* Low layer (below SLEVDHS) :
            Z_PDILEV=1.0_JPRB
          ELSE
            !* High layer (above SLEVDHS) :
            Z_PDILEV=ZP1DHS/STPRE(JLEV)
            Z_PDILEV=MIN(Z_PDILEV,1.0_JPRB/SLEVDH3)
          ENDIF
          ZPKDH=ZPKDH*Z_PDILEV

          ! * vorticity:
          RDSVORE(JLEV,IN)=ZPKDH*HRDSRVOR

          ! * divergence: 
          RDSDIVE(JLEV,IN)=ZPKDH*HRDSRDIV

          ! * NH vertical divergence variable:
          IF(LNHDYN) THEN
            RDSVDE(JLEV,IN)=ZPKDH*HRDSRVD
          ENDIF

        ENDDO
      ENDDO
    ENDDO

  ENDIF

ENDIF

! * 1.2: 2D variables.

IF (HRDIRSP .NE. 0.0_JPRB) THEN
  WRITE(NULOUT,*) 'SUEHDF:    ****WARNING****               '
  WRITE(NULOUT,*) 'DIFFUSING SURFACE PRESSURE IS DANGEROUS -'
  WRITE(NULOUT,*) 'IT IS BETTER TO ABORT YOUR TRIAL: IF YOU '
  WRITE(NULOUT,*) 'REALLY WISH IT, MODIFY SUEHDF ON YOUR OWN'
  WRITE(NULOUT,*) 'RISK AND DO NOT COMPLAIN ABOUT RESULTS ! '
  CALL ABOR1('SUEHDF : SOMETHING WRONG WITH SURFACE PRESSURE DIFFUSION')
ENDIF
DO JMLOC=1,NUMP
  IM=MYMS(JMLOC)
  #ifdef SX4
!cdir NOVECTOR
  #else
!ocl noeval, nopreex
  #endif
  DO JN  =0,NCPLM(IM)-1
    IN=NPME(IM)+JN
    RDISPE (IN)     =BDISPE(IM,JN,REXPDH)*HRDIRSP
  ENDDO
ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUEHDF',1,ZHOOK_HANDLE)
END SUBROUTINE SUEHDF

