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
!        Modified : 98-11-21 R. El Khatib set BACK NCPLM, NPME as global adresses
!        L. Gerard & D. Banciu: 98-11-30:
!            RPRESCR additional critical level for enhanced diffusion
!        M. Szczech 01-03-15 thermodynamical ozone
!        R. El Khatib : 01-08-07 Pruning options
!        F. Vana      : 03-08-25 new vertical profile of diffusion
!        G. Radnoti    : 03-09-23 GFL introduction
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        F. Vana and K. YESSAD: diffusion for SLHD + cleanings.
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG   ,NMSMAX   ,NSMAX    ,NUMP     ,LSPT
USE YOMDYN   , ONLY : REXPDH   ,HDIRVOR  ,HDIRDIV  ,HDIRT    ,&
 & HDIRQ    ,HDIRO3   ,HDIRPD   ,HDIRVD   ,HDIRSP   ,&
 & FRANDH   ,SLEVDH   ,&
 & SDRED    ,REXPDHS  ,HDSRVOR  ,HDSRDIV  ,SLEVDHS
USE YEMDYN   , ONLY : RDIVORE  ,RDIDIVE  ,RDITE    , RDIGFLE    ,&
 & RDIPDE   ,RDIVDE   ,RDISPE   ,RDSVORE  ,RDSDIVE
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

REAL(KIND=JPRB) :: ZEPS, ZP1DH, ZP1DHCR, ZPKDH, ZPRESCR, ZPKDV, ZP1DHS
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
      IF (HDIRVOR > 1.0_JPRB) THEN
        RDIVORE(1,IN)=BDISPE(IM,JN,REXPDH)/HDIRVOR
      ELSE
        RDIVORE(1,IN)=0.0_JPRB
      ENDIF

      ! * divergence:
      IF (HDIRDIV > 1.0_JPRB) THEN
        RDIDIVE(1,IN)=BDISPE(IM,JN,REXPDH)/HDIRDIV
      ELSE
        RDIDIVE(1,IN)=0.0_JPRB
      ENDIF

      ! * temperature:
      IF (LSPT) THEN
        IF (HDIRT > 1.0_JPRB) THEN
          RDITE(1,IN)=BDISPE(IM,JN,REXPDH)/HDIRT
        ELSE
          RDITE(1,IN)=0.0_JPRB
        ENDIF
      ENDIF

      ! -- GFL variables:

      ! * specific humidity:
      IF (YQ%LSP) THEN
        IF(HDIRQ  > 1.0_JPRB) THEN
          RDIGFLE(1,IN,YQ%MPSP)=BDISPE(IM,JN,REXPDH)/HDIRQ
        ELSE
          RDIGFLE(1,IN,YQ%MPSP)=0.0_JPRB
        ENDIF
      ENDIF

      ! * ozone:
      IF (YO3%LSP) THEN
        IF(HDIRO3 > 1.0_JPRB) THEN
          RDIGFLE(1,IN,YO3%MPSP)=BDISPE(IM,JN,REXPDH)/HDIRO3
        ELSE
          RDIGFLE(1,IN,YO3%MPSP)=0.0_JPRB
        ENDIF
      ENDIF

      ! * other GFL variables: they are currently not diffused.

      ! -- end of GFL variables:

      ! * NH pressure departure variable:
      IF(LNHDYN) THEN
        IF (HDIRPD > 1.0_JPRB) THEN
          RDIPDE(1,IN)=BDISPE(IM,JN,REXPDH)/HDIRPD
        ELSE
          RDIPDE(1,IN)=0.0_JPRB
        ENDIF
      ENDIF

      ! * NH vertical divergence variable:
      IF(LNHDYN) THEN
        IF (HDIRVD > 1.0_JPRB) THEN
          RDIVDE(1,IN)=BDISPE(IM,JN,REXPDH)/HDIRVD
        ELSE
          RDIVDE(1,IN)=0.0_JPRB
        ENDIF
      ENDIF

    ENDDO
  ENDDO

ELSE

  ! * 3D model:

  ! * Computation of RDI[X]:

  ZEPS=1.E-6_JPRB
  ZP1DH=MAX(2.0_JPRB*ZEPS,SLEVDH*VP00)
  ZPRESCR=0.0_JPRB
  ZP1DHCR=MAX(ZEPS,ZPRESCR)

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
          ZPKDV=1.0_JPRB
        ELSE
          !* High layer (above SLEVDH) :
          IF(STPRE(JLEV) >= ZP1DHCR) THEN
            ZPKDV=ZP1DH/STPRE(JLEV)
          ELSE
            ZPKDV=0.5_JPRB*(VP00/ZP1DHCR+ZP1DHCR/VP00 &
            &*(ZP1DH/STPRE(JLEV))*(ZP1DH/STPRE(JLEV)))
          ENDIF
        ENDIF

        ! * Diffusion reduction in case of SLHD:
        IF (LDSLHD) THEN
          ZPKDH=ZPKDH*(ZPKDV - SDRED)
        ELSE
          ZPKDH=ZPKDH*ZPKDV
        ENDIF

        ! * vorticity:
        IF (HDIRVOR > 1.0_JPRB) THEN
          RDIVORE(JLEV,IN)=ZPKDH/HDIRVOR
        ELSE
          RDIVORE(JLEV,IN)=0.0_JPRB
        ENDIF

        ! * divergence:
        IF (HDIRDIV > 1.0_JPRB) THEN
          RDIDIVE(JLEV,IN)=ZPKDH/HDIRDIV
        ELSE
          RDIDIVE(JLEV,IN)=0.0_JPRB
        ENDIF

        ! * temperature:
        IF (LSPT) THEN
          IF (HDIRT > 1.0_JPRB) THEN
            RDITE(JLEV,IN)=ZPKDH/HDIRT
          ELSE
            RDITE(JLEV,IN)=0.0_JPRB
          ENDIF
        ENDIF

        ! -- GFL variables:

        ! * specific humidity:
        IF (YQ%LSP) THEN
          IF(HDIRQ  > 1.0_JPRB) THEN
            RDIGFLE(JLEV,IN,YQ%MPSP)=ZPKDH/HDIRQ
          ELSE
            RDIGFLE(JLEV,IN,YQ%MPSP)=0.0_JPRB
          ENDIF
        ENDIF

        ! * ozone:
        IF (YO3%LSP) THEN
          IF(HDIRO3 > 1.0_JPRB) THEN
            RDIGFLE(JLEV,IN,YO3%MPSP)=ZPKDH/HDIRO3
          ELSE
            RDIGFLE(JLEV,IN,YO3%MPSP)=0.0_JPRB
          ENDIF
        ENDIF

        ! * other GFL variables: they are currently not diffused.

        ! -- end of GFL variables:

        ! * NH pressure departure variable:
        IF(LNHDYN) THEN
          IF (HDIRPD > 1.0_JPRB) THEN
            RDIPDE(JLEV,IN)=ZPKDH/HDIRPD
          ELSE
            RDIPDE(JLEV,IN)=0.0_JPRB
          ENDIF
        ENDIF

        ! * NH vertical divergence variable:
        IF(LNHDYN) THEN
          IF (HDIRVD > 1.0_JPRB) THEN
            RDIVDE(JLEV,IN)=ZPKDH/HDIRVD
          ELSE
            RDIVDE(JLEV,IN)=0.0_JPRB
          ENDIF
        ENDIF

      ENDDO
    ENDDO
  ENDDO

  ! * Computation of RDS[X]:

  IF (LDSLHD) THEN

    ZEPS=1.E-6_JPRB
    ZP1DHS=MAX(2.0_JPRB*ZEPS,SLEVDHS*VP00)
    ZPRESCR=0.0_JPRB
    ZP1DHCR=MAX(ZEPS,ZPRESCR)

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
            ZPKDV=1.0_JPRB
          ELSE
            !* High layer (above SLEVDHS) :
            IF(STPRE(JLEV) >= ZP1DHCR) THEN
              ZPKDV=ZP1DHS/STPRE(JLEV)
            ELSE
              ZPKDV=0.5_JPRB*(VP00/ZP1DHCR+ZP1DHCR/VP00 &
                &*(ZP1DHS/STPRE(JLEV))*(ZP1DHS/STPRE(JLEV)))
            ENDIF
          ENDIF
          ZPKDH=ZPKDH*ZPKDV

          ! * vorticity:
          IF (HDSRVOR > 1.0_JPRB) THEN
            RDSVORE(JLEV,IN)=ZPKDH/HDSRVOR
          ELSE
            RDSVORE(JLEV,IN)=0.0_JPRB
          ENDIF

          ! * divergence: 
          IF (HDSRDIV > 1.0_JPRB) THEN
            RDSDIVE(JLEV,IN)=ZPKDH/HDSRDIV
          ELSE
            RDSDIVE(JLEV,IN)=0.0_JPRB
          ENDIF

        ENDDO
      ENDDO
    ENDDO

  ENDIF

ENDIF

! * 1.2: 2D variables.

IF (HDIRSP > 1.0_JPRB) THEN
  WRITE(NULOUT,*) 'SUEHDF:    ****WARNING****               '
  WRITE(NULOUT,*) 'DIFFUSING SURFACE PRESSURE IS DANGEROUS -'
  WRITE(NULOUT,*) 'IT IS BETTER TO ABORT YOUR TRIAL: IF YOU '
  WRITE(NULOUT,*) 'REALLY WISH IT, MODIFY SUEHDF ON YOUR OWN'
  WRITE(NULOUT,*) 'RISK AND DO NOT COMPLAIN ABOUT RESULTS ! '
  CALL ABOR1('SUEHDF : SOMTHING WRONG WITH SURFACE PRESSURE DIFFUSION')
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
    IF (HDIRSP > 1.0_JPRB) THEN
      RDISPE (IN)     =BDISPE(IM,JN,REXPDH)/HDIRSP
    ELSE
      RDISPE (IN)=0.0_JPRB
    ENDIF
  ENDDO
ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUEHDF',1,ZHOOK_HANDLE)
END SUBROUTINE SUEHDF

