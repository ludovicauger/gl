!option! -O nomove
SUBROUTINE SUEHDF

!**** *SUEHDF*   - Initialize horizontal diffusion for the dynamics
!                  in the Aladin geometry.
!     Purpose.
!     --------


!**   Interface.
!     ----------
!        *CALL* *SUEHDF

!        Explicit arguments :
!        --------------------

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
!        F. Vana      : 08-Feb-2005 splitting of the global LSLHD key.
!        F. Vana      : 13-Jan-2009 removing argument + LSLHD_STATIC
!        F. Vana + NEC: 28-Apr-2009 OpenMP
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG   ,NMSMAX   ,NSMAX    ,NUMP     ,LSPT
USE YOMDYNA  , ONLY : LSLHD_W  ,LSLHD_T  ,LSLHD_SVD ,LSLHD_SPD  ,&
 & LSLHD_STATIC ,LSLHD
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
USE YOM_YGFL , ONLY : YQ       ,YO3       ,YQ_NL   ,YO3_NL

!     ------------------------------------------------------------------

IMPLICIT NONE


!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IM, IN, JLEV, JMLOC, JN

REAL(KIND=JPRB) :: ZEPS, ZP1DH, ZPKDH, ZPRESCR, Z_PDILEV, ZP1DHS, &
                & ZPKDH_REF, ZPKDH_SLHD

LOGICAL ::  LLSLHD_W  ,LLSLHD_T  ,LLSLHD_Q  ,LLSLHD_O3 ,&
        & LLSLHD_SVD ,LLSLHD_SPD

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

! * 1.0: Initialization of SLHD keys

LLSLHD_W  = (.NOT.LSLHD_STATIC) .AND. LSLHD_W
LLSLHD_T  = (.NOT.LSLHD_STATIC) .AND. LSLHD_T
LLSLHD_Q  = (.NOT.LSLHD_STATIC) .AND. YQ_NL%LSLHD
LLSLHD_O3 = (.NOT.LSLHD_STATIC) .AND. YO3_NL%LSLHD
LLSLHD_SVD= (.NOT.LSLHD_STATIC) .AND. LSLHD_SVD
LLSLHD_SPD= (.NOT.LSLHD_STATIC) .AND. LSLHD_SPD

! * 1.1: 3D variables.

IF(NFLEVG == 1) THEN

  ! * 2D model (SLHD scheme not implemented, computation of RDI[X] only).

!ocl noeval, nopreex
  DO JMLOC=1,NUMP
    IM=MYMS(JMLOC)
#ifdef NECSX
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

!$OMP PARALLEL DO &
!$OMP& PRIVATE(JLEV,JMLOC,IM,JN,IN,ZPKDH,Z_PDILEV,ZPKDH_REF,ZPKDH_SLHD)
  DO JLEV=1,NFLEVG

    DO JMLOC=1,NUMP
      IM=MYMS(JMLOC)

#ifdef NECSX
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

        ZPKDH_REF=ZPKDH*Z_PDILEV
        ! * Diffusion reduction in case of SLHD:
        IF (LSLHD.AND.(.NOT.LSLHD_STATIC)) THEN
          ZPKDH_SLHD=ZPKDH*(Z_PDILEV - SDRED)
        ELSE
          ZPKDH_SLHD=ZPKDH_REF
        ENDIF

        ! * vorticity and divergence
        IF (LLSLHD_W) THEN
          ZPKDH=ZPKDH_SLHD
        ELSE
          ZPKDH=ZPKDH_REF
        ENDIF

        ! * vorticity:
        RDIVORE(JLEV,IN)=ZPKDH*HRDIRVOR

        ! * divergence:
        RDIDIVE(JLEV,IN)=ZPKDH*HRDIRDIV


        ! * temperature:
        IF (LLSLHD_T) THEN
          ZPKDH=ZPKDH_SLHD
        ELSE
          ZPKDH=ZPKDH_REF
        ENDIF
        IF (LSPT) THEN
          RDITE(JLEV,IN)=ZPKDH*HRDIRT
        ENDIF

        ! -- GFL variables:

        ! * specific humidity:
        IF (LLSLHD_Q) THEN
          ZPKDH=ZPKDH_SLHD
        ELSE
          ZPKDH=ZPKDH_REF
        ENDIF
        IF (YQ%LSP) THEN
          RDIGFLE(JLEV,IN,YQ%MPSP)=ZPKDH*HRDIRQ
        ENDIF

        ! * ozone:
        IF (LLSLHD_O3) THEN
          ZPKDH=ZPKDH_SLHD
        ELSE
          ZPKDH=ZPKDH_REF
        ENDIF
        IF (YO3%LSP) THEN
          RDIGFLE(JLEV,IN,YO3%MPSP)=ZPKDH*HRDIRO3
        ENDIF

        ! * other GFL variables: they are currently not diffused.

        ! -- end of GFL variables:

        ! * NH pressure departure variable:
        IF (LLSLHD_SPD) THEN
          ZPKDH=ZPKDH_SLHD
        ELSE
          ZPKDH=ZPKDH_REF
        ENDIF
        IF(LNHDYN) THEN
          RDIPDE(JLEV,IN)=ZPKDH*HRDIRPD
        ENDIF

        ! * NH vertical divergence variable:
        IF (LLSLHD_SVD) THEN
          ZPKDH=ZPKDH_SLHD
        ELSE
          ZPKDH=ZPKDH_REF
        ENDIF
        IF(LNHDYN) THEN
          RDIVDE(JLEV,IN)=ZPKDH*HRDIRVD
        ENDIF

      ENDDO
    ENDDO
  ENDDO
!$OMP END PARALLEL DO

  ! * Computation of RDS[X]:

  IF (LLSLHD_W .OR. LLSLHD_SVD) THEN

    ZEPS=1.E-6_JPRB
    ZP1DHS=MAX(2.0_JPRB*ZEPS,SLEVDHS*VP00)
    ZPRESCR=0.0_JPRB

!$OMP PARALLEL DO &
!$OMP& PRIVATE(JLEV,JMLOC,IM,JN,IN,ZPKDH,Z_PDILEV)
    DO JLEV=1,NFLEVG

      DO JMLOC=1,NUMP
        IM=MYMS(JMLOC)

#ifdef NECSX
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

          IF (LLSLHD_W) THEN
            ! * vorticity:
            RDSVORE(JLEV,IN)=ZPKDH*HRDSRVOR

            ! * divergence: 
            RDSDIVE(JLEV,IN)=ZPKDH*HRDSRDIV
          ENDIF

          ! * NH vertical divergence variable:
          IF(LNHDYN.AND.LLSLHD_SVD) THEN
            RDSVDE(JLEV,IN)=ZPKDH*HRDSRVD
          ENDIF

        ENDDO
      ENDDO
    ENDDO
!$OMP END PARALLEL DO

  ENDIF

ENDIF

! * 1.2: 2D variables.

IF (HRDIRSP /= 0.0_JPRB) THEN
  WRITE(NULOUT,*) 'SUEHDF:    ****WARNING****               '
  WRITE(NULOUT,*) 'DIFFUSING SURFACE PRESSURE IS DANGEROUS -'
  WRITE(NULOUT,*) 'IT IS BETTER TO ABORT YOUR TRIAL: IF YOU '
  WRITE(NULOUT,*) 'REALLY WISH IT, MODIFY SUEHDF ON YOUR OWN'
  WRITE(NULOUT,*) 'RISK AND DO NOT COMPLAIN ABOUT RESULTS ! '
  CALL ABOR1('SUEHDF : SOMETHING WRONG WITH SURFACE PRESSURE DIFFUSION')
ENDIF
DO JMLOC=1,NUMP
  IM=MYMS(JMLOC)
#ifdef NECSX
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

