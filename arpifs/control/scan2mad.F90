SUBROUTINE SCAN2MAD(CDCONF)

!**** *SCAN2MAD* - Grid-point space computations (adjoint)

!     Purpose. Computations in grid-point space
!     --------

!     Interface.
!     ----------
!        *CALL* *SCAN2MAD(....)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   see includes below.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud   *ECMWF*
!      Original : 91-04-01

!     Modifications.
!     --------------
!      Modified 01-01-29 C. Temperton : case LSPRT=.TRUE.
!      C. Fischer   01-03-06: Merge LAM version into global code
!      Modified 01-06-20 D.Salmond   : Introduce GP_MODEL_AD
!      Modified 01-08-24 E. Holm     : Modified calls to  JGNRAD/IAD
!                                      because of new control variable for humidity
!      Modified 02-09-30 P. Smolikova : Interface to SC2CGAP for d4 in NH
!      Modified 03-06-02 C. Soci : nullify GPP when reallocated
!      C. Fischer : 03-06-03 use igpcomp/ngptot_cap in call to cobs for LAM/Jo
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      R. El Khatib 04-05-24 Allocate MASK_SL1 anytime because it is argument of subroutine
!      C Soci & C Fischer 04-06-18 GMVs set to zero up to NGPTOT for aladin/ifs compliency
!      Y.Tremolet    01-Aug-2005 Number sections consistently with SCAN2M
!      D Salmond 21-09-05 Fix for LSPRT=.true.
!      E. Holm   06-07-11 Move NSTEP=0 to CVARGPAD and remove unused option CDCONF(6)=W.
!      K. Yessad Dec 2008: merge the different (E)SLEXTPOL.. -> (E)SLEXTPOL.
!      K. Yessad (Jan 2010): revised code (first draft)
!      H. Hersbach Dec 2009: reset surface perts (moved from ec_phys_ad)
!      O.Riviere Oct 2010 : move reset_spert under key lephys
!      G.Mozdzynski (Jan 2011): OOPS cleaning, use of derived type SL_STRUCT
!      G.Mozdzynski (Feb 2011): OOPS cleaning, use of derived type TGSGEOM
!      J.Hague Mar 2011: Replace part with COBSALLAD for Observation Interpolation
!    -------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDIM   , ONLY : NFLEVG   ,&
 & NPROMA   ,&
 & NGPBLKS 
USE YOMCT0   , ONLY : LSPRT    , NSTOP
USE YOMCT3   , ONLY : NSTEP
USE YOMGEM   , ONLY : NGPTOT   
USE YOMGC    , ONLY : YRGSGEOM
USE YOMTNEWT , ONLY : LIDMODEL
USE TRAJECTORY_MOD, ONLY: LTRAJGP, GET_TRAJ_GRID
USE YOMGMV , ONLY : GMV,GMVS,GMV5,GMV5S,GMVT1,GMVT1S,GMV_DEPART,GMVS_DEPART,&
 & YT0,YT1,YT5
USE YOMGFL     , ONLY : GFL,GFL5,GFLT1,GFL_DEPART
USE YOM_YGFL , ONLY : YGFL,YQ,YGFLC
USE TESTVAR_MIX, ONLY: LTESTADJM
USE YOEPHY, ONLY: LEPHYS 
USE GOMS_MIX   , ONLY : YGOM
USE YOMECTAB   , ONLY : YECVAR

!    -------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=9), INTENT(IN) :: CDCONF

!    -------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IBL, ICEND, IEND,ICSTA,IOFF,JKGLO,IST
INTEGER(KIND=JPIM) :: JGFL
LOGICAL :: LLMODEL

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!    -------------------------------------------------------------------

#include "abor1.intfb.h"
#include "cobsallad.intfb.h"
#include "ctvtot5.intfb.h"
#include "ctvtotad.intfb.h"
#include "gp_model_ad.intfb.h"
#include "reset_spert.intfb.h"
#include "lcnorggad.intfb.h"

!    -------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SCAN2MAD',0,ZHOOK_HANDLE)
!    -------------------------------------------------------------------

!    -------------------------------------------------------------------
!*       1.    INITIAL SETUP, MAIN LOOP CONTROL.
!    -------------------------------------------------------------------

! Try to guess when we are in an actual model time step...
LLMODEL =       (CDCONF(2:2)=='A') &
        & .AND. (CDCONF(3:3)=='A') &
        & .AND. (CDCONF(4:4)=='0' .OR. CDCONF(4:4)=='A') &
        & .AND. (CDCONF(5:5)=='0') &
        & .AND. (CDCONF(6:6)=='0' .OR. CDCONF(6:6)=='V')

!    -------------------------------------------------------------------
!*       2.   TRAJECTORY HANDLING
!    -------------------------------------------------------------------

IF(CDCONF(4:4) /= '0'.OR. CDCONF(6:6) == 'G' .OR. CDCONF(6:6) == 'X' ) THEN
  IF( LTRAJGP )THEN
    ! retrieve grid-point trajectory
    IF (.NOT.ASSOCIATED(GMV5))  ALLOCATE(GMV5(NPROMA,NFLEVG,YT5%NDIM,NGPBLKS))
    IF (.NOT.ASSOCIATED(GMV5S)) ALLOCATE(GMV5S(NPROMA,YT5%NDIMS,NGPBLKS))
    IF (.NOT.ASSOCIATED(GFL5))  ALLOCATE(GFL5(NPROMA,NFLEVG,YGFL%NDIM5,NGPBLKS))
    CALL GSTATS(16,0)
    CALL GET_TRAJ_GRID(GMV5,GMV5S,GFL5,KSTEP=NSTEP)
    CALL GSTATS(16,1)
  ELSE
    IF(.NOT.ASSOCIATED(GMV5)) CALL ABOR1('SCAN2MTL:GMV5 NOT ALLOCATED')
  ENDIF
ENDIF

! If LSPRT=.T. trajectory temperature contains Tv, so it is converted to T here

IF (LSPRT) THEN
  CALL GSTATS(1044,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JKGLO,IBL,IST,IEND)
  DO JKGLO=1,NGPTOT,NPROMA
    IBL=(JKGLO-1)/NPROMA+1
    IST =1
    IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    CALL CTVTOT5(1,IEND,GMV5(:,:,YT5%MT,IBL),GFL5(:,:,YQ%MP5,IBL))
  ENDDO
!$OMP END PARALLEL DO
  CALL GSTATS(1044,1)
ENDIF

!     ------------------------------------------------------------------
!*       8.    "TIME-STEPPING" FOR GRID-POINT GFL FIELDS
!     ------------------------------------------------------------------

IF (CDCONF(7:7) /= '0') THEN
  CALL GSTATS(1044,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JKGLO,IBL,JGFL)
  DO JKGLO=1,NGPTOT,NPROMA
    IBL=(JKGLO-1)/NPROMA+1
    DO JGFL=1,YGFL%NUMFLDS
      IF(YGFLC(JGFL)%LGP.AND.YGFLC(JGFL)%LT1) THEN
        IF (YGFLC(JGFL)%NCOUPLING==0) THEN
          GFLT1(:,:,YGFLC(JGFL)%MP1,IBL) = GFL(:,:,YGFLC(JGFL)%MP,IBL)
          GFL(:,:,YGFLC(JGFL)%MP,IBL)= 0._JPRB
        ENDIF
      ENDIF
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
  CALL GSTATS(1044,1)
ENDIF

! Following loop moved from gp_model_ad
CALL GSTATS(1044,0)
!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(JKGLO,IBL,JGFL)
DO JKGLO=1,NGPTOT,NPROMA
  IBL=(JKGLO-1)/NPROMA+1
  GMV(:,:,1:YT0%NDIM,IBL)=0.0_JPRB
  GMVS(:,1:YT0%NDIMS,IBL)=0.0_JPRB
  DO JGFL=1,YGFL%NUMFLDS
    IF(YGFLC(JGFL)%LT1) THEN
      IF (LTESTADJM .AND. YGFLC(JGFL)%LGP .AND. CDCONF(7:7) == '0') THEN
!        GR: in test of adjoint we start from a non-zero state so
!        we must avoid zeroing if there was no swapping to GFLT1 before...      
!        to be cleaned...
      ELSE
         GFL(:,:,YGFLC(JGFL)%MP,IBL) = 0.0_JPRB
      ENDIF
      IF(YGFLC(JGFL)%LCDERS) THEN
        GFL(:,:,YGFLC(JGFL)%MPL,IBL) = 0.0_JPRB
        GFL(:,:,YGFLC(JGFL)%MPM,IBL) = 0.0_JPRB
      ENDIF
    ENDIF
  ENDDO
ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1044,1)

!    -------------------------------------------------------------------
!*    7. NORM LOCALIZATION
!    -------------------------------------------------------------------

IF(CDCONF(5:5) == 'L')THEN
  ICSTA=1
  CALL GSTATS(1045,0)
!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(JKGLO,ICEND,IBL,IOFF)
  DO JKGLO=1,NGPTOT,NPROMA
    ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1
    IOFF=JKGLO
    CALL LCNORGGAD (ICSTA,ICEND,&
     & YRGSGEOM(IBL)%GELAM,YRGSGEOM(IBL)%GELAT,YRGSGEOM(IBL)%GM,&
     & GMV(:,:,YT0%MU,IBL) ,GMV(:,:,YT0%MV,IBL) ,GMV(:,:,YT0%MT,IBL),&
     & GFL(:,:,YQ%MP,IBL) ,GMVS(:,YT0%MSP,IBL),&
     & GMVT1(:,:,YT1%MU,IBL) ,GMVT1(:,:,YT1%MV,IBL) ,GMVT1(:,:,YT1%MT,IBL),&
     & GFLT1(:,:,YQ%MP1,IBL) ,GMVT1S(:,YT1%MSP,IBL))
  ENDDO
!$OMP END PARALLEL DO
  CALL GSTATS(1045,1)
ENDIF

!     ------------------------------------------------------------------
!*       6.    INITIALIZE ADJOINT SURFACE FIELDS
!     ------------------------------------------------------------------

IF (NSTEP == NSTOP .AND. LEPHYS) CALL RESET_SPERT(NSTEP)

!     ------------------------------------------------------------------
!*       5.    GRIDPOINT MODEL (ADJOINT).
!     ------------------------------------------------------------------

CALL GSTATS(35,0)

IF (CDCONF(4:4) /= '0') THEN
  CALL GP_MODEL_AD(CDCONF)
ENDIF

CALL GSTATS(35,1)
!     ------------------------------------------------------------------
!*       4.    COMPARISON WITH OBSERVATIONS
!     ------------------------------------------------------------------
IF (CDCONF(6:6) == 'V' .OR. CDCONF(6:6) == 'F') THEN
  CALL COBSALLAD(YGOM%YGLOB,YGOM,YECVAR)
ENDIF

!    -------------------------------------------------------------------
!*       4.0 RESET ADJOINT SURFACE FIELDS 
!    -------------------------------------------------------------------

IF (NSTEP == 0 .AND. LEPHYS) CALL RESET_SPERT(NSTEP)

!    -------------------------------------------------------------------
!*       3.    INITIAL GRIDPOINT COMPUTATIONS
!    -------------------------------------------------------------------

!*       3.2 CONVERSION OF TTx ARRAY FROM 'TV' TO T

CALL GSTATS(35,0)

IF (LSPRT) THEN
  CALL GSTATS(1047,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JKGLO,IBL,IST,IEND)
  DO JKGLO=1,NGPTOT,NPROMA
    IBL=(JKGLO-1)/NPROMA+1
    IST =1
    IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    CALL CTVTOTAD(1,IEND,&
     & GMV(:,:,YT0%MT,IBL),GFL(:,:,YQ%MP,IBL),&
     & GMV5(:,:,YT5%MT,IBL),GFL5(:,:,YQ%MP5,IBL))
  ENDDO
!$OMP END PARALLEL DO
  CALL GSTATS(1047,1)
ENDIF

CALL GSTATS(35,1)

!*       3.x IDENTITY MODEL
IF(CDCONF(3:3) /= '0')THEN
  IF (LIDMODEL .AND. CDCONF(6:6) == 'V') THEN
    GMV(:,:,1:YT0%NDIM,:) = GMV_DEPART(:,:,1:YT0%NDIM,:)
    GMVS(:,1:YT0%NDIMS,:) = GMVS_DEPART(:,1:YT0%NDIMS,:)
    GFL(:,:,1:YGFL%NDIM0,:) = GFL_DEPART(:,:,1:YGFL%NDIM0,:)
  ENDIF
ENDIF

!    -------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SCAN2MAD',1,ZHOOK_HANDLE)
END SUBROUTINE SCAN2MAD
