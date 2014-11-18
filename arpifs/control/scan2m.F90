#ifdef RS6K
@PROCESS NOCHECK
#endif
SUBROUTINE SCAN2M(CDCONF,LD_TST_GPGFL,LD_DFISTEP, &
 & PGMV, PGMVS, PGFL, &
 & PSP_SB, PSP_SG, PSP_RR, PSP_CL, PSP_X2, PSP_CI, PSD_WS, PSD_VD, PSD_VX,&
 & PSD_VF, PSD_VV, YDSPEC, PTRAJEC)

!****-------------------------------------------------------------------
!**** *SCAN2M* - Grid-point space computations
!****-------------------------------------------------------------------
!     Purpose.   Computations in grid-point space
!     --------   

!**   Interface.
!     ----------
!        *CALL* *SCAN2M (..)

!        Explicit arguments :  
!        --------------------  

!     INPUT:
!     ------
!        CDCONF       : configuration of work (see doc.)
!        LD_TST_GPGFL : if T, do timestepping on grid-point GFL.
!        PSD_WS       : surface prognostic quantities over sea 
!        PSD_VD       : (ECMWF) diagnostic fields

!     INPUT/OUTPUT:
!     -------------
!        PGMV         : upper air GMV variables at t and t-dt.
!        PGMVS        : surface GMV variables at t and t-dt.
!        PGFL         : unified_treatment grid-point fields at t
!        PSP_SB       : soil prognostic quantities for the different reservoirs
!        PSP_SG       : surface snow prognostic quantities
!        PSP_RR       : surface prognostic quantities 
!        PSP_CL       : surface boundary layer prognostic quantities
!        PSP_X2       : extra 2-d prognostic fields
!        PSP_CI       : 2-d prognostic fields for CANARI
!        PSD_VX       : auxilary climatological diagnostic fields
!        PSD_VF       : climatological/geographical diagnostic fields
!        PSD_VV       : vegetation diagnostic fields


!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   See includes below.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud   *ECMWF*

! Modifications
! -------------
!   J. Vivoda  03-2002     PC schemes for NH dynamics (LPC_XXXX keys)
!   P. Smolikova 02-09-30 : variable d4 in NH (GPPAUX etc.)
!   G. Desroziers 02-09-16 : also treat Aladin mean wind trajectory
!   R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!   G.Mozdzynski: 02-10-01 support for radiation on-demand comms
!   C. Fischer   03-07-16: gppaux becomes part of gmv
!   O.Spaniel    03-04-15: cleaning-a same named entity from modules
!   R. El Khatib : 03-04-17 Fullpos improvemnts
!   C. Fischer : 03-06-03 - use igpcomp/ngptot_cap in call to cobs for LAM/Jo
!   R. El Khatib : 03-08-08 fullpos & gfl
!   G. Radnoti: 03-10-01 : update calls to eslextpol1
!   01-Oct-2003 M. Hamrud  CY28 Cleaning
!   05-Jan-2004 Y. Seity   time stepping only for not coupled GFL(bug LGPQ=T)
!   M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!   27-Feb-2004 M. Tudor   time stepping only for during predictor     
!   10-Jun-2004 J. Masek   NH cleaning (LPC_NOTR, LFULLIMP)
!   01-Jul-2004 K. Yessad  Make clearer the tests about PC schemes.
!   R. El Khatib : 04-10-21 Fullpos fix for extra gfl
!   Y. Seity : 04-11-16: new arguments to CTVTOT for R and Cp calc.
!   14-Mar-2005 R. Engelen   Fullpos of greenhouse gases
!   14-Mar-2005 A. Untch   Fullpos of aerosols
!   Y.Tremolet    01-Aug-2005 Number sections consistently with TL and AD
!   Y.Bouteloup : 05-01-19 : Add QL QI in the call to capotx
!   Y.Bouteloup : 05-01-31 : Add YR in the call to VPOS
!   G. Hello: 05-01-26 Fullpos fix for arome gfl
!   M.Hamrud  15-Jan-2005  Revised GPRCP
!   G. Desroziers and K. Yessad (sept 2005):
!    - split option LTRAJHR into LTRAJHR_ALTI and LTRAJHR_SURF.
!    - adapt option LTRAJHR to METEO-FRANCE configurations.
!   R. El Ouaraini & R. El Khatib : 05-07-28 Allocate CUF fields and CALL fpinvtrcuf.
!   R. El Khatib  20-May-2005 NFPWIDE moved to YOMWFPDS
!   Y.Bouteloup : 05-12-25 : Add QR QS in the call to capotx
!   O.Spaniel :   22-02-2006 : Phasing CY31
!   M. Bellus :   29-Sep-2006 : Add prognostic convection variables (ALARO-0)
!    - YDAL, YDOM, YUAL, YUOM, YUEN, YUNEBH in the call to VPOS
!   11-Apr-2005 J. Flemming Aerosol replaced with GRG (global ractive gases)
!   02-May-2005 A. Dethof  More changes for GRG fields
!   E. Holm      05-10-20: Move jbvcoord_interpolate to cvargptl
!   08-08-2006  S. Serrar diagnostic tracers (TRAC) added to GFL fields
!   M.Hamrud      01-Jul-2006  Revised surface fields
!   K. Yessad (oct 2006): bug correction for LTRAJHR in part 2.
!   J.Haseler 27-Feb-2007  Generalise read of gridpoint trajectory
!   S. Serrar 22-03-2007: changes for the post-processing of ERA40 GFL fields
!   S. Serrar 17-07-2007 post-processing methane related GFL fields
!   S. Serrar 02-05-2008 test on LERA40 removed
!   Y. Seity  11-01-2008: bf for non-coupled GFL not initialized in E zone
!   R. El Khatib  17-Oct-2008 bf for ALADIN fullpos with equal distribution
!                             of C+I+E (RDISTR_E=1.)
!   K. Yessad Dec 2008: merge SLCOMM+SLCOMM1 -> SLCOMM.
!   K. Yessad Dec 2008: merge the different (E)SLEXTPOL.. -> (E)SLEXTPOL.
!   K. Yessad (Aug 2009): rewrite vertical interpolator in post-processing.
!   K. Yessad (Jan 2010): revised code (first draft)
!   G.Mozdzynski (Jan 2011): OOPS cleaning, use of derived type SL_STRUCT
!   G.Mozdzynski (Feb 2011): OOPS cleaning, use of derived type TGSGEOM and TOROG
!   J.Hague (Oct 2011): CALL COBSALL moved here from SCAN2MTL
!   J.Hague (Oct 2011): VSURF (Surface derived type), GFL, GMV, GMVS passed down
!   J.Hague (Oct 2011):-L_OK set to true after first iteration (moved from GP_MODEL_TL) 
!   A. Geer  (Jan 2012): COBSALL before and after the GP model for diagnostic physics
!   A. Geer  (Mar 2012): GOM rewrite
!   G. Mozdzynski (May 2012): further cleaning
!   K. Yessad (Dec 2011)   : various contributions.
!   C. Soci  27-02-2012    : add Model orog and lsm for Mesan corr function
!   U. Andrae (Apr 2012)   : add graupels (ZGT) in the call to capotx
!   R. El Khatib 18-Jul-2012 Fullpos move away
!   K. Yessad (Nov 2012): simplify testings.
!   T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!   F. Vana  28-Nov-2013   : Redesigned trajectory handling 
!   R. El Khatib 02-Oct-2014 gp_model allocating large arrays on heap or stack
!-----------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT, NULERR 
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMCT0   , ONLY : NCONF, NSTOP, LIFSMIN, LSPRT, &
 & LELAM, LIFSTRAJ, LOBSREF, LOBSC1, LOBS, NINTERPTRAJ, NOPT_MEMORY
USE YOMCT3   , ONLY : NSTEP
USE YOMGEM   , ONLY : YRGEM
USE YOMGSGEOM, ONLY : YRGSGEOM, YRGSGEOM_NB
USE YOMDYN   , ONLY : YRDYN
USE QAGPSF   , ONLY : RSGPHI, RSGHUM
USE QALORI   , ONLY : QCAGUE
USE TRAJECTORY_MOD, ONLY: LTRAJSAVE, LTRAJCST, LTRAJHR, LREADGPTRAJ, &
 & LTRAJHR_ALTI, LTRAJHR_SURF, STORE_MAIN_TRAJ
USE SURFACE_FIELDS_MIX, ONLY : YRSURF, GPOPER
USE YOMLCZ   , ONLY : LFORCEWR, GPFORCEU, GPFORCEV, GPFORCET, GPFORCEQ, GPFORCESP  
USE TESTVAR_MIX,ONLY: LTESTINC
USE YOMGFL   , ONLY : YRGFL
USE QASSET   , ONLY : ESIG
USE YOM_YGFL , ONLY : YGFL
USE YOMGMV   , ONLY : YRGMV
USE GOM_MOD  , ONLY : TYPE_GOM, GOM
USE YOMECTAB , ONLY : YECVAR
USE YOMVRTL  , ONLY : L131TL, LOBSTL 
USE YOMINI   , ONLY : LSCRINI
USE YOMCST   , ONLY : RG
USE YOMTRAJ  , ONLY : NTRAJ_CST, MSTEPTRAJW, LPRTTRAJ, MTRAJ_GRIB, &
  &  NGP5, MIOTRAJSURF, MTYPE_SURF_TRAJ, LTRAJGP, TRAJ_TYPE
USE YOMOPH   , ONLY : CFNTRAJHRSURF
USE YOMVAR   , ONLY : NUPTRA
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)

!     ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=9),INTENT(IN) :: CDCONF
LOGICAL         ,INTENT(IN) :: LD_TST_GPGFL
LOGICAL         ,INTENT(IN) :: LD_DFISTEP
REAL(KIND=JPRB) ,INTENT(INOUT), TARGET :: PGMV(YRDIM%NPROMA,YRDIMV%NFLEVG,YRGMV%NDIMGMV,YRDIM%NGPBLKS) 
REAL(KIND=JPRB) ,INTENT(INOUT), TARGET :: PGMVS(YRDIM%NPROMA,YRGMV%NDIMGMVS,YRDIM%NGPBLKS) 
REAL(KIND=JPRB) ,INTENT(INOUT), TARGET :: PGFL(YRDIM%NPROMA,YRDIMV%NFLEVG,YGFL%NDIM,YRDIM%NGPBLKS) 
REAL(KIND=JPRB) ,INTENT(INOUT), TARGET :: PSP_SB(YRDIM%NPROMA,YRSURF%YSP_SBD%NLEVS,YRSURF%YSP_SBD%NDIM,YRDIM%NGPBLKS)
REAL(KIND=JPRB) ,INTENT(INOUT), TARGET :: PSP_SG(YRDIM%NPROMA,YRSURF%YSP_SGD%NDIM,YRDIM%NGPBLKS)
REAL(KIND=JPRB) ,INTENT(INOUT), TARGET :: PSP_RR(YRDIM%NPROMA,YRSURF%YSP_RRD%NDIM,YRDIM%NGPBLKS)
REAL(KIND=JPRB) ,INTENT(INOUT), TARGET :: PSP_CL(YRDIM%NPROMA,YRSURF%YSP_CLD%NDIM,YRDIM%NGPBLKS)
REAL(KIND=JPRB) ,INTENT(INOUT), TARGET :: PSP_CI(YRDIM%NPROMA,YRSURF%YSP_CID%NDIM,YRDIM%NGPBLKS)
REAL(KIND=JPRB) ,INTENT(INOUT), TARGET :: PSP_X2(YRDIM%NPROMA,YRSURF%YSP_X2D%NDIM,YRDIM%NGPBLKS)
REAL(KIND=JPRB) ,INTENT(IN)   , TARGET :: PSD_WS(YRDIM%NPROMA,YRSURF%YSD_WSD%NDIM,YRDIM%NGPBLKS)
REAL(KIND=JPRB) ,INTENT(IN)   , TARGET :: PSD_VD(YRDIM%NPROMA,YRSURF%YSD_VDD%NDIM,YRDIM%NGPBLKS)
REAL(KIND=JPRB) ,INTENT(INOUT), TARGET :: PSD_VX(YRDIM%NPROMA,YRSURF%YSD_VXD%NDIM,YRDIM%NGPBLKS)
REAL(KIND=JPRB) ,INTENT(INOUT), TARGET :: PSD_VF(YRDIM%NPROMA,YRSURF%YSD_VFD%NDIM,YRDIM%NGPBLKS)
REAL(KIND=JPRB) ,INTENT(INOUT), TARGET :: PSD_VV(YRDIM%NPROMA,YRSURF%YSD_VVD%NDIM,YRDIM%NGPBLKS)
TYPE(SPECTRAL_FIELD), INTENT(INOUT)    :: YDSPEC
TYPE(TRAJ_TYPE), INTENT(INOUT)         :: PTRAJEC

!     ------------------------------------------------------------------

REAL(KIND=JPRB), POINTER :: ZGFL5(:,:,:,:)

REAL(KIND=JPRB), ALLOCATABLE :: ZTEMP(:,:)  ! for CST trajectory
!    GRIBEX cannot handle more than one type of REAL and thus cannot accept MKINDTRAJ arrays
REAL(KIND=JPRB), ALLOCATABLE :: ZTRAJ_BUF(:,:,:) ! *  intermediate trajectory buffer

REAL(KIND=JPRB),ALLOCATABLE :: ZUT(:,:),ZVT(:,:),ZTT(:,:),ZQT(:,:),ZLT(:,:)
REAL(KIND=JPRB),ALLOCATABLE :: ZIT(:,:),ZRT(:,:),ZST(:,:),ZGT(:,:)
REAL(KIND=JPRB),ALLOCATABLE :: ZSP_SB(:,:,:),ZSP_SG(:,:),ZSP_RR(:,:),ZSP_CI(:,:),ZSP_X2(:,:)
REAL(KIND=JPRB),ALLOCATABLE :: ZSD_VF(:,:),ZSD_VV(:,:),ZSD_VX(:,:)
REAL(KIND=JPRB),DIMENSION(:),ALLOCATABLE :: ZPS,ZRCORI,ZGEMU,ZMORO,ZMLSM
REAL(KIND=JPRB),DIMENSION(:),ALLOCATABLE :: ZGM,ZGELAT,ZGELAM,ZGNORDL,ZGNORDM
REAL(KIND=JPRB),DIMENSION(:,:),ALLOCATABLE :: ZCAGUE,ZESIG,ZSGPHI,ZSGHUM

REAL(KIND=JPRB) :: ZDUMMY(YRDIM%NSPEC2)

INTEGER(KIND=JPIM) :: IBL, ICEND, IEND, INBPT, INDEX, &
 & IOFF, IST, ITASK, JKGLO, JROF, JLEV, JL, &
 & IGPCOMP, JGFL, ISTEP, JSTEP, IDUMMY(1)

CHARACTER(LEN=20) :: CLFILE

LOGICAL :: LLTRAJHR, LLFIRST, LLAST
LOGICAL :: LLCOBSALL, LLL, LL_GP_DONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "user_clock.h"

#include "abor1.intfb.h"
#include "capotx.intfb.h"
#include "ctvtot.intfb.h"
#include "gpnorm_gfl.intfb.h"
#include "gp_model_stack.intfb.h"
#include "gp_model_heap.intfb.h"
#include "save_test4dinc.intfb.h"
#include "spnorm.intfb.h"
#include "sujbvcoord.intfb.h"
#include "cobsall.intfb.h"
#include "write_grid_traj.intfb.h"

!     ------------------------------------------------------------------

ASSOCIATE(NSPEC2=>YRDIM%NSPEC2, NPROMA=>YRDIM%NPROMA, NGPBLKS=>YRDIM%NGPBLKS, &
 & NDIMGMVS=>YRGMV%NDIMGMVS, YT0=>YRGMV%YT0, NDIMGMV=>YRGMV%NDIMGMV, &
 & NGPTOT_CAP=>YRGEM%NGPTOT_CAP, NGPTOT=>YRGEM%NGPTOT, &
 & YI=>YGFL%YI, YL=>YGFL%YL, YCOMP=>YGFL%YCOMP, YG=>YGFL%YG, YQ=>YGFL%YQ, &
 & YS=>YGFL%YS, YR=>YGFL%YR, &
 & YSD_WSD=>YRSURF%YSD_WSD, YSP_SBD=>YRSURF%YSP_SBD, YSD_VXD=>YRSURF%YSD_VXD, &
 & YSP_RRD=>YRSURF%YSP_RRD, YSP_X2D=>YRSURF%YSP_X2D, YSD_VVD=>YRSURF%YSD_VVD, &
 & YSD_VX=>YRSURF%YSD_VX, YSP_SGD=>YRSURF%YSP_SGD, YSD_VDD=>YRSURF%YSD_VDD, &
 & YSP_CID=>YRSURF%YSP_CID, YSD_VF=>YRSURF%YSD_VF, YSP_CLD=>YRSURF%YSP_CLD, &
 & YSD_VFD=>YRSURF%YSD_VFD, YSP_CI=>YRSURF%YSP_CI, &
 & NFLEVG=>YRDIMV%NFLEVG, &
 & NCURRENT_ITER=>YRDYN%NCURRENT_ITER)
IF (LHOOK) CALL DR_HOOK('SCAN2M',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------
!*       1.    INITIAL SETUP, MAIN LOOP CONTROL.
!     ------------------------------------------------------------------

!*       1.1   INITIAL SETUP

! Total number of grid points - ndglg*ndlon in global / ndguxg*ndlon in LAM
! used for model computations
IF (LELAM) THEN
  IGPCOMP=MIN(NGPTOT,NGPTOT_CAP)
ELSE
  IGPCOMP=NGPTOT
ENDIF

! Trajectory step
ISTEP =MSTEPTRAJW(NSTEP)

!     ------------------------------------------------------------------
!*       2.    INITIAL GRIDPOINT COMPUTATIONS
!     ------------------------------------------------------------------

IF (.NOT. LFORCEWR) CALL GSTATS(8,0)

IF (CDCONF(3:3) == 'C' .OR. CDCONF(3:3) == 'D') THEN
  CALL ABOR1('SCAN2M: CDCONF(3:3)= C or D not supported')
ENDIF

!J--- Z fields used in minimisation sby forcing (below) and by COBSALL (later)----
 IF ( CDCONF(6:6) == 'V'.OR.CDCONF(6:6) == 'C'.OR.CDCONF(6:6) == 'F' .OR. &
  &   ((LTRAJHR.AND.LTRAJHR_SURF).AND.LTRAJSAVE.AND.LREADGPTRAJ) ) THEN
  IF(LIFSMIN) THEN
    ALLOCATE (ZGFL5(NPROMA,NFLEVG,YGFL%NDIM5,NGPBLKS))
    IF (ltrajgp) THEN
      CALL GSTATS(1051,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JKGLO,ICEND,IBL)
      DO JKGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
        IBL=(JKGLO-1)/NPROMA+1
        IF(.NOT.ASSOCIATED(PTRAJEC%MAIN(IBL)%GFL))&
           & CALL ABOR1('READING TRAJEC%MAIN: TRAJEC%MAIN%GFL NOT ALLOCATED')  
        ZGFL5(1:ICEND,:,1:YGFL%NDIM5,IBL)=PTRAJEC%MAIN(IBL)%GFL(1:ICEND,:,1:YGFL%NDIM5)
      ENDDO
!$OMP END PARALLEL DO
      CALL GSTATS(1051,1)
      IF (LPRTTRAJ)  WRITE(NULOUT,*)'GREPTRAJ GET_TRAJ_GRID GRID istep=',ISTEP
    ELSE
      CALL ABOR1('TRAJEC%MAIN:NOT YET DONE/GFL')
    ENDIF
  ENDIF
ENDIF

! Forcing surface fields with interpolated trajectory
IF (LIFSMIN.AND.(LTRAJHR.AND.LTRAJHR_SURF).AND.LTRAJSAVE &
  & .AND. (ISTEP > 0)) THEN

!$OMP PARALLEL DO SCHEDULE(STATIC,1) PRIVATE(JKGLO,IEND,IBL,IST,ZTEMP)
  DO JKGLO=1,NGPTOT,NPROMA
    IST =1
    IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1
    ALLOCATE(ZTEMP(NPROMA,NGP5))
    ZTEMP(IST:IEND,:) = PTRAJEC%SRFC(IBL)%MIX_SRFC(IST:IEND,:)
    CALL GPOPER('SET0TOTRAJ',YRSURF,KBL=IBL,PFIELD=ZTEMP)
    DEALLOCATE(ZTEMP)
    IF (LPRTTRAJ.AND.PTRAJEC%SRFC(IBL)%LASTCHUNK) WRITE(NULOUT,*)'GREPTRAJ FORCE TRAJEC%SRFC in SCAN2M'
  ENDDO
!$OMP END PARALLEL DO

ENDIF


! Forcing upper air fields with interpolated trajectory in the case LREADGPTRAJ=T.
IF (LIFSMIN.AND.(LTRAJHR.AND.LTRAJHR_ALTI).AND.LTRAJSAVE.AND.LREADGPTRAJ) THEN

  DO JGFL=1,YGFL%NDIM5
    IF (YCOMP(JGFL)%LTRAJIO) THEN
      PGFL(:,:,YCOMP(JGFL)%MP,:)=ZGFL5(:,:,YCOMP(JGFL)%MP,:)
    ENDIF
  ENDDO

  WRITE(NULOUT,*) 'NORMS IN SCAN2M AFTER HR TRAJECTORY FORCING'
  CALL SPNORM(YDSPEC)
  CALL GPNORM_GFL
ENDIF

!*       2.1  FORCE

IF (LFORCEWR) THEN
  DO JKGLO=1,NGPTOT,NPROMA
    ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1
    DO JLEV=1,NFLEVG
      DO JL=1,ICEND
        GPFORCEU(JL,JLEV,IBL,0)=PGMV(JL,JLEV,YT0%MU,IBL)
        GPFORCEV(JL,JLEV,IBL,0)=PGMV(JL,JLEV,YT0%MV,IBL)
        GPFORCET(JL,JLEV,IBL,0)=PGMV(JL,JLEV,YT0%MT,IBL)
        GPFORCEQ(JL,JLEV,IBL,0)=PGFL(JL,JLEV,YQ%MP,IBL)
      ENDDO
    ENDDO
    DO JL=1,ICEND
      GPFORCESP(JL,IBL,0)    =PGMVS(JL,YT0%MSP,IBL)
    ENDDO
  ENDDO
  IF (LHOOK) CALL DR_HOOK('SCAN2M',1,ZHOOK_HANDLE)
  RETURN
ENDIF

!*       2.2 CONVERSION OF TTx ARRAY FROM 'TV' TO T

IF (LSPRT) THEN
  CALL GSTATS(1033,0)
  IF (CDCONF(3:3)=='A'.OR.CDCONF(3:3)=='B'.OR.CDCONF(3:3)=='1') THEN
!$OMP PARALLEL DO SCHEDULE(STATIC,1) PRIVATE(JKGLO,ICEND,IBL)
    DO JKGLO=1,NGPTOT,NPROMA
      ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
      IBL=(JKGLO-1)/NPROMA+1
      CALL CTVTOT(1,ICEND,PGMV(1,1,YT0%MT,IBL),PGFL(1,1,1,IBL))
    ENDDO
!$OMP END PARALLEL DO
  ENDIF
  CALL GSTATS(1033,1)
ENDIF

!*       2.4 Save nonlinear fields for inner/outer loop tests
IF (LTESTINC .and. NCONF==1 .and. NSTOP>1 .and. CDCONF(5:5)=='0') THEN
  CALL SAVE_TEST4DINC(NSTEP)
ENDIF


!     ------------------------------------------------------------------
!*       3.    TRAJECTORY HANDLING
!     ------------------------------------------------------------------

! Store surface and grid-point trajectory
! ---------------------------------------

IF (LTRAJSAVE.AND.LTRAJCST) THEN
  ! This is a dirty fix.
  ! The trajectory should not contain any constants.
  IF (ISTEP==1) THEN
!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(JKGLO,IBL,IST,IEND,ZTEMP)
    DO JKGLO=1,NGPTOT,NPROMA
      IBL=(JKGLO-1)/NPROMA+1
      IST=1
      IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
      ! Temporary quantity ZTEMP required as the KIND of TRAJ_CST generaly differs
      !    from the one anticipated by GPOPER.
      ALLOCATE( ZTEMP(NPROMA,NTRAJ_CST))
      CALL GPOPER('TRAJSTORECST',YRSURF,KBL=IBL,PFIELD=ZTEMP)
      PTRAJEC%CST(IBL)%MIX_CST(IST:IEND,:)=ZTEMP(IST:IEND,:)
      DEALLOCATE(ZTEMP)
      IF (LPRTTRAJ.AND.PTRAJEC%CST(IBL)%LASTCHUNK) WRITE(NULOUT,*)'GREPTRAJ TRAJEC%CST: constants saved in SCAN2M '
    ENDDO
!$OMP END PARALLEL DO
  ENDIF
ENDIF


IF (NCURRENT_ITER == 0) THEN

  ! Saving main trajectory

  LLTRAJHR=LTRAJHR.AND.LTRAJHR_ALTI

  IF (LTRAJSAVE.AND. &
     & ((LLTRAJHR.AND.LIFSTRAJ).OR.(.NOT.LLTRAJHR.AND.LIFSMIN))) THEN

    ! Write out main upper air trajectory at inner-loop resolution 
    ! in either spectral space (VOR,DIV,T,Q,(O3)) or in grid point 
    ! space (Q,(O3)). Controlled by LREADGPTRAJ
    CALL STORE_MAIN_TRAJ(YDSPEC%SP3D,YDSPEC%SP,YDSPEC%SP1D, &
                       & PGMV,PGMVS,PGFL,NSTEP,LREADGPTRAJ,PTRAJEC)

  ENDIF

  ! Saving surface trajectory

  LLTRAJHR=LTRAJHR.AND.LTRAJHR_SURF

  IF (LTRAJSAVE.AND. &
     & ((LLTRAJHR.AND.LIFSTRAJ).OR.(.NOT.LLTRAJHR.AND.LIFSMIN))) THEN

    ! Write out surface fields. This is always done in grid point space.
    IF (ISTEP > 0) THEN
    
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JKGLO,IBL,IST,IEND,ZTEMP)
      DO JKGLO=1,NGPTOT,NPROMA
        IBL=(JKGLO-1)/NPROMA+1
        IST =1
        IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
        ALLOCATE(ZTEMP(NPROMA,NGP5))
        CALL GPOPER('TRAJSTORE',YRSURF,KBL=IBL,PFIELD=ZTEMP)
        PTRAJEC%SRFC(IBL)%MIX_SRFC(IST:IEND,:)= ZTEMP(IST:IEND,:)
        DEALLOCATE(ZTEMP)
      ENDDO
!$OMP END PARALLEL DO

      IF (LIFSTRAJ) THEN
        IF (ISTEP == 1) THEN
          llfirst = .TRUE.
        ELSE
          llfirst = .FALSE.
        ENDIF
        llast=.TRUE.
        DO JSTEP=NSTEP+1,NSTOP
          IF(MSTEPTRAJW(JSTEP) > 0) llast=.false.
        ENDDO

        IF(MIOTRAJSURF(ISTEP)== -1) THEN
          DO JSTEP=1,ISTEP-1
            IF(MIOTRAJSURF(JSTEP) /= JSTEP)THEN
              WRITE(NULERR,*)'HOLE IN SURF TRAJ',jstep,ISTEP,MIOTRAJSURF(jstep)
              CALL ABOR1('STORE_TRAJ_SURF:HOLE')
            ENDIF
          ENDDO

          CLFILE(1:20)=CFNTRAJHRSURF
          write(clfile( 7: 8),'(I2.2)') nuptra
          write(clfile(18:20),'(I3.3)') 0
          write(nulout,*)'GREPTRAJ Saving surface trajectory TRAJEC%SRFC in ',clfile

          ALLOCATE(ZTRAJ_BUF(NPROMA,NGP5,NGPBLKS))
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(IBL)
          DO IBL=1,NGPBLKS
            ZTRAJ_BUF(:,:,IBL)=PTRAJEC%SRFC(IBL)%MIX_SRFC(:,:)
          ENDDO
!$OMP END PARALLEL DO
      
          !  Better to be rewritten into grib_api compliant way...
          CALL WRITE_GRID_TRAJ(clfile,MTRAJ_GRIB,idummy,MTYPE_SURF_TRAJ, &
           & 0,NGP5,ZTRAJ_BUF,ZDUMMY,NINTERPTRAJ,llfirst,llast)
          MIOTRAJSURF(ISTEP)=ISTEP
          DEALLOCATE(ZTRAJ_BUF)
        ELSE
          WRITE(NULOUT,*)'GREPTRAJ Warning: Surf traj at step,',NSTEP,ISTEP,&
           & 'already written'  
        ENDIF
    
      ENDIF
      IF (LPRTTRAJ) WRITE(NULOUT,*)'GREPTRAJ STORE TRAJ_SFC istep=',ISTEP,' in SCAN2M'
    ENDIF
  ENDIF
ENDIF

!     ------------------------------------------------------------------
!*       5.    GRIDPOINT MODEL.
!     ------------------------------------------------------------------

LLCOBSALL=.FALSE.
LL_GP_DONE = .FALSE.
IF (CDCONF(6:6) == 'V'.OR.CDCONF(6:6) == 'C'.OR.CDCONF(6:6) == 'F') THEN
!J----------Checking-----
  LLL=((LOBSC1.AND..NOT.LSCRINI).AND.LOBS) .OR. &
       & (((NCONF==131).AND.LOBSREF).AND..NOT.(LOBSREF.AND.L131TL.AND.LOBSTL))
  IF(LLL.neqv.LOBSC1) THEN
    write(0,*) "JJJ SCAN2M: LLL,LOBSC1,LSCRINI,LOBS,NCONF,LOBSREF,L131TL,LOBSTL=", &
                          & LLL,LOBSC1,LSCRINI,LOBS,NCONF,LOBSREF,L131TL,LOBSTL
    ! for trajectory step    F     F     F      T    131     T      T      T      
    ! for minimisation step  T     T     F      T      1     F      F      F
    ! LLL comes from Cycle 37R3, but LOBSC1 should do 
  !  CALL ABOR1('SCAN2M: LLL ne LOBSC1')
  ENDIF
!J----------End Checking-
  IF(LOBSC1) LLCOBSALL=.TRUE.
ENDIF

IF (NCONF==701) LLCOBSALL=.TRUE.

IF (LLCOBSALL) THEN
  CALL COBSALL(NDIMGMV,GOM,YECVAR,PGFL,PGMV,PGMVS,&
    & PSP_SB,PSP_SG,PSP_RR,PSP_CL,PSP_X2,PSP_CI,&
    & PSD_VF,PSD_VV,PSD_VD,PSD_WS,PSD_VX,LL_GP_DONE,LDAFTER_GP_MODEL=.FALSE.)  
ENDIF

!     ------------------------------------------------------------------
!*       5.    GRIDPOINT MODEL.
!     ------------------------------------------------------------------

IF (CDCONF(4:4) /= '0') THEN
  IF (NOPT_MEMORY == 0) THEN
    CALL GP_MODEL_HEAP(CDCONF,LD_DFISTEP,PTRAJEC)
  ELSE
    CALL GP_MODEL_STACK(CDCONF,LD_DFISTEP,PTRAJEC)
  ENDIF
  LL_GP_DONE = .TRUE.
ENDIF

IF (LLCOBSALL) THEN 
  CALL COBSALL(NDIMGMV,GOM,YECVAR,PGFL,PGMV,PGMVS,&
    & PSP_SB,PSP_SG,PSP_RR,PSP_CL,PSP_X2,PSP_CI,&
    & PSD_VF,PSD_VV,PSD_VD,PSD_WS,PSD_VX,LL_GP_DONE,LDAFTER_GP_MODEL=.TRUE.)  
ENDIF

 IF ( CDCONF(6:6) == 'V'.OR.CDCONF(6:6) == 'C'.OR.CDCONF(6:6) == 'F' .OR. &
  &   ((LTRAJHR.AND.LTRAJHR_SURF).AND.LTRAJSAVE.AND.LREADGPTRAJ) ) THEN
  IF(LIFSMIN) THEN
    DEALLOCATE(ZGFL5)
  ENDIF
ENDIF

!     ------------------------------------------------------------------
!*       7.    GRID POINT CALCULATIONS FOR ANALYSIS.
!     ------------------------------------------------------------------

!*       7.1  GRID PONT CALCULATIONS FOR JG

IF (CDCONF(6:6) == 'H') THEN
!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(JKGLO,ICEND,IBL,IOFF)
  DO JKGLO=1,NGPTOT,NPROMA
    ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1

    IOFF=JKGLO
    CALL SUJBVCOORD (ICEND,JKGLO,&
     & PGMV(1,1,YT0%MT,IBL),PGFL(1,1,YQ%MP,IBL),PGMVS(1,YT0%MSP,IBL))  
  ENDDO
!$OMP END PARALLEL DO
ENDIF

!*       7.2  GRID POINT CALCULATIONS FOR CANARI

IF (CDCONF(6:6) == '1') THEN
  ITASK=1

!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(JKGLO,IST,IEND,IBL,INDEX,IOFF,JROF,INBPT)&
!$OMP&PRIVATE(ZUT,ZVT,ZTT,ZQT,ZLT,ZIT,ZRT,ZST,ZGT,ZPS,ZSP_SB,ZSP_SG,ZSP_RR,ZSP_CI,ZSP_X2)&
!$OMP&PRIVATE(ZSD_VF,ZSD_VV,ZSD_VX,ZRCORI,ZGM,ZGELAT,ZGELAM,ZMORO,ZMLSM,ZGNORDL,ZGNORDM)&
!$OMP&PRIVATE(ZGEMU,ZCAGUE,ZESIG,ZSGPHI,ZSGHUM)

  DO JKGLO=1,NGPTOT,NPROMA
    IBL=(JKGLO-1)/NPROMA+1
    IST=1
    IEND=MIN(NPROMA,NGPTOT-JKGLO+1)

    ALLOCATE(ZUT(NPROMA,NFLEVG))
    ALLOCATE(ZVT(NPROMA,NFLEVG))
    ALLOCATE(ZTT(NPROMA,NFLEVG))
    ALLOCATE(ZQT(NPROMA,NFLEVG))
    ALLOCATE(ZLT(NPROMA,NFLEVG))
    ALLOCATE(ZIT(NPROMA,NFLEVG))
    ALLOCATE(ZRT(NPROMA,NFLEVG))
    ALLOCATE(ZST(NPROMA,NFLEVG))
    ALLOCATE(ZGT(NPROMA,NFLEVG))
    ALLOCATE(ZPS(NPROMA))
    ALLOCATE(ZSP_SB(NPROMA,YSP_SBD%NLEVS,YSP_SBD%NDIM))
    ALLOCATE(ZSP_SG(NPROMA,YSP_SGD%NDIM))
    ALLOCATE(ZSP_RR(NPROMA,YSP_RRD%NDIM))
    ALLOCATE(ZSP_CI(NPROMA,YSP_CID%NDIM))
    ALLOCATE(ZSP_X2(NPROMA,YSP_X2D%NDIM))
    ALLOCATE(ZSD_VF(NPROMA,YSD_VFD%NDIM))
    ALLOCATE(ZSD_VV(NPROMA,YSD_VVD%NDIM))
    ALLOCATE(ZSD_VX(NPROMA,YSD_VXD%NDIM))
    ALLOCATE(ZRCORI(NPROMA))
    ALLOCATE(ZGM(NPROMA))
    ALLOCATE(ZGELAT(NPROMA))
    ALLOCATE(ZGELAM(NPROMA))
    ALLOCATE(ZMORO(NPROMA))
    ALLOCATE(ZMLSM(NPROMA))
    ALLOCATE(ZGNORDL(NPROMA))
    ALLOCATE(ZGNORDM(NPROMA))
    ALLOCATE(ZGEMU(NPROMA))
    ALLOCATE(ZCAGUE(2,NPROMA))
    ALLOCATE(ZESIG(2*NFLEVG+5,NPROMA))
    ALLOCATE(ZSGPHI(NFLEVG,NPROMA))
    ALLOCATE(ZSGHUM(NFLEVG,NPROMA))

! packing analysis points according to the required domain mask
    INDEX=0
    IOFF=JKGLO-1
    DO JROF = 1 , IEND
      IOFF=IOFF+1
      IF (PSP_CI(JROF,YSP_CI%YCI(3)%MP0,IBL) > 0.5_JPRB) THEN
        INDEX=INDEX+1
        ZUT(INDEX,1:NFLEVG)=PGMV(JROF,:,YT0%MU,IBL)
        ZVT(INDEX,1:NFLEVG)=PGMV(JROF,:,YT0%MV,IBL)
        ZTT(INDEX,1:NFLEVG)=PGMV(JROF,:,YT0%MT,IBL)
        ZQT(INDEX,1:NFLEVG)=PGFL(JROF,1:NFLEVG,YQ%MP,IBL)
        IF (YL%LACTIVE) THEN
            ZLT(INDEX,1:NFLEVG)=PGFL(JROF,1:NFLEVG,YL%MP,IBL)
        ELSE
            ZLT(INDEX,1:NFLEVG)=0.0_JPRB
        ENDIF        
        IF (YI%LACTIVE) THEN
           ZIT(INDEX,1:NFLEVG)=PGFL(JROF,1:NFLEVG,YI%MP,IBL)
        ELSE
           ZIT(INDEX,1:NFLEVG)=0.0_JPRB
        ENDIF      
        IF (YR%LACTIVE) THEN
           ZRT(INDEX,1:NFLEVG)=PGFL(JROF,1:NFLEVG,YR%MP,IBL)
        ELSE
           ZRT(INDEX,1:NFLEVG)=0.0_JPRB
        ENDIF
        IF (YS%LACTIVE) THEN
           ZST(INDEX,1:NFLEVG)=PGFL(JROF,1:NFLEVG,YS%MP,IBL)
        ELSE
           ZST(INDEX,1:NFLEVG)=0.0_JPRB
        ENDIF
        IF (YG%LACTIVE) THEN
           ZGT(INDEX,1:NFLEVG)=PGFL(JROF,1:NFLEVG,YG%MP,IBL)
        ELSE
           ZGT(INDEX,1:NFLEVG)=0.0_JPRB
        ENDIF
        ZPS(INDEX)=PGMVS(JROF,YT0%MSP,IBL)
        ZSP_SB(INDEX,:,:) = PSP_SB(JROF,:,:,IBL)
        ZSP_SG(INDEX,:) = PSP_SG(JROF,:,IBL)
        ZSP_RR(INDEX,:) = PSP_RR(JROF,:,IBL)
        ZSP_CI(INDEX,:) = PSP_CI(JROF,:,IBL)
        ZSP_X2(INDEX,:) = PSP_X2(JROF,:,IBL)
        ZSD_VF(INDEX,:) = PSD_VF(JROF,:,IBL)
        ZSD_VV(INDEX,:) = PSD_VV(JROF,:,IBL)
        ZSD_VX(INDEX,:) = PSD_VX(JROF,:,IBL)
        ZGM(INDEX)=YRGSGEOM(IBL)%GM(JROF)
        ZGELAT(INDEX)=YRGSGEOM(IBL)%GELAT(JROF)
        ZGELAM(INDEX)=YRGSGEOM(IBL)%GELAM(JROF)
        ZMORO(INDEX)= PSD_VX(JROF,YSD_VX%YORO%MP,IBL)/RG
        ZMLSM(INDEX)= PSD_VF(JROF,YSD_VF%YLSM%MP,IBL)
        ZGNORDL(INDEX)=YRGSGEOM_NB%GNORDL(IOFF)
        ZGNORDM(INDEX)=YRGSGEOM_NB%GNORDM(IOFF)
        ZGEMU(INDEX)=YRGSGEOM(IBL)%GEMU(JROF)
        ZRCORI(INDEX)=YRGSGEOM(IBL)%RCORI(JROF)
        ZCAGUE(:,INDEX)=QCAGUE(:,IOFF)
        ZESIG(:,INDEX)=ESIG(:,IOFF)
        ZSGPHI(:,INDEX)=RSGPHI(:,IOFF)
        ZSGHUM(:,INDEX)=RSGHUM(:,IOFF)
      ENDIF
    ENDDO
    INBPT=INDEX
    IF (INBPT > 0) THEN
! analysis
      CALL CAPOTX(ITASK,INBPT,ZUT,ZVT,ZTT,ZQT,ZLT,ZIT,ZRT,ZST,ZGT,ZPS,&
       & ZSP_SB,ZSP_SG,ZSP_RR,ZSP_CI,ZSP_X2,ZSD_VF,ZSD_VV,ZSD_VX,&
       & ZGM,ZGELAT,ZGELAM,ZMORO,ZMLSM,ZGNORDL,ZGNORDM,ZRCORI,&
       & ZGEMU,ZCAGUE,ZESIG,ZSGPHI,ZSGHUM)  
! results saving
      IOFF=JKGLO-1
      INDEX=0
      DO JROF = 1 , IEND
        IOFF=IOFF+1
        IF (PSP_CI(JROF,YSP_CI%YCI(3)%MP0,IBL) > 0.5_JPRB) THEN
          INDEX=INDEX+1
          PGMV(JROF,:,YT0%MU,IBL)=ZUT(INDEX,1:NFLEVG)
          PGMV(JROF,:,YT0%MV,IBL)=ZVT(INDEX,1:NFLEVG)
          PGMV(JROF,:,YT0%MT,IBL)=ZTT(INDEX,1:NFLEVG)
          PGFL(JROF,1:NFLEVG,YQ%MP,IBL)=ZQT(INDEX,1:NFLEVG)
          IF (YL%LACTIVE) PGFL(JROF,1:NFLEVG,YL%MP,IBL)=ZLT(INDEX,1:NFLEVG)
          IF (YI%LACTIVE) PGFL(JROF,1:NFLEVG,YI%MP,IBL)=ZIT(INDEX,1:NFLEVG)
          PGMVS(JROF,YT0%MSP,IBL)=ZPS(INDEX)
          PSP_SB(JROF,:,:,IBL)=ZSP_SB(INDEX,:,:)
          PSP_SG(JROF,:,IBL)=ZSP_SG(INDEX,:)
          PSP_RR(JROF,:,IBL)=ZSP_RR(INDEX,:)
          PSP_CI(JROF,:,IBL)=ZSP_CI(INDEX,:)
          PSP_X2(JROF,:,IBL)=ZSP_X2(INDEX,:)
          PSD_VF(JROF,:,IBL)=ZSD_VF(INDEX,:)
          PSD_VV(JROF,:,IBL)=ZSD_VV(INDEX,:)
          PSD_VX(JROF,:,IBL)=ZSD_VX(INDEX,:)
          RSGPHI(:,IOFF)=ZSGPHI(:,INDEX)
          RSGHUM(:,IOFF)=ZSGHUM(:,INDEX)
        ENDIF
      ENDDO
    ENDIF

    DEALLOCATE(ZUT,ZVT,ZTT,ZQT,ZLT,ZIT,ZRT,ZST,ZGT,ZPS,ZSP_SB,ZSP_SG,ZSP_RR, &
     &  ZSP_CI,ZSP_X2,ZSD_VF,ZSD_VV,ZSD_VX,ZRCORI,ZGM,ZGELAT,ZGELAM,ZGNORDL, &
     &  ZGNORDM,ZGEMU,ZCAGUE,ZESIG,ZSGPHI,ZSGHUM,ZMORO,ZMLSM)

  ENDDO
!$OMP END PARALLEL DO

  IF (ALLOCATED(YRGMV%GMVT1)) THEN
    WRITE(NULOUT,*)'SCAN2M: SIZE(GMVT1)= ',SIZE(YRGMV%GMVT1), ' SIZE(PGMV)= ',SIZE(PGMV)
    WRITE(NULOUT,*)'SCAN2M: SHAPE(GMVT1)=',SHAPE(YRGMV%GMVT1),' SHAPE(PGMV)=',SHAPE(PGMV)
  ELSE
    WRITE(NULOUT,*)'SCAN2M: GMVT1 IS NOT ALLOCATED !!!'
  ENDIF

!$OMP WORKSHARE
  YRGFL%GFLT1(:,:,:,:)=PGFL(:,:,:,:)

  ! Copy the correct part of PGMV to GMVT1 according to the rules of the Standard,
  ! that demand that the shape of the RHS is equal to the shape of the LHS.

  YRGMV%GMVT1(:,:,:,:)=PGMV(:SIZE(YRGMV%GMVT1,1)+LBOUND(PGMV,1)-1,&
   &                        :SIZE(YRGMV%GMVT1,2)+LBOUND(PGMV,2)-1,&
   &                        :SIZE(YRGMV%GMVT1,3)+LBOUND(PGMV,3)-1,&
   &                        :SIZE(YRGMV%GMVT1,4)+LBOUND(PGMV,4)-1)

  YRGMV%GMVT1S(:,:,:)=PGMVS(:,:,:)
!$OMP END WORKSHARE

ENDIF

CALL GSTATS(8,1)

!     ------------------------------------------------------------------
!*       8.    "TIME-STEPPING" FOR GRID-POINT GFL FIELDS
!     ------------------------------------------------------------------

IF (LD_TST_GPGFL) THEN
  CALL GSTATS(1032,0)
!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(JKGLO,ICEND,IBL,JGFL,JLEV,JL)
  DO JKGLO=1,IGPCOMP,NPROMA
    IBL=(JKGLO-1)/NPROMA+1
    ICEND=MIN(NPROMA,IGPCOMP-JKGLO+1)
    DO JGFL=1,YGFL%NUMFLDS
      IF(YCOMP(JGFL)%LGP.AND.YCOMP(JGFL)%LT1) THEN
        IF (YCOMP(JGFL)%NCOUPLING==0) THEN
          PGFL(1:ICEND,1:NFLEVG,YCOMP(JGFL)%MP,IBL) = &
           & YRGFL%GFLT1(1:ICEND,1:NFLEVG,YCOMP(JGFL)%MP1,IBL)
        ENDIF
      ENDIF
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
  CALL GSTATS(1032,1)
ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SCAN2M',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE SCAN2M
