#ifdef RS6K
@PROCESS NOCHECK
#endif
SUBROUTINE SCAN2M(CDCONF, &
 & PGMV, PGMVS, PGFL, &
 & PSP_SB, PSP_SG, PSP_RR, PSP_CL, PSP_X2, PSP_CI, PSD_WS, PSD_VD, PSD_VX,&
 & PSD_VF, PSD_VV)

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
!-----------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN    ,ONLY : NULOUT 
USE YOMDIM   , ONLY : NFLEVG   ,NPROMA   ,NGPBLKS
USE YOMCT0   , ONLY : NCONF    ,NSTOP    ,LIFSMIN  ,LSPRT    ,&
 & LELAM  ,LPC_FULL, LIFSTRAJ  ,LOBSREF, LOBSC1, LOBS
USE YOMCT3   , ONLY : NSTEP
USE YOMGEM   , ONLY : NGPTOT   ,NGPTOT_CAP
USE YOMDYN   , ONLY : NCURRENT_ITER
USE YOMGC    , ONLY : YRGSGEOM ,YRGSGEOM_NB
USE QAGPSF   , ONLY : RSGPHI   ,RSGHUM
USE QALORI   , ONLY : QCAGUE
USE YOMSP    , ONLY : SPA3,   SPSP,   SPA1
USE TRAJECTORY_MOD, ONLY: LTRAJSAVE, LTRAJCST, LTRAJHR, LREADGPTRAJ, &
 & LTRAJHR_ALTI,LTRAJHR_SURF, &
 & GET_TRAJ_GRID, &
 & STORE_TRAJ_MAIN, STORE_TRAJ_SFC, STORE_TRAJ_CST,  FORCE_SFC_TRAJ
USE SURFACE_FIELDS_MIX, ONLY : YSP_CI, &
 & YSP_SBD, YSP_SGD, YSP_RRD, YSP_CLD, YSP_CID, YSP_X2D, YSD_WSD, YSD_VDD, YSD_VXD,&
 & YSD_VFD, YSD_VVD, YSD_VX, YSD_VF
USE YOMLCZ   , ONLY : LFORCEWR ,GPFORCEU ,GPFORCEV ,GPFORCET ,&
 & GPFORCEQ ,GPFORCESP  
USE TESTVAR_MIX, ONLY: LTESTINC
USE YOMGFL   , ONLY : GFLT1
USE YOM_YGFL , ONLY : YGFL     ,YGFLC    ,YQ, YL, YI, YS, YR, YG
USE YOMGMV5  , ONLY : YT5
USE YOMGMV   , ONLY : GMVT1, GMVT1S, YT0, NDIMGMV, NDIMGMVS
USE GOM_MOD  , ONLY : TYPE_GOM, GOM
USE YOMECTAB , ONLY : YECVAR
USE YOMVRTL  , ONLY : L131TL, LOBSTL 
USE YOMINI   , ONLY : LSCRINI
USE YOMJG    , ONLY : JB_STRUCT ! JB_DATA%ESIG
USE YOMCST   , ONLY : RG

!     ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=9),INTENT(IN) :: CDCONF
REAL(KIND=JPRB) ,INTENT(INOUT), TARGET :: PGMV(NPROMA,NFLEVG,NDIMGMV,NGPBLKS) 
REAL(KIND=JPRB) ,INTENT(INOUT), TARGET :: PGMVS(NPROMA,NDIMGMVS,NGPBLKS) 
REAL(KIND=JPRB) ,INTENT(INOUT), TARGET :: PGFL(NPROMA,NFLEVG,YGFL%NDIM,NGPBLKS) 
REAL(KIND=JPRB) ,INTENT(INOUT), TARGET :: PSP_SB(NPROMA,YSP_SBD%NLEVS,YSP_SBD%NDIM,NGPBLKS)
REAL(KIND=JPRB) ,INTENT(INOUT), TARGET :: PSP_SG(NPROMA,YSP_SGD%NDIM,NGPBLKS)
REAL(KIND=JPRB) ,INTENT(INOUT), TARGET :: PSP_RR(NPROMA,YSP_RRD%NDIM,NGPBLKS)
REAL(KIND=JPRB) ,INTENT(INOUT), TARGET :: PSP_CL(NPROMA,YSP_CLD%NDIM,NGPBLKS)
REAL(KIND=JPRB) ,INTENT(INOUT), TARGET :: PSP_CI(NPROMA,YSP_CID%NDIM,NGPBLKS)
REAL(KIND=JPRB) ,INTENT(INOUT), TARGET :: PSP_X2(NPROMA,YSP_X2D%NDIM,NGPBLKS)
REAL(KIND=JPRB) ,INTENT(IN)   , TARGET :: PSD_WS(NPROMA,YSD_WSD%NDIM,NGPBLKS)
REAL(KIND=JPRB) ,INTENT(IN)   , TARGET :: PSD_VD(NPROMA,YSD_VDD%NDIM,NGPBLKS)
REAL(KIND=JPRB) ,INTENT(INOUT), TARGET :: PSD_VX(NPROMA,YSD_VXD%NDIM,NGPBLKS)
REAL(KIND=JPRB) ,INTENT(INOUT), TARGET :: PSD_VF(NPROMA,YSD_VFD%NDIM,NGPBLKS)
REAL(KIND=JPRB) ,INTENT(INOUT), TARGET :: PSD_VV(NPROMA,YSD_VVD%NDIM,NGPBLKS)

REAL(KIND=JPRB), POINTER :: ZGMV5(:,:,:,:)
REAL(KIND=JPRB), POINTER :: ZGMV5S(:,:,:)
REAL(KIND=JPRB), POINTER :: ZGFL5(:,:,:,:)

!     ------------------------------------------------------------------

REAL(KIND=JPRB),ALLOCATABLE :: ZUT(:,:),ZVT(:,:),ZTT(:,:),ZQT(:,:),ZLT(:,:)
REAL(KIND=JPRB),ALLOCATABLE :: ZIT(:,:),ZRT(:,:),ZST(:,:),ZGT(:,:)
REAL(KIND=JPRB),ALLOCATABLE :: ZSP_SB(:,:,:),ZSP_SG(:,:),ZSP_RR(:,:),ZSP_CI(:,:),ZSP_X2(:,:)
REAL(KIND=JPRB),ALLOCATABLE :: ZSD_VF(:,:),ZSD_VV(:,:),ZSD_VX(:,:)
REAL(KIND=JPRB),DIMENSION(:),ALLOCATABLE :: ZPS,ZRCORI,ZGEMU,ZMORO,ZMLSM
REAL(KIND=JPRB),DIMENSION(:),ALLOCATABLE :: ZGM,ZGELAT,ZGELAM,ZGNORDL,ZGNORDM
REAL(KIND=JPRB),DIMENSION(:,:),ALLOCATABLE :: ZCAGUE,ZESIG,ZSGPHI,ZSGHUM

REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTEGER(KIND=JPIM) :: IBL, ICEND, IEND, INBPT, INDEX, &
 & IOFF, IPCT, IST, ITASK, JKGLO, JROF, JLEV, IBLK, JL, &
 & IGPCOMP, JGFL

LOGICAL :: LLJGNR, LLINC, LLMODEL
LOGICAL :: LLTRAJHR
LOGICAL :: LLCOBSALL, LLL, LL_GP_DONE

!     ------------------------------------------------------------------

INTERFACE
#include "user_clock.h"
END INTERFACE

#include "abor1.intfb.h"
#include "capotx.intfb.h"
#include "ctvtot.intfb.h"
#include "gpnorm_gfl.intfb.h"
#include "gp_model.intfb.h"
#include "save_test4dinc.intfb.h"
#include "spnorm.intfb.h"
#include "sujbvcoord.intfb.h"
#include "cobsall.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SCAN2M',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------
!*       1.    INITIAL SETUP, MAIN LOOP CONTROL.
!     ------------------------------------------------------------------

!*       1.1   INITIAL SETUP

! ky: references to CDCONF(6:6)='M','S','W','Y','Z' seem obsolete.
LLJGNR = CDCONF(6:6) == 'A' .OR. CDCONF(6:6) == 'B' .OR.&
 & CDCONF(6:6) == 'G' .OR. CDCONF(6:6) == 'H' .OR.&
 & CDCONF(6:6) == 'M' .OR. CDCONF(6:6) == 'N' .OR.CDCONF(6:6) == 'S' .OR.&
 & CDCONF(6:6) == 'W' .OR. CDCONF(6:6) == 'X' .OR.&
 & CDCONF(6:6) == 'Y' .OR. CDCONF(6:6) == 'Z'

! Try to guess when we are in an actual model time step
! and do it only once per time step...
LLMODEL =     (CDCONF(1:1)=='0' .OR. CDCONF(1:1)=='A' .OR. CDCONF(1:1)=='T') &
      & .AND. (CDCONF(2:2)=='A') &
      & .AND. (CDCONF(3:3)=='A') &
      & .AND. (CDCONF(4:4)=='0' .OR. CDCONF(4:4)=='A') &
      & .AND. (CDCONF(5:5)=='0' .OR. CDCONF(5:5)=='B') &
      & .AND. (CDCONF(6:6)=='0' .OR. CDCONF(6:6)=='V')

LLINC=.FALSE.

! Total number of grid points - ndglg*ndlon in global / ndguxg*ndlon in LAM
! used for model computations
IF (LELAM) THEN
  IGPCOMP=MIN(NGPTOT,NGPTOT_CAP)
ELSE
  IGPCOMP=NGPTOT
ENDIF

IPCT=1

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
    ALLOCATE (ZGMV5(NPROMA,NFLEVG,YT5%NDIM,NGPBLKS))
    ALLOCATE (ZGMV5S(NPROMA,YT5%NDIMS,NGPBLKS))
    ALLOCATE (ZGFL5(NPROMA,NFLEVG,YGFL%NDIM5,NGPBLKS))
    CALL GET_TRAJ_GRID(ZGMV5,ZGMV5S,ZGFL5,KSTEP=NSTEP)
  ENDIF
ENDIF

IF ((NCURRENT_ITER == 0).OR.(NCURRENT_ITER > 0 .AND. LPC_FULL)) THEN

  ! Forcing surface fields with interpolated trajectory

  IF (LIFSMIN.AND.(LTRAJHR.AND.LTRAJHR_SURF).AND.LTRAJSAVE) THEN

    ! k.y.: this block has been validated at least at ECMWF
    !       and has to be checked by GMAP/PROC people for
    !       MF applications validity.

    IST =1
    IBLK=0
    DO JKGLO=1,NGPTOT,NPROMA
      IBLK=IBLK+1
      IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
      CALL FORCE_SFC_TRAJ(NSTEP,IBLK,IST,IEND)
    ENDDO

  ENDIF

  ! Forcing upper air fields with interpolated trajectory
  !  in the case LREADGPTRAJ=T.

  IF (LIFSMIN.AND.(LTRAJHR.AND.LTRAJHR_ALTI).AND.LTRAJSAVE.AND.LREADGPTRAJ) THEN

    DO JGFL=1,YGFL%NDIM5
      IF (YGFLC(JGFL)%LTRAJIO) THEN
        PGFL(:,:,YGFLC(JGFL)%MP,:)=ZGFL5(:,:,YGFLC(JGFL)%MP,:)
      ENDIF
    ENDDO

    WRITE(NULOUT,*) 'NORMS IN SCAN2M AFTER HR TRAJECTORY FORCING'
    CALL SPNORM(0)
    CALL GPNORM_GFL
  ENDIF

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

IF ((NCURRENT_ITER == 0).OR.(NCURRENT_ITER > 0 .AND. LPC_FULL)) THEN
  IF (LTRAJSAVE.AND.LTRAJCST) THEN
!   This is a dirty fix.
!   The trajectory should not contain any constants.
    IST =1
    IBLK=0
    DO JKGLO=1,NGPTOT,NPROMA
      IBLK=IBLK+1
      IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
      CALL STORE_TRAJ_CST(NSTEP,IBLK,IST,IEND)
    ENDDO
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
    CALL STORE_TRAJ_MAIN(SPA3,SPSP,SPA1,PGMV,PGMVS,PGFL,NSTEP,LREADGPTRAJ)

  ENDIF

  ! Saving surface trajectory

  LLTRAJHR=LTRAJHR.AND.LTRAJHR_SURF

  IF (LTRAJSAVE.AND. &
     & ((LLTRAJHR.AND.LIFSTRAJ).OR.(.NOT.LLTRAJHR.AND.LIFSMIN))) THEN

    ! Write out surface fields. This is always done in grid point space.

    IST =1
    IBLK=0
    DO JKGLO=1,NGPTOT,NPROMA
      IBLK=IBLK+1
      IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
      CALL STORE_TRAJ_SFC(NSTEP,IBLK,IST,IEND)
    ENDDO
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
    CALL ABOR1('SCAN2M: LLL ne LOBSC1')
  ENDIF
!J----------End Checking-
  IF(LOBSC1) LLCOBSALL=.TRUE.
ENDIF

IF (LLCOBSALL) THEN
  CALL COBSALL(CDCONF,NDIMGMV,GOM,YECVAR,PGFL,PGMV,PGMVS,&
    & PSP_SB,PSP_SG,PSP_RR,PSP_CL,PSP_X2,PSP_CI,&
    & PSD_VF,PSD_VV,PSD_VD,PSD_WS,PSD_VX,LL_GP_DONE,LDAFTER_GP_MODEL=.FALSE.)  
ENDIF

!     ------------------------------------------------------------------
!*       5.    GRIDPOINT MODEL.
!     ------------------------------------------------------------------

IF (CDCONF(4:4) /= '0') THEN
  CALL GP_MODEL(CDCONF)
  LL_GP_DONE = .TRUE.
ENDIF

IF (LLCOBSALL) THEN 
  CALL COBSALL(CDCONF,NDIMGMV,GOM,YECVAR,PGFL,PGMV,PGMVS,&
    & PSP_SB,PSP_SG,PSP_RR,PSP_CL,PSP_X2,PSP_CI,&
    & PSD_VF,PSD_VV,PSD_VD,PSD_WS,PSD_VX,LL_GP_DONE,LDAFTER_GP_MODEL=.TRUE.)  
ENDIF

IF ( CDCONF(6:6) == 'V'.OR.CDCONF(6:6) == 'C'.OR.CDCONF(6:6) == 'F' .OR. &
 &   ((LTRAJHR.AND.LTRAJHR_SURF).AND.LTRAJSAVE.AND.LREADGPTRAJ) ) THEN
  IF(LIFSMIN) THEN
    DEALLOCATE(ZGFL5,ZGMV5,ZGMV5S)
  ENDIF
ENDIF

!     ------------------------------------------------------------------
!*       7.    GRID POINT CALCULATIONS FOR ANALYSIS.
!     ------------------------------------------------------------------

!*       7.1  GRID PONT CALCULATIONS FOR JG

IF (LLJGNR) THEN

  DO JKGLO=1,NGPTOT,NPROMA
    ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1

    IOFF=JKGLO
    IF (CDCONF(6:6) == 'H') THEN
      CALL SUJBVCOORD (ICEND,JKGLO,&
       & PGMV(1,1,YT0%MT,IBL),PGFL(1,1,YQ%MP,IBL),PGMVS(1,YT0%MSP,IBL))  
    ELSE
      CALL ABOR1 ('SCAN2M: INVALID VALUE FOR CDCONF(6:6)')
    ENDIF
  ENDDO
ENDIF

!*       7.2  GRID POINT CALCULATIONS FOR CANARI

IF (CDCONF(6:6) == '1') THEN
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
  ITASK=1
  DO JKGLO=1,NGPTOT,NPROMA
    IBL=(JKGLO-1)/NPROMA+1
    IST=1
    IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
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
        ZESIG(:,INDEX)=JB_STRUCT%JB_DATA%ESIG(:,IOFF)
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
  ENDDO

  IF (ASSOCIATED(GMVT1)) THEN
    WRITE(NULOUT,*)'SCAN2M: SIZE(GMVT1)= ',SIZE(GMVT1), ' SIZE(PGMV)= ',SIZE(PGMV)
    WRITE(NULOUT,*)'SCAN2M: SHAPE(GMVT1)=',SHAPE(GMVT1),' SHAPE(PGMV)=',SHAPE(PGMV)
  ELSE
    WRITE(NULOUT,*)'SCAN2M: GMVT1 IS NOT ALLOCATED !!!'
  ENDIF

  GFLT1(:,:,:,:)=PGFL(:,:,:,:)

  ! Copy the correct part of PGMV to GMVT1 according to the rules of the Standard,
  ! that demand that the shape of the RHS is equal to the shape of the LHS.

  GMVT1(:,:,:,:)=PGMV(:SIZE(GMVT1,1)+LBOUND(PGMV,1)-1,&
   &                  :SIZE(GMVT1,2)+LBOUND(PGMV,2)-1,&
   &                  :SIZE(GMVT1,3)+LBOUND(PGMV,3)-1,&
   &                  :SIZE(GMVT1,4)+LBOUND(PGMV,4)-1)

  GMVT1S(:,:,:)=PGMVS(:,:,:)

  IF (ALLOCATED(ZUT)) DEALLOCATE(ZUT)
  IF (ALLOCATED(ZVT)) DEALLOCATE(ZVT)
  IF (ALLOCATED(ZTT)) DEALLOCATE(ZTT)
  IF (ALLOCATED(ZQT)) DEALLOCATE(ZQT)
  IF (ALLOCATED(ZLT)) DEALLOCATE(ZLT)
  IF (ALLOCATED(ZIT)) DEALLOCATE(ZIT)
  IF (ALLOCATED(ZRT)) DEALLOCATE(ZRT)
  IF (ALLOCATED(ZST)) DEALLOCATE(ZST)
  IF (ALLOCATED(ZGT)) DEALLOCATE(ZGT)
  IF (ALLOCATED(ZPS)) DEALLOCATE(ZPS)
  IF (ALLOCATED(ZSP_SB)) DEALLOCATE(ZSP_SB)
  IF (ALLOCATED(ZSP_SG)) DEALLOCATE(ZSP_SG)
  IF (ALLOCATED(ZSP_RR)) DEALLOCATE(ZSP_RR)
  IF (ALLOCATED(ZSP_CI)) DEALLOCATE(ZSP_CI)
  IF (ALLOCATED(ZSP_X2)) DEALLOCATE(ZSP_X2)
  IF (ALLOCATED(ZSD_VF)) DEALLOCATE(ZSD_VF)
  IF (ALLOCATED(ZSD_VV)) DEALLOCATE(ZSD_VV)
  IF (ALLOCATED(ZSD_VX)) DEALLOCATE(ZSD_VX)
  IF (ALLOCATED(ZRCORI)) DEALLOCATE(ZRCORI)
  IF (ALLOCATED(ZGM)) DEALLOCATE(ZGM)
  IF (ALLOCATED(ZGELAT)) DEALLOCATE(ZGELAT)
  IF (ALLOCATED(ZGELAM)) DEALLOCATE(ZGELAM)
  IF (ALLOCATED(ZGNORDL)) DEALLOCATE(ZGNORDL)
  IF (ALLOCATED(ZGNORDM)) DEALLOCATE(ZGNORDM)
  IF (ALLOCATED(ZGEMU)) DEALLOCATE(ZGEMU)
  IF (ALLOCATED(ZCAGUE)) DEALLOCATE(ZCAGUE)
  IF (ALLOCATED(ZESIG)) DEALLOCATE(ZESIG)
  IF (ALLOCATED(ZSGPHI)) DEALLOCATE(ZSGPHI)
  IF (ALLOCATED(ZSGHUM)) DEALLOCATE(ZSGHUM)
  IF (ALLOCATED(ZMORO)) DEALLOCATE(ZMORO)
  IF (ALLOCATED(ZMLSM)) DEALLOCATE(ZMLSM)

ENDIF

CALL GSTATS(8,1)

!     ------------------------------------------------------------------
!*       8.    "TIME-STEPPING" FOR GRID-POINT GFL FIELDS
!     ------------------------------------------------------------------

IF (CDCONF(7:7) /= '0') THEN
  IF((NCURRENT_ITER == 0).OR.(NCURRENT_ITER > 0 .AND. LPC_FULL)) THEN
    ! ??? Must it be done for the corrector of LPC_FULL ???
    CALL GSTATS(1032,0)
!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(JKGLO,ICEND,IBL,JGFL,JLEV,JL)
    DO JKGLO=1,IGPCOMP,NPROMA
      IBL=(JKGLO-1)/NPROMA+1
      ICEND=MIN(NPROMA,IGPCOMP-JKGLO+1)
      DO JGFL=1,YGFL%NUMFLDS
        IF(YGFLC(JGFL)%LGP.AND.YGFLC(JGFL)%LT1) THEN
          IF (YGFLC(JGFL)%NCOUPLING==0) THEN
            PGFL(1:ICEND,1:NFLEVG,YGFLC(JGFL)%MP,IBL) = &
             & GFLT1(1:ICEND,1:NFLEVG,YGFLC(JGFL)%MP1,IBL)
          ENDIF
        ENDIF
      ENDDO
    ENDDO
!$OMP END PARALLEL DO
    CALL GSTATS(1032,1)
  ENDIF
ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SCAN2M',1,ZHOOK_HANDLE)
END SUBROUTINE SCAN2M
