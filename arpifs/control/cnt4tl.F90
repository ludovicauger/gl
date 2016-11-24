SUBROUTINE CNT4TL(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC,YDGOM,YDGOM5,YDODB)

!**** *CNT4TL*  - Controls tangent linear model at level 4

!     Purpose.
!     --------
!     Controls the temporal loop

!**   Interface.
!     ----------
!        *CALL* *CNT4TL

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Called by CNT3TL.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original : 87-10-15

! Modifications
! -------------
!   J.Vivoda (03-2002) PC schemes for NH dynamics (LPC_XXXX keys)
!   G. Desroziers : 02-09-16 also treat Aladin mean wind trajectory
!   01-Oct-2003 M. Hamrud   CY28 Cleaning
!   25-Feb-2004 C. Fischer  merge Aladin into Arpege/IFS cnt4tl
!   Dec-2003 K. Yessad   cleaning in horizontal diffusion.
!   10-Jun-2004 J. Masek    NH cleaning (LPC_NOTR)
!   01-Jul-2004 K. Yessad   Cleaning in PC scheme, and paragraph numbering
!      harmonisation with the direct code.
!   R. El Khatib : 05-02-21 specific frequency array to reset instant. fluxes
!   Y.Tremolet    18-Mar-2004 Model error changes
!   V.Guidard&C.Fischer: 01-Apr-2004 Introduction of Jk event
!   K. Yessad     08-Feb-2005 SI scheme for ARPEGE NH model
!   K. Yessad     21-Apr-2005 cleanings for SPNORM-printings.
!   B. Chapnik    02-May-2007 fgat : temporal loop considered only if tstep corresponds to tslot
!                                    and call to stepo only when needed
!   Y. Seity     11-Jan-2008 : add ISHISTS for surfex output files   
!   Y.Tremolet    27-Nov-2008 Jc-DFI for long windows
!   F. Vana   13-Jan-2009 : Removed special specHD setup when LSLHD
!   A. Alias      07-Aug-2009 Arguments added/modified to MONIO for surfex output files
!   K. Yessad (Aug 2009): remove LSITRIC option
!   K. Yessad (Jan 2011): new architecture for LBC modules and set-up.
!   K. Yessad (Feb 2012): various contributions.
!   F. Vana  28-Nov-2013 : Redesigned trajectory handling.
!   R. El Khatib 04-Aug-2014 Pruning of the conf. 927/928
!   K. Yessad (July 2014): Move some variables.
!     F. Vana  05-Mar-2015  Support for single precision
!   A. Geer    27 Jul 2015 More OOPS cleaning: VARBC encapsulated in an object
!   A. Geer    05 Mar 2016 SuperGOM object for OOPS; protect against adjoint model test
!   M. Janiskova 14-Mar-2016 Post-processing increments
!   O. Marsden Augst  2016 Removed use of SPA3
!   P. Lean    17 Aug 2016 ODB dbase object for OOPS
!   R. El Khatib 07-Mar-2016 Pruning of ISP
!      -----------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1 , ONLY : JPRD, JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIMO  , ONLY : NOBTOTG
USE YOMLUN   , ONLY : NULOUT
USE YOMVAR   , ONLY : NSIMU, NSIM4D, NFRREF, NFRANA, NFRGRA, NSIM4DL,&
 & LTWINC, LTWANA, LJCDFI, LTRREF, LMODERR, LFCOBSTEST
USE YOMCT0   , ONLY : LNHDYN, NCONF, NFRPOS, &
 & NFRHIS, NFRSFXHIS, NFRGDI, NFRSDI, NFRDHFG, NFRDHFZ, NFRDHFD,&
 & NFRDHP, NFRMASSCON, LFDBOP, LTWOTL, LOBS, LELAM, LECMWF
USE YOMRIP   , ONLY : YRRIP
USE YOMCT2   , ONLY : NSTAR2, NSTOP2
USE YOMCT3   , ONLY : NSTEP
USE YOMDYN   , ONLY : YRDYN
USE YEMDYN   , ONLY : YREDYN
USE YOMECTAB , ONLY : NTSLVSTST
USE YOMLDDH  , ONLY : YRLDDH
USE YOMCFU   , ONLY : YRCFU
USE YOMXFU   , ONLY : YRXFU
USE YOMRES   , ONLY : NFRRES
USE YOMVRTL  , ONLY : L131TL, LOBSTL, LIDMODEL
USE YOMMP0   , ONLY : NOUTTYPE, NPRINTLEV
USE YOMTIM   , ONLY : RSTART, RVSTART, RTIMEF
USE YOEPHLI  , ONLY : YREPHLI
USE YEMJK    , ONLY : LEJK
USE YOMDFI   , ONLY : NSTDFI
USE YOMSP5   , ONLY: SPA5
USE YOETLDIAG, ONLY: NSIM4DWR
USE YOMLCZ   , ONLY: L_SOS, L_EOFS, NSTEPS_PER_STATE, YSTATE_VECTOR_4D, LOCNORM
USE TRAJECTORY_MOD, ONLY: LTRAJGP, GET_TRAJ_SPEC
USE YOMTRAJ  , ONLY : TRAJEC
USE YOMMODERR, ONLY : NTYPE_MODERR, NDIM_MODERR, NPRTMODERR,&
 & SPMODERR, GPMODERR, N_COUPLED_WINDOWS
USE CONTROL_VECTORS
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=), SPECTRAL_NORM
USE ELBC0A_MOD,ONLY : LE0COTA, NFRLSG
USE VARBC_CLASS,ONLY: CLASS_VARBC
USE SUPERGOM_CLASS, ONLY : CLASS_SUPERGOM
USE TESTVAR_MIX,ONLY: LTESTADJM
USE DBASE_MOD, ONLY : DBASE

!      -----------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)      ,INTENT(INOUT) :: YDGEOMETRY  !! INOUT needed for call to IOPACK
TYPE(FIELDS)        ,INTENT(INOUT) :: YDFIELDS
TYPE(MTRAJ)         ,INTENT(INOUT) :: YDMTRAJ
TYPE(CLASS_VARBC)   ,INTENT(INOUT) :: YDVARBC
TYPE(CLASS_SUPERGOM),INTENT(INOUT) :: YDGOM, YDGOM5
CLASS(DBASE)        ,INTENT(INOUT) :: YDODB

CHARACTER (LEN = 10) ::  CLTIMEOD,CLDAT(3)
CHARACTER (LEN = 9) ::  CLCONF ! see CDCONF comments in STEPOTL

! - IPOSTS : ARRAY CONTAINING POST-PROCESSING TIME STEPS
INTEGER(KIND=JPIM) :: IPOSTS(0:YRRIP%NSTOP/NFRPOS)
! - IHISTS : ARRAY CONTAINING TRAJECTORY TIME STEPS
INTEGER(KIND=JPIM) :: IHISTS(0:YRRIP%NSTOP/NFRHIS)
! - ISFXHISTS : ARRAY CONTAINING TRAJECTORY TIME STEPS FOR SURFACE
INTEGER(KIND=JPIM) :: ISFXHISTS(0:YRRIP%NSTOP/NFRSFXHIS)
! - IRESTS : ARRAY CONTAINING RESTART    TIME STEPS
INTEGER(KIND=JPIM) :: IRESTS(0:YRRIP%NSTOP/NFRRES)
! - IGDITS : GRID POINT DIAGNOSTICS TIME STEPS
INTEGER(KIND=JPIM) :: IGDITS(0:YRRIP%NSTOP/NFRGDI)
! - ISDITS : SPECTRAL DIAGNOSTICS TIME STEPS
INTEGER(KIND=JPIM) :: ISDITS(0:YRRIP%NSTOP/NFRSDI)
! - ICFUTS : CONTROLS ACCUMULATED FLUX WRITE-UP
INTEGER(KIND=JPIM) :: ICFUTS(0:YRRIP%NSTOP/YRCFU%NFRCFU)
! - IDHFGTS : WRITE OUT TIME STEPS FOR GLOBAL MEANS DDH
INTEGER(KIND=JPIM) :: IDHFGTS(0:YRRIP%NSTOP/NFRDHFG)
! - IDHFZTS : WRITE OUT TIME STEPS FOR ZONAL MEANS DDH
INTEGER(KIND=JPIM) :: IDHFZTS(0:YRRIP%NSTOP/NFRDHFZ)
! - IDHFDTS : WRITE OUT TIME STEPS FOR LIMITED AREAS DDH
INTEGER(KIND=JPIM) :: IDHFDTS(0:YRRIP%NSTOP/NFRDHFD)
! - IDHPTS : PAS DE TEMPS DE SORTIES IMPRIMEES DES DDH
INTEGER(KIND=JPIM) :: IDHPTS(0:YRRIP%NSTOP/NFRDHP)
! - IXFUTS : CONTROLS INSTANTANEOUS FLUX WRITE-UP
INTEGER(KIND=JPIM) :: IXFUTS(0:YRRIP%NSTOP/YRXFU%NFRXFU)
! - IRAZTS : CONTROLS INSTANTANEOUS FLUX RESET
INTEGER(KIND=JPIM) :: IRAZTS(0:YRRIP%NSTOP/YRXFU%NFRRAZ)
! - IANATS : ARRAY CONTAINING ITERATIONS FOR WHICH THE ANALYSIS
!        MUST BE WRITTEN ON FILE, POST-PROCESSED TO MODEL LEVELS.
INTEGER(KIND=JPIM) :: IANATS(0:NSIM4DL/NFRANA)
! - IGRATS : ARRAY CONTAINING ITERATIONS FOR WRITE OUT OF GRADIENTS
INTEGER(KIND=JPIM) :: IGRATS(0:NSIM4DL/NFRGRA)
! - IREFTS : ARRAY CONTAINING ITERATIONS FOR WRITE OUT OF REFERENCE STATE
INTEGER(KIND=JPIM) :: IREFTS(0:YRRIP%NSTOP/NFRREF)
! - IMASSCONS: ARRAY CONTAINING mass conservation fixup time steps
INTEGER(KIND=JPIM) :: IMASSCONS(0:YRRIP%NSTOP/NFRMASSCON)
! - ILSGTS : ARRAY CONTAINING ITERATIONS FOR LBC GRADIENTS I/O
INTEGER(KIND=JPIM) :: ILSGTS(0:YRRIP%NSTOP/NFRLSG)

REAL(KIND=JPRB), ALLOCATABLE :: ZSPA3(:,:,:), ZSPSP(:)

INTEGER(KIND=JPIM) :: IACTIM,IDIGLST,IOUTTYPE, ISTOP, J, JS, JSTEP, I&
                  & , JJ, IACTIM2, IPERSUB, ISTEP, ISUB
INTEGER(KIND=JPIM) :: IHOUR, IMIN, IVALUES(9)
REAL(KIND=JPRB) :: ZSEC

LOGICAL :: LL3DVAR, LLFDBOP, LLPLPP, LLSLOT, LLEVS
LOGICAL :: LLSPNRM,LLGPNRM, LLSLOT2, LLFGATLAM

REAL(KIND=JPRD) :: ZT1, ZT2
REAL(KIND=JPRD) :: ZCT, ZVT, ZWT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!      -----------------------------------------------------------------

#include "user_clock.h"

#include "abor1.intfb.h"
#include "add5to3.intfb.h"
#include "cain.intfb.h"
#include "cainin.intfb.h"
#include "chkobtim.intfb.h"
#include "digfil.intfb.h"
#include "elsin0ta.intfb.h"
#include "evarjk.intfb.h"
#include "gpnorm_gfl.intfb.h"
#include "iopack.intfb.h"
#include "lcnortl.intfb.h"
#include "moevar.intfb.h"
#include "monio.intfb.h"
#include "monvar.intfb.h"
#include "obsv.intfb.h"
#include "obsvtl.intfb.h"
#include "ppclose.intfb.h"
#include "ppflush.intfb.h"
#include "spnorm.intfb.h"
#include "stepo.intfb.h"
#include "stepotl.intfb.h"
#include "sbs5to3.intfb.h"
#include "sueheg.intfb.h"
#include "suhdu.intfb.h"
#include "suheg.intfb.h"
#include "sunhsi.intfb.h"
#include "updtim.intfb.h"
#include "savmoderr.intfb.h"
#include "gridpoint_norm.intfb.h"
#include "add_moderr_tl.intfb.h"

!      -----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CNT4TL',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5,YDGMV5=>YDMTRAJ%YRGMV5, YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV, &
 & YDSURF=>YDFIELDS%YRSURF, YDDIM=>YDGEOMETRY%YRDIM, &
 & YDDIMV=>YDGEOMETRY%YRDIMV, YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)

ASSOCIATE(NFRCFU=>YRCFU%NFRCFU, &
 & LSIDG=>YRDYN%LSIDG, LSTRHD=>YRDYN%LSTRHD, NCURRENT_ITER=>YRDYN%NCURRENT_ITER, &
 & NSITER=>YRDYN%NSITER, &
 & LESIDG=>YREDYN%LESIDG, &
 & LTLEVOL=>YREPHLI%LTLEVOL, &
 & LHDOUFD=>YRLDDH%LHDOUFD, LHDOUFG=>YRLDDH%LHDOUFG, LHDOUFZ=>YRLDDH%LHDOUFZ, &
 & LHDOUP=>YRLDDH%LHDOUP, &
 & NPSP=>YDMP%NPSP, &
 & NSTOP=>YRRIP%NSTOP, TDT=>YRRIP%TDT, TSTEP=>YRRIP%TSTEP, &
 & NFRRAZ=>YRXFU%NFRRAZ, NFRXFU=>YRXFU%NFRXFU)

!      -----------------------------------------------------------------

!*       1.    Initialize.
!              -----------

CALL GSTATS(22,0)
WRITE(NULOUT,*)'START CNT4TL, NSIM4D=',NSIM4D

LL3DVAR=(NCONF == 131.AND.NSTOP == 0)

!!BC 3d-fgat-case
LLFGATLAM=(LELAM .AND. LIDMODEL)

!      -----------------------------------------------------------------

!*       2.    Prepare occurences of I/O events.
!              ---------------------------------

CALL MONIO(IPOSTS,IHISTS,ISFXHISTS,IGDITS,ISDITS,IDHFGTS,IDHFZTS,&
 & IDHFDTS,IDHPTS,ICFUTS,IXFUTS,IRESTS,IMASSCONS,IRAZTS)
CALL MONVAR(IREFTS,IANATS,IGRATS)

IF (LELAM) THEN
  CALL MOEVAR(ILSGTS)
ENDIF

!* events not implemented
DO JS=0,NSTOP/NFRDHFG
  IDHFGTS(JS)=0
ENDDO
DO JS=0,NSTOP/NFRDHFZ
  IDHFZTS(JS)=0
ENDDO
DO JS=0,NSTOP/NFRDHFD
  IDHFDTS(JS)=0
ENDDO
DO JS=0,NSTOP/NFRDHP
  IDHPTS(JS)=0
ENDDO
IF (NPRINTLEV >= 1) THEN
  WRITE(NULOUT,'('' POST-PROCESSING EVENTS, IPOSTS '')')
  WRITE(NULOUT,'(40I2)')IPOSTS
  WRITE(NULOUT,'('' HISTORY WRITE-UP, IHISTS '')')
  WRITE(NULOUT,'(40I2)')IHISTS
  WRITE(NULOUT,'('' SURFACE HISTORY WRITE-UP, ISFXHISTS '')')
  WRITE(NULOUT,'(40I2)')ISFXHISTS
  WRITE(NULOUT,'('' AN WRITE-OUT EVENTS, IANATS '')')
  WRITE(NULOUT,'(40I2)') (IANATS(J),J=0,NSIMU/NFRANA)
ENDIF
IACTIM=1
IACTIM2=1

IF (NSIM4D<=2.OR.NSIM4D==NSIM4DL.OR.LTLEVOL) THEN
  WRITE(NULOUT,*)'NORMS AT START CNT4TL'
  CALL SPNORM(YDGEOMETRY,YDFIELDS%YRSPEC)  !! was SPA3
  CALL GPNORM_GFL(YDGEOMETRY,YDFIELDS%YRGFL,LDPRINT_TL=.TRUE.)
  LLEVS=(NPRTMODERR>=2)
  DO JJ=1,NDIM_MODERR
    CALL SPECTRAL_NORM (SPMODERR(JJ),'CNT4TL MODERR')
    CALL GRIDPOINT_NORM(YDGEOMETRY,GPMODERR(JJ),'CNT4TL MODERR',LLEVS)
  ENDDO
ENDIF

!      -----------------------------------------------------------------

!*       3.    Tangent-linear integration.
!              ---------------------------

!*       3.1  Main temporal loop

IF(NSTOP2 == NSTOP)THEN
  ! For final time step (diagnostics, post-processing)
  ISTOP=NSTOP
ELSE
  ISTOP=NSTOP2-1
ENDIF

!     Temporal loop begins ...

TEMPORAL_LOOP: DO JSTEP=NSTAR2,ISTOP

  IF (LLFGATLAM .AND. (ALL(NTSLVSTST /= JSTEP)) .AND. (JSTEP /= ISTOP)) CYCLE

  CALL USER_CLOCK(PTOTAL_CP=ZT1)

  !      3.1.1  Time filtering constraint based on digital filter is being computed.

  IF (LJCDFI) THEN
    ! Step should be local to subwindow
    IF (N_COUPLED_WINDOWS>1) THEN
      ISUB=1
      ISTEP=0
      IF (JSTEP>0) THEN
        IPERSUB=NSTOP/N_COUPLED_WINDOWS
        ISTEP=MOD(JSTEP-1,IPERSUB)+1
        ISUB=(JSTEP-1)/IPERSUB+1
      ENDIF
    ELSE
      ISUB=1
      ISTEP=JSTEP
    ENDIF
    IDIGLST=2*NSTDFI
    IF (NSIM4D==0.AND.N_COUPLED_WINDOWS>0) THEN
      WRITE(NULOUT,*)'CNT4TL: Calling DIGFIL: jstep,isub,istep=',JSTEP,ISUB,ISTEP
    ENDIF
    CALL DIGFIL(YDGEOMETRY,YDFIELDS%YRGFL,ISTEP, IDIGLST, ISUB, &
         &     YDFIELDS%YRSPEC%SP3D, YDFIELDS%YRSPEC%SP2D, YDFIELDS%YRSPEC%SP1D, .TRUE.)  !! were SPA3
  ENDIF

  !*     3.2  Current value of the time step length

  IF(JSTEP == 0.OR.LTWOTL)THEN
    TDT=TSTEP
  ELSE
    TDT=2.0_JPRB*TSTEP
  ENDIF

  !*     3.3  Reset of time dependant constants (clock,astronomy...)

  CALL UPDTIM(YDGEOMETRY,YDFIELDS%YRSURF,JSTEP,TDT,TSTEP,.FALSE.)

  !*     3.4  Reset semi-implicit solver in the multilevel model, and the
  !           additional horizontal diffusion operator.

  IF (.NOT.LELAM) THEN

    ! * SI scheme:
    IF (LNHDYN) THEN
      CALL SUNHSI(YDGEOMETRY,NULOUT,.FALSE.)
    ELSE
      IF (LSIDG) THEN
        CALL SUHEG(YDGEOMETRY)
      ENDIF
    ENDIF

    ! * HD scheme:
    IF (LSTRHD) THEN
      ! * This call to SUHDU actually does something in a leap-frog scheme if
      !   TDT=2*TSTEP for the current jstep, and TDT=TSTEP for the previous one.
      CALL SUHDU(YDGEOMETRY)
    ENDIF

  ELSE

    ! * SI scheme:
    IF (NSTOP > 0) THEN
      IF (LNHDYN) THEN
        CALL SUNHSI(YDGEOMETRY,NULOUT,.FALSE.)
      ELSE
        IF (LESIDG) CALL SUEHEG(YDGEOMETRY)
      ENDIF
    ENDIF

  ENDIF

  !*     3.6  Reset YOMCT3

  NSTEP=JSTEP

  !*     3.6.1  Nullify GT3

  IF (LELAM.AND.LE0COTA.AND.(NSTOP /= 0)) THEN
    CALL ELSIN0TA
  ENDIF

  !*     3.8  Reset time dependent variables

  LLSPNRM=ISDITS(JSTEP/MAX(1,NFRSDI)) == 1.AND.MOD(JSTEP,MAX(1,NFRSDI)) == 0
  LLGPNRM=IGDITS(JSTEP/MAX(1,NFRGDI)) == 1.AND.MOD(JSTEP,MAX(1,NFRGDI)) == 0

  !*     3.8.2  Some diagnostics

  IF (LFCOBSTEST.AND.(NSIM4D<=4.OR.NSIM4D==NSIM4DL)) THEN
    WRITE(NULOUT,*)'LFSOBS NORMS AT START CNT4TL'
    CALL SPNORM(YDGEOMETRY,YDFIELDS%YRSPEC)  !! was SPA3
    CALL GPNORM_GFL(YDGEOMETRY,YDFIELDS%YRGFL,LDPRINT_TL=.TRUE.)
  ENDIF
  IF(LLSPNRM) THEN
    WRITE(UNIT=NULOUT,FMT='('' NORMS AT NSTEP CNT4TL '',I4)')NSTEP
    CALL SPNORM(YDGEOMETRY,YDFIELDS%YRSPEC)  !! was SPA3
  ENDIF
  IF (LLGPNRM.OR.LTLEVOL) THEN
    CALL GPNORM_GFL(YDGEOMETRY,YDFIELDS%YRGFL,LDPRINT_TL=.TRUE.)
  ENDIF

  LLPLPP =IPOSTS(JSTEP/NFRPOS) == 1.AND.MOD(JSTEP,NFRPOS) == 0

  IF(IDHFGTS(JSTEP/NFRDHFG) == 1.AND.MOD(JSTEP,NFRDHFG) == 0) THEN
    LHDOUFG=.TRUE.
  ELSE
    LHDOUFG=.FALSE.
  ENDIF
  IF(IDHFZTS(JSTEP/NFRDHFZ) == 1.AND.MOD(JSTEP,NFRDHFZ) == 0) THEN
    LHDOUFZ=.TRUE.
  ELSE
    LHDOUFZ=.FALSE.
  ENDIF
  IF(IDHFDTS(JSTEP/NFRDHFD) == 1.AND.MOD(JSTEP,NFRDHFD) == 0) THEN
    LHDOUFD=.TRUE.
  ELSE
    LHDOUFD=.FALSE.
  ENDIF

  IF(IDHPTS(JSTEP/NFRDHP) == 1.AND.MOD(JSTEP,NFRDHP) == 0) THEN
    LHDOUP=.TRUE.
  ELSE
    LHDOUP=.FALSE.
  ENDIF

  !*     3.8.6  Add the forcing that was saved during the adjoint integration

  IF (L_EOFS) THEN
    IF (MOD((JSTEP+1),NSTEPS_PER_STATE)==0 .AND. JSTEP+1 < NSTOP) THEN
      I = (JSTEP+1)/NSTEPS_PER_STATE
      ALLOCATE (ZSPA3(SIZE(YDFIELDS%YRSPEC%SP3D,1),SIZE(YDFIELDS%YRSPEC%SP3D,2),SIZE(YDFIELDS%YRSPEC%SP3D,3)))  !! were SPA3
      ZSPA3(:,:,:) = YDFIELDS%YRSPEC%SP3D(:,:,:)
      IF (NPSP==1) THEN
        ALLOCATE (ZSPSP(SIZE(YDFIELDS%YRSPEC%SP)))
        ZSPSP(:)   = YDFIELDS%YRSPEC%SP(:)
      ENDIF
      CALL CAIN(YDGEOMETRY,YDFIELDS,YSTATE_VECTOR_4D(I),YDVARBC)
      YDFIELDS%YRSPEC%SP3D(:,:,:) = YDFIELDS%YRSPEC%SP3D(:,:,:) + ZSPA3(:,:,:)
      DEALLOCATE (ZSPA3)
      IF (NPSP==1) THEN
        YDFIELDS%YRSPEC%SP(:)   = YDFIELDS%YRSPEC%SP(:)   + ZSPSP(:)
        DEALLOCATE (ZSPSP)
      ENDIF
    ENDIF
  ENDIF

  !*     3.8.7  Manage trajectory

  IF(.NOT.LTRAJGP) THEN
    IF (LTRREF) THEN
      CLCONF(1:1)='B'
    ELSE
      CALL GSTATS(15,0)
      CALL GET_TRAJ_SPEC(YDGEOMETRY,TRAJEC(JSTEP),YDFIELDS%YRGMV,YDMTRAJ%YRGMV5,SPA5,JSTEP)
      CALL GSTATS(15,1)
      CLCONF(1:1)='0'
    ENDIF
    IF(LL3DVAR) THEN
      CLCONF(2:2)='K'
    ELSE
      CLCONF(2:2)='E'
    ENDIF
    CLCONF(3:9)='0000000'
    LLSLOT=.FALSE.
    CALL CHKOBTIM(YDGEOMETRY,LLSLOT,IACTIM)
    IF(.NOT. LIDMODEL .OR. (LLSLOT .AND. LIDMODEL) ) THEN
    CALL STEPO(YDGEOMETRY,YDFIELDS,YDMTRAJ,CLCONF, YDVARBC)
    ENDIF
  ENDIF

  !*     3.9  Post-processing time step

  IF (NSIM4D == NSIM4DWR .AND. JSTEP == NSTAR2) THEN
    LLPLPP=.TRUE.
    WRITE(NULOUT,*) 'forcing postprocessing LLPLPP for NSIM4D=', LLPLPP, NSIM4D
  ENDIF

  IF (LLPLPP .AND. (LTLEVOL .OR. NSIM4D==NSIM4DL&
   & .OR. NSIM4D==NSIM4DWR &
   & .OR. (.NOT.LECMWF .AND. IANATS(NSIM4D/NFRANA) == 1&
   & .AND.MOD(NSIM4D,NFRANA) == 0) )) THEN
    CLCONF(1:9)='A00000000'
    LLFDBOP=LFDBOP
    LFDBOP=.FALSE.
    IOUTTYPE=NOUTTYPE
    NOUTTYPE=1
    IF(LECMWF)THEN
      LTWINC=.TRUE.
      CALL IOPACK(YDGEOMETRY,YDFIELDS,YDMTRAJ%YRGFL5,'A',YDFIELDS%YRSPEC,PTRAJEC=TRAJEC(NSTEP))  !! was SPA3
      LTWINC=.FALSE.
    ELSE
      LTWANA=.TRUE.
      CALL ADD5TO3(YDGEOMETRY,YDFIELDS,YDGMV5)
      CALL STEPOTL(YDGEOMETRY,YDFIELDS,YDMTRAJ,CLCONF)
      LTWANA=.FALSE.
    ENDIF
    IF (LMODERR.AND.NTYPE_MODERR/=1.AND.JSTEP==0) CALL SAVMODERR(YDGEOMETRY)
    IF (LTLEVOL) THEN
      CALL PPFLUSH
      CALL PPCLOSE
    ENDIF
    IF(.NOT.LECMWF) CALL SBS5TO3(YDGEOMETRY,YDFIELDS,YDMTRAJ%YRGMV5)
    LFDBOP=LLFDBOP
    NOUTTYPE=IOUTTYPE
    LTWINC=.FALSE.
  ELSE
    LLPLPP=.FALSE.
  ENDIF

  !*     3.9.5 Comparison to the global analysis
  ! Not managed in the 4DVAR framework
  IF (LELAM) THEN
   IF (LEJK.AND.(JSTEP==0)) CALL EVARJK(YDGEOMETRY)
  ENDIF

  !*       3.10  Ordinary time step (predictor if PC scheme).

  IF(L131TL.AND.JSTEP == 0) THEN
    CLCONF(1:1)='I'
  ELSE
    CLCONF(1:1)='0'
  ENDIF

  IF(JSTEP < NSTOP)THEN
    CLCONF(2:4)='AAA'
  ELSE
    CLCONF(2:4)='000'
  ENDIF

  CLCONF(5:6)='00'

  IF(L131TL) THEN
    LLSLOT2=.FALSE.
    CALL CHKOBTIM(YDGEOMETRY,LLSLOT2,IACTIM2)
    IF(LLSLOT2) THEN
      IF(LL3DVAR) THEN
        CLCONF(2:3)='GB'
      ELSE
        CLCONF(2:3)='AA'
      ENDIF
      CLCONF(6:6)='V'
    ENDIF
  ENDIF

  NCURRENT_ITER=0
  IF(JSTEP < NSTOP)THEN
    CLCONF(7:8)='AA'
    IF (NSITER == 0) THEN
      CLCONF(9:9)='A'
    ELSEIF (NSITER > 0) THEN
      ! NSITER>0 not coded in the TL code
      CALL ABOR1(' CNT4TL: NSITER>0 not coded in the TL code')
    ELSEIF(NSITER < 0) THEN
      CALL ABOR1('NEGATIVE NSITER NOT ALLOWED')
    ENDIF
  ELSE
    CLCONF(7:9)='000'
  ENDIF

  ! Identity model (I)
  IF (LIDMODEL) THEN
    IF (JSTEP/=0) CLCONF(2:3)='00'
    CLCONF(4:5)='00'
    CLCONF(7:9)='000'
  ENDIF

  IF(CLCONF(1:9)/='000000000') THEN
    CALL STEPOTL(YDGEOMETRY,YDFIELDS,YDMTRAJ,CLCONF,YDGOM5,YDGOM)
  ENDIF

  !*     3.11  Corrector step.

  IF(JSTEP < NSTOP .AND. NSITER > 0) THEN
    ! NSITER>0 not coded in the TL code
    CALL ABOR1(' CNT4TL: NSITER>0 not coded in the TL code')
  ENDIF

  !*     3.12  MODERR

  IF (LMODERR.AND.NTYPE_MODERR==2) CALL ADD_MODERR_TL(YDGEOMETRY,YDFIELDS,SPMODERR,GPMODERR,NSTEP)

  !*     3.13  Copy state for use as forcing during the adjoint

  IF (L_SOS) THEN
    IF (MOD((JSTEP+1),NSTEPS_PER_STATE)==0 .AND. JSTEP+1 < NSTOP) THEN
      I = (JSTEP+1)/NSTEPS_PER_STATE
      IF(LOCNORM) THEN
        ALLOCATE (ZSPA3(SIZE(YDFIELDS%YRSPEC%SP3D,1),SIZE(YDFIELDS%YRSPEC%SP3D,2),SIZE(YDFIELDS%YRSPEC%SP3D,3)))  !! were SPA3
        ZSPA3(:,:,:) = YDFIELDS%YRSPEC%SP3D(:,:,:)
        IF (NPSP==1) THEN
          ALLOCATE (ZSPSP(SIZE(YDFIELDS%YRSPEC%SP)))
          ZSPSP(:)   = YDFIELDS%YRSPEC%SP(:)
        ENDIF
        CALL LCNORTL(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)
        CALL CAININ(YDGEOMETRY,YDFIELDS,YSTATE_VECTOR_4D(I),YDVARBC)
        YDFIELDS%YRSPEC%SP3D(:,:,:) = ZSPA3(:,:,:)
        DEALLOCATE (ZSPA3)
        IF (NPSP==1) THEN
          YDFIELDS%YRSPEC%SP(:)   = ZSPSP(:)
          DEALLOCATE (ZSPSP)
        ENDIF
      ELSE
        CALL CAININ(YDGEOMETRY,YDFIELDS,YSTATE_VECTOR_4D(I),YDVARBC)
      ENDIF
    ENDIF
  ENDIF

  !*     3.15  Signal SMS event for completion of post_processing

  CALL USER_CLOCK(PTOTAL_CP=ZT2)
  CALL DATE_AND_TIME(CLDAT(1),CLTIMEOD,CLDAT(3),IVALUES)
  ZSEC   = REAL(NSTEP,JPRB)*TSTEP +0.5_JPRB
  IHOUR  = INT( ZSEC/3600._JPRB )
  IMIN   = INT( (ZSEC-REAL(IHOUR,JPRB)*3600._JPRB)/60._JPRB )

ENDDO TEMPORAL_LOOP

!      -----------------------------------------------------------------

!*       4.    Miscellaneous.
!              --------------

! Computations in observation space

IF(LOBS .AND. NOBTOTG > 0 .AND. .NOT. LTESTADJM) THEN
  CALL USER_CLOCK(PELAPSED_TIME=ZWT,PVECTOR_CP=ZVT,PTOTAL_CP=ZCT)
  ZCT=ZCT-RSTART
  ZVT=ZVT-RVSTART
  ZWT=ZWT-RTIMEF
  RSTART=RSTART+ZCT
  RVSTART=RVSTART+ZVT
  RTIMEF=RTIMEF+ZWT
  WRITE(NULOUT,'('' NSTEP ='',I6,'' OBSVTL  '',A9)')&
   & NSTEP,CLCONF
  IF(NCONF == 131)THEN
    IF(LOBSTL)THEN
      CALL OBSVTL(YDVARBC,YDGOM,YDGOM5,YDODB)
    ENDIF
  ELSE
    CALL OBSV(YDVARBC,YDGOM5,YDODB,'DI')
  ENDIF
ENDIF

CALL GSTATS(22,1)
!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CNT4TL',1,ZHOOK_HANDLE)
END SUBROUTINE CNT4TL
