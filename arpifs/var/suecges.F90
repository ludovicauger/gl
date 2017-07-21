SUBROUTINE SUECGES(YDGEOMETRY,YDFIELDS,YDMTRAJ,YD_BG,YDVARBC,YD_JB_STRUCT)

!**** *SUECGES*  - Initializes the processing for the first guess constaint.
!****            - ECMWF version.

!     Purpose.
!     --------
!           Initializes the processing for the first guess constraint.
!           - ECMWF version.

!**   Interface.
!     ----------
!        *CALL* *SUECGES

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        The first guess field is read in. The forecast error variances are
!        read in. The forecast errors are interpolated in the horizontal to
!        the model grid. Surface pressure is found by transforming the first
!        guess to grid points. This information is then used to interpolate
!        the forecast errors in the vertical to the model levels. Errors
!        for specific humidity are calculated assuming a simple error in
!        relative humidity.

!     Fields, as input, are assumed to occur in the following order:
!     1 u field errors,
!     2 v field errors,
!     3 h field errors.
!     The same ordering is maintained for the interpolated fields.
!     Additional derived fields are added:
!     4 Ps field errors,
!     5 q field errors.

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Bill Heckley   *ECMWF*  90-03-09

!     Modifications.
!     --------------
!      P.Smolikova:  02-09-30 - Interface to SUSPEC for d4 in NH
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!      K.Yessad      June 2006   Possibility to read purely gp ARPEGE files
!      K.Yessad      09-Aug-2006 Bugfixes for LTRAJHR
!      R. El Khatib  26-Nov-2008  Cleaning
!      F. Vana        5-Dec-2013 arguments update for GET_TRAJ_SPEC
!      K. Yessad (July 2014): Move some variables.
!      A. Geer      27-Jul-2015   VarBC is now an object passed by argument, for OOPS
!      M. Fisher     June 2015 removed broken code for LSPRT=.TRUE.
!      M. Fisher     June 2015 pass background by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1 , ONLY : JPRB, JPIM
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIMF  , ONLY : YRDIMF
USE YOMLUN   , ONLY : NULOUT, NINMSH, NULTRAJHR
USE YOMJG    , ONLY : TYPE_JB_STRUCT
USE YOMCT3   , ONLY : NSTEP
USE YOMTRAJ  , ONLY : TRAJ_TYPE
USE YOMSP    , ONLY : SPA3
USE YOMMP0   , ONLY : NPRINTLEV
USE YOMCT0   , ONLY : NCONF, LELAM, LSPRT, LARPEGEF_TRAJHR, LARPEGEF_RDGP_INIT
USE TRAJECTORY_MOD, ONLY: READ_BACKGROUND, READ_TRAJECTORY, GET_TRAJ_SPEC, GET_TRAJ_GRID,&
 & LREADGPTRAJ, LPRTTRAJ, LTRAJHR, LTRAJHR_ALTI
USE YOM_YGFL , ONLY : YGFL
USE YOMGRIB  , ONLY : NGRBQ, NGRBCLWC, NGRBCIWC, NGRBSP3, NGRBSP2
USE YOMOPH0  , ONLY : CFNGSH, CFNTRAJHR
USE YOMVAR   , ONLY : NUPTRA
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=), ALLOCATE_SPEC, DEALLOCATE_SPEC
USE VARBC_CLASS, ONLY : CLASS_VARBC
USE TRAJ_MAIN_MOD

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)      ,INTENT(INOUT) :: YDGEOMETRY  !! INOUT for call to SUSPEC
TYPE(FIELDS)        ,INTENT(INOUT) :: YDFIELDS
TYPE(MTRAJ)         ,INTENT(INOUT) :: YDMTRAJ
TYPE(TRAJ_TYPE)     ,INTENT(INOUT) :: YD_BG
TYPE(CLASS_VARBC)   ,INTENT(INOUT) :: YDVARBC
TYPE(TYPE_JB_STRUCT),INTENT(INOUT) :: YD_JB_STRUCT

REAL(KIND=JPRB), ALLOCATABLE :: ZGMVBG(:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGMVBGS(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGFLBG(:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSP7Q(:,:),ZSP7L(:,:),ZSP7I(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGP7Q(:,:,:),ZGP7I(:,:,:),ZGP7L(:,:,:)

TYPE(SPECTRAL_FIELD) :: ZSPEC, ZSPBG
INTEGER(KIND=JPIM) :: ISTEP, IPT, IPTBG, JFIELD, IOFF, IBL
INTEGER(KIND=JPIM) :: IGRIB(YRDIMF%NS3D+YRDIMF%NS2D)
LOGICAL :: LLINOR, LLSPOR, LLASTRAJ
CHARACTER(LEN=16)  :: CL_FNTRAJHR
INTEGER(KIND=JPIM) :: IULTRAJHR
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "stepo.intfb.h"
#include "sugridf.intfb.h"
#include "suspec.intfb.h"
#include "sugridu.intfb.h"
#include "especrt.intfb.h"
#include "specrtges.intfb.h"
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUECGES',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5, &
 & YDGMV5=>YDMTRAJ%YRGMV5, YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV, YDSURF=>YDFIELDS%YRSURF, &
 & YDDIM=>YDGEOMETRY%YRDIM, YDDIMV=>YDGEOMETRY%YRDIMV, &
 & YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP, YDLAP=>YDGEOMETRY%YRLAP)

ASSOCIATE(NDIM5=>YGFL%NDIM5, NUMFLDS=>YGFL%NUMFLDS, NUMGPFLDS=>YGFL%NUMGPFLDS, &
 & YCOMP=>YGFL%YCOMP, &
 & NGPBLKS=>YDDIM%NGPBLKS, NMSMAX=>YDDIM%NMSMAX, NPROMA=>YDDIM%NPROMA, &
 & NSMAX=>YDDIM%NSMAX,  NSPEC2=>YDDIM%NSPEC2, NUMP=>YDDIM%NUMP, &
 & NFD2D=>YRDIMF%NFD2D, NFTHER=>YRDIMF%NFTHER, NS2D=>YRDIMF%NS2D, &
 & NS3D=>YRDIMF%NS3D, &
 & NFLEVG=>YDDIMV%NFLEVG, NFLEVL=>YDDIMV%NFLEVL, NFLSUR=>YDDIMV%NFLSUR, &
 & NGPTOT=>YDGEM%NGPTOT, &
 & GFL=>YDGFL%GFL, &
 & YT5=>YDGMV5%YT5, &
 & MYMS=>YDLAP%MYMS, &
 & NALLMS=>YDMP%NALLMS, NPSP=>YDMP%NPSP, NPSURF=>YDMP%NPSURF, &
 & NPTRLL=>YDMP%NPTRLL, NPTRMS=>YDMP%NPTRMS, NUMLL=>YDMP%NUMLL)

!     ------------------------------------------------------------------

NSTEP=-999

!*       1.    Initialize the first guess.
!              --------------------------------

!*    1.1   Read in the first guess


!--- SUSPEC should not be necessary for NCONF==131 (for ECMWF purposes),
!    but is. Mike F.
!--- The orography is still read in by SUSPEC. Lars I.

IGRIB(1:NS3D)=NGRBSP3(:)
IGRIB(NS3D+1:NS3D+NS2D)=NGRBSP2(:)

LLINOR=.TRUE.
CALL ALLOCATE_SPEC(ZSPEC,NFLEVL,NFLEVG,NUMP,MYMS,NSMAX,NMSMAX,&
 & NALLMS,NPTRMS,NUMLL,NPTRLL,NPSURF,NS3D,NS2D,IGRIB)
CALL SUSPEC(YDGEOMETRY,YDFIELDS%YRGFL,YDMTRAJ%YRGFL5,ZSPEC,KFILE=2,LDRDGRIDSP=LARPEGEF_RDGP_INIT,LDINOR=LLINOR)
IF (NPRINTLEV >=2) THEN
  WRITE(NULOUT,*) ' SUECGES: SUSPEC(KFILE=2) called '
  CALL FLUSH(NULOUT)
ENDIF

IF (NCONF==131) THEN

  IF (LTRAJHR) THEN
    ! ky: this piece of code acts on both upper air and surface fields.
    !     => called when LTRAJHR=T
    LPRTTRAJ=.TRUE.
    ISTEP    = 0
    LLASTRAJ = .FALSE.
  
    ! Read Background
    ! For MF applications, this call must read the same "background" file
    !  as a call to suspec(kfile=2).
    CALL READ_BACKGROUND(YDGEOMETRY,YD_BG,YDFIELDS,YDMTRAJ,ISTEP,LLASTRAJ,LREADGPTRAJ)

    ! Read trajectory step 0 (needed for linearization in change of variable)
    ! For MF applications, this call must read the "initial" file defined
    ! by (CFNGSH,NINMSH) (cf. call suspec(kfile=1)),
    ! so values of (CFNTRAJHR,NULTRAJHR) are provisionally
    ! modified, then restored after the call of READ_TRAJECTORY.
    IF (LARPEGEF_TRAJHR) THEN
      CL_FNTRAJHR=CFNTRAJHR
      IULTRAJHR=NULTRAJHR
      CFNTRAJHR=CFNGSH
      NULTRAJHR=NINMSH
    ENDIF
    CALL READ_TRAJECTORY(YDGEOMETRY,YDFIELDS,YDMTRAJ,ISTEP,LLASTRAJ,LREADGPTRAJ)
    IF (LARPEGEF_TRAJHR) THEN
      CFNTRAJHR=CL_FNTRAJHR
      NULTRAJHR=IULTRAJHR
    ENDIF

  ELSE
    IF (LELAM.AND.NUMGPFLDS>0) THEN
       CALL SUGRIDU(YDGEOMETRY,YDFIELDS%YRGFL,1)
       DO IBL=1,NGPBLKS
          YD_BG%MAIN(IBL)%GFL(:,:,:)=YDFIELDS%YRGFL%GFL(:,:,:,IBL)
       ENDDO
    ENDIF
    WRITE(NULOUT,*) "SUECGES : fields GP reading done"
    ISTEP    = 1
    LLASTRAJ = .FALSE.
    CALL READ_TRAJ_SPEC(YDGEOMETRY,YD_BG,YDMTRAJ,YDFIELDS%YRGFL,YDFIELDS%YRGMV, &
    & ISTEP,LLASTRAJ,LDBACKGR=.TRUE.)
  ENDIF
  IF (LSPRT) THEN
    ALLOCATE(ZSP7Q(1,1))
    ALLOCATE(ZSP7I(1,1))
    ALLOCATE(ZSP7L(1,1))
    ALLOCATE(ZGP7Q(1,1,1))
    ALLOCATE(ZGP7I(1,1,1))
    ALLOCATE(ZGP7L(1,1,1))
    DO JFIELD=1,YGFL%NUMFLDS
      IF (YCOMP(JFIELD)%LSP) THEN
        IPT=2+NFTHER+YCOMP(JFIELD)%MPSP
        IF (YCOMP(JFIELD)%IGRBCODE == NGRBQ) THEN
          DEALLOCATE(ZSP7Q)
          ALLOCATE(ZSP7Q(NFLSUR,NSPEC2))
          ZSP7Q(:,:)=ZSPEC%SP3D(:,:,IPT)
        ELSEIF (YCOMP(JFIELD)%IGRBCODE == NGRBCLWC) THEN
          DEALLOCATE(ZSP7L)
          ALLOCATE(ZSP7L(NFLSUR,NSPEC2))
          ZSP7L(:,:)=ZSPEC%SP3D(:,:,IPT)
        ELSEIF (YCOMP(JFIELD)%IGRBCODE == NGRBCIWC) THEN
          DEALLOCATE(ZSP7I)
          ALLOCATE(ZSP7I(NFLSUR,NSPEC2))
          ZSP7I(:,:)=ZSPEC%SP3D(:,:,IPT)
        ENDIF
      ENDIF
      IF (YCOMP(JFIELD)%LGP) THEN
        IPT=YCOMP(JFIELD)%MP
        IF (YCOMP(JFIELD)%IGRBCODE == NGRBQ) THEN
          DEALLOCATE(ZGP7Q)
          ALLOCATE(ZGP7Q(NPROMA,NFLEVG,NGPBLKS))
          ZGP7Q(:,:,:)=GFL(:,:,IPT,:)
        ELSEIF (YCOMP(JFIELD)%IGRBCODE == NGRBCLWC) THEN
          DEALLOCATE(ZGP7L)
          ALLOCATE(ZGP7L(NPROMA,NFLEVG,NGPBLKS))
          ZGP7L(:,:,:)=GFL(:,:,IPT,:)
        ELSEIF (YCOMP(JFIELD)%IGRBCODE == NGRBCIWC) THEN
          DEALLOCATE(ZGP7I)
          ALLOCATE(ZGP7I(NPROMA,NFLEVG,NGPBLKS))
          ZGP7I(:,:,:)=GFL(:,:,IPT,:)
        ENDIF
      ENDIF
    ENDDO
    IF (LELAM) THEN
      CALL ESPECRT(YDGEOMETRY,YDGFL,YDGFL5,KDIR=0,LDBCKGR=.TRUE.,PSP7Q=ZSP7Q,&
         & PSP7I=ZSP7I,PSP7L=ZSP7L,PGP7Q=GFL(:,:,IPT,:),PGP7I=ZGP7I, &
         & PGP7L=ZGP7L,YDSP=YD_BG%SPEC(NUPTRA) )
    ELSE
      CALL SPECRTGES(YDGEOMETRY,YDGFL,YDGFL5,0,ZSP7Q,ZSP7I,ZSP7L,ZGP7Q,ZGP7I,ZGP7L)
    ENDIF

    DEALLOCATE(ZSP7Q)
    DEALLOCATE(ZSP7I)
    DEALLOCATE(ZSP7L)
    DEALLOCATE(ZGP7Q)
    DEALLOCATE(ZGP7I)
    DEALLOCATE(ZGP7L)
  ENDIF

ENDIF

CALL DEALLOCATE_SPEC(ZSPEC)

!*    2.2   Initialise surface fields and calculate pressure on Jb vertical
!           levels

IF (YD_JB_STRUCT%CONFIG%L_JBVCOORD) THEN
  ! ky: non-existing clconf(2:3)='IB' leading to ABOR1 in TRANSINVH => obsolete piece of code.
  CALL ABOR1(' SUECGES: non existing conf CLCONF(2:3)=IB ')
  ALLOCATE (YD_JB_STRUCT%JB_DATA%BLTOP(NGPTOT))
  CALL SUGRIDF(YDGEOMETRY,YDFIELDS%YRSURF,1,SPA3%OROG,LLSPOR,YD_JB_STRUCT%JB_DATA%BLTOP)
  WRITE(NULOUT,'(/'' Initializing Jb Vertical Coordinate''/)')
  CALL STEPO(YDGEOMETRY,YDFIELDS,YDMTRAJ,'0IB00H000', SPA3,YDVARBC)
  DEALLOCATE (YD_JB_STRUCT%JB_DATA%BLTOP)
ELSE
  CALL SUGRIDF(YDGEOMETRY,YDFIELDS%YRSURF,1,SPA3%OROG,LLSPOR)
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUECGES',1,ZHOOK_HANDLE)
END SUBROUTINE SUECGES
