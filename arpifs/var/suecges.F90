SUBROUTINE SUECGES(YDFIELDS,YDMTRAJ)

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
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1 , ONLY : JPRB, JPIM
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMDIMF  , ONLY : YRDIMF
USE YOMMP    , ONLY : YRMP
USE YOMLUN   , ONLY : NULOUT, NINMSH, NULTRAJHR
USE YOMJG    , ONLY : JB_STRUCT
USE YOMCT3   , ONLY : NSTEP
USE YOMSPJB  , ONLY : SPA7, GP7A3
USE YOMSP    , ONLY : SPA3
USE YOMGEM   , ONLY : YRGEM
USE YOMMP0   , ONLY : NPRINTLEV
USE YOMCT0   , ONLY : NCONF, LELAM, LSPRT, LARPEGEF_TRAJHR, LARPEGEF_RDGP_INIT
USE TRAJECTORY_MOD, ONLY: READ_TRAJECTORY, GET_TRAJ_SPEC, GET_TRAJ_GRID, &
 & LREADGPTRAJ, LPRTTRAJ, LTRAJHR, LTRAJHR_ALTI
USE YOM_YGFL , ONLY : YGFL
USE YOMGRIB  , ONLY : NGRBQ, NGRBCLWC, NGRBCIWC, NGRBSP3, NGRBSP2
USE YOMOPH   , ONLY : YROPH
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=), ALLOCATE_SPEC, DEALLOCATE_SPEC

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(FIELDS), INTENT(INOUT)  :: YDFIELDS
TYPE(MTRAJ), INTENT(INOUT)   :: YDMTRAJ
REAL(KIND=JPRB), ALLOCATABLE :: ZGMVBG(:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGMVBGS(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGFLBG(:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSP7Q(:,:),ZSP7L(:,:),ZSP7I(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGP7Q(:,:,:),ZGP7I(:,:,:),ZGP7L(:,:,:)
TYPE(SPECTRAL_FIELD) :: ZSPEC, ZSPBG
INTEGER(KIND=JPIM) :: ISTEP, IPT, IPTBG, JFIELD, IOFF
INTEGER(KIND=JPIM) :: IGRIB(YRDIMF%NS3D+YRDIMF%NS2D)
LOGICAL :: LLINOR, LLSPOR, LLASTRAJ
CHARACTER(LEN=16)  :: CL_FNTRAJHR
INTEGER(KIND=JPIM) :: IULTRAJHR
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "stepo.intfb.h"
#include "sugridf.intfb.h"
#include "sugridu.intfb.h"
#include "suspec.intfb.h"
#include "specrtges.intfb.h"
#include "especrt.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUECGES',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5,YDGMV5=>YDMTRAJ%YRGMV5, &
 & YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV, YDSURF=>YDFIELDS%YRSURF)
ASSOCIATE(NDIM5=>YGFL%NDIM5, NUMFLDS=>YGFL%NUMFLDS, NUMGPFLDS=>YGFL%NUMGPFLDS, &
 & YCOMP=>YGFL%YCOMP, &
 & NGPBLKS=>YRDIM%NGPBLKS, NPROMA=>YRDIM%NPROMA, NSMAX=>YRDIM%NSMAX, &
 & NMSMAX=>YRDIM%NMSMAX, NSPEC2=>YRDIM%NSPEC2, &
 & NFD2D=>YRDIMF%NFD2D, NFTHER=>YRDIMF%NFTHER, NS2D=>YRDIMF%NS2D, &
 & NS3D=>YRDIMF%NS3D, &
 & NFLEVG=>YRDIMV%NFLEVG, NFLEVL=>YRDIMV%NFLEVL, NFLSUR=>YRDIMV%NFLSUR, &
 & NGPTOT=>YRGEM%NGPTOT, &
 & GFL=>YDGFL%GFL, &
 & YT5=>YDGMV5%YT5, &
 & NPSP=>YRMP%NPSP, &
 & CFNGSH=>YROPH%CFNGSH, CFNTRAJHR=>YROPH%CFNTRAJHR)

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
CALL ALLOCATE_SPEC(ZSPEC,NSMAX,NMSMAX,NS3D,NS2D,IGRIB)
CALL SUSPEC(YDFIELDS%YRGFL,YDMTRAJ%YRGFL5,ZSPEC,KFILE=2,LDRDGRIDSP=LARPEGEF_RDGP_INIT,LDINOR=LLINOR)
IF (LELAM) SPA7%SP1D(:,:) = ZSPEC%SP1D(:,:)
IF (NPRINTLEV >=2) THEN
  WRITE(NULOUT,*) ' SUECGES: SUSPEC(KFILE=2) called '
  CALL FLUSH(NULOUT)
ENDIF

! ky: this piece of code acts on upper air fields so I assume that it must
!     be executed for LTRAJHR_ALTI=.F., even if LTRAJHR_SURF=.T.
IF (.NOT. LTRAJHR_ALTI ) THEN
  IF(NUMGPFLDS>0) THEN
    CALL SUGRIDU(YDFIELDS%YRGFL,1)
  ENDIF
  DO JFIELD=1,JB_STRUCT%CONFIG%N_SPJB_VARS
    IPTBG = JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTBG
    IPT   = JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPT
    IF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPA2) THEN
      IF (NPSP>0) THEN
        SPA7%SP2D(:,IPTBG) = ZSPEC%SP2D(:,IPT)
      ENDIF
    ELSEIF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPA3) THEN
      SPA7%SP3D(:,:,IPTBG) = ZSPEC%SP3D(:,:,IPT)
    ELSEIF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPGFL) THEN
      IOFF=2+NFTHER
      SPA7%SP3D(:,:,IPTBG) = ZSPEC%SP3D(:,:,IPT+IOFF)
    ENDIF
  ENDDO
  DO JFIELD=1,JB_STRUCT%CONFIG%N_SPJB_VARS
    IPTBG = JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTBG
    IPT   = JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPT
    IF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_GPGFL) THEN
      GP7A3(:,:,IPTBG,:) = GFL(:,:,IPT,:)
    ENDIF
  ENDDO
  IF (LSPRT) THEN
!   Is this code used????
    CALL ABOR1 ('Allocates below cannot possibly be right, arrays are used.')
    ALLOCATE(ZSP7Q(1,1))
    ALLOCATE(ZSP7I(1,1))
    ALLOCATE(ZSP7L(1,1))
    ALLOCATE(ZGP7Q(1,1,1))
    ALLOCATE(ZGP7I(1,1,1))
    ALLOCATE(ZGP7L(1,1,1))
    DO JFIELD=1,NUMFLDS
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
        CALL ESPECRT(YDGFL,YDGFL5,KDIR=0,LDBCKGR=.TRUE.,PSP7Q=ZSP7Q, &
         & PSP7I=ZSP7I,PSP7L=ZSP7L,PGP7Q=ZGP7Q,PGP7I=ZGP7I,PGP7L=ZGP7L)
    ELSE
        CALL SPECRTGES(0,ZSP7Q,ZSP7I,ZSP7L,ZGP7Q,ZGP7I,ZGP7L)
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

IF (NCONF==131 .AND. LTRAJHR ) THEN

  ! ky: this piece of code acts on both upper air and surface fields.
  !     => called when LTRAJHR=T
  LPRTTRAJ=.TRUE.
  ISTEP    = 0
  LLASTRAJ = .FALSE.

  ! Read Background
  ! For MF applications, this call must read the same "background" file
  !  as a call to suspec(kfile=2).
  CALL READ_TRAJECTORY(YDFIELDS,YDMTRAJ,ISTEP,LLASTRAJ,LREADGPTRAJ,LDBACKGR=.TRUE.)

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
  CALL READ_TRAJECTORY(YDFIELDS,YDMTRAJ,ISTEP,LLASTRAJ,LREADGPTRAJ)
  IF (LARPEGEF_TRAJHR) THEN
    CFNTRAJHR=CL_FNTRAJHR
    NULTRAJHR=IULTRAJHR
  ENDIF

  ! ky: this piece of code seems to act only on upper air fields,
  !     so it has been put under LTRAJHR_ALTI=T.

  IF (LTRAJHR_ALTI) THEN

    IF (UBOUND(SPA7%SP3D,3)+UBOUND(SPA7%SP2D,2)>0) THEN
      CALL ALLOCATE_SPEC(ZSPBG,SPA7)
      CALL GET_TRAJ_SPEC(YDGMV,YDGMV5,ZSPBG,ISTEP,LDBACKGR=.TRUE.)
    ENDIF

    IF (UBOUND(GP7A3,3)>0) THEN
      ALLOCATE (ZGMVBG(NPROMA,NFLEVG,YT5%NDIM,NGPBLKS))
      ALLOCATE (ZGMVBGS(NPROMA,YT5%NDIMS,NGPBLKS))
      ALLOCATE (ZGFLBG(NPROMA,NFLEVG,NDIM5,NGPBLKS))
      ZGMVBG(:,:,:,NGPBLKS)=0.0_JPRB
      ZGMVBGS(:,:,NGPBLKS)=0.0_JPRB
      ZGFLBG(:,:,:,NGPBLKS)=0.0_JPRB
      ISTEP=0
      CALL GET_TRAJ_GRID(YDGMV,YDGMV5,ZGMVBG,ZGMVBGS,ZGFLBG,KSTEP=ISTEP,LDBACKGR=.TRUE.)
    ENDIF
    LPRTTRAJ=.FALSE.

    DO JFIELD=1,JB_STRUCT%CONFIG%N_SPJB_VARS
      IPTBG = JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTBG
      IPT   = JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPT

      IF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPA2) THEN
        IF (NPSP>0) THEN
          SPA7%SP2D(:,IPTBG) = ZSPBG%SP2D(:,IPT)
        ENDIF
      ELSEIF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPA3) THEN
        SPA7%SP3D(:,:,IPTBG) = ZSPBG%SP3D(:,:,IPT)
      ELSEIF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPGFL) THEN
        IOFF=2+NFTHER
        SPA7%SP3D(:,:,IPTBG) = ZSPBG%SP3D(:,:,IPT+IOFF)
      ELSEIF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_GPGFL) THEN
        GP7A3(:,:,IPTBG,:) = ZGFLBG(:,:,IPT,:)
      ELSE
        WRITE (NULOUT,*) 'DON''T KNOW WHERE TO COPY BG FIELD FROM : ',JFIELD
        CALL ABOR1 ('DON''T KNOW WHERE TO COPY BG FIELD FROM')
      ENDIF
    ENDDO

    ! =========================================================================
    ! ky: option LTRAJHR is not yet coded in ALADIN, work has to be done later
    !     (especially here).
    IF (LELAM) THEN
      SPA7%SP1D(:,:) = ZSPBG%SP1D(:,:)
    ENDIF
    IF (LELAM) THEN
      WRITE (NULOUT,*) ' SUECGES: LTRAJHR not yet coded for LELAM.'
      WRITE (NULOUT,*) ' SUECGES: COPY OF SP7A1 FROM TRAJ NOT YET CODED.'
      CALL ABOR1 (' SUECGES: ABOR1 CALLED')
    ENDIF
    ! =========================================================================

    CALL DEALLOCATE_SPEC(ZSPBG)
    IF (ALLOCATED(ZGMVBG )) DEALLOCATE(ZGMVBG )
    IF (ALLOCATED(ZGMVBGS)) DEALLOCATE(ZGMVBGS)
    IF (ALLOCATED(ZGFLBG )) DEALLOCATE(ZGFLBG )

  ENDIF

ENDIF

!*    2.2   Initialise surface fields and calculate pressure on Jb vertical
!           levels

IF (JB_STRUCT%CONFIG%L_JBVCOORD) THEN
  ! ky: non-existing clconf(2:3)='IB' leading to ABOR1 in TRANSINVH => obsolete piece of code.
  CALL ABOR1(' SUECGES: non existing conf CLCONF(2:3)=IB ')
  ALLOCATE (JB_STRUCT%JB_DATA%BLTOP(NGPTOT))
  CALL SUGRIDF(YDFIELDS%YRSURF,1,SPA3%OROG,LLSPOR,JB_STRUCT%JB_DATA%BLTOP)
  WRITE(NULOUT,'(/'' Initializing Jb Vertical Coordinate''/)')
  CALL STEPO(YDFIELDS,YDMTRAJ,'0IB00H000', SPA3)
  DEALLOCATE (JB_STRUCT%JB_DATA%BLTOP)
ELSE
  CALL SUGRIDF(YDFIELDS%YRSURF,1,SPA3%OROG,LLSPOR)
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUECGES',1,ZHOOK_HANDLE)
END SUBROUTINE SUECGES
