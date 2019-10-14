SUBROUTINE SUECGES(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YD_BG,YD_JB_STRUCT)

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
!      O. Marsden    Aug  2016 removed use of SPA3
!      T. Montmerle  Oct 2018 Manage broken LELAM stuffs
!     ------------------------------------------------------------------

USE TYPE_MODEL         , ONLY : MODEL
USE GEOMETRY_MOD       , ONLY : GEOMETRY
USE FIELDS_MOD         , ONLY : FIELDS,FIELDS_CREATE,FIELDS_DELETE
USE MTRAJ_MOD          , ONLY : MTRAJ
USE PARKIND1           , ONLY : JPRB, JPIM
USE YOMHOOK            , ONLY : LHOOK, DR_HOOK
USE YOMLUN             , ONLY : NULOUT, NINMSH, NULTRAJHR
USE YOMJG              , ONLY : TYPE_JB_STRUCT
USE YOMCT3             , ONLY : NSTEP
USE YOMTRAJ            , ONLY : TRAJ_TYPE,LTRAJGP
USE YOMMP0             , ONLY : NPRINTLEV
USE YOMCT0             , ONLY : NCONF, LELAM, LSPRT, LARPEGEF_TRAJHR, LARPEGEF_RDGP_INIT,LECMWF
USE TRAJECTORY_MOD     , ONLY : READ_BACKGROUND, READ_TRAJECTORY, GET_TRAJ_SPEC, GET_TRAJ_GRID,&
 &                              LREADGPTRAJ, LPRTTRAJ, LTRAJHR, LTRAJHR_ALTI
USE YOM_GRIB_CODES     , ONLY : NGRBQ, NGRBCLWC, NGRBCIWC
USE YOMOPH0            , ONLY : CFNGSH, CFNTRAJHR
USE YOMVAR             , ONLY : NUPTRA
USE YOMACV             , ONLY : LJB_ACV
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=), ALLOCATE_SPEC, DEALLOCATE_SPEC
<<<<<<< HEAD
USE VARBC_CLASS, ONLY : CLASS_VARBC
USE TRAJ_MAIN_MOD
=======
USE VARBC_CLASS        , ONLY : CLASS_VARBC
USE VARIABLES_MOD      , ONLY : VARIABLES, VARIABLES_CREATE, VARIABLES_DELETE
>>>>>>> mf-CY46T1_bf.02

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)      ,INTENT(INOUT) :: YDGEOMETRY  !! INOUT for call to SUSPEC
TYPE(FIELDS)        ,INTENT(INOUT) :: YDFIELDS
TYPE(MTRAJ)         ,INTENT(INOUT) :: YDMTRAJ
<<<<<<< HEAD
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
=======
TYPE(MODEL)         ,INTENT(INOUT) :: YDMODEL
TYPE(TRAJ_TYPE)     ,INTENT(INOUT) :: YD_BG
TYPE(TYPE_JB_STRUCT),INTENT(INOUT) :: YD_JB_STRUCT

TYPE(SPECTRAL_FIELD) :: ZSPEC
INTEGER(KIND=JPIM) :: ISTEP, IOFF,J1,JFLD,JKGLO,ICEND,IBL,JFIELD,IPT
INTEGER(KIND=JPIM) :: IGRIB(YDMODEL%YRML_GCONF%YRDIMF%NS3D+YDMODEL%YRML_GCONF%YRDIMF%NS2D)
>>>>>>> mf-CY46T1_bf.02
LOGICAL :: LLINOR, LLSPOR, LLASTRAJ
CHARACTER(LEN=16)  :: CL_FNTRAJHR
INTEGER(KIND=JPIM) :: IULTRAJHR
CHARACTER(LEN=9)   :: CLCONF
LOGICAL :: LLREASUR
TYPE(FIELDS)    :: YL_BG, YL_TRAJ
TYPE(VARIABLES) :: YL_VARS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "stepo.intfb.h"
#include "sugridf.intfb.h"
#include "suspec.intfb.h"
<<<<<<< HEAD
#include "sugridu.intfb.h"
#include "especrt.intfb.h"
#include "specrtges.intfb.h"
=======
#include "suinif.intfb.h"
#include "transinvh.intfb.h"
#include "etransinvh.intfb.h"
>>>>>>> mf-CY46T1_bf.02
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUECGES',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5, YDGMV5=>YDMTRAJ%YRGMV5, &
 & YDGFL=>YDFIELDS%YRGFL, &
 & YDGMV=>YDFIELDS%YRGMV, YDSURF=>YDFIELDS%YRSURF, YDDIM=>YDGEOMETRY%YRDIM, YDDIMV=>YDGEOMETRY%YRDIMV, &
 & YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP, &
 & YDLAP=>YDGEOMETRY%YRLAP, YGFL=>YDMODEL%YRML_GCONF%YGFL,YDDIMF=>YDMODEL%YRML_GCONF%YRDIMF, &
 & YDPHY=>YDMODEL%YRML_PHY_MF%YRPHY,YDML_LBC=>YDMODEL%YRML_LBC)

ASSOCIATE(NDIM5=>YGFL%NDIM5, NUMFLDS=>YGFL%NUMFLDS, NUMGPFLDS=>YGFL%NUMGPFLDS, &
 & YCOMP=>YGFL%YCOMP, &
 & NGPBLKS=>YDDIM%NGPBLKS, NMSMAX=>YDDIM%NMSMAX, NPROMA=>YDDIM%NPROMA, &
 & NSMAX=>YDDIM%NSMAX,  NSPEC2=>YDDIM%NSPEC2, NUMP=>YDDIM%NUMP, &
 & NFD2D=>YDDIMF%NFD2D, NFTHER=>YDDIMF%NFTHER, NS2D=>YDDIMF%NS2D, &
 & NS3D=>YDDIMF%NS3D,NGRBSP3=>YDDIMF%NGRBSP3,NGRBSP2=>YDDIMF%NGRBSP2,&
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
 & NALLMS,NPTRMS,NUMLL,NPTRLL,NPSURF,NS3D,NS2D,IGRIB, LDADDACV=LJB_ACV)
CALL SUSPEC(YDGEOMETRY,YDFIELDS%YRGFL,YDMODEL%YRML_GCONF,YDMODEL%YRML_DYN%YRDYN,YDML_LBC, &
 &          ZSPEC,KFILE=2,LDRDGRIDSP=LARPEGEF_RDGP_INIT, LDINOR=LLINOR)
IF (NPRINTLEV >=2) THEN
  WRITE(NULOUT,*) ' SUECGES: SUSPEC(KFILE=2) called '
  CALL FLUSH(NULOUT)
ENDIF

<<<<<<< HEAD
IF (NCONF==131) THEN

=======
CALL DEALLOCATE_SPEC(ZSPEC)

IF (NCONF==131) THEN

  IF (LSPRT.AND..NOT.LECMWF) CALL ABOR1(' SUECGES: LSPRT IS DEAD FOR MINIM, FORGET IT!')

>>>>>>> mf-CY46T1_bf.02
  IF (LTRAJHR) THEN
    ! ky: this piece of code acts on both upper air and surface fields.
    !     => called when LTRAJHR=T
    LPRTTRAJ=.TRUE.
    ISTEP    = 0
    LLASTRAJ = .FALSE.
<<<<<<< HEAD
  
    ! Read Background
    ! For MF applications, this call must read the same "background" file
    !  as a call to suspec(kfile=2).
    CALL READ_BACKGROUND(YDGEOMETRY,YD_BG,YDFIELDS,YDMTRAJ,ISTEP,LLASTRAJ,LREADGPTRAJ)
=======

    ! Read Background
    ! For MF applications, this call must read the same "background" file
    !  as a call to suspec(kfile=2).
    CALL READ_BACKGROUND(YDGEOMETRY,YDMODEL%YRML_GCONF,YDMODEL%YRML_DYN%YRDYN,YDML_LBC,YD_BG,YDFIELDS,YDMTRAJ, &
 &                     ISTEP,LLASTRAJ,LREADGPTRAJ)
>>>>>>> mf-CY46T1_bf.02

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
<<<<<<< HEAD
    CALL READ_TRAJECTORY(YDGEOMETRY,YDFIELDS,YDMTRAJ,ISTEP,LLASTRAJ,LREADGPTRAJ)
=======
    CALL READ_TRAJECTORY(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,ISTEP,LLASTRAJ,LREADGPTRAJ)
>>>>>>> mf-CY46T1_bf.02
    IF (LARPEGEF_TRAJHR) THEN
      CFNTRAJHR=CL_FNTRAJHR
      NULTRAJHR=IULTRAJHR
    ENDIF
<<<<<<< HEAD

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

=======
    
  ELSE
    CALL VARIABLES_CREATE(YL_VARS, .TRUE.)
    CALL FIELDS_CREATE(YL_BG,  YDGEOMETRY, YDMODEL, YL_VARS)
    LLREASUR = YDPHY%LREASUR
    YDPHY%LREASUR = .FALSE.
    CALL SUINIF(YL_BG%GEOM,YL_BG%YRGFL,YL_BG%YRSURF,YD_BG%SPEC(NUPTRA),YL_BG%YRCFU,YL_BG%YRXFU,YDMODEL,1)
    YDPHY%LREASUR = LLREASUR
    IF (LTRAJGP) THEN
       !    CALL SUALSPA(YL_BG%GEOM)
      CLCONF(1:9)='0AAX00000'
      IF(.NOT.LELAM) THEN
         CALL TRANSINVH(YL_BG%GEOM,YL_BG%YRGFL,YL_BG%YRGMV,YDMODEL%YRML_DIAG,YDMODEL%YRML_GCONF, &
 &           YDMODEL%YRML_DYN%YRDYN%LRFRIC,YDMODEL%YRML_DYN%YRDYN%RKRF,CLCONF,YD_BG%SPEC(NUPTRA))
      ELSE
         CALL ETRANSINVH(YL_BG%GEOM,YDMTRAJ,YDGFL,YDGMV,YDMODEL%YRML_DIAG,YDMODEL%YRML_GCONF,CLCONF, &
           &  YD_BG%SPEC(NUPTRA))
      ENDIF
      J1=1
      DO JKGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
        IBL=(JKGLO-1)/NPROMA+1
        DO JFLD=1,YGFL%NDIM5
          YD_BG%MAIN(IBL)%GFL(1:ICEND,:,JFLD) = YL_BG%YRGFL%GFL(1:ICEND,:,JFLD,IBL)
        ENDDO
        DO JFLD=1,YT5%NDIM
          YD_BG%MAIN(IBL)%GMV(1:ICEND,:,JFLD) = YL_BG%YRGMV%GMV(1:ICEND,:,JFLD,IBL)
        ENDDO
        DO JFLD=1,YT5%NDIMS
          YD_BG%MAIN(IBL)%GMVS(1:ICEND,JFLD)  = YL_BG%YRGMV%GMVS(1:ICEND,JFLD,IBL)
        ENDDO
      ENDDO
   ENDIF
   CALL VARIABLES_DELETE(YL_VARS)
   CALL FIELDS_DELETE(YL_BG)
   ENDIF
>>>>>>> mf-CY46T1_bf.02
ENDIF

CALL DEALLOCATE_SPEC(ZSPEC)

!*    2.2   Initialise surface fields and calculate pressure on Jb vertical
!           levels

IF (YD_JB_STRUCT%CONFIG%L_JBVCOORD) THEN
  ! ky: non-existing clconf(2:3)='IB' leading to ABOR1 in TRANSINVH => obsolete piece of code.
  CALL ABOR1(' SUECGES: non existing conf CLCONF(2:3)=IB ')
  ALLOCATE (YD_JB_STRUCT%JB_DATA%BLTOP(NGPTOT))
  CALL SUGRIDF(YDGEOMETRY,YDFIELDS%YRSURF,YDMODEL,1,YDFIELDS%YRSPEC%OROG,LLSPOR,YD_JB_STRUCT%JB_DATA%BLTOP)
  WRITE(NULOUT,'(/'' Initializing Jb Vertical Coordinate''/)')
  CALL STEPO(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,'0IB00H000')
  DEALLOCATE (YD_JB_STRUCT%JB_DATA%BLTOP)
ELSE
  CALL SUGRIDF(YDGEOMETRY,YDFIELDS%YRSURF,YDMODEL,1,YDFIELDS%YRSPEC%OROG,LLSPOR)
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUECGES',1,ZHOOK_HANDLE)
END SUBROUTINE SUECGES
