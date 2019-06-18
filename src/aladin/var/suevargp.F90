SUBROUTINE SUEVARGP(YDGEOMETRY)

!**** *SUEVARGP*  - Initialize geometry parameters for gridpoint
!                   error standard deviations in Aladin C+I zone

!     Purpose.
!     --------
!           Initialize gridpoint C+I projection for 3D-VAR
!        The projection is defined as a (x,y) function in the projected
!        limited area plane, with 0 in the interior (roughly covering the
!        C+I zone) and 1 outside the rim zone. The rim zone is chosen by
!        the NEMVAR namelist parameters: if nbzonvar_ew=8, the usual 
!        width of the coupling zone is recovered, but this is not mandatory.
!        The exterior border of the rim zone is exactly following the border
!        between the C and the E-zones.
!        Furthermore, this projection is free and it might not correspond
!        at all to the coupling function "alpha" used in the Davies relaxation.
!        The shape of the projection function is chosen so that it will be
!        smoothly going from 0 to 1 while crossing the rim zone.
!        The smoothness can be adapted both by the rim width nbzonvar_ew and
!        by the sine exponent expvar. The parameter evarepsilon is a special
!        control to avoid having exactly 0 for some standard deviations,
!        which is impossible because of the need to keep the background
!        error matrix invertible and bijective as a whole.
!        Checks are done anyway to forbid impossible values in the setup.

!**   Interface.
!     ----------
!        *CALL* *SUEVARGP

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        COMMON YEMVARGP

!     Method.
!     -------
!        See purpose above

!     Externals.
!     ----------
!        None

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!        Claude Fischer *CNRM/GMAP*

!     Modifications.
!     --------------
!        Original : 99-12-30
!        01-03-15 : C. Fischer : remove lmessp
!    R. El Khatib : 01-12-06 Cleaning sm variables
!        03-01-21 : C. Fischer : lcorcosu related stuff - enil1, enil2,
!                   enilhbal1, enilhbal2, lcorcosu_*, lstream
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!      T. Montmerle (May 2011) : oopsimization
!      B. Bochenek 11-04-2013 - Phasing cy40, coherence with modified modules
!                               and renamed namelist function
!                               O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMVAR   , ONLY : LCNTBAL 
USE YOMLUN   , ONLY : NULOUT   ,NULNAM
USE YOMCST   , ONLY : RPI
USE YOMMP0   , ONLY : MYSETB   
USE YEMVARGP , ONLY : GVARGP   ,EVAREPSILON,LEVARGP  ,&
 & EXPVAR   ,NBZONVAR_EW,NBZONVAR_NS, ENIL1, ENIL2   ,&
 & LCORCOSU_AUTO,LCORCOSU_STAT,LCORCOSU_HBAL, ENILHBAL1,&
 & ENILHBAL2, LSTREAM, LPERTRELAX,LSTBALB,LSTBALC,LSTBALD, &
 & LSTBALF, LSTBALE,LSTBALG,LMODEPS 
USE YOMJG    , ONLY : JB_STRUCT ! LCORCOSU

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
INTEGER(KIND=JPIM) ::  IRESP

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "nemvar.nam.h"
#include "abor1.intfb.h"
#include "posnam.intfb.h"
#include "ebndgp.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUEVARGP',0,ZHOOK_HANDLE)

!ASSOCIATE(NDGLG=>YDGEOMETRY%YRDIM%NDGLG,  &
! & NDLON=>YDGEOMETRY%YRDIM%NDLON, &
! & NDGUXG=>YDGEOMETRY%YRDIM%NDGUXG, NDLUXG=>YDGEOMETRY%YRDIM%NDLUXG, &
! & NGPTOT=>YDGEOMETRY%YRGEM%NGPTOT)
!     ------------------------------------------------------------------

WRITE(NULOUT,*) ' *** SUEVARGP : SETUP GRIDPOINT 3DVAR GEOMETRY '

!     1. ALLOCATE
!     -----------

ALLOCATE(GVARGP(YDGEOMETRY%YRGEM%NGPTOT))
WRITE(NULOUT,9990) 'GVARGP   ',SIZE(GVARGP),SHAPE(GVARGP)
GVARGP(:)=0.0_JPRB

9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!     2. READ NAMELIST AND CHECK CONSISTENCY
!     --------------------------------------

NBZONVAR_EW=0
EXPVAR=0.0_JPRB
EVAREPSILON=1.0_JPRB
LEVARGP=.FALSE.
LPERTRELAX=.FALSE.
LMODEPS=.FALSE.
LSTBALB=.TRUE.
LSTBALC=.TRUE.
LSTBALD=.TRUE.
LSTBALF=.TRUE.
LSTBALE=.TRUE.
LSTBALF=.TRUE.

ENIL1=0.0_JPRB
ENIL2=0.0_JPRB
LCORCOSU_AUTO=.FALSE.
LCORCOSU_STAT=.FALSE.
LCORCOSU_HBAL=.FALSE.

ENILHBAL1=0.0_JPRB
ENILHBAL2=0.0_JPRB
LSTREAM=.FALSE.

CALL POSNAM(NULNAM,'NEMVAR')
READ(NULNAM,NEMVAR)

NBZONVAR_NS=INT(REAL(YDGEOMETRY%YRDIM%NDGLG*NBZONVAR_EW)&
     &/REAL(YDGEOMETRY%YRDIM%NDLON))

WRITE(NULOUT,*) 'NBZONVAR_EW = ',NBZONVAR_EW,' NBZONVAR_NS = ',NBZONVAR_NS,&
 & ' EXPVAR = ',EXPVAR,' EVAREPSILON = ',EVAREPSILON,' LEVARGP = ',LEVARGP  
WRITE(NULOUT,*) ' ENIL1 = ',ENIL1,' ENIL2 = ',ENIL2,&
 & ' LCORCOSU_AUTO = ',LCORCOSU_AUTO,' LCORCOSU_STAT = ',LCORCOSU_STAT,&
 & ' LCORCOSU_HBAL = ',LCORCOSU_HBAL,' ENILHBAL1 = ',ENILHBAL1,&
 & ' ENILHBAL2 = ',ENILHBAL2,' LSTREAM = ',LSTREAM  
WRITE(NULOUT,*) 'CONTROL JBSTAT: LCNTSTBAL, B,C,D,E,F,G ', &
 & LCNTBAL, LSTBALB,LSTBALC,LSTBALD,LSTBALE,LSTBALF,LSTBALG 
WRITE(NULOUT,*) 'CONTROL GENERATION OF PERTURBATIONS: LMODEPS =', &
 & LMODEPS


IRESP=0
IF (.NOT.((0.0_JPRB < EVAREPSILON).AND.(EVAREPSILON <= 1.0_JPRB))) THEN
  WRITE(NULOUT,*) 'EVAREPSILON FORBIDDEN VALUE'
  IRESP=1
ELSEIF (.NOT.((0 <= NBZONVAR_EW).AND.&
    &(NBZONVAR_EW <= YDGEOMETRY%YRDIM%NDLUXG/2))) THEN
  WRITE(NULOUT,*) 'NBZONVAR_EW FORBIDDEN VALUE'
  IRESP=1
ELSEIF (.NOT.((0 <= NBZONVAR_NS).AND.&
    & (NBZONVAR_NS <= YDGEOMETRY%YRDIM%NDGUXG/2))) THEN
  WRITE(NULOUT,*) 'NBZONVAR_NS FORBIDDEN VALUE'
  IRESP=1
ELSEIF (.NOT.(0.0_JPRB <= EXPVAR)) THEN
  WRITE(NULOUT,*) 'EXPVAR FORBIDDEN VALUE'
  IRESP=1
ENDIF
IF (IRESP /= 0) THEN
  CALL ABOR1('SUEVARGP : FORBIDDEN PROJECTION PARAMETER')
ENDIF

IF ((.NOT.JB_STRUCT%CONFIG%LCORCOSU).AND. &
    &  (LCORCOSU_AUTO.OR.LCORCOSU_STAT.OR.LCORCOSU_HBAL)) THEN
  WRITE(NULOUT,*) 'LCORCOSU switched off but one sub-key is active'
  IRESP=2
ELSEIF (JB_STRUCT%CONFIG%LCORCOSU.AND. &
    &  .NOT.(LCORCOSU_AUTO.OR.LCORCOSU_STAT.OR.LCORCOSU_HBAL)) THEN
  WRITE(NULOUT,*) 'LCORCOSU switched on but none of the sub-keys is active'
  IRESP=2
ENDIF
IF (IRESP /= 0) THEN
  CALL ABOR1('SUEVARGP : UNCONSISTENT LCORCOSU KEYS')
ENDIF


IF ((.NOT.LPERTRELAX).AND.(LMODEPS)) THEN
 WRITE(NULOUT,*) 'LMODEPS==.TRUE. requires LPERTRELAX==.TRUE.'
 IRESP=3
ENDIF
IF (IRESP /= 0) THEN
  CALL ABOR1('SUEVARGP : INCONSISTENT PERTURBATION GENERATION MODE')
ENDIF


!     3. COMPUTE ZVARGP PROJECTION ARRAY: 0 IN THE INTERIOR AND 1 OUTSIDE
!        THE RIM ZONE DEFINED BY NBZONVAR_EW AND _NS
!     ----------------------------------------------
CALL EBNDGP(YDGEOMETRY, GVARGP,LEVARGP,         &
                 & NBZONVAR_EW,NBZONVAR_NS,&
                 & EXPVAR,EVAREPSILON)

!     ------------------------------------------------------------------
!END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUEVARGP',1,ZHOOK_HANDLE)
END SUBROUTINE SUEVARGP
