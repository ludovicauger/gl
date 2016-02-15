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

USE YOMLUN   , ONLY : NULOUT   ,NULNAM
USE YOMCST   , ONLY : RPI
USE YOMMP0   , ONLY : MYSETB   
USE YEMVARGP , ONLY : GVARGP   ,EVAREPSILON,LEVARGP  ,&
 & EXPVAR   ,NBZONVAR_EW,NBZONVAR_NS, ENIL1, ENIL2   ,&
 & LCORCOSU_AUTO,LCORCOSU_STAT,LCORCOSU_HBAL, ENILHBAL1,&
 & ENILHBAL2, LSTREAM  
USE YOMJG    , ONLY : JB_STRUCT ! LCORCOSU

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
INTEGER(KIND=JPIM) :: IENDLAT, IENDLON, IGLG,&
 & IROF, ISTLAT, ISTLON, JGL, JLON, IRESP  

REAL(KIND=JPRB) :: ZVARGP(0:YDGEOMETRY%YRDIM%NDLSUR,YDGEOMETRY%YRDIM%NDGSAG:YDGEOMETRY%YRDIM%NDGENG)
REAL(KIND=JPRB) :: ZYY,ZXX,ZVARGPY,ZVARGPX
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "nemvar.nam.h"
#include "abor1.intfb.h"
#include "posnam.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUEVARGP',0,ZHOOK_HANDLE)

ASSOCIATE(NDGENL=>YDGEOMETRY%YRDIM%NDGENL, NDGLG=>YDGEOMETRY%YRDIM%NDGLG, NDGSAG=>YDGEOMETRY%YRDIM%NDGSAG, &
 & NDGENG=>YDGEOMETRY%YRDIM%NDGENG, NDLON=>YDGEOMETRY%YRDIM%NDLON, NDLSUR=>YDGEOMETRY%YRDIM%NDLSUR, &
 & NDGUXG=>YDGEOMETRY%YRDIM%NDGUXG, NDLUXG=>YDGEOMETRY%YRDIM%NDLUXG, &
 & NGPTOT=>YDGEOMETRY%YRGEM%NGPTOT, &
 & NSTA=>YDGEOMETRY%YRMP%NSTA, NONL=>YDGEOMETRY%YRMP%NONL, MYLATS=>YDGEOMETRY%YRMP%MYLATS, NPTRFLOFF=>YDGEOMETRY%YRMP%NPTRFLOFF)
!     ------------------------------------------------------------------

WRITE(NULOUT,*) ' *** SUEVARGP : SETUP GRIDPOINT 3DVAR GEOMETRY '

!     1. ALLOCATE
!     -----------

ALLOCATE(GVARGP(NGPTOT))
WRITE(NULOUT,9990) 'GVARGP   ',SIZE(GVARGP),SHAPE(GVARGP)
GVARGP(:)=0.0_JPRB

9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!     2. READ NAMELIST AND CHECK CONSISTENCY
!     --------------------------------------

ISTLAT=1
IENDLAT=NDGENL

NBZONVAR_EW=0
EXPVAR=0.0_JPRB
EVAREPSILON=1.0_JPRB
LEVARGP=.FALSE.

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

NBZONVAR_NS=INT(REAL(NDGLG*NBZONVAR_EW)/REAL(NDLON))

WRITE(NULOUT,*) 'NBZONVAR_EW = ',NBZONVAR_EW,' NBZONVAR_NS = ',NBZONVAR_NS,&
 & ' EXPVAR = ',EXPVAR,' EVAREPSILON = ',EVAREPSILON,' LEVARGP = ',LEVARGP  
WRITE(NULOUT,*) ' ENIL1 = ',ENIL1,' ENIL2 = ',ENIL2,&
 & ' LCORCOSU_AUTO = ',LCORCOSU_AUTO,' LCORCOSU_STAT = ',LCORCOSU_STAT,&
 & ' LCORCOSU_HBAL = ',LCORCOSU_HBAL,' ENILHBAL1 = ',ENILHBAL1,&
 & ' ENILHBAL2 = ',ENILHBAL2,' LSTREAM = ',LSTREAM  

IRESP=0
IF (.NOT.((0.0_JPRB < EVAREPSILON).AND.(EVAREPSILON <= 1.0_JPRB))) THEN
  WRITE(NULOUT,*) 'EVAREPSILON FORBIDDEN VALUE'
  IRESP=1
ELSEIF (.NOT.((0 <= NBZONVAR_EW).AND.(NBZONVAR_EW <= NDLUXG/2))) THEN
  WRITE(NULOUT,*) 'NBZONVAR_EW FORBIDDEN VALUE'
  IRESP=1
ELSEIF (.NOT.((0 <= NBZONVAR_NS).AND.(NBZONVAR_NS <= NDGUXG/2))) THEN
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

!     3. COMPUTE ZVARGP PROJECTION ARRAY: 0 IN THE INTERIOR AND 1 OUTSIDE
!        THE RIM ZONE DEFINED BY NBZONVAR_EW AND _NS
!     ----------------------------------------------

ZVARGP(:,:)=1.0_JPRB
IF(LEVARGP)THEN
  DO JGL=NDGSAG,NDGENG
    ZYY=-999._JPRB
    IF((1<=JGL).AND.(JGL<=NBZONVAR_NS))THEN
      ZYY=REAL(NBZONVAR_NS+1-JGL,JPRB)/REAL(NBZONVAR_NS,JPRB)
    ELSEIF((NBZONVAR_NS<JGL).AND.(JGL<NDGUXG-NBZONVAR_NS+1))THEN
      ZYY=0.0_JPRB
    ELSEIF((NDGUXG-NBZONVAR_NS+1<=JGL).AND.(JGL<=NDGUXG))THEN
      ZYY=REAL(JGL-NDGUXG+NBZONVAR_NS,JPRB)/REAL(NBZONVAR_NS,JPRB)
    ENDIF
    DO JLON=0,NDLSUR
      ZXX=-999._JPRB
      IF((1<=JLON).AND.(JLON<=NBZONVAR_EW))THEN
        ZXX=REAL(NBZONVAR_EW+1-JLON,JPRB)/REAL(NBZONVAR_EW,JPRB)
      ELSEIF((NBZONVAR_EW<JLON).AND.(JLON<NDLUXG-NBZONVAR_EW+1))THEN
        ZXX=0.0_JPRB
      ELSEIF((NDLUXG-NBZONVAR_EW+1<=JLON).AND.(JLON<=NDLUXG))THEN
        ZXX=REAL(JLON-NDLUXG+NBZONVAR_EW,JPRB)/REAL(NBZONVAR_EW,JPRB)
      ENDIF

      IF((ZXX/=-999._JPRB).AND.(ZYY/=-999._JPRB))THEN
        ZVARGPX=(SIN(ZXX*RPI/2.0_JPRB))**EXPVAR
        ZVARGPY=(SIN(ZYY*RPI/2.0_JPRB))**EXPVAR
        ZVARGP(JLON,JGL)=MAX(ZVARGPX,ZVARGPY)
      ENDIF
    ENDDO
  ENDDO
ENDIF

!     3. STORE GLOBAL DM GLOBAL VALUES OF ZVARGP INTO DM-LOCAL GVARGP
!     ---------------------------------------------------------------

IROF=1
DO JGL =ISTLAT,IENDLAT
  IGLG=MYLATS(JGL)
  ISTLON=NSTA(NPTRFLOFF+JGL,MYSETB)
  IENDLON=NSTA(NPTRFLOFF+JGL,MYSETB)+NONL(NPTRFLOFF+JGL,MYSETB)-1

  DO JLON=ISTLON,IENDLON
    GVARGP(IROF)=ZVARGP(JLON,IGLG)*(1.0_JPRB-EVAREPSILON)
    IROF=IROF+1
  ENDDO
ENDDO

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUEVARGP',1,ZHOOK_HANDLE)
END SUBROUTINE SUEVARGP
