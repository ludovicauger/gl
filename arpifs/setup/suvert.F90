#ifdef RS6K
! compiler bug on RS6000
@PROCESS NOOPTIMIZE
#endif
SUBROUTINE SUVERT(YDGEOMETRY)

!**** *SUVERT*  - Routine to initialize vertical coordinate

!     Purpose.
!     --------
!           Initialize the hybrid-cordinate system of the model.

!**   Interface.
!     ----------

!     *CALL* SUVERT
!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------
!        see the modules used above.

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original : 87-10-15

!     Modifications.
!     --------------
!      30-Jun-2008 J. Masek   Auxiliary quantities for SLHD interpolators.
!      15-Sep-2008 K. Yessad  LREGETA -> LREGETA+LVFE_REGETA.
!      31-Mar-2011 M.Hamrud Intruduce NAMVV0 to have the possibility to
!       force reading NAMVV1. This is because of issues with representing
!       the A and B in GRIB1 and GRIB2 (not bit-identicle)
!      G.Mozdzynski (Feb 2011): OOPS cleaning, use of derived type TVAB, TVETA, TVSLETA
!      R. El Khatib 10-Aug-2011 NIOLEVG management
!      K. Yessad (Mar 2012): code reorganisation
!      R. El Khatib 26-Jul-2012 part 1 moved in SUVV1
!      P. Smolikova and J. Vivoda (Oct 2013): new options for VFE-NH
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!      K. Yessad (July 2014): Move some variables.
!      J. Vivoda and P. Smolikova (Sep 2017): new options for VFE-NH
! End Modifications
!-------------------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LREGETA, LVFE_REGETA
USE YOMMP0   , ONLY : LOUTPUT, NPRINTLEV
USE YOMCVER  , ONLY : LVERTFE, LVFE_CENTRI, LVFE_ECMWF, NVFE_ORDER, NVFE_INTERNALS, &
 &                    RVFE_CENTRI
USE YOMVERT  , ONLY : VP00

!-------------------------------------------------------------------------------

IMPLICIT NONE

!-------------------------------------------------------------------------------

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRB) :: ZS(YDGEOMETRY%YRDIMV%NFLEVG+1)
REAL(KIND=JPRB) :: ZP1,ZP2
INTEGER(KIND=JPIM) :: JLEV

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "suvertfe.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUVERT',0,ZHOOK_HANDLE)
ASSOCIATE(YDVAB=>YDGEOMETRY%YRVAB,YDVETA=>YDGEOMETRY%YRVETA,YDVFE=>YDGEOMETRY%YRVFE,YDSTA=>YDGEOMETRY%YRSTA, &
 & YDSTADLR=>YDGEOMETRY%YRSTADLR, &
 & YDLAP=>YDGEOMETRY%YRLAP,YDCSGLEG=>YDGEOMETRY%YRCSGLEG,YDVSPLIP=>YDGEOMETRY%YRVSPLIP,YDVSLETA=>YDGEOMETRY%YRVSLETA, &
 & YDHSLMER=>YDGEOMETRY%YRHSLMER, &
 & YDCSGEOM=>YDGEOMETRY%YRCSGEOM,YDCSGEOM_NB=>YDGEOMETRY%YRCSGEOM_NB,YDGSGEOM=>YDGEOMETRY%YRGSGEOM, &
 & YDGSGEOM_NB=>YDGEOMETRY%YRGSGEOM_NB, YDSPGEOM=>YDGEOMETRY%YSPGEOM)
ASSOCIATE(NFLEVG=>YDGEOMETRY%YRDIMV%NFLEVG, &
  & NIOLEVG=>YDGEOMETRY%YRDIMV%NIOLEVG,YDDIMV=>YDGEOMETRY%YRDIMV)

!*            1. SET UP VERTICAL SYSTEM: YRVETA and VFE OPERATORS.
!             ----------------------------------------------------

IF (NFLEVG > 1) THEN

  DO JLEV=0,NFLEVG
    IF (LREGETA) THEN
      YDVETA%VETAH(JLEV)=REAL(JLEV,JPRB)/REAL(NFLEVG,JPRB)
    ELSE
      YDVETA%VETAH(JLEV)=YDVAB%VALH(JLEV)+YDVAB%VBH(JLEV)
    ENDIF
    IF(JLEV > 0) YDVETA%VETAF(JLEV)=(YDVETA%VETAH(JLEV)+YDVETA%VETAH(JLEV-1))*0.5_JPRB
  ENDDO
  YDVETA%VETAF(0)=YDVETA%VETAH(0) ! equal to zero if the top pressure is zero.
  YDVETA%VETAF(NFLEVG+1)=YDVETA%VETAH(NFLEVG) ! equal to one.

  IF(LVERTFE) THEN
    IF(NIOLEVG /= NFLEVG) THEN
      CALL ABOR1('SUVERT: HANDLING NIOLEVG /= NFLEVG WITH LVERTFE IS NOT YET CODED')
    ENDIF 
    ! half level eta definition for VFE
    IF (LVFE_CENTRI) THEN
      ! centripetal definition
      ZS(1) = 0.0_JPRB
      DO JLEV = 2,NFLEVG+1
        ZP1 = YDVAB%VAH(JLEV-1) + YDVAB%VBH(JLEV-1) * VP00
        ZP2 = YDVAB%VAH(JLEV  ) + YDVAB%VBH(JLEV  ) * VP00
        ZS(JLEV) = ZS(JLEV-1) + (ZP2-ZP1)**RVFE_CENTRI
      ENDDO
      DO JLEV = 1,NFLEVG+1
        YDVETA%VFE_ETAH(JLEV) = ZS(JLEV) / ZS(NFLEVG+1)
      ENDDO
    ELSEIF( LVFE_REGETA )THEN
      ! regular definition
      DO JLEV=0,NFLEVG
        YDVETA%VFE_ETAH(JLEV)=REAL(JLEV,JPRB)/REAL(NFLEVG,JPRB)
      ENDDO
    ELSE
      ! standard definition (so called chordal);
      ! dpi/deta == 1 by definition since A/pref + B = eta
      DO JLEV=0,NFLEVG
        YDVETA%VFE_ETAH(JLEV)=YDVAB%VALH(JLEV)+YDVAB%VBH(JLEV)
      ENDDO
    ENDIF

    ! full level eta definition for VFE
    DO JLEV=1,NFLEVG
      YDVETA%VFE_ETAF(JLEV)=(YDVETA%VFE_ETAH(JLEV)+YDVETA%VFE_ETAH(JLEV-1))*0.5_JPRB
    ENDDO
    YDVETA%VFE_ETAF(0)=YDVETA%VFE_ETAH(0) ! equal to zero if the top pressure is zero.
    YDVETA%VFE_ETAF(NFLEVG+1)=YDVETA%VFE_ETAH(NFLEVG) ! equal to one.
    ! inverse of layers depth for VFE
    DO JLEV=1,NFLEVG
      YDVETA%VFE_RDETAH(JLEV)=1.0_JPRB/(YDVETA%VFE_ETAH(JLEV)-YDVETA%VFE_ETAH(JLEV-1))
    ENDDO

    IF (.NOT.LVFE_ECMWF) THEN
    ! initialize internal knots (first guess)
      IF( MOD(NVFE_ORDER,2) == 0 )THEN
        DO JLEV = 1, NVFE_INTERNALS
          YDVFE%VFE_KNOT(JLEV) = YDVETA%VFE_ETAF(JLEV+1)
        ENDDO
      ELSE
        DO JLEV = 1, NVFE_INTERNALS
          YDVFE%VFE_KNOT(JLEV) = YDVETA%VFE_ETAH(JLEV+1)
        ENDDO
      ENDIF
    ENDIF

    ! check consistency of half and full level layers
    IF (LOUTPUT.AND.NPRINTLEV >= 1) THEN
    WRITE(NULOUT,*) "HALF AND FULL LEVELS CONSISTENCY"
      DO JLEV=1,NFLEVG
        IF (YDVETA%VFE_ETAH(JLEV-1)<YDVETA%VFE_ETAF(JLEV) .AND. &
         & YDVETA%VFE_ETAF(JLEV)<YDVETA%VFE_ETAH(JLEV)) THEN
          WRITE(NULOUT,*) "LEVEL :", JLEV, " OK"
        ELSE
          WRITE(NULOUT,*) "LEVEL :", JLEV, " INCONSISTENCY; CORRECTION OF RELEVANT FULL LEVEL."
          ! YDVETA%VFE_ETAF(JLEV) = 0.5_JPRB*(YDVETA%VFE_ETAH(JLEV) + YDVETA%VFE_ETAH(JLEV-1))
         ENDIF
      ENDDO
    ENDIF

    ! * compute VFE operators (RDERI, RINTE, ...)
    CALL SUVERTFE(YDGEOMETRY)
  ENDIF

  IF (LOUTPUT.AND.NPRINTLEV >= 1) THEN
    WRITE(NULOUT,*) ''
    WRITE(NULOUT,*) ' * ETA at half levels:'
    WRITE(UNIT=NULOUT,FMT='(1X,''JLEV'',1X,5X,''     ETA            '')')
    DO JLEV=0,NFLEVG
      WRITE(UNIT=NULOUT,FMT='(1X,I3,2X,(5X,F20.10))')JLEV,YDVETA%VETAH(JLEV)
    ENDDO
    IF (LVERTFE) THEN
      WRITE(NULOUT,*) ''
      WRITE(NULOUT,*) ' * VFE_ETA at half levels:'
      WRITE(UNIT=NULOUT,FMT='(1X,''JLEV'',1X,5X,''     VFE_ETAH       '')')
      DO JLEV=0,NFLEVG
        WRITE(UNIT=NULOUT,FMT='(1X,I3,2X,(5X,F20.10))')JLEV,YDVETA%VFE_ETAH(JLEV)
      ENDDO
      WRITE(NULOUT,*) ''
      WRITE(NULOUT,*) ' * VFE_ETA at full levels:'
      WRITE(UNIT=NULOUT,FMT='(1X,''JLEV'',1X,5X,''     VFE_ETAF       '')')
      DO JLEV=1,NFLEVG
        WRITE(UNIT=NULOUT,FMT='(1X,I3,2X,(5X,F20.10))')JLEV,YDVETA%VFE_ETAF(JLEV)
      ENDDO
    ENDIF
  ENDIF

ELSE

  !*  Set-up vertical system for 2D models (coherence with SUOPH)
  YDVETA%VETAF(0)=0._JPRB
  YDVETA%VETAF(1)=0.5_JPRB
  YDVETA%VETAF(2)=1.0_JPRB
  DO JLEV=0,1
    YDVETA%VETAH(JLEV)=YDVAB%VALH(JLEV)+YDVAB%VBH(JLEV)
  ENDDO

ENDIF

!     ------------------------------------------------------------------

!*            2. SET UP VERTICAL SYSTEM: YRVAB.
!             ---------------------------------

IF(NFLEVG > 1 .AND. LVERTFE) THEN

  CALL SUVFE_ADJUST_AB(YDGEOMETRY)

ELSEIF (NFLEVG > 1 .AND. .NOT.LVERTFE) THEN

  ! attributes VDELA, VAF, VBF are not used in this case.
  DO JLEV=1,NFLEVG
    YDVAB%VC(JLEV)=YDVAB%VAH(JLEV)*YDVAB%VBH(JLEV-1)-YDVAB%VAH(JLEV-1)*YDVAB%VBH(JLEV)
    YDVAB%VDELB(JLEV)=YDVAB%VBH(JLEV)-YDVAB%VBH(JLEV-1)
  ENDDO

ELSE

  !*  Set-up vertical system for 2D models (coherence with SUOPH)
  ! attributes VC, VDELA, VDELB, VAF, VBF are not used in this case.
  YDVAB%VAH(0)=0._JPRB
  YDVAB%VAH(1)=0._JPRB
  YDVAB%VALH(0)=0._JPRB
  YDVAB%VALH(1)=0._JPRB
  YDVAB%VBH (0)=0._JPRB
  YDVAB%VBH (1)=1._JPRB

ENDIF

IF (LOUTPUT) THEN

  WRITE(NULOUT,*) ''
  WRITE(NULOUT,*) ' * A and B at half levels:'
  WRITE(UNIT=NULOUT,FMT='(1X,''JLEV'',1X,&
   & 5X,''     ALPHA          '',&
   & 5X,''     B              '',&
   & 5X,''     A              '')')  

  DO JLEV=0,NFLEVG
    WRITE(UNIT=NULOUT,FMT='(1X,I3,2X,3(5X,F20.10))')&
     & JLEV,YDVAB%VALH(JLEV),YDVAB%VBH(JLEV),YDVAB%VAH(JLEV)  
  ENDDO

  IF (LVERTFE) THEN
    WRITE(NULOUT,*) ''
    WRITE(NULOUT,*) ' * A and B at full levels:'
    WRITE(UNIT=NULOUT,FMT='(1X,''JLEV'',1X,&
     & 5X,''     B              '',&
     & 5X,''     A              '')')

    DO JLEV=1,NFLEVG
      WRITE(UNIT=NULOUT,FMT='(1X,I3,2X,2(5X,F20.10))')&
       & JLEV,YDVAB%VBF(JLEV),YDVAB%VAF(JLEV)  
    ENDDO
  ENDIF

ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUVERT',1,ZHOOK_HANDLE)
END SUBROUTINE SUVERT

!-------------------------------------------------------
! externalized VFE computation of A and B on full levels
! and VDELB and VDELA
!-------------------------------------------------------

SUBROUTINE SUVFE_ADJUST_AB(YDGEOMETRY)

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LVFE_REGETA
USE YOMCVER  , ONLY : LVFE_CENTRI, LVFE_ECMWF, NVFE_INTBC
USE YOMLUN   , ONLY : NULOUT
USE YOMVERT  , ONLY : VP00

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRB) :: ZVALH(0:YDGEOMETRY%YRDIMV%NIOLEVG)
REAL(KIND=JPRB) :: ZVBH (0:YDGEOMETRY%YRDIMV%NIOLEVG)
REAL(KIND=JPRB) :: ZIN  (0:YDGEOMETRY%YRDIMV%NFLEVG+1)
REAL(KIND=JPRB) :: ZVBF (YDGEOMETRY%YRDIMV%NFLEVG+1)

INTEGER(KIND=JPIM) :: JLEV, IREF, JIT, JITM
REAL(KIND=JPRB)    :: ZFAC, ZDETA

#include "verdisint.intfb.h"

IF (LHOOK) CALL DR_HOOK('SUVFE_ADJUST_AB',0,ZHOOK_HANDLE)
ASSOCIATE(YDVAB=>YDGEOMETRY%YRVAB,YDVETA=>YDGEOMETRY%YRVETA,YDVFE=>YDGEOMETRY%YRVFE)
ASSOCIATE(NFLEVG=>YDGEOMETRY%YRDIMV%NFLEVG, NIOLEVG=>YDGEOMETRY%YRDIMV%NIOLEVG)

DO JLEV=1,NFLEVG
  YDVAB%VDELB(JLEV)=YDVAB%VBH(JLEV)-YDVAB%VBH(JLEV-1)
  ZVBH(JLEV)=YDVAB%VDELB(JLEV)*YDVETA%VFE_RDETAH(JLEV)
  YDVAB%VDELA(JLEV)=YDVAB%VAH(JLEV)-YDVAB%VAH(JLEV-1)
ENDDO
ZIN(0) = 0.0_JPRB
ZIN(1:NFLEVG) = ZVBH(1:NFLEVG)
ZIN(NFLEVG+1) = 0.0_JPRB
CALL VERDISINT(YDVFE,'ITOP','11',1,1,1,NFLEVG,ZIN,ZVBF)

! NORMALIZE VDELB
DO JLEV=1,NFLEVG
  YDVAB%VDELB(JLEV)=YDVAB%VDELB(JLEV)/ZVBF(NFLEVG+1)
  ZVBH(JLEV)=YDVAB%VDELB(JLEV)*YDVETA%VFE_RDETAH(JLEV)
ENDDO

! COMPUTE FULL LEVEL VBF INTEGRATING dB/dETA (in ZVBH)
ZIN(0)=0.0_JPRB
ZIN(1:NFLEVG)=ZVBH(1:NFLEVG)
ZIN(NFLEVG+1)=0.0_JPRB
CALL VERDISINT(YDVFE,'ITOP','11',1,1,1,NFLEVG,ZIN,ZVBF)
DO JLEV=1,NFLEVG
  YDVAB%VBF(JLEV)=ZVBF(JLEV)
ENDDO
WRITE(NULOUT,*) ''
WRITE(NULOUT,*) ' INTEGRAL OF VDELB=',ZVBF(NFLEVG+1)

!------------------------------------
! COMPUTE VDELA
!------------------------------------
IF (LVFE_ECMWF.OR.(NVFE_INTBC<=1)) THEN
  JITM=3
ELSE
  JITM=10
ENDIF
IF(.NOT.(LVFE_REGETA.OR.LVFE_CENTRI))THEN
  DO JLEV=1,NFLEVG
    ZDETA = YDVETA%VFE_RDETAH(JLEV)
    YDVAB%VDELA(JLEV)= VP00/ZDETA*(1.0_JPRB-YDVAB%VDELB(JLEV)*ZDETA)
    ZVBH(JLEV)=YDVAB%VDELA(JLEV)*YDVETA%VFE_RDETAH(JLEV)
  ENDDO
  WRITE(NULOUT,*) "VDELA adjusted to keep dpi/deta=1"
ELSE
  IREF = 0
  ! ITERATIVE SEARCH FOR CONSISTENT PROFILE OF A
  ! Integral(A,{eta,0,1}) must be 0
  DO JIT=1,JITM
    DO JLEV=1,NFLEVG
      ZVBH(JLEV)=YDVAB%VDELA(JLEV)*YDVETA%VFE_RDETAH(JLEV)
      IF(YDVAB%VDELA(JLEV) < 0.0_JPRB) THEN
        IF(JLEV==1) THEN
          IREF=1
        ELSEIF(YDVAB%VDELA(JLEV-1)>=0._JPRB.AND.IREF==0) THEN
          IREF=JLEV
         ENDIF
      ENDIF
    ENDDO
    IF( IREF > 0 )THEN
      ZIN(0) = 0.0_JPRB
      ZIN(1:NFLEVG) = ZVBH(1:NFLEVG)
      ZIN(NFLEVG+1) = 0.0_JPRB
      CALL VERDISINT(YDVFE,'ITOP','11',1,1,1,NFLEVG,ZIN,ZVBF)
      WRITE(NULOUT,*) ' ITERATION ',JIT,', INTEGRAL OF VDELA=',ZVBF(NFLEVG+1)
      ZFAC=ZVBF(IREF)/(ZVBF(IREF)-ZVBF(NFLEVG+1))
      DO JLEV=1,IREF
        YDVAB%VDELA(JLEV)=YDVAB%VDELA(JLEV)/ZFAC
        ZVBH(JLEV)=YDVAB%VDELA(JLEV)*YDVETA%VFE_RDETAH(JLEV)
      ENDDO
    ENDIF
  ENDDO
ENDIF

ZIN(0) = 0.0_JPRB
ZIN(1:NFLEVG) = ZVBH(1:NFLEVG)
ZIN(NFLEVG+1) = 0.0_JPRB
CALL VERDISINT(YDVFE,'ITOP','11',1,1,1,NFLEVG,ZIN,ZVBF)
WRITE(NULOUT,*) ' AFTER ADJUSTING, INTEGRAL OF VDELA=',ZVBF(NFLEVG+1)
DO JLEV=1,NFLEVG
  YDVAB%VAF(JLEV)=ZVBF(JLEV)
ENDDO

ZIN(0)=0.0_JPRB
DO JLEV=1,NFLEVG
  ZIN(JLEV)=1.0_JPRB
ENDDO
ZIN(NFLEVG+1)=0.0_JPRB
CALL VERDISINT(YDVFE,'ITOP','11',1,1,1,NFLEVG,ZIN,ZVALH)
WRITE(NULOUT,*) ' INTEGRAL OF 1.=',ZVALH(NFLEVG)

DO JLEV=1,NFLEVG
  YDVAB%VC(JLEV)=YDVAB%VAH(JLEV)*YDVAB%VBH(JLEV-1)-YDVAB%VAH(JLEV-1)*YDVAB%VBH(JLEV)
ENDDO

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUVFE_ADJUST_AB',1,ZHOOK_HANDLE)
END SUBROUTINE SUVFE_ADJUST_AB

