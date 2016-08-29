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
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      Modified : 04-11-15 by K. YESSAD: add printings for VAF and VBF.
!      15-Feb-2005 K. Yessad  add variable TOPPRES.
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
! End Modifications
!-------------------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMDIMV  , ONLY : TDIMV
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LREGETA, LVFE_REGETA
USE YOMMP0   , ONLY : LOUTPUT, NPRINTLEV
USE YOMCVER  , ONLY : LVERTFE, LVFE_CENTRI, LVFE_VDA, RVFE_CENTRI, LVFE_INTB
USE YOMVERT  , ONLY : VP00

!-------------------------------------------------------------------------------

IMPLICIT NONE

!-------------------------------------------------------------------------------

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
REAL(KIND=JPRB) :: ZVALH(0:YDGEOMETRY%YRDIMV%NIOLEVG), ZVBH(0:YDGEOMETRY%YRDIMV%NIOLEVG)
REAL(KIND=JPRB) :: ZVBF(YDGEOMETRY%YRDIMV%NFLEVG+1)
REAL(KIND=JPRB) :: ZZD(0:YDGEOMETRY%YRDIMV%NFLEVG),ZP1,ZP2,ZPOWER_CENTRI
REAL(KIND=JPRB) :: ZIN(0:YDGEOMETRY%YRDIMV%NFLEVG+1)
REAL(KIND=JPRB), ALLOCATABLE :: ZKNOT(:)

INTEGER(KIND=JPIM) :: IORDER, ILEVEL, J, ID

INTEGER(KIND=JPIM) :: IREF, JLEV, JIT

REAL(KIND=JPRB) :: ZFAC
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "suvertfe.intfb.h"
#include "suvfe_knot.intfb.h"
#include "verint.intfb.h"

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
!*            2. SET UP VERTICAL SYSTEM: YRVETA and VFE OPERATORS.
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
    IF (LVFE_CENTRI) THEN
      ! ZPOWER_CENTRI=1.0 => original LVFE_REGETA=F formulation
      ! ZPOWER_CENTRI=0.0 => original LVFE_REGETA=T formulation
      ZPOWER_CENTRI=RVFE_CENTRI
      ZZD(0) = 0.0_JPRB
      DO JLEV = 1,NFLEVG
        ZP1=(YDVAB%VALH(JLEV  )+YDVAB%VBH(JLEV  ))*VP00
        ZP2=(YDVAB%VALH(JLEV-1)+YDVAB%VBH(JLEV-1))*VP00
        ZZD(JLEV)=ZZD(JLEV-1)+(ZP1-ZP2)**ZPOWER_CENTRI
      ENDDO
    ENDIF
    DO JLEV=0,NFLEVG
      IF (LVFE_REGETA) THEN
        YDVETA%VFE_ETAH(JLEV)=REAL(JLEV,JPRB)/REAL(NFLEVG,JPRB)
      ELSE
        IF (LVFE_CENTRI) THEN
          ! centripetal definition with respect to pressure
          YDVETA%VFE_ETAH(JLEV)=ZZD(JLEV)/ZZD(NFLEVG)
        ELSE
          YDVETA%VFE_ETAH(JLEV)=YDVAB%VALH(JLEV)+YDVAB%VBH(JLEV)
        ENDIF
      ENDIF
      IF(JLEV > 0) YDVETA%VFE_ETAF(JLEV)=(YDVETA%VFE_ETAH(JLEV)+YDVETA%VFE_ETAH(JLEV-1))*0.5_JPRB
    ENDDO
    YDVETA%VFE_ETAF(0)=YDVETA%VFE_ETAH(0) ! equal to zero if the top pressure is zero.
    YDVETA%VFE_ETAF(NFLEVG+1)=YDVETA%VFE_ETAH(NFLEVG) ! equal to one.
    DO JLEV=1,NFLEVG
      YDVETA%VFE_RDETAH(JLEV)=1.0_JPRB/(YDVETA%VFE_ETAH(JLEV)-YDVETA%VFE_ETAH(JLEV-1))
    ENDDO

    IF( LVFE_VDA )THEN

      IORDER = 4
      ILEVEL = NFLEVG + 2

      ALLOCATE( ZKNOT(ILEVEL + IORDER) )

      YDVETA%VFE_ETAF_VDA(0)        = 0.0_JPRB
      YDVETA%VFE_ETAF_VDA(1:NFLEVG) = YDVETA%VFE_ETAF(1:NFLEVG)
      YDVETA%VFE_ETAF_VDA(NFLEVG+1) = 1.0_JPRB

      CALL SUVFE_KNOT(2,ILEVEL,IORDER,ILEVEL,YDVETA%VFE_ETAF_VDA,ZKNOT)

      ! redefine full levels using variation diminishing approach
      ID = IORDER - 1
      YDVETA%VFE_ETAF = 0.0_JPRB
      DO JLEV = 1,NFLEVG
        DO J = 1,ID
          YDVETA%VFE_ETAF(JLEV)=YDVETA%VFE_ETAF(JLEV)+ZKNOT(JLEV+J+1)
        ENDDO
        YDVETA%VFE_ETAF(JLEV)=YDVETA%VFE_ETAF(JLEV)/REAL(ID,JPRB)
      ENDDO

      IF (LOUTPUT.AND.NPRINTLEV >= 1) THEN
        WRITE(NULOUT,*) ' Print JLEV, VFE_ETAF_VDA, ZKNOT:'
        DO JLEV=1,ILEVEL+IORDER
          WRITE(NULOUT,'(1X,I3,2F20.10)') JLEV,YDVETA%VFE_ETAF_VDA(JLEV),ZKNOT(JLEV)
        ENDDO
      ENDIF

      ! redefine VFE_ETAH for consistency
      YDVETA%VFE_ETAH(0) = 0.0_JPRB
      YDVETA%VFE_ETAH(NFLEVG) = 1.0_JPRB
      DO JLEV=1,NFLEVG-1
        YDVETA%VFE_ETAH(JLEV) = 0.5_JPRB * ( YDVETA%VFE_ETAF(JLEV) + YDVETA%VFE_ETAF(JLEV+1) )
      ENDDO

      DEALLOCATE(ZKNOT)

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

!*            3. SET UP VERTICAL SYSTEM: YRVAB.
!             ---------------------------------

IF(NFLEVG > 1 .AND. LVERTFE) THEN

  DO JLEV=1,NFLEVG
    YDVAB%VDELB(JLEV)=YDVAB%VBH(JLEV)-YDVAB%VBH(JLEV-1)
    ZVBH(JLEV)=YDVAB%VDELB(JLEV)*YDVETA%VFE_RDETAH(JLEV)
    YDVAB%VDELA(JLEV)=YDVAB%VAH(JLEV)-YDVAB%VAH(JLEV-1)
  ENDDO

  IF ( LVFE_INTB ) THEN
    ZIN(0) = 0.0_JPRB
    ZIN(1:NFLEVG) = ZVBH(1:NFLEVG)
    ZIN(NFLEVG+1) = 0.0_JPRB
    CALL VERINT(1,1,1,NFLEVG+2,NFLEVG+1,YDVFE%RINTBF11,ZIN,ZVBF,0)
  ELSE
    CALL VERINT(1,1,1,NFLEVG,NFLEVG+1,YDVFE%RINTE,ZVBH(1),ZVBF,0)
  ENDIF

  ! NORMALIZE VDELB
  DO JLEV=1,NFLEVG
    YDVAB%VDELB(JLEV)=YDVAB%VDELB(JLEV)/ZVBF(NFLEVG+1)
    ZVBH(JLEV)=YDVAB%VDELB(JLEV)*YDVETA%VFE_RDETAH(JLEV)
  ENDDO
  IF ( LVFE_INTB ) THEN
    ZIN(0) = 0.0_JPRB
    ZIN(1:NFLEVG) = ZVBH(1:NFLEVG)
    ZIN(NFLEVG+1) = 0.0_JPRB
    CALL VERINT(1,1,1,NFLEVG+2,NFLEVG+1,YDVFE%RINTBF11,ZIN,ZVBF,0)
  ELSE
    CALL VERINT(1,1,1,NFLEVG,NFLEVG+1,YDVFE%RINTE,ZVBH(1),ZVBF,0)
  ENDIF
  DO JLEV=1,NFLEVG
    YDVAB%VBF(JLEV)=ZVBF(JLEV)
  ENDDO
  WRITE(NULOUT,*) ''
  WRITE(NULOUT,*) ' INTEGRAL OF VDELB=',ZVBF(NFLEVG+1)

  ! CHECK VDELA
  IREF = 0
  DO JIT=1,3
    DO JLEV=1,1
      ZVBH(JLEV)=YDVAB%VDELA(JLEV)*YDVETA%VFE_RDETAH(JLEV)
      IF(YDVAB%VDELA(JLEV) < 0.0_JPRB) IREF=JLEV
    ENDDO
    DO JLEV=2,NFLEVG
      ZVBH(JLEV)=YDVAB%VDELA(JLEV)*YDVETA%VFE_RDETAH(JLEV)
      IF(YDVAB%VDELA(JLEV) < 0.0_JPRB .AND. YDVAB%VDELA(JLEV-1) >= 0.0_JPRB) IREF=JLEV
    ENDDO
    IF( IREF > 0 )THEN
      IF ( LVFE_INTB ) THEN
        ZIN(0) = 0.0_JPRB
        ZIN(1:NFLEVG) = ZVBH(1:NFLEVG)
        ZIN(NFLEVG+1) = 0.0_JPRB
        CALL VERINT(1,1,1,NFLEVG+2,NFLEVG+1,YDVFE%RINTBF11,ZIN,ZVBF,0)
      ELSE
        CALL VERINT(1,1,1,NFLEVG,NFLEVG+1,YDVFE%RINTE,ZVBH(1),ZVBF,0)
      ENDIF
      WRITE(NULOUT,*) ' ITERATION ',JIT,', INTEGRAL OF VDELA=',ZVBF(NFLEVG+1)
      ZFAC=ZVBF(IREF)/(ZVBF(IREF)-ZVBF(NFLEVG+1))
      DO JLEV=1,IREF
        YDVAB%VDELA(JLEV)=YDVAB%VDELA(JLEV)/ZFAC
        ZVBH(JLEV)=YDVAB%VDELA(JLEV)*YDVETA%VFE_RDETAH(JLEV)
      ENDDO
    ENDIF
  ENDDO
  IF ( LVFE_INTB ) THEN
    ZIN(0) = 0.0_JPRB
    ZIN(1:NFLEVG) = ZVBH(1:NFLEVG)
    ZIN(NFLEVG+1) = 0.0_JPRB
    CALL VERINT(1,1,1,NFLEVG+2,NFLEVG+1,YDVFE%RINTBF11,ZIN,ZVBF,0)
  ELSE
    CALL VERINT(1,1,1,NFLEVG,NFLEVG+1,YDVFE%RINTE,ZVBH(1),ZVBF,0)
  ENDIF
  WRITE(NULOUT,*) ' AFTER ADJUSTING, INTEGRAL OF VDELA=',ZVBF(NFLEVG+1)
  DO JLEV=1,NFLEVG
    YDVAB%VAF(JLEV)=ZVBF(JLEV)
  ENDDO

  DO JLEV=1,NFLEVG
    ZVBH(JLEV)=1.0_JPRB
  ENDDO
  IF ( LVFE_INTB ) THEN
    ZIN(0) = 0.0_JPRB
    ZIN(1:NFLEVG) = ZVBH(1:NFLEVG)
    ZIN(NFLEVG+1) = 0.0_JPRB
    CALL VERINT(1,1,1,NFLEVG+2,NFLEVG+1,YDVFE%RINTBF11,ZIN,ZVALH,0)
  ELSE
    CALL VERINT(1,1,1,NFLEVG,NFLEVG+1,YDVFE%RINTE,ZVBH(1),ZVALH,0)
  ENDIF
  WRITE(NULOUT,*) ' INTEGRAL OF 1.=',ZVALH(NFLEVG)

  DO JLEV=1,NFLEVG
    YDVAB%VC(JLEV)=YDVAB%VAH(JLEV)*YDVAB%VBH(JLEV-1)-YDVAB%VAH(JLEV-1)*YDVAB%VBH(JLEV)
  ENDDO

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
