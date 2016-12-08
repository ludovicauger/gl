SUBROUTINE SUEGEM1B(YDGEOMETRY)

!**** *SUEGEM1B*  - Initialize geometry parameters in LAM models: part 1b

!     Purpose.
!     --------
!        Initialize geometry and biperiodicisation keys: part 1b
!        LAM version of SUGEM1B.

!        Initialize some quantities of YOMGEM:
!         * part 1: R4JP,RC2P1,RC2M1,RCOR0,RCOR1
!         * part 2: NLOEN,NMEN
!         * part 3: NSTAGP,NTSTAGP
!         * Part 4: RDELXN.

!**   Interface.
!     ----------
!        *CALL* *SUEGEM1B

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        None

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!      Sylvie Malardel and Andras Horanyi *COMPAS/GMAP MICECO*
!      Original : 92-02-24
!      Initial name: SUEGEO2

!     Modifications.
!     --------------
!      S. Ivatek-S. 07-04-10 Initialisation for NEC
!      01-Aug-2007 J. Masek  Fix for SLHD in vertical plane 2D model.
!      K. Yessad (Jan 2010): remove useless variables.
!      K. Yessad (Jan 2011): new architecture for LBC modules and set-up.
!      K. Yessad (Jul 2011): SLHDP, GSGEOM and CSGEOM now in SUEBIG.
!      K. Yessad (Dec 2011): renaming into SUEGEM1B; make it the mirror of SUGEM1B.
!      B. Bochenek 15-04-2013 - Phasing cy40, coherence with modified modules
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!      B. Bochenek (Apr 2015): Phasing: move some variables.
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!      K. Yessad (Dec 2016): Prune obsolete options.
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCST   , ONLY : RPI
USE YOMCT0   , ONLY : LALLOPR
USE YOMLUN   , ONLY : NULOUT
USE YOMMP0   , ONLY : LOUTPUT, MYSETW, MY_REGION_EW, NPRINTLEV

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
INTEGER(KIND=JPIM) :: IENDL, IENDLAT, IGLG, IGLGLO,&
 & IROF, IROFT,  ISTAL, ISTALAT, IU, JGL
LOGICAL :: LLP

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUEGEM1B',0,ZHOOK_HANDLE)

ASSOCIATE( &
 & R4JP=>YDGEOMETRY%YRGEM%R4JP, RDELXN=>YDGEOMETRY%YRGEM%RDELXN, NLOENG=>YDGEOMETRY%YRGEM%NLOENG, &
 & RC2M1=>YDGEOMETRY%YRGEM%RC2M1, RC2P1=>YDGEOMETRY%YRGEM%RC2P1, RCOR1=>YDGEOMETRY%YRGEM%RCOR1, &
 & RCOR0=>YDGEOMETRY%YRGEM%RCOR0, NMENG=>YDGEOMETRY%YRGEM%NMENG, NMEN=>YDGEOMETRY%YRGEM%NMEN, &
 & NLOEN=>YDGEOMETRY%YRGEM%NLOEN, &
 & NSTAGP=>YDGEOMETRY%YRGEM%NSTAGP, NTSTAGP=>YDGEOMETRY%YRGEM%NTSTAGP, &
 & NDGLG=>YDGEOMETRY%YRDIM%NDGLG, NDGLL=>YDGEOMETRY%YRDIM%NDGLL, &
 & NDGENL=>YDGEOMETRY%YRDIM%NDGENL, NDLON=>YDGEOMETRY%YRDIM%NDLON, NDLUNL=>YDGEOMETRY%YRDIM%NDLUNL, &
 & NDLUXL=>YDGEOMETRY%YRDIM%NDLUXL, NDGUXG=>YDGEOMETRY%YRDIM%NDGUXG, &
 & NPTRFLOFF=>YDGEOMETRY%YRMP%NPTRFLOFF, NONL=>YDGEOMETRY%YRMP%NONL, NPTRLS=>YDGEOMETRY%YRMP%NPTRLS, &
 & MYLATS=>YDGEOMETRY%YRMP%MYLATS, &
 & EDELX=>YDGEOMETRY%YREGEO%EDELX, EDELY=>YDGEOMETRY%YREGEO%EDELY)
!     ------------------------------------------------------------------

!*       1.     Initialize constants
!                --------------------

! k.y.: .NOT.LELAM counterpart of this piece of code is in part 1 of SUGEM1B

R4JP   = REAL(NDGLG,JPRB)/RPI ! should not be used in LAM models
RC2P1  = 2.0_JPRB             ! should not be used in LAM models
RC2M1  = 0.0_JPRB             ! should not be used in LAM models
RCOR0  = 0.0_JPRB
RCOR1  = 0.0_JPRB
IF (LOUTPUT) THEN
  WRITE(NULOUT,'('' FAILE - SAFE VARIABLES IN ALADIN: '')')
  WRITE(NULOUT,'('' R4JP  = '',E14.7,'' RC2P1 = '',E14.7,&
   & '' RC2M1  = '',E14.7)') R4JP, RC2P1, RC2M1
  WRITE(NULOUT,'('' RCOR0 = '',E14.7,'' RCOR1 = '',E14.7)') RCOR0,RCOR1
ENDIF

!     ------------------------------------------------------------------

!*       2.    Initialize NLOEN, NMEN.
!              -----------------------

! ky: .NOT.LELAM counterpart of these calculations is in part 2 of SUGEM1B.

ISTAL=1
IENDL=NDGLL

! * Compute NMEN and NLOEN:
DO JGL=ISTAL,IENDL
  IGLGLO = NPTRLS(MYSETW)+JGL-1
  NMEN(JGL)=NMENG(IGLGLO)
  NLOEN(JGL)=NLOENG(IGLGLO)
ENDDO

! * Print NLOEN, NMEN.
IF (LOUTPUT.AND.NPRINTLEV >= 1) THEN
  WRITE(UNIT=NULOUT,FMT='('' (JGL,NLOEN,NMEN) '')')
  WRITE(UNIT=NULOUT,FMT='(8(1X,''('',I4,I4,I4,'')''))')&
   & (JGL,NLOEN(JGL),NMEN(JGL),JGL=ISTAL,IENDL)  
ENDIF

!     ------------------------------------------------------------------

!*       3.     Compute NSTAGP and NTSTAGP
!               --------------------------

! ky: .NOT.LELAM counterpart of these calculations is in part 3 of SUGEM1B.
!     NTSTAGP is ignored (useless) in global models.

ISTALAT=1
IENDLAT=NDGENL

LLP = NPRINTLEV >= 1.OR. LALLOPR
IU = NULOUT
ALLOCATE(YDGEOMETRY%YRGEM%NSTAGP(ISTALAT:IENDLAT))
IF(LLP)WRITE(IU,'(1X,"ARRAY ",A10," ALLOCATED ",8I8)') 'NSTAGP   ',SIZE(YDGEOMETRY%YRGEM%NSTAGP ),SHAPE(YDGEOMETRY%YRGEM%NSTAGP )
ALLOCATE(YDGEOMETRY%YRGEM%NTSTAGP(ISTALAT:IENDLAT))
IF(LLP)WRITE(IU,'(1X,"ARRAY ",A10," ALLOCATED ",8I8)') 'NTSTAGP ',SIZE(YDGEOMETRY%YRGEM%NTSTAGP ), &
 & SHAPE(YDGEOMETRY%YRGEM%NTSTAGP )
! * Compute NSTAGP:
IROF=1
DO JGL=ISTALAT,IENDLAT
  IGLG=MYLATS(JGL)
  IF (NONL(NPTRFLOFF+JGL,MY_REGION_EW) > 0) THEN
    YDGEOMETRY%YRGEM%NSTAGP(JGL)=IROF
    IF (IGLG <= NDGUXG) THEN
      IROF=IROF+NDLUXL(NPTRFLOFF+JGL,MY_REGION_EW)-NDLUNL(NPTRFLOFF+JGL,MY_REGION_EW)+1
    ELSE
      IROF=IROF+NONL(NPTRFLOFF+JGL,MY_REGION_EW)
    ENDIF
  ELSE
    YDGEOMETRY%YRGEM%NSTAGP(JGL)=0
  ENDIF
ENDDO

! * Compute NTSTAGP:
IROFT=1
DO JGL=ISTALAT,IENDLAT
  IGLG=MYLATS(JGL)
  IF (NONL(NPTRFLOFF+JGL,MY_REGION_EW) > 0) THEN
    YDGEOMETRY%YRGEM%NTSTAGP(JGL)=IROFT
    IROFT=IROFT+NONL(NPTRFLOFF+JGL,MY_REGION_EW)
  ELSE
    YDGEOMETRY%YRGEM%NTSTAGP(JGL)=0
  ENDIF
ENDDO

IF (LOUTPUT.AND.NPRINTLEV >= 1) THEN
  WRITE(UNIT=NULOUT,FMT='('' NSTAGP'')')
  WRITE(UNIT=NULOUT,FMT='(24(1X,I6))')(YDGEOMETRY%YRGEM%NSTAGP(JGL),JGL=ISTALAT,IENDLAT)
  WRITE(UNIT=NULOUT,FMT='('' NTSTAGP'')')
  WRITE(UNIT=NULOUT,FMT='(24(1X,I6))')(YDGEOMETRY%YRGEM%NTSTAGP(JGL),JGL=ISTALAT,IENDLAT)
ENDIF

!     ------------------------------------------------------------------

!*       4.     Compute RDELXN
!               --------------

RDELXN=MIN(EDELX,EDELY)
WRITE(UNIT=NULOUT,FMT='(A,E16.7)') ' RDELXN= ',RDELXN

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUEGEM1B',1,ZHOOK_HANDLE)
END SUBROUTINE SUEGEM1B
