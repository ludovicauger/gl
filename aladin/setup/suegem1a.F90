SUBROUTINE SUEGEM1A(YDGEOMETRY)

!**** *SUEGEM1A*  - Initialize geometry parameters in LAM models: part 1a

!     Purpose.
!     --------
!        Initialize geometry: compute NMENG and NDGLU in LAM models.
!        LAM version of SUGEM1A.

!**   Interface.
!     ----------
!        *CALL* *SUEGEM1A

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!      Sylvie Malardel and Andras Horanyi *COMPAS/GMAP MICECO*
!      Original : 92-02-24
!      Initial name: SUEGEO1

!     Modifications.
!     --------------
!      C. Fischer & J.D. Gril 02-04-16 : Improve new EGGX calls
!      O.Spaniel    : 03-04-15 cleaning-a same named entity from modules
!      R. El Khatib : 04-08-06 Initialize RNLGINC
!      J-D Gril : 04-11-16  calls modif. for Mercator Rotated/tilted
!      S. Ivatek-Sahdan : 04-12-03 Initialization of ERPK for LAT-LON e923
!      F. Bouyssel 05-03-01: REFLRHC
!      J-D Gril : 06-01-31 Initialization at 0,0 of ELAT0,ELON0 for latlon Clim Files
!      K. Yessad (Dec 2011): renaming into SUEGEM1A; make it the mirror of SUGEM1A.
!      D. Degrauwe  : Feb 2012 alternative extension zone (E')
!      K. Yessad (July 2012): namelist variables in SUEGEM_NAML.
!      B. Bochenek (Apr 2015): Phasing: move some variables.
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : LALLOPR  ,LRETCFOU, LWRTCFOU
USE YOMMP0   , ONLY : LOUTPUT  ,NPRINTLEV
USE YOMLUN   , ONLY : NULOUT

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
INTEGER(KIND=JPIM) :: ISGL, IISMAX, JGL, JM
INTEGER(KIND=JPIM) :: IDGLU(0:YDGEOMETRY%YRDIM%NMSMAX,YDGEOMETRY%YRDIM%NDGSAG:YDGEOMETRY%YRDIM%NDGNH)
LOGICAL :: LLP

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUEGEM1A',0,ZHOOK_HANDLE)

ASSOCIATE(NDGNH=>YDGEOMETRY%YRDIM%NDGNH, NDGSAG=>YDGEOMETRY%YRDIM%NDGSAG, &
 & NDGENG=>YDGEOMETRY%YRDIM%NDGENG, NMSMAX=>YDGEOMETRY%YRDIM%NMSMAX)

!     ------------------------------------------------------------------

!*       0.    Allocations (moved from SUALLO)
!              -------------------------------

LLP = NPRINTLEV >= 1.OR. LALLOPR
IISMAX = NMSMAX

ALLOCATE(YDGEOMETRY%YRGEM%NMEN   (NDGSAG:NDGENG))
IF(LLP)WRITE(NULOUT,9) 'NMEN     ',SIZE(YDGEOMETRY%YRGEM%NMEN     ),SHAPE(YDGEOMETRY%YRGEM%NMEN     )
IF (LRETCFOU.OR.LWRTCFOU) THEN
  ALLOCATE(YDGEOMETRY%YRGEM%NMENTC (NDGSAG:NDGENG))
  IF(LLP)WRITE(NULOUT,9) 'NMENTC   ',SIZE(YDGEOMETRY%YRGEM%NMENTC   ),SHAPE(YDGEOMETRY%YRGEM%NMENTC   )
ENDIF
ALLOCATE(YDGEOMETRY%YRGEM%NMENG  (NDGSAG:NDGENG))
IF(LLP)WRITE(NULOUT,9) 'NMENG    ',SIZE(YDGEOMETRY%YRGEM%NMENG    ),SHAPE(YDGEOMETRY%YRGEM%NMENG    )
ALLOCATE(YDGEOMETRY%YRGEM%NDGLU  (0:IISMAX))
IF(LLP)WRITE(NULOUT,9) 'NDGLU    ',SIZE(YDGEOMETRY%YRGEM%NDGLU    ),SHAPE(YDGEOMETRY%YRGEM%NDGLU    )

!     ------------------------------------------------------------------

!*       1.   Initialize NMENG and NDGLU
!             --------------------------

DO JGL=NDGSAG,NDGENG
  YDGEOMETRY%YRGEM%NMENG(JGL)=NMSMAX
ENDDO

DO JGL=NDGSAG,NDGNH
  DO JM =YDGEOMETRY%YRGEM%NMENG(JGL)+1,NMSMAX
    IDGLU(JM,JGL)=0
  ENDDO
ENDDO

DO JGL=NDGSAG,NDGNH
  DO JM =0,YDGEOMETRY%YRGEM%NMENG(JGL)
    IDGLU(JM,JGL)=1
  ENDDO
ENDDO

ISGL=1
DO JM =0,NMSMAX
  YDGEOMETRY%YRGEM%NDGLU(JM)=0
  DO JGL=ISGL,NDGNH
    YDGEOMETRY%YRGEM%NDGLU(JM)=YDGEOMETRY%YRGEM%NDGLU(JM)+IDGLU(JM,JGL)
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*       2.    Printings.
!              ----------

IF (LOUTPUT.AND.NPRINTLEV >= 1) THEN
  WRITE(NULOUT,*) ' '
  WRITE(NULOUT,*) ' --- Printings in SUEGEM1A:'
  WRITE(NULOUT,FMT='('' (JGL,NMENG) '')')
  WRITE(NULOUT,FMT='(8(1X,''('',I4,I5,'')''))') (JGL,YDGEOMETRY%YRGEM%NMENG(JGL),JGL=NDGSAG,NDGENG)
  WRITE(NULOUT,FMT='('' (JM,NDGLU) '')')
  WRITE(NULOUT,FMT='(10(1X,''('',I4,I4,'')''))') (JM,YDGEOMETRY%YRGEM%NDGLU(JM),JM=0,NMSMAX)
ENDIF

!     ------------------------------------------------------------------
9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUEGEM1A',1,ZHOOK_HANDLE)
END SUBROUTINE SUEGEM1A
