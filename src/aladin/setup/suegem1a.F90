SUBROUTINE SUEGEM1A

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
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NDGNH    ,NDGSAG   ,NDGENG   ,NMSMAX
USE YOMCT0   , ONLY : NPRINTLEV,LOUTPUT
USE YOMLUN   , ONLY : NULOUT
USE YOMGEM   , ONLY : NMENG    ,NDGLU

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM) :: ISGL, JGL, JM
INTEGER(KIND=JPIM) :: IDGLU(0:NMSMAX,NDGSAG:NDGNH)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUEGEM1A',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1.   Initialize NMENG and NDGLU
!             --------------------------

DO JGL=NDGSAG,NDGENG
  NMENG(JGL)=NMSMAX
ENDDO

DO JGL=NDGSAG,NDGNH
  DO JM =NMENG(JGL)+1,NMSMAX
    IDGLU(JM,JGL)=0
  ENDDO
ENDDO

DO JGL=NDGSAG,IENDROW
  DO JM =0,NMENG(JGL)
    IDGLU(JM,JGL)=1
  ENDDO
ENDDO

ISGL=1
DO JM =0,NMSMAX
  NDGLU(JM)=0
  DO JGL=ISGL,IENDROW
    NDGLU(JM)=NDGLU(JM)+IDGLU(JM,JGL)
  ENDDO
ENDDO
DEALLOCATE(IDGLU)

!     ------------------------------------------------------------------

!*       2.    Printings.
!              ----------

IF (LOUTPUT.AND.NPRINTLEV >= 1) THEN
  WRITE(NULOUT,*) ' '
  WRITE(NULOUT,*) ' --- Printings in SUEGEM1A:'
  WRITE(NULOUT,FMT='('' (JGL,NMENG) '')')
  WRITE(NULOUT,FMT='(8(1X,''('',I4,I5,'')''))') (JGL,NMENG(JGL),JGL=NDGSAG,NDGENG)
  WRITE(NULOUT,FMT='('' (JM,NDGLU) '')')
  WRITE(NULOUT,FMT='(10(1X,''('',I4,I4,'')''))') (JM,NDGLU(JM),JM=0,NMSMAX)
ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUEGEM1A',1,ZHOOK_HANDLE)
END SUBROUTINE SUEGEM1A
