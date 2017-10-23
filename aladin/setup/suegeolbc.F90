SUBROUTINE SUEGEOLBC(YDGEOMETRY)

!**** *SUEGEOLBC*  - Initialize variables belonging to geometry object:
!                    specific LBC items (I+E zones).

!     Purpose.
!     --------
!        Initialize variables belonging to geometry object:
!        compute NEDLST, NIND_LIST, NIND_LEN

!**   Interface.
!     ----------
!        *CALL* *SUEGEOLBC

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
!      Bogdan Bochenek 
!      Original : 2014-09-02

!     Modifications.
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     --------------
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM,    JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : LALLOPR
USE YOMLUN   , ONLY : NULOUT

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTEGER(KIND=JPIM) :: JGPBLKS, JROMA, ILONG, IND, IGLG

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUEGEOLBC',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       0.    Allocations
!              -----------
ALLOCATE(YDGEOMETRY%YRELBC_GEO)
ALLOCATE(YDGEOMETRY%YRELBC_GEO%NIND_LIST(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIM%NGPBLKS))
ALLOCATE(YDGEOMETRY%YRELBC_GEO%NIND_LEN(0:YDGEOMETRY%YRDIM%NGPBLKS))

!     ------------------------------------------------------------------

!*       1.   Initialize
!             ----------

DO JGPBLKS=1,YDGEOMETRY%YRDIM%NGPBLKS
  IND=0
  DO JROMA=1,YDGEOMETRY%YRDIM%NPROMA
    IF (YDGEOMETRY%YRMP%NLATGPP(JROMA,JGPBLKS) > 0) THEN
      IGLG=YDGEOMETRY%YRMP%NLATGPP(JROMA,JGPBLKS)
      ILONG=YDGEOMETRY%YRMP%NLONGPP(JROMA,JGPBLKS)
      IF (ILONG <= YDGEOMETRY%YREDIM%NBZONL .OR. ILONG > YDGEOMETRY%YRDIM%NDLUXG-YDGEOMETRY%YREDIM%NBZONL&
       & .OR. IGLG <= YDGEOMETRY%YREDIM%NBZONG .OR. IGLG > YDGEOMETRY%YRDIM%NDGUXG-YDGEOMETRY%YREDIM%NBZONG) THEN
        IND=IND+1
        YDGEOMETRY%YRELBC_GEO%NIND_LIST(IND,JGPBLKS)=JROMA
      ENDIF
    ENDIF
  ENDDO
  YDGEOMETRY%YRELBC_GEO%NIND_LEN(JGPBLKS)=IND
ENDDO

YDGEOMETRY%YRELBC_GEO%NIND_LEN(0)=0
DO JGPBLKS=2,YDGEOMETRY%YRDIM%NGPBLKS
  YDGEOMETRY%YRELBC_GEO%NIND_LEN(JGPBLKS)=YDGEOMETRY%YRELBC_GEO%NIND_LEN(JGPBLKS)+YDGEOMETRY%YRELBC_GEO%NIND_LEN(JGPBLKS-1)
ENDDO

YDGEOMETRY%YRELBC_GEO%NEDLST=YDGEOMETRY%YRELBC_GEO%NIND_LEN(YDGEOMETRY%YRDIM%NGPBLKS)

!     ------------------------------------------------------------------

!*       2.    Printings.
!              ----------

IF (LALLOPR) WRITE(NULOUT,"(1X,'ARRAY ',A10,' ALLOCATED ',8I8)") &
 & 'NIND_LIST',SIZE(YDGEOMETRY%YRELBC_GEO%NIND_LIST),SHAPE(YDGEOMETRY%YRELBC_GEO%NIND_LIST)
IF (LALLOPR) WRITE(NULOUT,"(1X,'ARRAY ',A10,' ALLOCATED ',8I8)") &
 &'NIND_LEN',SIZE(YDGEOMETRY%YRELBC_GEO%NIND_LEN),SHAPE(YDGEOMETRY%YRELBC_GEO%NIND_LEN)
WRITE(UNIT=NULOUT,FMT='(''  NEDLST = '',I8)') YDGEOMETRY%YRELBC_GEO%NEDLST

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUEGEOLBC',1,ZHOOK_HANDLE)
END SUBROUTINE SUEGEOLBC
