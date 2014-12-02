SUBROUTINE SUEGEOLBC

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
!     --------------
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM,    JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : LALLOPR
USE YOMLUN   , ONLY : NULOUT
USE YOMMP    , ONLY : YRMP
USE YOMDIM   , ONLY : YRDIM
USE YEMDIM   , ONLY : YREDIM
USE YEMGEOLBC, ONLY : YRGEOLBC

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTEGER(KIND=JPIM) :: JGPBLKS, JROMA, ILONG, IND, IGLG

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUEGEOLBC',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       0.    Allocations
!              -----------
ALLOCATE(YRGEOLBC)
ALLOCATE(YRGEOLBC%NIND_LIST(YRDIM%NPROMA,YRDIM%NGPBLKS))
ALLOCATE(YRGEOLBC%NIND_LEN(0:YRDIM%NGPBLKS))

!     ------------------------------------------------------------------

!*       1.   Initialize
!             ----------

DO JGPBLKS=1,YRDIM%NGPBLKS
  IND=0
  DO JROMA=1,YRDIM%NPROMA
    IF (YRMP%NLATGPP(JROMA,JGPBLKS) > 0) THEN
      IGLG=YRMP%NLATGPP(JROMA,JGPBLKS)
      ILONG=YRMP%NLONGPP(JROMA,JGPBLKS)
      IF (ILONG <= YREDIM%NBZONL .OR. ILONG > YRDIM%NDLUXG-YREDIM%NBZONL &
       & .OR. IGLG <= YREDIM%NBZONG .OR. IGLG > YRDIM%NDGUXG-YREDIM%NBZONG) THEN
        IND=IND+1
        YRGEOLBC%NIND_LIST(IND,JGPBLKS)=JROMA
      ENDIF
    ENDIF
  ENDDO
  YRGEOLBC%NIND_LEN(JGPBLKS)=IND
ENDDO

YRGEOLBC%NIND_LEN(0)=0
DO JGPBLKS=2,YRDIM%NGPBLKS
  YRGEOLBC%NIND_LEN(JGPBLKS)=YRGEOLBC%NIND_LEN(JGPBLKS)+YRGEOLBC%NIND_LEN(JGPBLKS-1)
ENDDO

YRGEOLBC%NEDLST=YRGEOLBC%NIND_LEN(YRDIM%NGPBLKS)

!     ------------------------------------------------------------------

!*       2.    Printings.
!              ----------

IF (LALLOPR) WRITE(NULOUT,"(1X,'ARRAY ',A10,' ALLOCATED ',8I8)") &
 & 'NIND_LIST',SIZE(YRGEOLBC%NIND_LIST),SHAPE(YRGEOLBC%NIND_LIST)
IF (LALLOPR) WRITE(NULOUT,"(1X,'ARRAY ',A10,' ALLOCATED ',8I8)") &
 &'NIND_LEN',SIZE(YRGEOLBC%NIND_LEN),SHAPE(YRGEOLBC%NIND_LEN)
WRITE(UNIT=NULOUT,FMT='(''  NEDLST = '',I8)') YRGEOLBC%NEDLST

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUEGEOLBC',1,ZHOOK_HANDLE)
END SUBROUTINE SUEGEOLBC
