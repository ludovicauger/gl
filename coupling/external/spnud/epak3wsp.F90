SUBROUTINE EPAK3WSP(KDIM,KFIELDS,LDSPTENC,PDATA,PGT3SPBUF)

!**** EPAK3WSP
!     --------

!     Purpose
!     -------
!       Transfering spectral data variables to PGT3SPBUF
!       for coupling on spectral data

!**   Interface.
!     ----------

!     Explicit arguments :
!     --------------------
!      INPUT:
!        KDIM         : horizontal dimension of PDATA.
!        KFIELDS      : number of fields in PDATA.
!        PDATA        : input data to transfer.

!      OUTPUT:
!        PGT3SPBUF    : output buffer.

!     Implicit arguments :
!     --------------------

!     Method.
!     -------

!     Externals.
!     ----------
!      none

!     Reference.
!     ----------
!      Arpege/Aladin documentation and also documentation of Arepeg/IFS

!     Author.
!     -------
!      01/10/04, R.Radu original

!     Modifications.
!     --------------
!      K. Yessad (Jan 2011): new architecture for LBC modules and set-up.
!      F. Voitus (Feb 2012): Introduce LSPTENC case for tendency interpolation.
!      B. Bochenek (Oct 2013): LDESWLS removed
!      --------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK

!      --------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM) ,INTENT(IN)  :: KDIM
INTEGER(KIND=JPIM) ,INTENT(IN)  :: KFIELDS
LOGICAL            ,INTENT(IN)  :: LDSPTENC
REAL(KIND=JPRB)    ,INTENT(IN)  :: PDATA(KDIM,KFIELDS)
REAL(KIND=JPRB)    ,INTENT(OUT) :: PGT3SPBUF(:)

!      --------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     IGT3SP: index of spectral coupling data (for ALL fields)
!     ISWAP : offset due to coupling data swap
!             (start address to write data on PGT3SPBUF)
INTEGER(KIND=JPIM) :: IGT3SP, ISWAP, JF, JS, ISWAP1

!      --------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EPAK3WSP',0,ZHOOK_HANDLE)
!      --------------------------------------------------------------------

!     1.     PREPARATIONS
!            ------------


ISWAP=KDIM*KFIELDS
ISWAP1=2*KDIM*KFIELDS

!     2.     STORE COUPLING DATA
!            -------------------

IF (LDSPTENC) THEN
  DO JF=1,KFIELDS
    IGT3SP=(JF-1)*KDIM
    DO JS=1,KDIM
      PGT3SPBUF(IGT3SP+JS)=PGT3SPBUF(IGT3SP+JS+ISWAP)
      PGT3SPBUF(IGT3SP+JS+ISWAP1)=PGT3SPBUF(IGT3SP+JS+ISWAP)
      PGT3SPBUF(IGT3SP+JS+ISWAP)=PDATA(JS,JF)
    ENDDO
  ENDDO
ELSE
  DO JF=1,KFIELDS
    IGT3SP=(JF-1)*KDIM
    DO JS=1,KDIM
      PGT3SPBUF(IGT3SP+JS)=PGT3SPBUF(IGT3SP+JS+ISWAP)
      PGT3SPBUF(IGT3SP+JS+ISWAP)=PDATA(JS,JF)
    ENDDO
  ENDDO
ENDIF

!      --------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EPAK3WSP',1,ZHOOK_HANDLE)
END SUBROUTINE EPAK3WSP
