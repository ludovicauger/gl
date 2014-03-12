SUBROUTINE SUSC2A

!**** *SUSC2A*  Initialize control of calc in gridpoint space (part 1)

!     Purpose.
!     -------

!     Interface.
!     ---------
!        *CALL*  *SUSC2A*

!        Explicit arguments : None
!        ------------------
!        Implicit arguments :
!        ------------------
!        see above "USE MODULE"

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!          None

!     Author.
!     ------
!      Mats Hamrud  * ECMWF *
!      Original  : 91-01-15

!     Modifications.
!     -------------
!      Y.Tremolet : 01-02-28 cleaning
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!      S.Ivatek-S.   10-Apr-2007 NEC
!      K. Yessad (Jan 2011): new architecture for LBC modules and set-up.
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NDGLL    ,NDGSAL   ,NDGLG    ,NDLUNG   ,NDLUXG     
USE YEMDIM   , ONLY : NNOEXTZY
USE YOMCT0   , ONLY : LELAM    ,NCONF
USE YOMGEM   , ONLY : NLOEN    
USE YOMSC2   , ONLY : NDIST    ,NDIEND   ,NCIST    ,NCIEND
USE YOMVRTL  , ONLY : L801TL
USE ELBC0A_MOD,ONLY : NECOAD   ,NECOTL

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM) :: IPROMAG, JL, IGL, IGLSTA, &
 & IGLEND, IEN, ISP, IDWIDE, ISTA, IEND, JGL, &
 & IGLLEN, ISTABUF  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUSC2A',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------
!*     1. INITIALIZE YOMSC2.
!         -----------------

!*     1.1   CONTROL FOR SCAN2, START ADRESSES FOR ROWS IN BUFFERS ETC.

IPROMAG=0
DO JL=1,NDGLL
  IPROMAG=IPROMAG+NLOEN(JL)+3
ENDDO
IPROMAG=IPROMAG+1-MOD(IPROMAG,2)

IGLSTA = NDGSAL - 1
IGLEND = IGLSTA
IEN = NDGLL
ISP = IGLSTA

!    The definitions set in the following loop refer to fourier-space
!    ----------------------------------------------------------------

IDWIDE=(NDGLG-NNOEXTZY)/2

ISTA=1
IEND=NDGLL

DO JGL = ISTA,IEND
  IGL = JGL
  ISP = ISP + 1
  ISTABUF = 1
  IF (LELAM .AND. ((NCONF == 401).OR.(NCONF == 501).OR.&
     & (NCONF == 601).OR.&
     & (NCONF == 801.AND..NOT.L801TL))&
     & .AND. (NECOTL == 0.AND.NECOAD == 0)) THEN  
    NDIST  (ISP)=ISTABUF + 1
    NDIEND (ISP)=ISTABUF + NLOEN(ISP)
  ELSE
    NDIST  (ISP)=ISTABUF + MAX(1,NDLUNG)
    NDIEND (ISP)=ISTABUF + MIN(NLOEN(ISP),NDLUXG)
  ENDIF
  NCIST  (ISP)=ISTABUF + 1
  NCIEND (ISP)=ISTABUF + NLOEN(ISP)
  IGLSTA = IGLEND + 1
  IGLEND = IGLSTA
  IGLLEN = NLOEN(IGLSTA) + 3

  DO WHILE (IGLEND+1 <= IEN .AND. &
   & (IGLLEN + NLOEN(IGLEND+1) + 3  <=  IPROMAG))
    IGLEND = IGLEND + 1
    ISP = ISP + 1
    ISTABUF = 1 + IGLLEN
    IF (LELAM .AND. ((NCONF == 401).OR.(NCONF == 501).OR.&
     & (NCONF == 601).OR.&
     & (NCONF == 801.AND..NOT.L801TL))&
     & .AND. (NECOTL == 0.AND.NECOAD == 0)) THEN  
      NDIST  (ISP)=ISTABUF + 1
      NDIEND (ISP)=ISTABUF + NLOEN(ISP)
    ELSE
      NDIST  (ISP)=ISTABUF + MAX(1,NDLUNG)
      NDIEND (ISP)=ISTABUF + MIN(NLOEN(ISP),NDLUXG)
    ENDIF
    NCIST  (ISP)=ISTABUF + 1
    NCIEND (ISP)=ISTABUF + NLOEN(ISP)
    IGLLEN = IGLLEN + NLOEN(IGLEND) + 3
    IF (IGLEND == IEN) EXIT
  ENDDO

  IF (IGLEND == IEN) EXIT
ENDDO

!    ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUSC2A',1,ZHOOK_HANDLE)
END SUBROUTINE SUSC2A
