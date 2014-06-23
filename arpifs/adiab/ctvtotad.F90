SUBROUTINE CTVTOTAD(KSTART,KPROF,PT,PQ,PT5,PQ5)

!**** *CTVTOTAD* - Computes T from 'TV' (TV defined as RT/Rd)

!     Purpose.
!     --------
!           COMPUTES T FROM 'TV'  (adjoint version)

!**   Interface.
!     ----------
!        *CALL* *CTVTOTAD(...)

!        Explicit arguments :
!        --------------------
!                              PT(NPROMA,NFLEVG)    - input: T
!                                                  - output: TV
!                              PQ(NPROMA,NFLEVG)    - Q
!                              PT5, PQ5 - same but for trajectory
!        (N.B. assumes PT5 has ** ALREADY ** been converted to T)

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Clive Temperton  *ECMWF*

!     Modifications.
!     --------------
!        Original : 01-01-29
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Jidane 09-04-2006 : R with q variables under key
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMCST   , ONLY : RD, RV
USE YOMDYN   , ONLY : YRDYN

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PT(YRDIM%NPROMA,YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQ(YRDIM%NPROMA,YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PT5(YRDIM%NPROMA,YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQ5(YRDIM%NPROMA,YRDIMV%NFLEVG) 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZR5, ZR0

INTEGER(KIND=JPIM) :: IEND, IST, JLEV, JROF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
ASSOCIATE(NFLEVG=>YRDIMV%NFLEVG, &
 & NPROMA=>YRDIM%NPROMA, &
 & LDRY_ECMWF=>YRDYN%LDRY_ECMWF)
IF (LHOOK) CALL DR_HOOK('CTVTOTAD',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1.    COMPUTES T FROM 'TV'
!              --------------------

IST =KSTART
IEND=KPROF

DO JLEV = 1, NFLEVG
  DO JROF = IST, IEND
    ZR5=RD+(RV-RD)*PQ5(JROF,JLEV)
    IF (.NOT. LDRY_ECMWF) THEN
      ZR0=-PT5(JROF,JLEV)*PT(JROF,JLEV)/ZR5
      PQ(JROF,JLEV)=PQ(JROF,JLEV)+(RV-RD)*ZR0
    ENDIF
    PT(JROF,JLEV)=RD*PT(JROF,JLEV)/ZR5
  ENDDO
ENDDO

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CTVTOTAD',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE CTVTOTAD

