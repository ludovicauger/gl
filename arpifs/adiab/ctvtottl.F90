SUBROUTINE CTVTOTTL(KSTART,KPROF,PT,PQ,PT5,PQ5)

!**** *CTVTOTTL* - Computes T from 'TV' (TV defined as RT/Rd)

!     Purpose.
!     --------
!           COMPUTES T FROM 'TV'    (T/L version)
!            (and T5 from TV5)

!**   Interface.
!     ----------
!        *CALL* *CTVTOTTL(...)

!        Explicit arguments :
!        --------------------
!                              PT(NPROMA,NFLEVG)    - output: T
!                                                  - input: TV
!                              PQ(NPROMA,NFLEVG)    - Q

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
!        Original : 01-07-24
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Jidane  08-04-2006 : Reintro of R dep. on q variables under key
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
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQ(YRDIM%NPROMA,YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PT5(YRDIM%NPROMA,YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQ5(YRDIM%NPROMA,YRDIMV%NFLEVG) 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZR   ,ZR5

INTEGER(KIND=JPIM) :: IEND, IST, JLEV, JROF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
ASSOCIATE(NFLEVG=>YRDIMV%NFLEVG, &
 & NPROMA=>YRDIM%NPROMA, &
 & LDRY_ECMWF=>YRDYN%LDRY_ECMWF)
IF (LHOOK) CALL DR_HOOK('CTVTOTTL',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1.    COMPUTES T FROM 'TV'
!              --------------------

IST =KSTART
IEND=KPROF

DO JLEV = 1, NFLEVG
  DO JROF = IST, IEND
    ZR5=RD+(RV-RD)*PQ5(JROF,JLEV)
    PT5(JROF,JLEV)=RD*PT5(JROF,JLEV)/ZR5
    PT(JROF,JLEV)=RD*PT(JROF,JLEV)/ZR5
    IF (.NOT. LDRY_ECMWF) THEN
      ZR=(RV-RD)*PQ(JROF,JLEV)
      PT(JROF,JLEV)=PT(JROF,JLEV)-ZR*PT5(JROF,JLEV)/ZR5
    ENDIF
  ENDDO
ENDDO

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CTVTOTTL',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE CTVTOTTL
