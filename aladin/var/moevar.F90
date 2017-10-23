SUBROUTINE MOEVAR(YDRIP,KLSGTS)

!**** *MOEVAR* - Management of the LAM/VAR I/O events

!     Purpose.
!     --------
!     setup the LAM/VAR events control arrays

!**   Interface.
!     ----------
!        CALL MOEVAR(KLSGTS)

!     Explicit arguments :
!     --------------------
!        KLSGTS : array containing lateral boundary gradient write-out events

!     Implicit arguments :
!     --------------------
!        None

!     Method.
!     -------
!        stores content of GT3BUF buffer at regular coupling timesteps

!     Externals.
!     ----------
!        No matter

!     Documentation.
!     --------------
!        see Aladin internal report by Cornel Soci (INMH):
!        "Impact of lateral boundary conditions in sensitivity studies"
!           march 2000

!     Author.
!     -------
!        Claude Fischer    *CNRM/GMAP*

!     Modifications.
!     --------------
!        Original : 00-05-23
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        K. Yessad (Jan 2011): new architecture for LBC modules and set-up.
!     ------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMRIP   , ONLY : TRIP
USE YEMLBC_INIT,ONLY : NFRLSG   ,NLSGTS   ,N1LSG

!     ------------------------------------------------------------------------

IMPLICIT NONE

TYPE(TRIP)        ,INTENT(INOUT) :: YDRIP
INTEGER(KIND=JPIM),INTENT(OUT)   :: KLSGTS(0:YDRIP%NSTOP/NFRLSG) 

!     ------------------------------------------------------------------------

INTEGER(KIND=JPIM) :: ISS, JS, ILS
REAL(KIND=JPRB) :: ZISS, ZISSX, ZLS, ZTSTEP, ZUNIT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('MOEVAR',0,ZHOOK_HANDLE)
ASSOCIATE(NSTART=>YDRIP%NSTART, NSTOP=>YDRIP%NSTOP,TSTEP=>YDRIP%TSTEP)
!     ------------------------------------------------------------------------

!*    4.6  BOUNDARY SCALE GRADIENT WRITE OUT EVENTS

DO JS=NSTART,NSTOP/NFRLSG
  KLSGTS(JS)=0
ENDDO

!  ZUNIT  : NUMBER OF SECONDS IN TIME UNIT
ZUNIT=3600._JPRB

IF(ABS(TSTEP) < TINY(ZLS))THEN
  ZTSTEP=TINY(ZLS)
ELSE
  ZTSTEP=TSTEP
ENDIF
ZISSX=REAL(HUGE(ILS),JPRB)

IF (NLSGTS(0) >= 1)THEN
!DEC$ IVDEP
  DO JS=1,NLSGTS(0)
    ISS=NLSGTS(JS)*NFRLSG
    IF (ISS >= NSTART .AND.ISS <= NSTOP) KLSGTS(NLSGTS(JS))=N1LSG
  ENDDO
ELSEIF(NLSGTS(0) <= -1)THEN
!DEC$ IVDEP
  DO JS=1,-NLSGTS(0)
    ZISS=ZUNIT*REAL(-NLSGTS(JS),JPRB)*REAL(NFRLSG,JPRB)/ZTSTEP
    ZISS=MIN(ZISSX,ZISS)
    ISS=NINT(ZISS)
    IF(ISS >= NSTART.AND.ISS <= NSTOP)THEN
      KLSGTS(ISS/NFRLSG)=N1LSG
    ENDIF
  ENDDO
ELSE
  DO JS=NSTART,NSTOP
    IF (MOD(JS,NFRLSG) == 0) KLSGTS(JS/NFRLSG)=N1LSG
  ENDDO
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('MOEVAR',1,ZHOOK_HANDLE)
END SUBROUTINE MOEVAR
