SUBROUTINE SUGEM3

!**** *SUGEM3*  Set-up of geometry: part 3

!     Purpose.
!     -------
!        Computes NDGSAH and NDGENH.
!        Reallocates NLOEN, NMEN, RLATI and fills them.

!     Interface.
!     ---------
!        *CALL*  *SUGEM3*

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

!     Author.
!     ------
!        K. Yessad (Dec 2013) after SUSC2B.

!     Modifications.
!     -------------
!      K. Yessad (July 2014): Move some variables.
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK

USE PARDIM   , ONLY : JPSLWIDE
USE YOMLUN   , ONLY : NULOUT
USE YOMMP0   , ONLY : NPRINTLEV, MYSETW
USE YOMMP    , ONLY : YRMP
USE YOMDIM   , ONLY : YRDIM
USE YOMCT0   , ONLY : LALLOPR
USE YOMGEM   , ONLY : YRGEM
USE YOMLEG   , ONLY : YRCSGLEG

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM) :: IU, JGLLOC, IGLGLO
LOGICAL :: LLP

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!    -------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUGEM3',0,ZHOOK_HANDLE)
ASSOCIATE(NDGENG=>YRDIM%NDGENG, NDGENH=>YRDIM%NDGENH, NDGENL=>YRDIM%NDGENL, &
 & NDGLL=>YRDIM%NDGLL, NDGSAG=>YRDIM%NDGSAG, NDGSAH=>YRDIM%NDGSAH, &
 & NDGSAL=>YRDIM%NDGSAL, &
 & NGPTOT=>YRGEM%NGPTOT, NLOENG=>YRGEM%NLOENG, NMENG=>YRGEM%NMENG, &
 & NFRSTLOFF=>YRMP%NFRSTLOFF, NPTRLS=>YRMP%NPTRLS)
!    -------------------------------------------------------------------

!*        1. SETUP.
!            ------

LLP = NPRINTLEV >= 1.OR. LALLOPR
IU = NULOUT

NDGSAH=MAX(NDGSAG,NDGSAL+NFRSTLOFF-JPSLWIDE)-NFRSTLOFF
NDGENH=MIN(NDGENG,NDGENL+NFRSTLOFF+JPSLWIDE)-NFRSTLOFF

IF (ALLOCATED(YRGEM%NLOEN)) DEALLOCATE(YRGEM%NLOEN)
IF (ALLOCATED(YRGEM%NMEN)) DEALLOCATE(YRGEM%NMEN)
IF (ALLOCATED(YRCSGLEG%RLATI)) DEALLOCATE(YRCSGLEG%RLATI)

WRITE(NULOUT,'('' Allocations in SUGEM3:'')')
ALLOCATE(YRGEM%NLOEN  (NDGSAL-JPSLWIDE:NDGLL+JPSLWIDE))
IF(LLP)WRITE(IU,9) 'NLOEN    ',SIZE(YRGEM%NLOEN    ),SHAPE(YRGEM%NLOEN    )
ALLOCATE(YRGEM%NMEN   (NDGSAL-JPSLWIDE:NDGLL+JPSLWIDE))
IF(LLP)WRITE(IU,9) 'NMEN     ',SIZE(YRGEM%NMEN     ),SHAPE(YRGEM%NMEN     )
ALLOCATE(YRCSGLEG%RLATI(NDGSAH:NDGENH))
IF(LLP)WRITE(IU,9) 'RLATI    ',SIZE(YRCSGLEG%RLATI),SHAPE(YRCSGLEG%RLATI)

DO JGLLOC=NDGSAL-JPSLWIDE,NDGLL+JPSLWIDE
  IGLGLO=NPTRLS(MYSETW)+JGLLOC-1
  IF( IGLGLO >= NDGSAG.AND.IGLGLO <= NDGENG )THEN
    YRGEM%NLOEN(JGLLOC)=NLOENG(IGLGLO)
    YRGEM%NMEN (JGLLOC)=NMENG(IGLGLO)
  ENDIF
ENDDO
DO JGLLOC=NDGSAH,NDGENH
  IGLGLO=JGLLOC+NFRSTLOFF
  YRCSGLEG%RLATI(JGLLOC)=YRCSGLEG%RLATIG(IGLGLO)
ENDDO

!    -------------------------------------------------------------------

!*        2. PRINTINGS.
!            ----------

WRITE(NULOUT,'('' Printings in SUGEM3:'')')
WRITE(NULOUT,'(2X,A,I5,A,I5)') ' NDGSAH = ',NDGSAH,' NDGENH = ',NDGENH
WRITE(NULOUT,'('' NGPTOT ='',I9)') NGPTOT

9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!    -------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUGEM3',1,ZHOOK_HANDLE)
END SUBROUTINE SUGEM3
