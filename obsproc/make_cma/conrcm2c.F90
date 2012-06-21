SUBROUTINE CONRCM2C(PREPORT,KREPORT)

!**** SUBROUTINE CONCCM2C - CONVERT REAL PART OF CMA REPORT INTO
!                           CHARACTER

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        REAL PART OF CMA REPORT CONVERSION INTO CHARACTER

!**   INTERFACE
!     ---------

!        CALL CONRCM2C(PREPORT,KREPORT)
!     WHERE:
!           PREPORT  = REPORT'S ARRAY
!           KREPORT  = REPORT'S ARRAY

!        CONRCM2C IS CALLED BY SUBROUTINES:

!     METHOD
!     ------

!        SIMPLE CONVERSION.

!     EXTERNALS
!     ---------

!        RTOC  - REAL TO CHARACTER CONVERSION

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMCMA   , ONLY : NMXCRL
USE YOMCMHDR , ONLY : NCMFHILN ,NCMFHCLN


IMPLICIT NONE
REAL(KIND=JPRB) ::PREPORT (NMXCRL  )

!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) ::KREPORT (NMXCRL  )  ,  IL      (       8)

!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: IC, INOS2CHA, IPOSC, IPOSR, JC

!     LOCAL CHARACTER SCALARS
CHARACTER*8 :: CL

!*
!-----------------------------------------------------------------------

!        1.             CONVERT REAL PART OF CMA REPORT INTO CHARACTER
!                       ----------------------------------------------


!*          1.1         CMA HEADER


!*          1.1.1       FIXED PART

INOS2CHA = KREPORT(NCMFHCLN)
IPOSC    = KREPORT(NCMFHILN) + 1
IPOSR    = KREPORT(NCMFHILN) + 1
CALL RTOC(PREPORT(IPOSR),CL,INOS2CHA)

CALL CHAR2INT(CL,IL,1,INOS2CHA,INOS2CHA)
DO JC = IPOSC , IPOSC+INOS2CHA-1
  IC     = (JC-IPOSC) + 1
  KREPORT(JC) = IL(IC)
ENDDO

!*          1.1.2       OPTIONAL PART (NO CHARACTERS)


!*          1.2         BODY (NO CHARACTERS)

!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

RETURN
END SUBROUTINE CONRCM2C
