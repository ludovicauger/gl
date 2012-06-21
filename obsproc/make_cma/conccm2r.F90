SUBROUTINE CONCCM2R(PREPORT,KREPORT)

!**** SUBROUTINE CONCCM2R - COVERT CHARACTER PART OF CMA REPORT INTO
!                           REAL

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        CHARACTER PART OF CMA REPORT CONVERSION INTO REAL

!**   INTERFACE
!     ---------

!        CALL CONCCM2R(PREPORT,KREPORT)
!     WHERE:
!           PREPORT  = REPORT'S ARRAY
!           KREPORT  = REPORT'S ARRAY

!        CONCCM2R IS CALLED BY SUBROUTINES:

!     METHOD
!     ------

!        SIMPLE CONVERSION.

!     EXTERNALS
!     ---------

!        INT2CHAR - INTEGER TO CHARACTER STORE
!        CTOR     - CHARACTER TO REAL CONVERSION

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
INTEGER(KIND=JPIM) :: IC, INOS2REA, IPOSC, IPOSR, JC

!     LOCAL CHARACTER SCALARS
CHARACTER*8 :: CL

!*
!-----------------------------------------------------------------------

!        1.             CONVERT CHARACTER PART OF CMA REPORT INTO REAL
!                       ---------------------------------------------


!*          1.1         CMA HEADER


!*          1.1.1       FIXED PART

INOS2REA = KREPORT(NCMFHCLN)
IPOSC    = KREPORT(NCMFHILN) + 1

DO JC = IPOSC , IPOSC+INOS2REA-1
  IC     = (JC-IPOSC) + 1
  IL(IC) = KREPORT(JC)
ENDDO
CALL INT2CHAR(CL,IL,1,INOS2REA,INOS2REA)

IPOSR    = KREPORT(NCMFHILN) + 1
CALL CTOR(CL,PREPORT(IPOSR),INOS2REA)

!*          1.1.2       OPTIONAL PART (NO CHARACTERS)


!*          1.2         BODY (NO CHARACTERS)

!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

RETURN
END SUBROUTINE CONCCM2R
