SUBROUTINE CONICD2R(CDDR,PDDR,KDDR)

!**** SUBROUTINE CONICD2R - COVERT INTEGER PART OF CMA DDR TO
!                           REAL

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        INTEGER PART OF CMA DDR CONVERSION INTO REAL

!**   INTERFACE
!     ---------

!        CALL CONICD2R(CDDR,PDDR,KDDR)
!     WHERE:
!           CDDR   = DDR TYPE
!           PDDR   = DDR ARRAY
!           KDDR   = DDR ARRAY

!        CONICMDR IS CALLED BY SUBROUTINES:

!     METHOD
!     ------

!        SIMPLE CONVERSION.

!     EXTERNALS
!     ---------

!        ITOR  - INTEGER TO REAL CONVERSION

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMCMA   , ONLY : NMXDCL
USE YOMCMDDR , ONLY : NCD1IL   ,NCD2IL
USE YOMIOD   , ONLY : NOUT


IMPLICIT NONE
CHARACTER*(*)CDDR

!-----------------------------------------------------------------------

REAL(KIND=JPRB) ::PDDR    (NMXDCL  )

!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) ::KDDR    (NMXDCL  )

!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: INOS2REA, IPOSI, IPOSR

!*
!-----------------------------------------------------------------------

!        1.             CONVERT INTEGER PART OF CMA DDR INTO REAL
!                       -----------------------------------------


!*          1.1         INTEGER SECTION


!*          1.1.1       FIND OUT POS./LEN.

INOS2REA = 0
IF(CDDR == 'DDR 1')                THEN
  INOS2REA = KDDR   (NCD1IL  )
ELSEIF(CDDR == 'DDR 2')           THEN
  INOS2REA = KDDR   (NCD2IL  )
ELSE
  WRITE (NOUT,'(''0ERROR IN CONICD2R'')')
  WRITE (NOUT,'('' UNKNOWN DDR TYPE: '',A)') CDDR
  CALL ABOR1('SUBROUTINE CONICD2R')
ENDIF

IPOSI    = 1
IPOSR    = 1

!*          1.1.2       CONVERT IT

CALL ITOR(KDDR   (IPOSI),PDDR   (IPOSR),INOS2REA)
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

RETURN
END SUBROUTINE CONICD2R
