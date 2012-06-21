SUBROUTINE CONRCD2I(CDDR,PDDR,KDDR)

!**** SUBROUTINE CONRCD2I - COVERT REAL PART OF CMA DDR TO
!                           INTEGER

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        REAL PART OF CMA DDR CONVERSION INTO INTEGER

!**   INTERFACE
!     ---------

!        CALL CONRCD2I(CDDR,PDDR,KDDR)
!     WHERE:
!           CDDR   = DDR TYPE
!           PDDR   = DDR ARRAY
!           KDDR   = DDR ARRAY

!        CONRCMDI IS CALLED BY SUBROUTINES:

!     METHOD
!     ------

!        SIMPLE CONVERSION.

!     EXTERNALS
!     ---------

!        RTOI  - REAL TO INTEGER CONVERSION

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
INTEGER(KIND=JPIM) :: INOS2INT, IPOSI, IPOSR

!*
!-----------------------------------------------------------------------

!        1.             CONVERT REAL PART OF CMA DDR INTO INTEGER
!                       -----------------------------------------


!*          1.1         INTEGER SECTION


!*          1.1.1       FIND OUT POS./LEN.

INOS2INT = 0
IPOSI    = 1
IPOSR    = 1
IF(CDDR == 'DDR 1')                THEN
  CALL RTOI(PDDR   (NCD1IL  ),KDDR   (NCD1IL  ),1)
  INOS2INT = KDDR   (NCD1IL  )
ELSEIF(CDDR == 'DDR 2')           THEN
  CALL RTOI(PDDR   (NCD2IL  ),KDDR   (NCD2IL  ),1)
  INOS2INT = KDDR   (NCD2IL  )
ELSE
  WRITE (NOUT,'(''0ERROR IN CONRCD2I'')')
  WRITE (NOUT,'('' UNKNOWN DDR TYPE: '',A)') CDDR
  CALL ABOR1('SUBROUTINE CONRCD2I')
ENDIF

!*          1.1.2       CONVERT IT

CALL RTOI(PDDR   (IPOSR),KDDR   (IPOSI),INOS2INT)
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

RETURN
END SUBROUTINE CONRCD2I
