SUBROUTINE CONCCD2R(CDDR,PDDR,KDDR)

!**** SUBROUTINE CONCCD2R - COVERT CHARACTER PART OF CMA DDR TO
!                           REAL

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        CHARACTER PART OF CMA DDR CONVERSION INTO REAL

!**   INTERFACE
!     ---------

!        CALL CONCCD2R(CDDR,PDDR,KDDR)
!     WHERE:
!           CDDR   = DDR TYPE
!           PDDR   = DDR ARRAY
!           KDDR   = DDR ARRAY

!        CONCCMDR IS CALLED BY SUBROUTINES:

!     METHOD
!     ------

!        SIMPLE CONVERSION.

!     EXTERNALS
!     ---------

!        INT2CHAR - STORE INTEGER INTO CHARACTE
!        CTOR     - CHARACTER TO REAL CONVERSION

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMCMA   , ONLY : NMXDCL
USE YOMCMDDR , ONLY : NCD1IL   ,NCD1LFS  ,NCD1LSS  ,NCD2IL   ,&
            &NCD2LFS  ,NCD2LSS
USE YOMIOD   , ONLY : NOUT


IMPLICIT NONE
CHARACTER*(*)CDDR

!-----------------------------------------------------------------------

REAL(KIND=JPRB) ::PDDR    (NMXDCL  )

!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) ::KDDR    (NMXDCL  )

!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: IAPOSI, IAPOSR, INOS2REA, IPOSC, IPOSR, JL8

!     LOCAL CHARACTER SCALARS
CHARACTER*8 :: CL

!*
!-----------------------------------------------------------------------

!        1.             CONVERT CHARACTER PART OF CMA DDR INTO REAL
!                       -------------------------------------------


!*          1.1         CHARACTER SECTION


!*          1.1.1       FIND OUT POS./LEN.

INOS2REA = 0
IPOSC    = 0
IPOSR    = 0
IF(CDDR == 'DDR 1')                THEN
  INOS2REA = KDDR   (NCD1LSS )
  IPOSC    = KDDR   (NCD1IL  ) + KDDR   (NCD1LFS) + 1
  IPOSR    = KDDR   (NCD1IL  ) + KDDR   (NCD1LFS) + 1
ELSEIF(CDDR == 'DDR 2')           THEN
  INOS2REA = KDDR   (NCD2LSS )
  IPOSC    = KDDR   (NCD2IL  ) + KDDR   (NCD2LFS) + 1
  IPOSR    = KDDR   (NCD2IL  ) + KDDR   (NCD2LFS) + 1
ELSE
  WRITE (NOUT,'(''0ERROR IN CONCCD2R'')')
  WRITE (NOUT,'('' UNKNOWN DDR TYPE: '',A)') CDDR
  CALL ABOR1('SUBROUTINE CONCCD2R')
ENDIF

!*          1.1.2       CONVERT IT

DO JL8 = 0 , INOS2REA-1 , 8
  IAPOSI = IPOSC + JL8
  IAPOSR = IPOSR + JL8
  CALL INT2CHAR(CL,KDDR   (IAPOSI),1,8,8)
  CALL CTOR(CL,PDDR   (IAPOSR),8)
ENDDO
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

RETURN
END SUBROUTINE CONCCD2R
