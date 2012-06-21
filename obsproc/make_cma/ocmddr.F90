SUBROUTINE OCMDDR(KSLOT  ,KTABLE ,LDPRINT,&
                  &KTOTOB ,KNONTOV,KSCAOB ,KTOTLN,&
                  &KNODATR,KMXDARL,KMXREPL,&
                  &KNOAA10,KNOAA11,KNOAA12,KNOAA14)

!**** SUBROUTINE OCMDDR - CREATION OF OLD CMA DDRS

!        D. VASILJEVIC    ECMWF    17/10/1994

!     PURPOSE
!     -------

!        CREATE CMA DDRS

!**   INTERFACE
!     ---------

!        CALL OCMDDR(KSLOT  ,KTABLE ,
!    1               KTOTOB ,KNONTOV,KSCAOB ,KTOTLN,
!    2               KNODATR,KMXDARL,KMXREPL,
!    3               KNOAA10,KNOAA11,KNOAA12,KNOAA14)
!     WHERE:

!        OCMDDR IS CALLED BY SUBROUTINE

!     METHOD
!     ------

!        OLD CMA CONTAINS TWO DDRS AND THIS IS MASTER SUBRROUTINE FOR
!     THEIR CREATION.

!**   EXTERNALS
!     ---------

!     IOREQ   -  IO
!     OCMDDR1 -  FIRST CMA DDR CREATION
!     OCMDDR2 -  SECOND CMA DDR CREATION
!     ENDRUN  -  ABORT

!-----------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE PAROCMA  , ONLY : JPXOCMDL
USE YOMOCMA  , ONLY : NLATM    ,NMXOCMDL ,NMXROWS
USE COMDIA   , ONLY : LOPRCMD
USE YOMIOD   , ONLY : NOUT     ,NOCMAIO


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM) :: KMXDARL
INTEGER(KIND=JPIM) :: KMXREPL
INTEGER(KIND=JPIM) :: KNOAA10
INTEGER(KIND=JPIM) :: KNOAA11
INTEGER(KIND=JPIM) :: KNOAA12
INTEGER(KIND=JPIM) :: KNOAA14
INTEGER(KIND=JPIM) :: KNODATR
INTEGER(KIND=JPIM) :: KNONTOV
INTEGER(KIND=JPIM) :: KSCAOB
INTEGER(KIND=JPIM) :: KSLOT
INTEGER(KIND=JPIM) :: KTOTLN
INTEGER(KIND=JPIM) :: KTOTOB

!     DUMMY LOGICAL SCALARS
LOGICAL LDPRINT

REAL(KIND=JPRB) ::ZCMDDR1(     JPXOCMDL) , ZCMDDR2(     JPXOCMDL)

!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) ::&
 &ICMDDR1(     JPXOCMDL) , ICMDDR2(     JPXOCMDL)&

 &,KTABLE (NMXROWS      )

!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: IDDRLEN, IUNIT, IUNITS


!-----------------------------------------------------------------------

#ifdef OCMA
EQUIVALENCE(ZCMDDR1(1),ICMDDR1(1)),(ZCMDDR2(1),ICMDDR2(1))
#endif

!-----------------------------------------------------------------------

!        1.       PRESET
!                 ------

IDDRLEN = NMXOCMDL
!*
!-----------------------------------------------------------------------

!        2.       FIRST OLD CMA DDR CREATION
!                 --------------------------


!*          2.1   FIRST OLD CMA DDR


!*          2.1.1 MAKE IT

CALL OCMDDR1(KSLOT  ,&
             &ZCMDDR1,ICMDDR1,IDDRLEN,&
             &KTOTOB ,KNONTOV,KSCAOB ,KTOTLN,&
             &KNODATR,KMXDARL,KMXREPL        )

!*          2.1.2 WRITE IT OUT

IUNIT    = NOCMAIO(KSLOT)
CALL WRITEU(IUNIT ,ZCMDDR1,NMXOCMDL,       1,&
            &KTABLE,NLATM+1,       0,NMXOCMDL )

!*          2.1.3 CHECK FOR I/O

IUNITS = 0
CALL CHECKIO(IUNIT,IUNITS)
IF(IUNITS < 0)                                   GO TO 214

WRITE(NOUT,'(''1I/O ERROR ON UNIT'',I5)') IUNIT
IF(IUNITS == 0) WRITE(NOUT,'('' END OF FILE DETECTED'')')
CALL ABOR1('SUBROUTINE OCMDDR')

!*          2.1.4 PRINT DDR

214 CONTINUE
IF(LOPRCMD.AND.LDPRINT)         THEN
  CALL PRTOCDDR('DDR 1',ICMDDR1,ZCMDDR1)
ENDIF

!*          2.2   SECOND CMA DDR


!*          2.2.1 MAKE IT

CALL OCMDDR2(KSLOT  ,&
             &ZCMDDR2,ICMDDR2,IDDRLEN,KTABLE ,&
             &KNOAA10,KNOAA11,KNOAA12,KNOAA14 )

!*          2.2.2 WRITE IT OUT

IUNIT    = NOCMAIO(KSLOT)
CALL WRITEU(IUNIT ,ZCMDDR2,NMXOCMDL,       2,&
            &KTABLE,NLATM+1,       0,NMXOCMDL )

!*          2.2.3 CHECK FOR I/O

IUNITS = 0
CALL CHECKIO(IUNIT,IUNITS)
IF(IUNITS < 0)                                   GO TO 224

WRITE(NOUT,'(''1I/O ERROR ON UNIT'',I5)') IUNIT
IF(IUNITS == 0) WRITE(NOUT,'('' END OF FILE DETECTED'')')
CALL ABOR1('SUBROUTINE OCMDDR')

!*          2.2.4 PRINT DDR

224 CONTINUE
IF(LOPRCMD.AND.LDPRINT)         THEN
  CALL PRTOCDDR('DDR 2',ICMDDR2,ZCMDDR2)
ENDIF
!*
!-----------------------------------------------------------------------

!        3.       RETURN
!                 ------

RETURN
END SUBROUTINE OCMDDR
