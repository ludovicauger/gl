SUBROUTINE GETIOCMR(PROWOCMA,KROWOCMA,KTABLE ,KROW   ,&
                    &KPASSSL ,KPASSFL ,LDTABLE,LDEMPTY )

!**** SUBROUTINE GETIOCMR - GET A ROW OF OLD CMA DATA

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        GET A ROW OF OLD CMA DATA

!**   INTERFACE
!     ---------

!        CALL GETIOCMR(PROWOCMA,KROWOCMA,KTABLE ,KROW   ,
!                      KPASSSL ,KPASSFL ,LDTABLE,LDEMPTY )
!     WHERE:
!           PROWOCMA = ROW OF OLD CMA DATA
!           KROWOCMA = ROW OF OLD CMA DATA
!           KTABLE   = TABLE OF RECORD LENGTHS
!           KROW     = ROW NO.
!           KPASSSL  = TIME SLOT NO.
!           KPASSFL  = FILE NO.
!           LDTABLE  = TABLE SWITCH
!           LDEMPTY  = EMPTY ROW SWITCH

!        GETIOCMR IS CALLED BY SUBROUTINES:

!     METHOD
!     ------

!        SIMPLE READ IN OF A OLD CMA DATA RECORD

!     EXTERNALS
!     ---------


!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------



#ifdef OCMA

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM) :: KPASSFL
INTEGER(KIND=JPIM) :: KPASSSL
INTEGER(KIND=JPIM) :: KROW
INTEGER(KIND=JPIM) :: KROWOCMA
INTEGER(KIND=JPIM) :: KTABLE

!     DUMMY LOGICAL SCALARS
LOGICAL LDEMPTY
LOGICAL LDTABLE

!     DUMMY REAL SCALARS
REAL(KIND=JPRB) :: PROWOCMA

REAL(KIND=JPRB) ::ZDDR    (JPXOCMDL),PROWOCMA(NMXROCML)


!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) ::IDDR    (JPXOCMDL),KROWOCMA(NMXROCML),KTABLE  (NMXROWS )



!-----------------------------------------------------------------------

EQUIVALENCE(ZDDR    (1),IDDR    (1))
!*
!-----------------------------------------------------------------------

!        1.             GET REC. LEN. TABLE
!                       -------------------

IF(LDTABLE)                                    GO TO 2

!*          1.1         READ SECOND DDR

IUNIT  = NOCMAIO(KPASSSL)
CALL READU (IUNIT  ,ZDDR,NMXOCMDL,   2,KTABLE,&
            &NLATM+1,   0,NMXOCMDL             )

!*          1.1.1       CHECK UNIT

IUNITS = 0
CALL CHECKIO(IUNIT,IUNITS)
IF(IUNITS < 0)                                   GO TO 120

WRITE(NOUT,'(''1I/O ERROR ON UNIT'',I5)') IUNIT
IF(IUNITS == 0) WRITE(NOUT,'('' END OF FILE DETECTED'')')
CALL ABOR1('SUBROUTINE GETIOCMR')

!*          1.2         GET TABLE

120 CONTINUE
IPOINT      =    IDDR(NOCM2TB)
DO JRL  =   1  ,   NLATM+1
  KTABLE(JRL) =   IDDR(JRL+IPOINT-1)
ENDDO

!*          1.3         SET TABLE SWITCH

LDTABLE = .TRUE.
!*
!-----------------------------------------------------------------------

!        2.             GET ROW OF DATA
!                       ---------------

2 CONTINUE

!*          2.1         READ RECORD


!*          2.1.1       CHECK IF ROW EMPTY

IF(KTABLE(KROW) == 0)       THEN
  LDEMPTY = .TRUE.
  GO TO 3
ENDIF

!*          2.1.2       GET IT

IUNIT  = NOCMAIO(KPASSSL)
CALL READU  (IUNIT,PROWOCMA,KTABLE(KROW),&
             &KROW ,KTABLE  ,NLATM+1     ,     2,NMXOCMDL)

!*          2.1.3       CHECK UNIT

IUNITS = 0
CALL CHECKIO(IUNIT,IUNITS)
IF(IUNITS < 0)                                   GO TO 3

WRITE(NOUT,'(''1I/O ERROR ON UNIT'',I5)') IUNIT
IF(IUNITS == 0) WRITE(NOUT,'('' END OF FILE DETECTED'')')
CALL ABOR1('SUBROUTINE GETIOCMR')
#endif
!*
!-----------------------------------------------------------------------

!        3.             RETURN
!                       ------

3 CONTINUE
RETURN
END SUBROUTINE GETIOCMR
