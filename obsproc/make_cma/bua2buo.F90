SUBROUTINE BUA2BUO(PREPORT ,KREPORT ,&
                   &KSLOT   ,&
                   &PGLOBBUF,KGLOBBUF,KBUFARL,KBUFMEL,KNOBUFM)

!**** SUBROUTINE BUA2BUO - CREATE FINAL OUTPUT BUFR FILE

!        D. VASILJEVIC   ECMWF     22/1/93

!     PURPOSE
!     -------

!        FINAL OUTPUT BUFR FILE CREATION

!**   INTERFACE
!     ---------

!        CALL BUA2BUO(PREPORT,KREPORT  ,
!                     KSLOT  ,  
!                     PGLOBBUF,KGLOBBUF,KBUFARL,KBUFMEL,KNOBUFM)
!     WHERE:
!           PREPORT  = BUFR REPORT
!           KREPORT  = BUFR REPORT
!           KSLOT    = 1HR TIME SLOT INDEX
!           PGLOBBUF = GLOBAL BUFR ARRAY
!           KGLOBBUF = GLOBAL BUFR ARRAY
!           KBUFARL  = GLOBAL BUFR ARRAY LEN. (USEFUL)
!           KBUFMEL  = TABLE OF BUFR REPORT LENGTHS
!           KNOBUFM  = NO. OF OUTPUT BUFR REPORTS

!        BUA2BUO IS CALLED BY SCANBUFR, TOOLS

!     METHOD
!     ------


!     EXTERNALS
!     ---------

!        GETOBUFR- GET OUTPUT BUFR REPORT
!        IOREQ   - IO FOR OBSERVATIONS
!        ENDRUN  - ABORT

!-----------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE COMBUFR  , ONLY : NMXGIBUL ,NMXGRBUL ,NMXBR    ,NPBFLI   ,LOBUFMER
USE YOMCIOD  , ONLY : CTEMPBF
USE YOMIOD   , ONLY : LOBUFSIN ,NOUT     ,NTEMPBF  ,NIORQTYP ,NFILETYP


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM) :: KBUFARL
INTEGER(KIND=JPIM) :: KNOBUFM
INTEGER(KIND=JPIM) :: KSLOT

CHARACTER*14 CLUNIT
REAL(KIND=JPRB) ::PREPORT (NPBFLI  ),PGLOBBUF(NMXGRBUL)


!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) ::KREPORT (NPBFLI  ),KGLOBBUF(NMXGIBUL),KBUFMEL (NMXBR   )



!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: IFILETYP, IGLBUFP, ILEN, ILENIN, ILENOUT,&
             &INEXTBM, IORQTYP, IUNIT, IUNITS

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLEND

!     LOCAL CHARACTER SCALARS
CHARACTER*8 :: CLFILN


!-----------------------------------------------------------------------

!*
!        1.             BRANCH OFF DEPENDING ON FILE/MEMORY RESIDENT
!                       --------------------------------------------

IF(LOBUFMER)                                    GO TO 3
!*
!-----------------------------------------------------------------------

!        2.             FILE RESIDENT BUFR; READ IN AUX. BUFR AND
!                       -----------------------------------------
!                       COPY IT TO OUTPUT BUFR FILE
!                       ---------------------------


!*          2.1         NOTHING TO DO

GO TO 4
!*
!-----------------------------------------------------------------------

!        3.             MEMORY RESIDENT BUFR
!                       --------------------

3 CONTINUE

!*          3.1         PRESET


!*          3.1.1       INITIAL POSITION OF BUFR GLOBAL ARRAY

IGLBUFP = 0

!*          3.1.2       OUTPUT BUFR FILE PARAMETERS

IUNIT   = NTEMPBF(KSLOT)
CLUNIT  = CTEMPBF(KSLOT)

!*          3.1.3       NOT END OF BUFR GLOBAL ARRAY

LLEND   = .FALSE.

!*          3.1.4       INITIAL BUFR REPORT NO.

INEXTBM = 0

!*          3.1.5       IO REQUEST, FILE NAME AND TYPE

IORQTYP  = NIORQTYP(21)
CLFILN   = 'BUFR'
IFILETYP = NFILETYP( 3)

!*          3.2         WRITE OUT SINGLE BUFR REPORTS

IF(LOBUFSIN)             THEN

!*          3.2.1       LOOP OVER BUFR ARRAY

  321 CONTINUE

!*          3.2.1.1     GET NEXT BUFR REPORT

  INEXTBM  = INEXTBM + 1
  ILEN     = 0
  CALL GETOBUFR(PREPORT ,KREPORT ,ILEN   ,&
   &PGLOBBUF,KGLOBBUF,KBUFARL,IGLBUFP,&
   &KBUFMEL ,KNOBUFM ,INEXTBM,&
   &LLEND                             )

!*          3.2.1.2     CHECK IF END

  IF(LLEND)                               GO TO 340

!*          3.2.1.3     WRITE IT OUT

  ILENIN   = ILEN
  ILENOUT  = ILENIN
  IUNITS   = 0
  CALL IOREQ(IORQTYP,IFILETYP,CLFILN,IUNIT,CLUNIT,&
   &KREPORT,ILENIN,ILENOUT,IUNITS)
!    1              PREPORT,ILENIN,ILENOUT,IUNITS)
  IF(IUNITS /= -1)      THEN
    WRITE(NOUT,'(''0ERROR IN SUBROUTINE BUA2BUO; IO ERROR'')')
    WRITE(NOUT,'('' UNIT STATUS= '',I10)') IUNITS
    WRITE(NOUT,'('' UNIT NAME  = '',A)')   CLUNIT
    WRITE(NOUT,'('' UNIT NO.   = '',I10)') IUNIT
    CALL ABOR1('SUBROUTINE BUA2BUO')
  ENDIF

!*          3.2.1.4     GO FOR NEXT REPORT

  GO TO 321

!*          3.3         WRITE OUT A LONG ARRAY

ELSE

!*          3.3.1       WRITE IT OUT

  ILENIN   = KBUFARL
  ILENOUT  = ILENIN
  IUNITS   = 0
  CALL IOREQ(IORQTYP,IFILETYP,CLFILN,IUNIT,CLUNIT,&
   &KGLOBBUF,ILENIN,ILENOUT,IUNITS)
!    1              PGLOBBUF,ILENIN,ILENOUT,IUNITS)
  IF(IUNITS /= -1)      THEN
    WRITE(NOUT,'(''0ERROR IN SUBROUTINE BUA2BUO; IO ERROR'')')
    WRITE(NOUT,'('' UNIT STATUS= '',I10)') IUNITS
    WRITE(NOUT,'('' UNIT NAME  = '',A)')   CLUNIT
    WRITE(NOUT,'('' UNIT NO.   = '',I10)') IUNIT
    CALL ABOR1('SUBROUTINE BUA2BUO')
  ENDIF
ENDIF

!*          3.4         EXIT

340 CONTINUE
!*
!-----------------------------------------------------------------------

!        4.             RETURN
!                       ------

4 CONTINUE
RETURN
END SUBROUTINE BUA2BUO
