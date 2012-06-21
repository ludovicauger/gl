SUBROUTINE GETIBUFR(PREPORT ,KREPORT ,KREPLEN ,&
                    &PIGLOBUF,KIGLOBUF,KIGLBUFL,KIGLBUFP,&
                    &KIBUFMEL,KNOIBUFM,KBUFMSQ ,&
                    &KSLOT   ,KPASS   ,LDFILE  ,LDEND    )  

!**** SUBROUTINE GETIBUFR - GET INPUT BUFR REPORT

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        GET AN INPUT BUFR REPORT EITHER FROM A FILE OR ARRAY

!**   INTERFACE
!     ---------

!        CALL GETIBUFRR(PREPORT ,KREPORT ,KREPLEN ,
!                       PIGLOBUF,KIGLOBUF,KIGLBUFP,
!                       KIBUFMEL,KNOIBUFM,KBUFMSQ ,
!                       KPASS   ,LDFILE  ,LDEND    )  
!     WHERE:
!           PREPORT  = REPORT'S ARRAY
!           KREPORT  = REPORT'S ARRAY
!           KREPLEN  = CURRENT REPORT'S LEN.
!           PIGLOBUF = GLOBAL BUFR ARRAY
!           KIGLOBUF = GLOBAL BUFR ARRAY
!           KIGLBUFL = LENGTH OF GLOBAL BUFR ARRAY
!           KIGLBUFP = CURRENT OF THE GLOBAL BUFR ARRAY
!           KIBUFMEL =
!           KNOIBUFM =
!           KBUFMSQ  =
!           KPASS    =
!           LDFILE   =
!           LDEND    =

!        GETIBUFR IS CALLED BY SUBROUTINES:

!     METHOD
!     ------

!        SIMPLE READ IN/COPY OF A BUFR REPORT.

!     EXTERNALS
!     ---------

!        IOREQ  - IO

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE COMBUFR  , ONLY : NMXGIBUL ,NMXGRBUL ,NMXBR    ,NPBFLI   ,&
            &LCONVF   ,LTOVSF   ,LATOVF   ,LSCATF   ,LSSMIF   ,&
            &LGEOSF   ,LREO3F   ,LAUXBF   ,LIBUFMER
USE YOMCIOD  , ONLY : CCONVIO  ,CTOVSIO  ,CATOVIO  ,CSCATIO  ,&
            &CSSMIIO  ,CGEOSIO  ,CREO3IO  ,CA1BUIO  ,CFBBOI
USE YOMIOD   , ONLY : NOUT     ,NCONVIO  ,NTOVSIO  ,NATOVIO  ,&
            &NSCATIO  ,NSSMIIO  ,NGEOSIO  ,NREO3IO  ,NA1BUIO  ,&
            &NFBBOI  , NIORQTYP ,NFILETYP


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM) :: KBUFMSQ
INTEGER(KIND=JPIM) :: KIGLBUFL
INTEGER(KIND=JPIM) :: KIGLBUFP
INTEGER(KIND=JPIM) :: KNOIBUFM
INTEGER(KIND=JPIM) :: KPASS
INTEGER(KIND=JPIM) :: KREPLEN
INTEGER(KIND=JPIM) :: KSLOT

!     DUMMY LOGICAL SCALARS
LOGICAL LDEND
LOGICAL LDFILE

REAL(KIND=JPRB) ::PREPORT (NPBFLI  ),PIGLOBUF(NMXGRBUL)


!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) ::KREPORT (NPBFLI  ),KIGLOBUF(NMXGIBUL),KIBUFMEL(NMXBR   )



!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: IBUFUNT, IFILE, IFILETYP, ILENIN, ILENOUT, IORQTYP, JCOPY

!     LOCAL CHARACTER SCALARS
CHARACTER*8 :: CLFILE, CLFILEN

!*
!-----------------------------------------------------------------------

!        1.             GET A BUFR REPORT FROM A FILE
!                       -----------------------------

IF(LIBUFMER)                                    GO TO 2

!*          1.1         SEE WHICH FILE TO READ

IORQTYP    = NIORQTYP(11)
IFILETYP   = NFILETYP( 3)
CLFILEN    = 'BUFR'

!*          1.1.1       CONVENTIONAL OBS. FILE

IF(KPASS      == 1)                   THEN
  IF(LCONVF(KSLOT))                     THEN
    IFILE  = NCONVIO(KSLOT)
    CLFILE = CCONVIO(KSLOT)
    LDFILE = .TRUE.
  ELSE
    LDFILE = .FALSE.
  ENDIF
ENDIF

!*          1.1.2       TOVS OBS. FILE

IF(KPASS == 2)                        THEN
  IF(LTOVSF(KSLOT))                     THEN
    IFILE  = NTOVSIO(KSLOT)
    CLFILE = CTOVSIO(KSLOT)
    LDFILE = .TRUE.
  ELSE
    LDFILE = .FALSE.
  ENDIF
ENDIF

!*          1.1.3       ATOVS OBS. FILE

IF(KPASS == 3)                        THEN
  IF(LATOVF(KSLOT))                     THEN
    IFILE  = NATOVIO(KSLOT)
    CLFILE = CATOVIO(KSLOT)
    LDFILE = .TRUE.
  ELSE
    LDFILE = .FALSE.
  ENDIF
ENDIF

!*          1.1.4       SCAT. OBS. FILE

IF(KPASS == 4)                        THEN
  IF(LSCATF(KSLOT))                     THEN
    IFILE  = NSCATIO(KSLOT)
    CLFILE = CSCATIO(KSLOT)
    LDFILE = .TRUE.
  ELSE
    LDFILE = .FALSE.
  ENDIF
ENDIF

!*          1.1.5       SSMI/TRMM OBS. FILE

IF(KPASS == 5)                        THEN
  IF(LSSMIF(KSLOT))                     THEN
    IFILE  = NSSMIIO(KSLOT)
    CLFILE = CSSMIIO(KSLOT)
    LDFILE = .TRUE.
  ELSE
    LDFILE = .FALSE.
  ENDIF
ENDIF

!*          1.1.6       GEOS OBS. FILE

IF(KPASS == 6)                        THEN
  IF(LGEOSF(KSLOT))                     THEN
    IFILE  = NGEOSIO(KSLOT)
    CLFILE = CGEOSIO(KSLOT)
    LDFILE = .TRUE.
  ELSE
    LDFILE = .FALSE.
  ENDIF
ENDIF

!*          1.1.7       RETRIEVED OZONE LAYERS OBS. FILE

IF(KPASS == 7)                        THEN
  IF(LREO3F(KSLOT))                     THEN
    IFILE  = NREO3IO(KSLOT)
    CLFILE = CREO3IO(KSLOT)
    LDFILE = .TRUE.
  ELSE
    LDFILE = .FALSE.
  ENDIF
ENDIF

!*          1.1.8       AUX. OBS. FILE

IF(KPASS == 8)                        THEN
  IF(LAUXBF(KSLOT))                     THEN
    IFILE  = NA1BUIO(KSLOT)
    CLFILE = CA1BUIO(KSLOT)
    LDFILE = .TRUE.
  ELSE
    LDFILE = .FALSE.
  ENDIF
ENDIF

!*          1.1.9       FEEDBACK OBS. FILE

IF(KPASS == 9)                        THEN
!        IF(LAUXBF)                            THEN
  IFILE  = NFBBOI (KSLOT)
  CLFILE = CFBBOI (KSLOT)
  LDFILE = .TRUE.
!        ELSE
!           LDFILE = .FALSE.  
!        ENDIF
ENDIF

!*          1.2         READ

IF(.NOT.LDFILE)                             GO TO 3
ILENIN     = NPBFLI
ILENOUT    = ILENIN
IBUFUNT    = 0
CALL IOREQ (IORQTYP,IFILETYP,CLFILEN,IFILE,CLFILE,&
            &KREPORT,ILENIN,ILENOUT,IBUFUNT)
!    1            PREPORT,ILENIN,ILENOUT,IBUFUNT)

!*          1.2.1       NORMAL IO COMPLITION

IF(IBUFUNT == -1)          THEN
  LDEND    = .FALSE.
  KREPLEN  = ILENOUT
  GO TO 3
ENDIF

!*          1.2.2       END OF FILE

IF(IBUFUNT ==  0)          THEN
  LDEND    = .TRUE.
  GO TO 3
ENDIF

!*          1.2.3       ABNORMAL IO

WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETIBUFR; IO ERROR'')')
WRITE(NOUT,'('' UNIT STATUS='',I10)') IBUFUNT
WRITE(NOUT,'('' UNIT NO.   ='',I10)') IFILE
WRITE(NOUT,'('' UNIT NAME  ='',A)')   CLFILE
CALL ABOR1('SUBROUTINE GETIBUFR')
!*
!-----------------------------------------------------------------------

!        2.             GET NEXT BUFR REPORT FROM MEMORY
!                       --------------------------------

2 CONTINUE

!*          2.0         PRESET/CHECK


!*          2.0.1       CHECK IF ANY MESSAGE LEFT

IF(KBUFMSQ > KNOIBUFM) THEN
  LDEND = .TRUE.
  GO TO 3
ELSE
  LDEND = .FALSE.
ENDIF

!*          2.0.2       NEXT BUFR MESSAGE LENGTH

KREPLEN = KIBUFMEL(KBUFMSQ)

!*          2.0.3       CHECK IF END OF ARRAY

IF(KIGLBUFP+KREPLEN > KIGLBUFL)  THEN
  LDEND = .TRUE.
  GO TO 3
ELSE
  LDEND = .FALSE.
ENDIF

!*          2.1         COPY

DO JCOPY  = 1 , KREPLEN
!     PREPORT(JCOPY) = PIGLOBUF(KIGLBUFP+JCOPY)
  KREPORT(JCOPY) = KIGLOBUF(KIGLBUFP+JCOPY)
ENDDO

!*          2.2         UPDATE GLOBAL ARRAY POSITION

KIGLBUFP = KIGLBUFP + KREPLEN
!*
!-----------------------------------------------------------------------

!        3.             RETURN
!                       ------

3 CONTINUE
RETURN
END SUBROUTINE GETIBUFR
