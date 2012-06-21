SUBROUTINE GETISIMR(PREPORT ,KREPORT ,KREPLEN,&
                    &PGLOBSIM,KGLOBSIM,KIGLSIML,KIGLSIMP,&
                    &KNOISIMM,KSIMMSQ ,&
                    &KSLOT   ,KPASS   ,LDFILE ,LDEND   )  

!**** SUBROUTINE GETISIMR - GET SIM. OBS. REPORT

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        GET A SIM. OBS. REPORT EITHER FROM A FILE OR ARRAY

!**   INTERFACE
!     ---------

!        CALL GETISIMR(PREPORT ,KREPORT ,KREPLEN,
!                      PGLOBSIM,KGLOBSIM,KIGLSIML,KIGLSIMP,
!                      KNOISIMM,KSIMMSQ ,
!                      KSLOT   ,KPASS   ,LDFILE ,LDEND   )  
!     WHERE:
!           PREPORT  = REPORT'S ARRAY
!           KREPORT  = REPORT'S ARRAY
!           KREPLEN  = CURRENT REPORT'S LEN.
!           PGLOBSIM = GLOBAL SIM. OBS. ARRAY
!           KGLOBSIM = GLOBAL SIM. OBS. ARRAY
!           KIGLSIML = LEN. OF GLOBAL SIM. OBS. ARRAY
!           KIGLSIMP = CURRENT OF THE GLOBAL SIM. OBS. ARRAY
!           KNOISIMM =
!           KSIMMSQ  =
!           KSLOT    =
!           KPASS    =
!           LDFILE   =
!           LDEND    = EOF/END SWITCH

!        GETISIMR IS CALLED BY SUBROUTINES:

!     METHOD
!     ------

!        SIMPLE READ IN/COPY OF A SIM. OBS. REPORT.

!     EXTERNALS
!     ---------

!        IOREQ  - IO

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMSIM   , ONLY : LISIMMER ,NMXGISML ,NMXGRSML ,NMXSRL
USE YOMSIMF  , ONLY : NSIMHEL  ,NSIRLN   ,NSILEV   ,NSIMBEL
USE YOMCIOD  , ONLY : CSIMUIO
USE YOMIOD   , ONLY : NOUT     ,NSIMUIO  ,NIORQTYP ,NFILETYP


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM) :: KIGLSIML
INTEGER(KIND=JPIM) :: KIGLSIMP
INTEGER(KIND=JPIM) :: KNOISIMM
INTEGER(KIND=JPIM) :: KPASS
INTEGER(KIND=JPIM) :: KREPLEN
INTEGER(KIND=JPIM) :: KSIMMSQ
INTEGER(KIND=JPIM) :: KSLOT

!     DUMMY LOGICAL SCALARS
LOGICAL LDEND
LOGICAL LDFILE

REAL(KIND=JPRB) ::PREPORT (NMXSRL  ),PGLOBSIM(NMXGRSML)


!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) ::KREPORT (NMXSRL  ),KGLOBSIM(NMXGISML)


!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: IFILE, IFILETYP, ILENIN, ILENOUT, INOLEV,&
             &IORQTYP, IPOINT, IREPLEN, ISIMUNT, JCOPY, &
             &JLEV

!     LOCAL CHARACTER SCALARS
CHARACTER*8 :: CLFILE, CLFILEN

!*
!-----------------------------------------------------------------------

!        1.             GET A SIM. OBS. REPORT FROM A FILE
!                       ----------------------------------

IF(LISIMMER)                                    GO TO 2

!*          1.1         SIM. OBS. FILE

IFILE   = NSIMUIO(KSLOT)
CLFILE  = CSIMUIO(KSLOT)
IORQTYP = NIORQTYP(11)
IFILETYP= NFILETYP( 6)
CLFILEN = 'ORDINARY'

!*          1.2         READ


!*          1.2.1       GET HEADER

ILENIN  = NSIMHEL
ILENOUT = ILENIN
ISIMUNT = 0
CALL IOREQ (IORQTYP,IFILETYP,CLFILEN,IFILE,CLFILE,&
            &PREPORT(NSIRLN  ),ILENIN,ILENOUT,ISIMUNT)

!*          1.2.1.1     NORMAL IO COMPLITION

IF(ISIMUNT == -1)          THEN
  LDEND   = .FALSE.
  KREPLEN = NINT(PREPORT(NSIRLN  ))
  GO TO 122
ENDIF

!*          1.2.1.2     END OF FILE

IF(ISIMUNT ==  0)          THEN
  LDEND    = .TRUE.
  GO TO 3
ENDIF

!*          1.2.1.3     ABNORMAL IO

WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETISIMR; IO ERROR'')')
WRITE(NOUT,'('' ISIMUNT='',I10)') ISIMUNT
WRITE(NOUT,'('' CLFILE ='',A)')   CLFILE
CALL ABOR1('SUBROUTINE GETISIMR')

!*          1.2.2       FURTHER READ OF BODY ENTRIES

122 CONTINUE
INOLEV  = NINT(PREPORT(NSILEV))
IPOINT  = NSIMHEL - NSIMBEL + 1
DO JLEV = 1 , INOLEV
  ILENIN  = NSIMBEL
  ILENOUT = ILENIN
  ISIMUNT = 0
  IPOINT  = IPOINT + NSIMBEL
  CALL IOREQ (IORQTYP,IFILETYP,CLFILEN,IFILE,CLFILE,&
   &PREPORT(IPOINT),ILENIN,ILENOUT,ISIMUNT)

!*          1.2.2.1     NORMAL IO COMPLITION

  IF(ISIMUNT == -1)          THEN
    LDEND   = .FALSE.
    GO TO 1224
  ENDIF

!*          1.2.2.2     END OF FILE

  IF(ISIMUNT ==  0)          THEN
    LDEND    = .TRUE.
    GO TO 3
  ENDIF

!*          1.2.2.3     ABNORMAL IO

  WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETISIMR; IO ERROR'')')
  WRITE(NOUT,'('' ISIMUNT='',I10)') ISIMUNT
  WRITE(NOUT,'('' CLFILE ='',A)')   CLFILE
  CALL ABOR1('SUBROUTINE GETISIMR')

!*          1.2.2.4     CLOSE THE LOOP

  1224 continue
ENDDO

!*          1.2.3       OTHERWISE EXIT

GO TO 3
!*
!-----------------------------------------------------------------------

!        2.             GET A SIM. OBS. REPORT FROM MEMORY
!                       ----------------------------

2 CONTINUE

!*          2.1         CHECK IF END OF ARRAY

IF(KIGLSIMP >= KIGLSIML   )           THEN
  LDEND = .TRUE.
  GO TO 3
ELSE
  LDEND = .FALSE.
ENDIF

!*          2.2         COPY

IREPLEN = NINT(PGLOBSIM(KIGLSIMP+NSIRLN))
DO JCOPY = 1 , IREPLEN
  PREPORT(JCOPY) = PGLOBSIM(KIGLSIMP+JCOPY)
ENDDO
KIGLSIMP = KIGLSIMP + IREPLEN
KREPLEN  = IREPLEN
!*
!-----------------------------------------------------------------------

!        3.             RETURN
!                       ------

3 CONTINUE
RETURN
END SUBROUTINE GETISIMR
