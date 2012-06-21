SUBROUTINE GETOBUFR(PREPORT ,KREPORT ,KREPLEN,&
                    &PGLOBBUF,KGLOBBUF,KBUFARL,KGLBUFP,&
                    &KBUFMEL ,KNOBUFM ,KNEXTBM,&
                    &LDEND                             )  

!**** SUBROUTINE GETOBUFR - GET OUTPUT BUFR REPORT

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        GET AN OUTPUT BUFR REPORT EITHER FROM A FILE OR ARRAY

!**   INTERFACE
!     ---------

!        CALL GETOBUFR(PREPORT ,KREPORT ,KREPLEN,
!                      PGLOBBUF,KGLOBBUF,KBUFARL,KGLBUFP,
!                      KPASS   ,LDFILE  ,LDEND   )  
!                      KBUFMEL ,KNOBUFM ,KNEXTBM,
!                      LDEND                             )  
!     WHERE:
!           PREPORT  = REPORT'S ARRAY
!           KREPORT  = REPORT'S ARRAY
!           KREPLEN  = CURRENT REPORT'S LEN.
!           PGLOBBUF = GLOBAL BUFR ARRAY
!           KGLOBBUF = GLOBAL BUFR ARRAY
!           KBUFARL  = LEN. OF THE GLOBAL BUFR ARRAY
!           KGLBUFP  = CURRENT POINTER OF THE GLOBAL BUFR ARRAY
!           KBUFMEL  = LEN.s OF INDIVIDUAL BUFR MESSAGES
!           KNOBUFM  = NO. OF OUTPUT BUFR MESSAGES
!           KNEXTBM  = NEXT BUFR MESSAGE NO.
!           LDEND    = END SWITCH

!        GETOBUFR IS CALLED BY SUBROUTINES:

!     METHOD
!     ------

!        SIMPLE READ IN/COPY OF A BUFR REPORT.

!     EXTERNALS
!     ---------


!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE COMBUFR  , ONLY : NMXGIBUL ,NMXGRBUL ,NMXBR    ,NPBFLI   ,LOBUFMER


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM) :: KBUFARL
INTEGER(KIND=JPIM) :: KGLBUFP
INTEGER(KIND=JPIM) :: KNEXTBM
INTEGER(KIND=JPIM) :: KNOBUFM
INTEGER(KIND=JPIM) :: KREPLEN

!     DUMMY LOGICAL SCALARS
LOGICAL LDEND

REAL(KIND=JPRB) ::PREPORT (NPBFLI  ),PGLOBBUF(NMXGRBUL)


!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) ::KREPORT (NPBFLI  ),KGLOBBUF(NMXGIBUL),KBUFMEL (NMXBR   )



!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: IGLBUFP, JCOPY

!*
!-----------------------------------------------------------------------

!        1.             GET OUTPUT BUFR REPORT FROM A FILE
!                       ----------------------------------

IF(LOBUFMER)                                    GO TO 2

!*          1.1         NOTHING TO DO YET

GO TO 3
!*
!-----------------------------------------------------------------------

!        2.             GET OUTPUT BUFR REPORT FROM MEMORY
!                       ----------------------------------

2 CONTINUE

!*          2.1         CHECK IF PAST LAST REPORT, IF NOT TAKE
!                       REPORTS LEN.

IF(KNEXTBM > KNOBUFM)         THEN
  LDEND   = .TRUE.
  GO TO 3
ELSE
  LDEND   = .FALSE.
  KREPLEN = KBUFMEL(KNEXTBM)
ENDIF

!*          2.2         CHECK IF PAST END OF ARRAY

IGLBUFP = KGLBUFP + KREPLEN
IF(IGLBUFP > KBUFARL)         THEN
  LDEND = .TRUE.
  GO TO 3
ELSE
  LDEND = .FALSE.
ENDIF

!*          2.3         COPY

DO JCOPY = 1 , KREPLEN
  KREPORT(JCOPY) = KGLOBBUF(KGLBUFP+JCOPY)
!     PREPORT(JCOPY) = PGLOBBUF(KGLBUFP+JCOPY)
ENDDO

!*          2.4         UPDATE GLOBAL ARRAY POSITION

KGLBUFP = IGLBUFP
!*
!-----------------------------------------------------------------------

!        3.             RETURN
!                       ------

3 CONTINUE
RETURN
END SUBROUTINE GETOBUFR
