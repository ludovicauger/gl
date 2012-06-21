SUBROUTINE DT2BUTS(KDATE,KTIME,KSLOT)

!**** SUBROUTINE DT2BUTS - FIND OUT BUFR TIME SLOT                             

!        D. VASILJEVIC   ECMWF     30/9/94                                      

!**   PURPOSE                                                                   
!     -------                                                                   

!        FIND OUT BUFR TIME SLOT FROM DATE AND TIME 

!**   INTERFACE                                                                 
!     ---------                                                                 

!        CALL DT2BUTS(KDATE,KTIME,KSLOT)
!     WHERE:
!           KNOSLTS = TOTAL NO. OF TIME SLOTS

!        DT2BUTS IS CALLED BY

!**   METHOD                                                                    
!     ------                                                                    

!**   EXTERNALS
!     ---------

!        TIMDIF -
!        ENDRUN -


!-----------------------------------------------------------------------        


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE COMBUFR  , ONLY : NBFDATE  ,NBFTIME
USE YOMGLP   , ONLY : NANCDY   ,NANMIN   ,NOBF
USE YOMIOD   , ONLY : NOUT

IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER(KIND=JPIM), EXTERNAL :: IYMD2CD



!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM) :: KDATE
INTEGER(KIND=JPIM) :: KSLOT
INTEGER(KIND=JPIM) :: KTIME


!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: IANCDY, IANHOU, IANMIN, IRET, ITMO100, JT

!     LOCAL REAL SCALARS
REAL(KIND=JPRB) :: ZTIMDIF


!*
!-----------------------------------------------------------------------

!        1.             FIND OUT BUFR TIME SLOT                               
!                       -----------------------                               


!*          1.0         

IANCDY = NANCDY
IANMIN = NANMIN


!*          1.1         LOOP OVER ALL BUFR TIME SLOTS

ITMO100= KTIME / 100
DO JT = 1 , NOBF
  IRET   = 0
  NANCDY = IYMD2CD(NBFDATE(JT),IRET)
  IF(IRET /= 0)     THEN
    WRITE(NOUT,'(''0DT2BUTS; ERROR: '',I10,'' IN IYMD2CD'')') IRET
    CALL ABOR1('SUBROUTINE DT2BUTS')
  ENDIF
  IANHOU = NBFTIME(JT) / 10000
  NANMIN = IANHOU * 60
  CALL TIMDIF(KDATE,ITMO100,ZTIMDIF)
  IF(ABS(ZTIMDIF) > 180._JPRB)                   GO TO 1101
  KSLOT  = JT
  GO TO 112
  1101 continue
ENDDO

!*          1.1.1       NO TIME SLOT FOUND

WRITE(NOUT,'(''0ERROR IN DT2BUTS'')')
WRITE(NOUT,'('' NO BUFR TIME SLOT FOUND'')')
CALL ABOR1('SUBROUTINE DT2BUTS')

!*          1.1.2       CHECK LIMITS

112 CONTINUE
IF(KSLOT <    0.OR.KSLOT > NOBF    ) THEN
  WRITE(NOUT,'(''0ERROR IN DT2BUTS'')')
  WRITE(NOUT,'('' FOUND BUFR TIME SLOT OUT OF RANGE'')')
  CALL ABOR1('SUBROUTINE DT2BUTS')
ENDIF

!*          1.2         RESTORE SAVED PARAMETERS

NANCDY = IANCDY
NANMIN = IANMIN
!*                                                                              
!-----------------------------------------------------------------------        

!        2.             RETURN
!                       ------

2 CONTINUE

RETURN
END SUBROUTINE DT2BUTS
