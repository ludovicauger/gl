SUBROUTINE IO_SERV_LOG (YDIOS, CDMESS, KTYPE, LDCLOSE)

!**** *IO_SERV_LOG*  - Write IO serv log (XML format)

!     Author. 
!     ------- 
!      Philippe Marguinaud *METEO FRANCE* 
!      Original : 01-01-2011

!     Modifications :
!     P. Marguinaud : 10-10-2013 : Cleaning
!     M.Hamrud      : 01-03-2015 : Return directly (without opening file)  if NMSG_LEVEL == 0
!     R. El Khatib  : 09-03-2015 : flexible directory for output xml files
!     F. Vana       : 17-12-2015 : Support for single precision.


USE PARKIND1,   ONLY : JPRB, JPIM, JPRD
USE YOMHOOK,    ONLY : LHOOK, DR_HOOK
USE YOMIO_SERV, ONLY : IO_SERV,              &
                     & CIO_SERV_PROCESS_LABL
USE YOMLUN,     ONLY : NUIO_SERV_LOG

IMPLICIT NONE

! IO server
TYPE (IO_SERV),      INTENT (INOUT)        :: YDIOS
! String to be printed
CHARACTER (LEN=*),   INTENT (IN), OPTIONAL :: CDMESS
! XML tag : 1 = opening tag, 2 = closing tag, 3 = open/close
INTEGER (KIND=JPIM), INTENT (IN), OPTIONAL :: KTYPE
! Close IO serv log
LOGICAL,             INTENT (IN), OPTIONAL :: LDCLOSE

CHARACTER(LEN=32)   :: CLIO_SERV_LOG
INTEGER (KIND=JPIM) :: ITYPE1
CHARACTER(LEN=32)   :: CLBTIME
REAL (KIND=JPRD)    :: ZTIME
CHARACTER(LEN=32)   :: CLTIME

REAL (KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK ('IO_SERV_LOG',0,ZHOOK_HANDLE)

IF(YDIOS%NMSG_LEVEL == 0) THEN
  IF (LHOOK) CALL DR_HOOK ('IO_SERV_LOG',1,ZHOOK_HANDLE)
  RETURN
ENDIF

ITYPE1 = 3_JPIM
IF (PRESENT (KTYPE)) ITYPE1 = KTYPE

CALL FI_GETTIMEOFDAY (ZTIME)

IF (PRESENT (CDMESS)) THEN


  IF (.NOT. YDIOS%LLOG_OPEN) THEN

    YDIOS%ZBTIME = ZTIME
    WRITE (CLBTIME, '(E20.15)') ZTIME

    WRITE (CLIO_SERV_LOG, '("io_serv.",I6.6,".xml")') YDIOS%MYPROC_WRIO
    OPEN (NUIO_SERV_LOG, FILE=TRIM(YDIOS%COXMLDIR)//'/'//CLIO_SERV_LOG, FORM='FORMATTED')

    IF (YDIOS%LIO_SERVER) THEN
      WRITE (NUIO_SERV_LOG, '("<io_serv type=""io"" rank=""",I6.6,"""'//                            &
                           & ' level=""'//TRIM(CIO_SERV_PROCESS_LABL(YDIOS%NPROCESS_LEVEL))//'""'// &
                           & ' basetime=""'//TRIM(CLBTIME)//'""'//                                  &
                           &'>")') YDIOS%MYPROC_WRIO
    ELSE
      WRITE (NUIO_SERV_LOG, '("<io_serv type=""wr"" rank=""",I6.6,"""'//                             &
                           & ' level=""'//TRIM(CIO_SERV_PROCESS_LABL(YDIOS%NPROCESS_LEVEL))//'""'//  &
                           & ' basetime=""'//TRIM(CLBTIME)//'""'//                                   &
                           &'>")') YDIOS%MYPROC_WRIO
    ENDIF

    YDIOS%LLOG_OPEN = .TRUE.

    IF (YDIOS%LMSG_FLUSH) CALL FLUSH (NUIO_SERV_LOG)

  ENDIF


  ZTIME = ZTIME - YDIOS%ZBTIME
  WRITE (CLTIME, '(E14.8)') ZTIME

  SELECT CASE (ITYPE1)

    CASE (1)
      WRITE (NUIO_SERV_LOG, '(A)') '<'//TRIM (CDMESS)//' time="'//TRIM(CLTIME)//'">'

    CASE (2)
      WRITE (NUIO_SERV_LOG, '(A)') '</'//TRIM (CDMESS)//'>'

    CASE (3)
      WRITE (NUIO_SERV_LOG, '(A)') '<'//TRIM (CDMESS)//' time="'//TRIM(CLTIME)//'"/>'

    CASE DEFAULT

      WRITE (NUIO_SERV_LOG, '(A)') TRIM (CDMESS)

  END SELECT

  IF (YDIOS%LMSG_FLUSH) CALL FLUSH (NUIO_SERV_LOG)

ENDIF


IF (PRESENT (LDCLOSE) .AND. YDIOS%LLOG_OPEN) THEN

  IF (LDCLOSE) THEN
    WRITE (NUIO_SERV_LOG, '("</io_serv>")')
    CLOSE (NUIO_SERV_LOG)
    YDIOS%LLOG_OPEN = .FALSE.
  ENDIF

ENDIF

IF (LHOOK) CALL DR_HOOK ('IO_SERV_LOG',1,ZHOOK_HANDLE)

END SUBROUTINE IO_SERV_LOG


