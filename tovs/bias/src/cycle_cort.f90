  PROGRAM CYCLE_CORT

  USE RAD_BIAS

  IMPLICIT NONE

! CAT TOGETHER CORT PLOT FILES FROM CYCLING BIAS CORRECTION.
!-----------------------------------------------------------

  INTEGER, EXTERNAL :: IYMD2C
  
  INTEGER :: JYEAR, JMON, JDAY, ILFN, ITIM, IERR
  INTEGER :: JYEARt, JMONt, JDAYt, ILFNt, ITIMt

  CHARACTER(LEN=80) :: YPARMS, YPFTABB, YDEL
  CHARACTER(LEN=8)  :: YTABB
  CHARACTER(LEN=3)  :: YSAT
  CHARACTER(LEN=4)  :: CEXPT, CEXPTt
  CHARACTER(LEN=6)  :: CSUITE, CSUITEt

  TYPE(BIAS) :: cort_tovs

!---------------------------------------------------------------------------
! INITIALIZE CONSTANTS AND VARIABLES.

  INTEGER :: count = 0

!---------------------------------------------------------------------------
! NAMELIST INPUT

  INTEGER :: ISAT

  NAMELIST /INPUTS/ ISAT

!---------------------------------------------------------------------------
! BEGIN MAIN PROGRAM

  READ(5,INPUTS,END=100)

  100  CONTINUE

  JYEAR = 0
  JMON = 0
  JDAY = 0
  ITIM = 0
  CEXPT = ' '
  CSUITE = ' '
  

! OPEN INPUT LIST FILE

  OPEN(30,FORM='FORMATTED')

! OPEN OUTPUT FILES

  CALL OPEN_BIAS(UNIT=21,MODE='NEW')

mainloop:&
  DO
    READ(30,210,END=999,ERR=999) JYEARt, JMONt, JDAYt, ITIMt, CSUITEt, CEXPTt
    210 FORMAT(1X,I4,3I2,1X,A6,1X,A4)

    IF ((JYEAR == JYEARt) .AND. (JMON == JMONt) .AND. (JDAY == JDAYt) .AND. &
        (CSUITE == CSUITEt) .AND. (CEXPT == CEXPTt)) THEN
      CYCLE mainloop
    ELSE
      JYEAR = JYEARt
      JMON = JMONt
      JDAY = JDAYt
      ITIM = ITIMt
      CSUITE = CSUITEt
      CEXPT = CEXPTt
    ENDIF

    ILFN = 10000*JYEAR + 100*JMON + JDAY

    WRITE(YTABB,'(I8)') ILFN
    WRITE(YSAT,'(I3)') ISAT

    PRINT *, 'DATE = ', YTABB, ', CSUITE, ', CEXPT

    YPFTABB = 'cort_'//YSAT//'_'//YTABB//'00'
!---------------------------------------------------------------------------
!   GET CORT FILES

    IF (CSUITE == 'esuite') THEN
      YPARMS = 'ecfile -da -p/emos/an/0011/bias/'//YTABB//'/cor/'//YPFTABB// &
               ' get '//YPFTABB                                ! esuite
    ELSEIF (CSUITE == 'prepan') THEN
      YPARMS = 'ENV=$HOME/.kshrc ksh ecp ec:/prepan/'//CEXPT//'/bias/' &   ! prepan
                 //YTABB//'/cor/'//YPFTABB
    ELSEIF (CSUITE == '   ops') THEN
      YPARMS = 'ecfile -da -p/emos/an/0001/bias/'//YTABB//'/cor/'//YPFTABB// &
                ' get '//YPFTABB                                ! esuite
    ELSE
      PRINT *, 'BAD SUITE TYPE : ', CSUITE
    ENDIF
 
    YDEL = 'rm '//YPFTABB
 
    PRINT * ,' Executing    ',YPARMS
    CALL SYSTEM(YPARMS)
 
!---------------------------------------------------------------------------
!   OPEN CORT FILE

    PRINT * ,' OPENING FILE ',YPFTABB

    CALL OPEN_BIAS(UNIT=20,NAME=YPFTABB)

readloop:&
    DO
      CALL READ_BIAS(UNIT=20,RADS=cort_tovs,IERR=ierr)
      IF (ierr /= 0) EXIT

      CALL WRITE_BIAS(UNIT=21,RADS=cort_tovs)
      count = count + 1
    ENDDO readloop

    CALL CLOSE_BIAS(UNIT=20)
    CALL SYSTEM(YDEL)

  ENDDO mainloop

  999 CONTINUE
  PRINT *, 'NUMBER OF RECORDS WRITTEN = ', count

  CALL CLOSE_BIAS(UNIT=21)
  CLOSE(30)

  END PROGRAM CYCLE_CORT
