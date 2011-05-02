!!    ######################### 
      MODULE MODI_CH_OPEN_INPUTB
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!!    ######################### 
!!
INTERFACE
!!
SUBROUTINE CH_OPEN_INPUTB(HKEYWORD,KCHANNEL,KLUOUT)
IMPLICIT NONE
CHARACTER(LEN=*), INTENT(IN) :: HKEYWORD         ! keyword for positioning
INTEGER         , INTENT(IN) :: KCHANNEL         ! I/O channel to choose
INTEGER,          INTENT(IN) :: KLUOUT           ! output listing logical unit
END SUBROUTINE CH_OPEN_INPUTB
!!
END INTERFACE
!!
END MODULE MODI_CH_OPEN_INPUTB
!!
!!    ######################################################################### 
      SUBROUTINE CH_OPEN_INPUTB(HKEYWORD,KCHANNEL,KLUOUT)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!!    #########################################################################
!!
!!*** *CH_OPEN_INPUTB*
!!
!!    PURPOSE
!!    -------
!       Open the general purpose chemical input file and position the
!     file pointer after the indicated keyword.
!!
!!**  METHOD
!!    ------
!!      An unused input channel is selected using OPEN_ll.
!!    The file will be rewinded
!!    at each call and data will be read in using (A8)-format until the
!!    given keyword is found. The following comment line will then
!!    be read and printed and the input channel number will be returned.
!!    After reading the needed data, the user must assure that the file
!!    will be closed and that the unit will be freed using CLOSE_ll.
!!
!!    REFERENCE
!!    ---------
!!    MesoNH book 2
!!
!!    AUTHOR
!!    ------
!!    K. Suhre   *Laboratoire d'Aerologie*
!!
!!    MODIFICATIONS
!!    -------------
!!    Original 03/11/95
!!    05/08/96 (K. Suhre) restructured
!!    11/08/98 (N. Asencio) add parallel code
!!
!!    EXTERNAL
!!    --------
!!
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!    none
!!
!
!-------------------------------------------------------------------------------
!
!*       0.     DECLARATIONS
!               ------------
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
CHARACTER(LEN=*), INTENT(IN) :: HKEYWORD         ! keyword for positioning
INTEGER         , INTENT(IN) :: KCHANNEL         ! I/O channel to choose
INTEGER,          INTENT(IN) :: KLUOUT           ! output listing logical unit
!
!*      0.2    declarations of local variables
!
CHARACTER(LEN=79) :: YIN ! character string for line-by-line read
!
!-------------------------------------------------------------------------------
!
!*       1.    READ INPUT DATA UNTIL KEYWORD IS FOUND
!              --------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('CH_OPEN_INPUTB',0,ZHOOK_HANDLE)
REWIND(KCHANNEL)
!
! open the input file
WRITE(KLUOUT,*) "CH_OPEN_INPUTB: opened channel ", KCHANNEL, &
                " for input chemistry file "
!
! read general comment line and print it
READ(KCHANNEL,"(A)") YIN
WRITE(KLUOUT, *) YIN
!
search_key : DO
  READ(KCHANNEL,"(A8)", END=100) YIN
  IF (HKEYWORD(1:8) .EQ. YIN(1:8)) EXIT search_key
ENDDO search_key
!
! read specific comment line and print it
WRITE(KLUOUT,*) &
   "Keyword ", HKEYWORD(1:8), " has been found, the specific comment is:"
READ(KCHANNEL,"(A)") YIN
WRITE(KLUOUT, *) YIN
!
IF (LHOOK) CALL DR_HOOK('CH_OPEN_INPUTB',1,ZHOOK_HANDLE)
RETURN
!
!-------------------------------------------------------------------------------
!
!*       2.    IF THE KEYWORD HAS NOT BEEN FOUND, ABORT
!              ---------------------------------------
!
100 CONTINUE
WRITE(KLUOUT,*) "CH_OPEN_INPUTB-Error: Keyword ", HKEYWORD(1:8), " not found."
CALL ABOR1_SFX('CH_OPEN_INPUTB: KEYWORD '//HKEYWORD(1:8)//' NOT FOUND')
!
IF (LHOOK) CALL DR_HOOK('CH_OPEN_INPUTB',1,ZHOOK_HANDLE)
END SUBROUTINE CH_OPEN_INPUTB
