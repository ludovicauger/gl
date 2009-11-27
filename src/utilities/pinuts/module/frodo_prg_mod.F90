MODULE FRODO_MOD
  !
  ! Version 2005.1118 by JD GRIL
  !
#include "mykind.h"
  !
  USE PARKIND1, ONLY : JPIM, JPRB
  USE CONSTANTES_STANDART, ONLY : LENNF, CDEGR, CRADN, CGRAD, C1RNO, C1YES, FPI
  USE NEW_TYPES, ONLY : FACAD
  USE STRING_CONVERT, ONLY : NAME_FILE
  USE CADRE_FA, ONLY : DATA_FA_CAD, PRINT_DATA_FA
  USE DEBUG_MOD, ONLY : FREE_FILEID

  IMPLICIT NONE

CONTAINS

  INTEGER(KIND=JPIM) FUNCTION FRODO (NARG) RESULT (IRROR)

    INTEGER(KIND=JPIM), INTENT(IN)                                          :: NARG


    TYPE(FACAD)                                                :: VALCAD
    INTEGER(KIND=JPIM)                                         :: IU
    CHARACTER(1_JPIM)                                          :: UNI, OF    
    CHARACTER(LEN=LENNF)                                       :: CI, OUTN
    LOGICAL                                                    :: FLGF  
    !
    ! A cause du compilateur hp jusqu a la version 2.5.3
    ! ou il faut utiliser le getarg de la lib77 (avec +U77)
    !
    _EXTERN1_(IARGC, GETARG)
    IRROR= 0_JPIM
    IU   = FREE_FILEID(11_JPIM)
    FLGF = .TRUE.

    SELECT CASE (NARG)
    CASE (1_JPIM)
       CALL GETARG(1_JPIM,CI)
       UNI = CDEGR
       OF  = C1YES
    CASE (2_JPIM)
       CALL GETARG(1_JPIM,CI) 
       CALL GETARG(2_JPIM,UNI)
       OF  = C1YES
    CASE (3_JPIM)
       CALL GETARG(1_JPIM,CI) 
       CALL GETARG(2_JPIM,UNI)
       CALL GETARG(3_JPIM,OF)
    CASE DEFAULT
       CALL TEXTERR
       RETURN
    END SELECT
    IF (UNI /= CDEGR.AND.UNI /= CRADN.AND.UNI /= CGRAD) THEN 
       CALL TEXTERR
       IRROR=-1_JPIM
       RETURN   
    END IF
    CALL DATA_FA_CAD(IRROR,IU,CI,VALCAD,FLGF)
    IF (IRROR < 0_JPIM) RETURN   
    IF (OF == C1RNO) THEN
       CALL PRINT_DATA_FA(VALCAD,UNI)
    ELSE IF (OF == C1YES) THEN
       OUTN = 'INFO.' // NAME_FILE(CI) 
       CALL PRINT_DATA_FA(VALCAD,UNI,OUTN)
    ELSE
       CALL TEXTERR
       IRROR=-1_JPIM
       RETURN   
    END IF
  END FUNCTION FRODO

  SUBROUTINE TEXTERR
    WRITE(*,*) 'NEEDS ONE, TWO OR THREE ARGUMENTS : '
    WRITE(*,*) '   1) REQUIERED : INPUT FILE'
    WRITE(*,*) '   2) OPTIONAL  : UNIT OF LAT-LON VALUES :'
    WRITE(*,*) '          R FOR RADIANS'
    WRITE(*,*) '          G FOR GRADES'
    WRITE(*,*) '          D FOR DEGREES (DEFAULT)'
    WRITE(*,*) '   3) OPTIONAL  : RESULTS :'
    WRITE(*,*) '          Y FOR RESULTS IN OUTPUT FILE NAMED "INFO.INPUT_FILE_NAME (DEFAULT)"'
    WRITE(*,*) '          N FOR RESULTS ON SCREEN'
    WRITE(*,*) ' TRY AGAIN !!!'
  END SUBROUTINE TEXTERR

END MODULE FRODO_MOD
