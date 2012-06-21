PROGRAM ALTO
  !
  !Version 2006.0411 JD Gril
  !
#include "mykind.h"
  !
  USE PARKIND1, ONLY : JPIM, JPRB
  USE SUBDO_MOD, ONLY : SUBDO
  USE DOMOLALO_MOD, ONLY : YRMA
  USE EDITFIELD_MOD, ONLY : EDITFIELD
  USE CONEO_MOD, ONLY : CONEO
  USE PSEUDO_MOD, ONLY : PSEUDO_TEMP
  USE ECTOPLASM_MOD, ONLY : ECTO
  USE FRODO_MOD, ONLY : FRODO
  USE MAKDO_MOD, ONLY : MAKDOM

  USE CONSTANTES_STANDART, ONLY : LENNF
  USE STRING_CONVERT, ONLY : NAME_FILE

  INTEGER                    :: IARGC, NARG, IRET, IX
  CHARACTER(LEN=LENNF)       :: CI

  !
  ! A cause du compilateur hp jusqu a la version 2.5.3
  ! ou il faut utiliser le getarg de la lib77 (avec +U77)
  !
  _EXTERN1_(IARGC, GETARG)

  NARG = IARGC()
  CALL GETARG(0_JPIM,CI)
  CI = NAME_FILE(CI)
  WRITE (*,*) '*******************************'
  WRITE (*,*) '* PROGRAM : ',TRIM(CI)
  WRITE (*,*) '*******************************'
  IX = INDEX(CI,"_SH",BACK=.TRUE.) + INDEX(CI,"_sh",BACK=.TRUE.)
  IF (IX.NE.0) CI = CI(1:IX-1)
  SELECT CASE (TRIM(CI))
  CASE ('DOMOLALO','domolalo') 
     IRET=YRMA(NARG)
  CASE ('MAKDO','makdo') 
     IRET=MAKDOM(NARG)
  CASE ('SUBDO','subdo') 
     IRET=SUBDO(NARG)
  CASE ('FRODO','frodo')
     IRET=FRODO(NARG)
  CASE ('ECTO','ecto')
     IRET=ECTO(NARG)
  CASE ('EDF','edf')
     IRET=EDITFIELD(NARG)
  CASE ('PSEUDO','pseudo')
     IRET=PSEUDO_TEMP(NARG)
  CASE ('CONEO','coneo')
     IRET=CONEO(NARG)
  CASE DEFAULT
     WRITE (*,*) '*******************************'
     WRITE (*,*) '*    GENERIC PROGRAM NAME :   *' 
     WRITE (*,*) '*   YOU MUST USE A LINK NAME  *'
     WRITE (*,*) '*******************************'
  END SELECT
  ! error or not
  WRITE (*,*) '*******************************'
  WRITE (*,*) '*       PROGRAM FINISHED      *'
  SELECT CASE (IRET)
  CASE (-5_JPIM,-1_JPIM)
     WRITE (*,*) '*  WITH ERROR N° : ',IRET,'       *'  
  CASE DEFAULT
     WRITE (*,*) '*       WITH NO ERROR         *'     
  END SELECT
  WRITE (*,*) '*******************************'

END PROGRAM ALTO
