SUBROUTINE IO_SERV_MAKE_CHUNKS (KNVG_B, KNVG_A, KVAL_B, KNVL_B, KNVL_A, KOFL_A)

!**** *IO_SERV_MAKE_CHUNKS*  - Plan field distribution among IO server tasks

!     Author. 
!     ------- 
!      Philippe Marguinaud *METEO FRANCE*
!      Original : 11-09-2012

USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK, ONLY : LHOOK, DR_HOOK
USE YOMLUN, ONLY : NULOUT

IMPLICIT NONE

! Equilibrage a une unite pres de KNVG_A items sur KNVG_B items 
! (par exemple KNVG_A champs sur KNVG_B procs d'IO). 
! KNVG_A et KNVL_A peuvent être differents; par exemple, chaque 
! processeurs NSTROUT  tient INFD (MYPROC) champs; dans ce cas,
! on cherche l'equilibrage de KNVG_A sur l'ensemble des procs d'IO,
! et KNVL_A represente le nombre de champs sur le proc courant,
! et KOFL_A son offset dans la liste globale.
! En sortie, KVAL_B et KNVL_B sont alloues. KVAL_B contient la liste
! des items B qui recoivent une valeur, et KNVL_B le nombre
! d'items de type A qui lui sont affectes.
! 

! Arguments may be, for instance :
! KNVG_B Number of IO tasks
! KNVG_A Global number of fields
! KNVL_A Number of fields on this processor
! KOFL_A Offset of fields for this processor
! KVAL_B Ranks of IO processors to send to
! KNVL_B Number of fields to send to IO processors

INTEGER (KIND=JPIM), INTENT (IN)           :: KNVG_B
INTEGER (KIND=JPIM), INTENT (IN)           :: KNVG_A
INTEGER (KIND=JPIM), POINTER               :: KVAL_B (:)
INTEGER (KIND=JPIM), POINTER               :: KNVL_B (:)
INTEGER (KIND=JPIM), INTENT (IN), OPTIONAL :: KNVL_A
INTEGER (KIND=JPIM), INTENT (IN), OPTIONAL :: KOFL_A

#include "abor1.intfb.h"

INTEGER (KIND=JPIM) :: IVAL_B1, IVAL_B2
INTEGER (KIND=JPIM) :: INVL_A, I, J
INTEGER (KIND=JPIM) :: JNVL_A, JOFL_A

INTEGER (KIND=JPIM), POINTER               :: IVAL_B (:)
INTEGER (KIND=JPIM), POINTER               :: INVL_B (:)

REAL (KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK ('IO_SERV_MAKE_CHUNKS',0,ZHOOK_HANDLE)

JNVL_A = KNVG_A
IF (PRESENT (KNVL_A)) JNVL_A = KNVL_A

JOFL_A = 0
IF (PRESENT (KOFL_A)) JOFL_A = KOFL_A

IVAL_B => NULL ()
INVL_B => NULL ()

IVAL_B1 = 1 + INT (REAL ( JOFL_A           * KNVG_B, JPRB) / REAL (KNVG_A, JPRB))
IVAL_B2 = 1 + INT (REAL ((JOFL_A+JNVL_A-1) * KNVG_B, JPRB) / REAL (KNVG_A, JPRB))

ALLOCATE (IVAL_B (IVAL_B2-IVAL_B1+1), INVL_B (IVAL_B2-IVAL_B1+1))

IVAL_B = (/ (I, I = IVAL_B1, IVAL_B2) /)

INVL_B = 0
DO INVL_A = 1, JNVL_A
  I = 1 + INT (REAL ((JOFL_A+INVL_A-1) * KNVG_B, JPRB) / REAL (KNVG_A, JPRB))
  INVL_B (I-IVAL_B1+1) = INVL_B (I-IVAL_B1+1) + 1
ENDDO

J = COUNT (INVL_B /=0)

IF (J /= SIZE (INVL_B)) THEN

  ALLOCATE (KVAL_B (J), KNVL_B (J))

  KVAL_B = PACK (IVAL_B, INVL_B /=0)
  KNVL_B = PACK (INVL_B, INVL_B /=0)

  DEALLOCATE (IVAL_B, INVL_B)

ELSE

  KVAL_B => IVAL_B
  KNVL_B => INVL_B

ENDIF

NULLIFY (IVAL_B, INVL_B)

IF (ANY (KVAL_B > KNVG_B)) THEN
  WRITE (NULOUT, '("IO_SERV_MAKE_CHUNKS: KNVG_A = ",I5," JNVL_A = ",I5," JOFL_A = ",I5)') KNVG_A, JNVL_A, JOFL_A
  DO I = 1, SIZE (KVAL_B)
    WRITE (NULOUT, '("KVAL_B = ",I5," INVL_B = ",I5)') KVAL_B (I), KNVL_B (I)
  ENDDO
  CALL ABOR1 ('IO_SERV_MAKE_CHUNKS: IO RANK IS OUT OF BOUNDS')
ENDIF

IF (LHOOK) CALL DR_HOOK ('IO_SERV_MAKE_CHUNKS',1,ZHOOK_HANDLE)

END SUBROUTINE IO_SERV_MAKE_CHUNKS
