MODULE QAIMPO

USE PARKIND1  ,ONLY : JPIM, JPRB
USE VARNO_MODULE, ONLY : NVNUMAX
USE PARCMA   , ONLY : JPMXOTP

IMPLICIT NONE

SAVE

!****----------------------------------------------------------------
!****  CD QAIMPO : Gestion de la visualisation des tableaux d'observa
!****  ---------   tions via le sous-programme CAVISO
!****
!****  Auteur    : Ph. Caille                  27/10/92
!****----------------------------------------------------------------
!***
!***  LAVISO : .T. visualisation des tableaux d'observations
!***  LAVOLO : .T. visualisation apres la lecture des observations
!***  LAVORO : .T. visualisation apres les residus observes
!***  LAVOCQ : .T. visualisation apres le controle de qualite
!***  LAVOAN : .T. visualisation apres les analyses Ps, T, u, v et Hu
!***
!***  NBSYVO : nombre de SYNOP a visualiser
!***  NBAIVO : nombre d'AIREP a visualiser
!***  NBSBVO : nombre de SATOB a visualiser
!***  NBDRVO : nombre de DRIBU a visualiser
!***  NBTPVO : nombre de TEMP a visualiser
!***  NBPLVO : nombre de PILOT a visualiser
!***  NBSTVO : nombre de SATEM a visualiser
!***
!***-----------------------------------------------------------------
LOGICAL :: LAVISO
LOGICAL :: LAVOLO
LOGICAL :: LAVORO
LOGICAL :: LAVOCQ
LOGICAL :: LAVOAN
INTEGER(KIND=JPIM) :: NBSYVO
INTEGER(KIND=JPIM) :: NBAIVO
INTEGER(KIND=JPIM) :: NBSBVO
INTEGER(KIND=JPIM) :: NBDRVO
INTEGER(KIND=JPIM) :: NBTPVO
INTEGER(KIND=JPIM) :: NBPLVO
INTEGER(KIND=JPIM) :: NBSTVO

CHARACTER (LEN = 32) :: CLNOM(NVNUMAX) ! caini.F90
CHARACTER (LEN = 10) :: CLUNIT(NVNUMAX) 
CHARACTER (LEN = 13) :: CLTYPO(JPMXOTP)
CHARACTER (LEN = 34) :: CLPRE(16)
CHARACTER (LEN = 34) :: CLZON(5)
REAL(KIND=JPRB) :: ZPRESS(15)
END MODULE QAIMPO
