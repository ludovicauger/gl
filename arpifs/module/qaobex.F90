MODULE QAOBEX

#include "tsmbkind.h"

USE PARDIMO


IMPLICIT NONE

SAVE

!****----------------------------------------------------------------
!****  CD QAOBEX : Tableaux contenant toutes les observations lues
!****     ------   dans le fichier CMAFOC
!****
!****   Auteur :     Ph. Caille   27/01/92
!****----------------------------------------------------------------
!     JPNBAO   : nombre maximum d'articles d'observations
!     MOXPNT   : tableau des pseudo-adresses des observations dans
!                ROLL ou MOBS
!     MOPOSI   : tableau des positions eventuelles des observations
!                de ROLL/MOLL dans ROBSAR/MOBSAR
!     MADOXP   : adresse du tableau MOXPNT
!     MADOPO   : adresse du tableau MOPOSI
INTEGER_M, PARAMETER :: JPNBAO=1000

INTEGER_M,ALLOCATABLE:: MOXPNT(:)
INTEGER_M,ALLOCATABLE:: MOPOSI(:)

INTEGER_M :: MNBOLU(JPNBAO)
INTEGER_M :: MPROLU(JPNBAO)
INTEGER_M :: MNBOTL(JPNOTP)
INTEGER_M :: NNBOLU
INTEGER_M :: NBARTO


INTEGER_M :: NOEXLN
!****----------------------------------------------------------------
END MODULE QAOBEX
