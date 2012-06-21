MODULE QAPAVU


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!****----------------------------------------------------------------
!****  CD QAPAVU : Dimensions et indices relatifs au  QAVARA
!****     ------
!****  Auteurs :      MCP 01/90, PC 10/90, VC 08/94
!****----------------------------------------------------------------
!*** ****************************************************************
!*** *                    A T T E N T I O N                         *
!*** * il faut garder JPPXZ < JPPXT < JPPXU < JPPXV < JPPXDZ < etc. *
!*** * ou modifier CACOVA, CATRMA et CAVTAX                         *
!*** ****************************************************************
!***  JPNVX  : nombre de types de predictants possibles
!***  JPNVY  : nombre de types de predicteurs possibles
!***  JPNINV : valeur maximale dans NVNUMB. Dimensionne NVXINV et NVYINV
!***  JPPX#  : numero du modele stat associe au predictant #
!***  JPPY#  : numero du modele stat associe au predicteur #
!****----------------------------------------------------------------
INTEGER_M, PARAMETER :: JPNVX=8
INTEGER_M, PARAMETER :: JPNVY=8
INTEGER_M, PARAMETER :: JPNINV=200
INTEGER_M, PARAMETER :: JPPXZ=1
INTEGER_M, PARAMETER :: JPPXT=2
INTEGER_M, PARAMETER :: JPPXU=3
INTEGER_M, PARAMETER :: JPPXV=4
INTEGER_M, PARAMETER :: JPPXDZ=5
INTEGER_M, PARAMETER :: JPPXHU=6
INTEGER_M, PARAMETER :: JPPXST=7
INTEGER_M, PARAMETER :: JPPXSN=8
INTEGER_M, PARAMETER :: JPPYZ=1
INTEGER_M, PARAMETER :: JPPYT=2
INTEGER_M, PARAMETER :: JPPYU=3
INTEGER_M, PARAMETER :: JPPYV=4
INTEGER_M, PARAMETER :: JPPYDZ=5
INTEGER_M, PARAMETER :: JPPYHU=6
INTEGER_M, PARAMETER :: JPPYST=7
!****----------------------------------------------------------------
END MODULE QAPAVU
