MODULE QAPAVU
!****----------------------------------------------------------------
!****  CD QAPAVU : Dimensions et indices relatifs au  QAVARA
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

#include "tsmbkind.h"

IMPLICIT NONE

SAVE

INTEGER_M, PARAMETER :: JPNVX=13
INTEGER_M, PARAMETER :: JPNVY=13
INTEGER_M, PARAMETER :: JPNINV=200

INTEGER_M, PARAMETER :: JPPXZ=1
INTEGER_M, PARAMETER :: JPPXT=2
INTEGER_M, PARAMETER :: JPPXU=3
INTEGER_M, PARAMETER :: JPPXV=4
INTEGER_M, PARAMETER :: JPPXDZ=5
INTEGER_M, PARAMETER :: JPPXHU=6
INTEGER_M, PARAMETER :: JPPXST=7
INTEGER_M, PARAMETER :: JPPXSN=8
INTEGER_M, PARAMETER :: JPPXQ=9
INTEGER_M, PARAMETER :: JPPXT2=10
INTEGER_M, PARAMETER :: JPPXH2=11
INTEGER_M, PARAMETER :: JPPXU1=12
INTEGER_M, PARAMETER :: JPPXV1=13

INTEGER_M, PARAMETER :: JPPYZ=1
INTEGER_M, PARAMETER :: JPPYT=2
INTEGER_M, PARAMETER :: JPPYU=3
INTEGER_M, PARAMETER :: JPPYV=4
INTEGER_M, PARAMETER :: JPPYDZ=5
INTEGER_M, PARAMETER :: JPPYHU=6
INTEGER_M, PARAMETER :: JPPYST=7
INTEGER_M, PARAMETER :: JPPYSN=8
INTEGER_M, PARAMETER :: JPPYQ=9
INTEGER_M, PARAMETER :: JPPYT2=10
INTEGER_M, PARAMETER :: JPPYH2=11
INTEGER_M, PARAMETER :: JPPYU1=12
INTEGER_M, PARAMETER :: JPPYV1=13
!****----------------------------------------------------------------
END MODULE QAPAVU
