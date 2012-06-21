      MODULE QAPAVU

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
      INTEGER, PARAMETER :: JPNVX=8 
      INTEGER, PARAMETER :: JPNVY=8 
      INTEGER, PARAMETER :: JPNINV=200 
      INTEGER, PARAMETER :: JPPXZ=1 
      INTEGER, PARAMETER :: JPPXT=2 
      INTEGER, PARAMETER :: JPPXU=3 
      INTEGER, PARAMETER :: JPPXV=4 
      INTEGER, PARAMETER :: JPPXDZ=5 
      INTEGER, PARAMETER :: JPPXHU=6 
      INTEGER, PARAMETER :: JPPXST=7 
      INTEGER, PARAMETER :: JPPXSN=8 
      INTEGER, PARAMETER :: JPPYZ=1 
      INTEGER, PARAMETER :: JPPYT=2 
      INTEGER, PARAMETER :: JPPYU=3 
      INTEGER, PARAMETER :: JPPYV=4 
      INTEGER, PARAMETER :: JPPYDZ=5 
      INTEGER, PARAMETER :: JPPYHU=6 
      INTEGER, PARAMETER :: JPPYST=7 
!****----------------------------------------------------------------
      END MODULE QAPAVU
