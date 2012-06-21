      MODULE QAOBEX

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
      INTEGER, PARAMETER :: JPNBAO=1000 

      INTEGER,ALLOCATABLE:: MOXPNT(:) 
      INTEGER,ALLOCATABLE:: MOPOSI(:) 

      INTEGER MNBOLU(JPNBAO) 
      INTEGER MPROLU(JPNBAO) 
      INTEGER MNBOTL(JPNOTP) 
      INTEGER NNBOLU 
      INTEGER NBARTO 


      INTEGER NOEXLN 
!****----------------------------------------------------------------
      END MODULE QAOBEX
