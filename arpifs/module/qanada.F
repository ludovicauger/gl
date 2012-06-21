      MODULE QANADA

      IMPLICIT NONE
      SAVE

!****-------------------------------------------------------------------
!**** CD QANADA : donnees issues de la selection geographique
!****    ------
!****  Auteur : VC 08/94, 01/97
!****-------------------------------------------------------------------
!     NINSELG : nombre d'OBS. selectionnees par type
!     NIASELG : adresses des OBS. selectionnees
!     RZDSELG : distance aux OBS. selectionnees

      INTEGER,ALLOCATABLE:: NINSELG(:,:,:) 
      INTEGER,ALLOCATABLE:: NIASELG(:,:,:) 

      REAL,ALLOCATABLE:: RZDSELG(:,:,:) 

!****-------------------------------------------------------------------
      END MODULE QANADA
