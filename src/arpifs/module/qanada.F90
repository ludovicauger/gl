MODULE QANADA

USE PARKIND1  ,ONLY : JPIM     ,JPRB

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

INTEGER(KIND=JPIM),ALLOCATABLE:: NINSELG(:,:,:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NIASELG(:,:,:)

REAL(KIND=JPRB),ALLOCATABLE:: RZDSELG(:,:,:)

!****-------------------------------------------------------------------
END MODULE QANADA
