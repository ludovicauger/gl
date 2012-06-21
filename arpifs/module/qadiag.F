      MODULE QADIAG

      IMPLICIT NONE
      SAVE

!****-------------------------------------------------------------------
!**** CD QADIAG : CONTIENT DES CHAMPS SPECIFIQUES A CANARI
!****    ------
!****  Auteurs :     VC 10/94
!****-------------------------------------------------------------------
!     RCATSL   : TAILLE DES SYSTEMES LINEAIRES RESOLUS PAR *CANARI*. 
!     RCARES   : RESIDUS ANALYSES PAR *CANARI*.                     
!     RCASIG   : RAPPORT "SIGMA a"/"SIGMA p" CALCULES PAR *CANARI*.

      REAL,ALLOCATABLE:: RCATSL(:,:,:) 
      REAL,ALLOCATABLE:: RCARES(:,:,:) 
      REAL,ALLOCATABLE:: RCASIG(:,:,:) 

!****-------------------------------------------------------------------
      END MODULE QADIAG
