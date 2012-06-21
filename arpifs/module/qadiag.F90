MODULE QADIAG


#include "tsmbkind.h"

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

REAL_B,ALLOCATABLE:: RCATSL(:,:,:)
REAL_B,ALLOCATABLE:: RCARES(:,:,:)
REAL_B,ALLOCATABLE:: RCASIG(:,:,:)

!****-------------------------------------------------------------------
END MODULE QADIAG
