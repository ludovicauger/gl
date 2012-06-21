MODULE QALORI

#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!****------------------------------------------------------------------
!****   QALORI : fonctions de transformation et coefficients divers
!****   ------
!****
!****   Auteur :       P. MOLL
!**** ------------------------------------------------------------------

!     QCAGUE   : fonction exp(alpha.(x-1/x)) pour les points du guess
!                 avec x etirement local
!     QCAOBS   : fonction exp(alpha.(x-1/x)) pour les points d'obs
!                 avec x etirement local
!     QCAOBSET : Adressage pour QCAOBS par set d'observations

!     RCALPH   : Alpha
!     RCAPRP   : Coefficient de ponderation pour le lissage vertical des
!                 ecart-types d'erreur du guess
!     NCAMNS   : Amplitude vers le bas du sus-dit lissage
!     NCAPLS   : Amplitude vers le haut du sus-dit lissage

REAL_B,ALLOCATABLE:: QCAGUE(:,:)
REAL_B,ALLOCATABLE:: QCAOBS(:,:), QCAOBSET(:,:)

REAL_B :: RCALPH
REAL_B :: RCAPRP
INTEGER_M :: NCAMNS
INTEGER_M :: NCAPLS

!****-------------------------------------------------------------------
END MODULE QALORI
