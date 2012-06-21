      MODULE QALORI

      IMPLICIT NONE
      SAVE

!****------------------------------------------------------------------
!****  CD QALORI : fonctions de transformation
!****     ------   et coefficients divers
!****
!****   Auteur :       P. MOLL
!**** ------------------------------------------------------------------

!     QCAGUE : fonction exp(alpha.(x-1/x)) pour les points du guess
!              et coeff d'ageostrophisme because la variance du relief
!     QCAOBS : fonction exp(alpha.(x-1/x)) pour les points d'obs
!              et coeff d'ageostrophisme because la variance du relief
!     RCALPH : Alpha
!     RCAUTE : Hauteur caracteristique pour le doublement du coefficient
!              d'ageostrophisme
!     RCAPRP : Coefficient de ponderation pour le lissage vertical des
!           ecart-types d'erreur du guess
!     NCAMNS : Amplitude vers le bas du sus-dit lissage
!     NCAPLS : Amplitude vers le haut du sus-dit lissage

      REAL,ALLOCATABLE:: QCAGUE(:,:) 
      REAL,ALLOCATABLE:: QCAOBS(:,:) 

      REAL RCALPH 
      REAL RCAUTE 
      REAL RCAPRP 
      INTEGER NCAMNS 
      INTEGER NCAPLS 

!****-------------------------------------------------------------------
      END MODULE QALORI
