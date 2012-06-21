      MODULE QARBUR

      IMPLICIT NONE
      SAVE

!*
!     /QARBUR/  P. MOLL     91/01/02

!     ARRAYS OF MODEL ERRORS AT THE OBSERVATION POINTS.
!     TABLEAUX DES ERREURS DU MODELE AUX POINTS D'OBSERVATION.


!     VARIABLE     / TYPE /               MEANING
!     --------       ----                 ------
!     EMMOP/SE....   REAL   MULTI-LEVEL MODEL ERRORS AT OBS POINTS
!                           ERREURS DU MODELE MULTI-NIVEAUX AUX POINTS D'OBS
!     EMSOP/SE....   REAL   IDEM FOR SURFACE MODEL ERRORS.
!                           IDEM POUR LES ERREURS DE SURFACE DU MODELE.
!*

      REAL,ALLOCATABLE:: EMMZ(:,:) 
      REAL,ALLOCATABLE:: EMMH(:,:) 

      REAL,ALLOCATABLE:: EMMST(:) 

!****-------------------------------------------------------------------
      END MODULE QARBUR
