      PROGRAM OULAN

!--------------------------------------------------------------------
!  DK OULAN : constitution des fichiers d'observations pour ARPEGE
!  --------   a partirr de la BDM

!  Auteur                : Ph. Caille                  04/01/96
!--------------------------------------------------------------------
 
!  - 1 -  Initialisations generales
!         -------------------------
 
      CALL OULAN_INIT
 
!--------------------------------------------------------------------
 
!  - 2 -  Lecture des NAMELIST
!         --------------------

      CALL OULAN_NAMELIST
 
!--------------------------------------------------------------------

!  - 3 -  Traitements
!         -----------
 
      CALL OULAN_TRAITEMENTS

!-------------------------------------------------------------------

      STOP
      END
