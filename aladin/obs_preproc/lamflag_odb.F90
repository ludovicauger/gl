PROGRAM lamflag_odb

!=====================================================================
!  Objet : Aladin frame ODB  
!
!  Appels :
!
!  Auteur : Sadiki W.  DMN/Maroc
!---------------------------------------------------------------------
!  - 0 -  Declaration des variables
!----------------------------------
USE YOMDB

implicit none
  integer :: info(32)
 

!  - 1 -  Ouvertures
!-----------------------------------
   call opendb('ECMA','OLD',info,0)


!  - 2 - Selection
!-----------------------------------
 
   call lamflag_odb_select


!  - 3 -  Fin de programme
!------------------------------------------------------------------
    call closedb(.true.)


STOP

END PROGRAM lamflag_odb
