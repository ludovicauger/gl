PROGRAM lamflag_odb

!=====================================================================
!  Objet : Aladin frame ODB  

!  Appels :

!  Auteur : Sadiki W.  DMN/Maroc
!---------------------------------------------------------------------
!  - 0 -  Declaration des variables
!----------------------------------
USE YOMDB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

implicit none
INTEGER(KIND=JPIM) :: info(32)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "lamflag_odb_select.intfb.h"
 
!  - 1 -  Ouvertures
!-----------------------------------
IF (LHOOK) CALL DR_HOOK('LAMFLAG_ODB',0,ZHOOK_HANDLE)
call opendb('ECMA','OLD',info,0)

!  - 2 - Selection
!-----------------------------------
 
call lamflag_odb_select

!  - 3 -  Fin de programme
!------------------------------------------------------------------
call closedb(.true.)

STOP
IF (LHOOK) CALL DR_HOOK('LAMFLAG_ODB',1,ZHOOK_HANDLE)

END PROGRAM lamflag_odb
