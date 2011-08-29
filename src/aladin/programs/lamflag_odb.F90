PROGRAM LAMFLAG_ODB

!=====================================================================
!  Objet : Aladin frame ODB  

!  Calls :

!  Auteur : Sadiki W.  DMN/Maroc
!  2007-Nov-04 O.Spaniel - removing of severe breaks of coding norms 
!---------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

!---------------------------------------------------------------------

IMPLICIT NONE
INTEGER(KIND=JPIM) :: INFO(32)
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

!---------------------------------------------------------------------

#include "lamflag_odb_select.intfb.h"

!---------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('LAMFLAG_ODB',0,ZHOOK_HANDLE)
!---------------------------------------------------------------------

!  - 1 - File opening

CALL OPENDB('ECMA','OLD',INFO,0)

!  - 2 - Selection
 
CALL LAMFLAG_ODB_SELECT

!  - 3 - File closing

CALL CLOSEDB(.TRUE.)

!---------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAMFLAG_ODB',1,ZHOOK_HANDLE)

END PROGRAM LAMFLAG_ODB
