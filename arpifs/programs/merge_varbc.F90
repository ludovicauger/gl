PROGRAM MERGE_VARBC
!-----------------------------------------------------------------------
!   MERGE_VARBC - Merge entries from two VARBC.cycle files

!   Purpose. 
!   --------
!   Merge entries found in file VARBC.cycle2 which are not present in
!   file VARBC.cycle. The output file is VARBC.cycle_out

!   Interface.
!   ----------

!   Externals.
!   ----------
!   SULUN
!   SUANCT

!   Author.
!   -------
!   Vincent GUIDARD (Meteo-France)

!   Modifications.
!   --------------
!   Original    2008/03/10
!   V. Guidard  2010/02/03  Adaptation to new VarBC structure (cy36)
!   R. El Khatib 17-Apr-2010 Allocatable arrays
!      R. El Khatib 22-Mar-2012 Fix uninitialized variables
!   V. Guidard  2012/08/20  Remove usage of yomvarbc (obsolete)
!   T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!   K. Yessad (July 2014): Move some variables.
!   V. Guidard  2015/10/07  ouput now has same date as 2nd input
!-----------------------------------------------------------------------

USE PARKIND1, ONLY : JPRB, JPIM
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
USE YOMCT0  , ONLY : LSCREEN, CNMEXP
USE YOMANA  , ONLY : NANDAT, NANTIM
USE YOMCST  , ONLY : RPI
USE YOMMP0  , ONLY : LSCMEC, NPROC, MYPROC
USE YOMANCS , ONLY : NMDI 
USE YOMLUN  , ONLY : NULERR
USE VARBC_SETUP, ONLY : VARBC_SETUP_TRAJ, VARBC_SAVE, &
  & TYPE_VARBC, VARBC_COPY_TABLE, YVARBC, NOBGROUP, NOBPARAM
USE VARBC_PRED,  ONLY : MPREDXCNT, APREDMEAN, APREDXCOV

!-----------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM) :: ILOOP1, ILOOP2, IGROUPID, INBADDGRP, INBADDPARAM
INTEGER(KIND=JPIM) :: INOBGROUP2
INTEGER(KIND=JPIM) :: IDATEINFO(2)
REAL(KIND=JPRB)    :: ZHOOK_HANDLE
TYPE(TYPE_VARBC), ALLOCATABLE :: YLVARBC2(:)

!-----------------------------------------------------------------------

#include "suanct.intfb.h"
#include "sulun.intfb.h"

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('MERGE_VARBC',0,ZHOOK_HANDLE)
!-----------------------------------------------------------------------

LSCMEC=.FALSE.

CALL SULUN

WRITE(NULERR,'(/,a)') 'BEGINNING OF MERGE_VARBC'

! Various initialisations
LSCREEN = .FALSE.
RPI=2.0_JPRB*ASIN(1.0_JPRB)
MYPROC=1
NPROC=1
CALL SUANCT


! Read VARBC.cycle2
WRITE(NULERR,'(/,a)') 'READ VARBC.cycle2'
CALL VARBC_SETUP_TRAJ("VARBC.cycle2",IDATEINFO)
WRITE(NULERR,'(/,a)') 'ALLOCATE(YLVARBC2)'
ALLOCATE(YLVARBC2(SIZE(YVARBC)))
WRITE(NULERR,'(/,a)') 'varbc_copy_table'
CALL VARBC_COPY_TABLE(YLVARBC2)
INOBGROUP2=NOBGROUP
DEALLOCATE(MPREDXCNT,APREDMEAN,APREDXCOV)
! Read VARBC.cycle
WRITE(NULERR,'(/,a)') 'READ VARBC.cycle'
CALL VARBC_SETUP_TRAJ("VARBC.cycle")

! Find new groups
INBADDPARAM=0
INBADDGRP=0
DO ILOOP2=1, INOBGROUP2
  IGROUPID = NMDI
  DO ILOOP1=1, NOBGROUP
    IF (YVARBC(ILOOP1)%GROUPKEY == YLVARBC2(ILOOP2)%GROUPKEY) IGROUPID = ILOOP1
  ENDDO
  IF (IGROUPID == NMDI) THEN
    WRITE(NULERR,*) 'new entry found: ',YLVARBC2(iloop2)%groupkey
    INBADDGRP   = INBADDGRP+1
    INBADDPARAM = INBADDPARAM + YLVARBC2(ILOOP2)%NPARAM
    YVARBC(NOBGROUP+INBADDGRP)=YLVARBC2(ILOOP2)
  ENDIF
ENDDO
WRITE(NULERR,*)
WRITE(NULERR,*) 'new groups found: ',inbaddgrp
WRITE(NULERR,*) 'new params found: ',inbaddparam
NOBGROUP=NOBGROUP+INBADDGRP
NOBPARAM=NOBPARAM+INBADDPARAM

! Various initialisations
CNMEXP(1:4)='MRGE'
NANDAT=IDATEINFO(1)
NANTIM=IDATEINFO(2)
! Write merged output file
CALL VARBC_SAVE("VARBC.cycle_out")

DEALLOCATE(YLVARBC2)

WRITE(NULERR,'(/,a)') 'END OF MERGE_VARBC'

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('MERGE_VARBC',1,ZHOOK_HANDLE)
END PROGRAM MERGE_VARBC
