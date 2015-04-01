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

INTEGER(KIND=JPIM) :: iloop1, iloop2, igroupid, inbaddgrp, inbaddparam
INTEGER(KIND=JPIM) :: INOBGROUP2
REAL(KIND=JPRB)    :: zhook_handle
TYPE(type_varbc), ALLOCATABLE :: YLVARBC2(:)

!-----------------------------------------------------------------------

#include "suanct.intfb.h"
#include "sulun.intfb.h"

!-----------------------------------------------------------------------
IF (lhook) CALL dr_hook('MERGE_VARBC',0,zhook_handle)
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
CALL varbc_setup_traj("VARBC.cycle2")
WRITE(NULERR,'(/,a)') 'ALLOCATE(YLVARBC2)'
ALLOCATE(YLVARBC2(SIZE(YVARBC)))
WRITE(NULERR,'(/,a)') 'varbc_copy_table'
CALL varbc_copy_table(YLVARBC2)
INOBGROUP2=NOBGROUP
DEALLOCATE(MPREDXCNT,apredmean,apredxcov)
! Read VARBC.cycle
WRITE(NULERR,'(/,a)') 'READ VARBC.cycle'
CALL varbc_setup_traj("VARBC.cycle")

! Find new groups
inbaddparam=0
inbaddgrp=0
DO iloop2=1, INOBGROUP2
  igroupid = NMDI
  DO iloop1=1, NOBGROUP
    IF (YVARBC(iloop1)%groupkey == YLVARBC2(iloop2)%groupkey) igroupid = iloop1
  ENDDO
  IF (igroupid == NMDI) THEN
    WRITE(NULERR,*) 'new entry found: ',YLVARBC2(iloop2)%groupkey
    inbaddgrp   = inbaddgrp+1
    inbaddparam = inbaddparam + YLVARBC2(iloop2)%NPARAM
    YVARBC(NOBGROUP+inbaddgrp)=YLVARBC2(iloop2)
  ENDIF
ENDDO
WRITE(NULERR,*)
WRITE(NULERR,*) 'new groups found: ',inbaddgrp
WRITE(NULERR,*) 'new params found: ',inbaddparam
NOBGROUP=NOBGROUP+inbaddgrp
NOBPARAM=NOBPARAM+inbaddparam

! Various initialisations
CNMEXP(1:4)='MRGE'
NANDAT=19790709
NANTIM=224500
! Write merged output file
CALL varbc_save("VARBC.cycle_out")

DEALLOCATE(YLVARBC2)

WRITE(NULERR,'(/,a)') 'END OF MERGE_VARBC'

!-----------------------------------------------------------------------
IF (lhook) CALL dr_hook('MERGE_VARBC',1,zhook_handle)
END PROGRAM MERGE_VARBC
