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
!   A. Geer   31-July-2015 Sorry, but Pre-OOPS cleaning broke this (AJGDB).
!                          It should not be too hard to get going again.
!   V.Guidard 06-Oct-2016  Make merge_varbc work again with OOPS
!-----------------------------------------------------------------------

USE PARKIND1, ONLY : JPRB, JPIM
USE PARDIMO , ONLY : JPNOTP
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
USE VARBC_CLASS, ONLY : CLASS_VARBC
USE VARBC_SETUP, ONLY : NAMVARBC, LMRG_REPLACE_SFCOBS, JPMXNGROUP
USE YOMANA  ,    ONLY : NANDAT, NANTIM
USE YOMANCS ,    ONLY : NMDI
USE YOMCT0  ,    ONLY : CNMEXP
USE YOMLUN  ,    ONLY : NULERR, NULNAM
USE YOMMP0  ,    ONLY : NPROC, MYPROC

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE(CLASS_VARBC)  :: YLVARBC1, YLVARBC2
INTEGER(KIND=JPIM) :: ILOOP1, ILOOP2, IGROUPID, INBADDGRP, INBADDPARAM
INTEGER(KIND=JPIM) :: IG, JG
INTEGER(KIND=JPIM), ALLOCATABLE :: JGKEEP(:)
INTEGER(KIND=JPIM) :: IDATEINFO(2)
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "posnam.intfb.h"

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('MERGE_VARBC',0,ZHOOK_HANDLE)
!-----------------------------------------------------------------------

WRITE(NULERR,'(/,a)') 'BEGINNING OF MERGE_VARBC'

! Read namelist parameters for settings applying to all groups:
WRITE(NULERR,*) 'Reading namelist NAMVARBC in MERGEVARBC'
CALL POSNAM(NULNAM,'NAMVARBC')
READ(NULNAM,NAMVARBC)

! Various initialisations
MYPROC=1
NPROC=1
INBADDGRP=0
INBADDPARAM=0
ALLOCATE(JGKEEP(JPMXNGROUP))

! Read VarBC_files
CALL YLVARBC1%SETUP_TRAJ("VARBC.cycle")
CALL YLVARBC2%SETUP_TRAJ("VARBC.cycle2",IDATEINFO)

! Clean the table
IF (LMRG_REPLACE_SFCOBS) THEN
  IG = 0
  DO JG = 1, YLVARBC1%NOBGROUP
    IF (YLVARBC1%YVARBC(JG)%OBSCLASS=='sfcobs') THEN
      WRITE(NULERR,'(a,i0,a)') 'Marking group ', JG, &
     &                       ' for deletion'
    ELSE
      IG = IG + 1
      JGKEEP(IG) = JG
    ENDIF
  ENDDO
  IF (IG/=YLVARBC1%NOBGROUP) THEN
    YLVARBC1%NOBGROUP = IG
    CALL YLVARBC1%COMPRESS_TABLE(JGKEEP)
  ENDIF
ENDIF

! Find new groups
DO ILOOP2=1, YLVARBC2%NOBGROUP
  IGROUPID = NMDI
  DO ILOOP1=1, YLVARBC1%NOBGROUP
    IF (YLVARBC1%YVARBC(ILOOP1)%GROUPKEY == YLVARBC2%YVARBC(ILOOP2)%GROUPKEY) IGROUPID=ILOOP1
  ENDDO
  IF (IGROUPID == NMDI) THEN
    WRITE(NULERR,*) 'new entry found: ',YLVARBC2%YVARBC(iloop2)%groupkey
    INBADDGRP   = INBADDGRP+1
    INBADDPARAM = INBADDPARAM + YLVARBC2%YVARBC(ILOOP2)%NPARAM
    YLVARBC1%YVARBC(YLVARBC1%NOBGROUP+INBADDGRP)=YLVARBC2%YVARBC(ILOOP2)
  ENDIF
ENDDO

WRITE(NULERR,*)
WRITE(NULERR,*) 'new groups found: ',inbaddgrp
WRITE(NULERR,*) 'new params found: ',inbaddparam
YLVARBC1%NOBGROUP=YLVARBC1%NOBGROUP+INBADDGRP
YLVARBC1%NOBPARAM=YLVARBC1%NOBPARAM+INBADDPARAM

CNMEXP(1:4)='MRGE'
NANDAT=IDATEINFO(1)
NANTIM=IDATEINFO(2)

! Write merged VarBC file
CALL YLVARBC1%FINALISE_TRAJ("VARBC.cycle_out")

WRITE(NULERR,'(/,a)') 'END OF MERGE_VARBC'

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('MERGE_VARBC',1,ZHOOK_HANDLE)
END PROGRAM MERGE_VARBC
