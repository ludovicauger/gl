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
!-----------------------------------------------------------------------

USE parkind1, ONLY : JPRB, JPIM
USE yomhook , ONLY : LHOOK, DR_HOOK
USE yomct0  , ONLY : LSCREEN, NPROC, CNMEXP, LSCMEC
USE yomana  , ONLY : NANDAT, NANTIM
USE YOMCST  , ONLY : RPI
USE YOMMP   , ONLY : MYPROC
USE yomancs , ONLY : NMDI 
USE YOMLUN, ONLY : NULERR, NULOUT
USE VARBC_SETUP, ONLY : VARBC_SETUP_TRAJ, VARBC_SAVE,&
  & TYPE_VARBC, varbc_copy_table, YVARBC, NOBGROUP, NOBPARAM
USE PARCMA  , ONLY : JPMXTOCH
USE YOMTVRAD, ONLY : MXSENSOR
USE yomvarbc, ONLY : MPREDXHST ,LCS       ,JPMXNGROUP,NBINS     ,NBG_RAD1C , &
 &         LCLDCOVER_AIRS      ,LCONSTANT_VARBC      ,LMASKRS   ,LMODE     , &
 &         JPMXNPRED

IMPLICIT NONE

INTEGER(KIND=JPIM) :: iloop1, iloop2, igroupid, inbaddgrp, inbaddparam
INTEGER(KIND=JPIM) :: INOBGROUP2
REAL(KIND=JPRB)    :: zhook_handle
TYPE(type_varbc), ALLOCATABLE :: YLVARBC2(:)

#include "suanct.intfb.h"
#include "sulun.intfb.h"

IF (lhook) CALL dr_hook('MERGE_VARBC',0,zhook_handle)

LSCMEC=.FALSE.

CALL SULUN

WRITE(NULERR,'(/,a)') 'BEGINNING OF MERGE_VARBC'

ALLOCATE(MPREDXHST(JPMXNGROUP,NBINS))
ALLOCATE(LCS(JPMXNGROUP))
ALLOCATE(NBG_RAD1C(0:MXSENSOR,JPMXTOCH,0:JPMXNPRED))
ALLOCATE(LCLDCOVER_AIRS(0:MXSENSOR,JPMXTOCH,0:JPMXNPRED))
ALLOCATE(LCONSTANT_VARBC(0:MXSENSOR,JPMXTOCH,0:JPMXNPRED))
ALLOCATE(LMASKRS(0:MXSENSOR,JPMXTOCH,0:JPMXNPRED))
ALLOCATE(LMODE(0:MXSENSOR,JPMXTOCH))

! Various initialisations
LSCREEN = .FALSE.
RPI=2.0_JPRB*ASIN(1.0_JPRB)
MYPROC=1
NPROC=1
CALL SUANCT


! Read VARBC.cycle2
CALL varbc_setup_traj("VARBC.cycle2")
ALLOCATE(YLVARBC2(SIZE(YVARBC)))
CALL varbc_copy_table(YLVARBC2)
INOBGROUP2=NOBGROUP

! Read VARBC.cycle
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
WRITE(NULERR,'(/,a)') 'PLEASE ACKNOWLEDGE YOUR VARBC HERO'

IF (lhook) CALL dr_hook('MERGE_VARBC',1,zhook_handle)

END PROGRAM MERGE_VARBC
