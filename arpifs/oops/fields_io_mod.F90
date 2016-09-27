!
! Copyright 2011 ECMWF
! 
! This software was developed at ECMWF for evaluation
! and may be used for academic and research purposes only.
! The software is provided as is without any warranty.
! 
! This software can be used, copied and modified but not
! redistributed or sold. This notice must be reproduced
! on each copy made.
!

!> Handle state for the IFS model

MODULE FIELDS_IO_MOD

IMPLICIT NONE
PRIVATE

PUBLIC :: READ_FILE, WRITE_FILE

! ------------------------------------------------------------------------------
CONTAINS
! ------------------------------------------------------------------------------

SUBROUTINE READ_FILE(YDFIELDS,YDMTRAJ,KFILE,CDMEXP)
USE MTRAJ_MOD,    ONLY : MTRAJ
USE PARKIND1,     ONLY : JPIM, JPRB
USE YOMHOOK,      ONLY : LHOOK, DR_HOOK
USE YOMLUN,       ONLY : NULOUT
USE YOMCT0,       ONLY : LSPRT, CNMEXP
USE YOMCT3,       ONLY : NSTEP
USE YOMMP0,       ONLY : NPRINTLEV
USE YOMDYNA,      ONLY : LGRADSP
USE YOMOPH0,      ONLY : CFNIGG, CFNISH
USE FIELDS_MOD,   ONLY : FIELDS, FIELDS_ZEROS
USE YOMRIP0,      ONLY : NINDAT, NSSSSS ! TOWIL HACK
USE YOMARG,       ONLY : CUNMEXP => CNMEXP ! TOWIL HACK
USE YOMOPH,       ONLY : VALHIO

IMPLICIT NONE
TYPE(FIELDS), INTENT(INOUT)    :: YDFIELDS
TYPE(MTRAJ), INTENT(INOUT)     :: YDMTRAJ
INTEGER(KIND=JPIM), INTENT(IN) :: KFILE    !< File type to read
CHARACTER(LEN=4), OPTIONAL, INTENT(IN) :: CDMEXP
INTEGER(KIND=JPIM) :: JKGLO, ICEND, IBL
CHARACTER(LEN=9)   :: CLCONF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "suinif.intfb.h"
#include "ctvtot.intfb.h"
#include "transinvh.intfb.h"
#include "inv_trans.h"
#include "sualspa.intfb.h"
#include "suarg.intfb.h"
#include "sucst.intfb.h"
#include "surip0.intfb.h"

#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK('FIELDS_IO_MOD:READ_FILE',0,ZHOOK_HANDLE)

! MODIF EA: Causes a crash in ARPEGE, seems to be properly initialized in model_mod by SUDYNA
! LGRADSP=.TRUE.

IF (PRESENT(CDMEXP)) THEN
  CNMEXP = CDMEXP
  CFNISH(6:9) = CDMEXP(1:4)
  CFNIGG(6:9) = CDMEXP(1:4)

  ! TOWIL HACK to enable two different experiments at two different dates in the two forecast test
  CUNMEXP = CDMEXP
  CALL SUARG
  CALL SURIP0(NULOUT)
  CALL SUCST(NULOUT,NINDAT,NSSSSS,NPRINTLEV)
ENDIF

CALL FIELDS_ZEROS(YDFIELDS)

! MODIF EA: VALHIO at least is needed in FA reads
IF (.NOT.ALLOCATED(VALHIO) ) THEN
  ! REK  CALL SUOPH(YDFIELDS%GEOM)
  ! REK I thing that call to suoph is now useless : VALHIO must have been allocated before
  ! REK sorry if I am wrong ...
  CALL ABOR1('FIELDS_IO_MOD:READ_FILE : VALHIO NOT YET ALLOCATED')
ENDIF

CALL SUINIF(YDFIELDS%GEOM,YDFIELDS%YRGFL,YDMTRAJ%YRGFL5,YDFIELDS%YRSURF,KFILE,YDFIELDS%YRSPEC)

! TOWIL hack: Set NSTEP=0 so that PGMV(:,:,YT9%MSGRTL,:) etc is initialized in TRANSINV_MDL.
NSTEP=0

CLCONF(1:9)='0AAX00000'
CALL SUALSPA(YDFIELDS%GEOM)
CALL TRANSINVH(YDFIELDS%GEOM,YDMTRAJ,YDFIELDS%YRGFL,YDFIELDS%YRGMV,CLCONF,YDFIELDS%YRSPEC)

!*       2.2 CONVERSION OF TTx ARRAY FROM 'TV' TO T (from scan2m.F90)

IF (LSPRT) THEN
  CALL GSTATS(1033,0)
!$OMP PARALLEL DO SCHEDULE(STATIC,1) PRIVATE(JKGLO,ICEND,IBL)
  DO JKGLO=1,YDFIELDS%GEOM%YRGEM%NGPTOT,YDFIELDS%GEOM%YRDIM%NPROMA
    ICEND=MIN(YDFIELDS%GEOM%YRDIM%NPROMA,YDFIELDS%GEOM%YRGEM%NGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/YDFIELDS%GEOM%YRDIM%NPROMA+1
    CALL CTVTOT(YDFIELDS%GEOM,1,ICEND,YDFIELDS%YRGMV%GMV(:,:,YDFIELDS%YRGMV%YT0%MT,IBL),YDFIELDS%YRGFL%GFL(:,:,:,IBL))
  ENDDO
!$OMP END PARALLEL DO
  CALL GSTATS(1033,1)
ENDIF

IF (LHOOK) CALL DR_HOOK('FIELDS_IO_MOD:READ_FILE',1,ZHOOK_HANDLE)
END SUBROUTINE READ_FILE

! ------------------------------------------------------------------------------

SUBROUTINE WRITE_FILE(YDFIELDS,YDMTRAJ)
USE MTRAJ_MOD,    ONLY : MTRAJ
USE YOMHOOK,      ONLY : LHOOK, DR_HOOK
USE PARKIND1,     ONLY : JPIM, JPRB
USE YOMGRIB,      ONLY : NLOCGRB
USE YOMLUN,       ONLY : NULOUT
USE FIELDS_MOD,   ONLY : FIELDS

IMPLICIT NONE
TYPE(FIELDS), INTENT(INOUT) :: YDFIELDS
TYPE(MTRAJ),  INTENT(INOUT) :: YDMTRAJ

CHARACTER(LEN=1)   :: CLCONF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "gpnorm_gmv.intfb.h"
#include "su_grib_api.intfb.h"
#include "supp.intfb.h"
#include "surip0.intfb.h"
#include "transdirh.intfb.h"
#include "wrmlppg.intfb.h"

IF (LHOOK) CALL DR_HOOK('FIELDS_IO_MOD:WRITE_FILE',0,ZHOOK_HANDLE)

NLOCGRB=1 !This is not good
CALL SURIP0(NULOUT)   ! Set up date and time
CALL SU_GRIB_API(YDFIELDS%GEOM)

!-- transform to generate spectral fields

CALL GPNORM_GMV(YDFIELDS%GEOM,YDFIELDS%YRGMV)

CLCONF(1:1)='A'
CALL TRANSDIRH(YDFIELDS%GEOM,YDFIELDS%YRGFL,YDFIELDS%YRGMV,CLCONF, YDFIELDS%YRSPEC)

CALL SUPP(' ')

CALL WRMLPPG(YDFIELDS%GEOM,YDFIELDS%YRGFL,YDMTRAJ%YRGFL5,YDFIELDS%YRSURF, YDFIELDS%YRSPEC, LDOOPS=.TRUE.)

IF (LHOOK) CALL DR_HOOK('FIELDS_IO_MOD:WRITE_FILE',1,ZHOOK_HANDLE)
END SUBROUTINE WRITE_FILE

! ------------------------------------------------------------------------------

END MODULE FIELDS_IO_MOD
