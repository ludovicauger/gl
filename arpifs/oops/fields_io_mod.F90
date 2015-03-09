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

SUBROUTINE READ_FILE(FLD, KFILE,CDMEXP)
! Needs more interface clean-up here...
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LSPRT, CNMEXP
USE YOMCT3   , ONLY : NSTEP
USE YOMMP0   , ONLY : NPRINTLEV
USE YOMDIM   , ONLY : YRDIM
USE YOMGEM   , ONLY : YRGEM
USE YOMGFL   , ONLY : YRGFL
USE YOMGMV   , ONLY : YRGMV
USE YOMDYNA   ,ONLY : LGRADSP
USE YOMRIP0  , ONLY : NINDAT, NSSSSS  
USE YOMOPH   , ONLY : YROPH
USE YOMARG   , ONLY : CUNMEXP => CNMEXP
USE FIELDS_MOD,ONLY : FIELDS, FIELDS_SET, FIELDS_UNSET, FIELDS_DOT_PROD, FIELDS_ZEROS

IMPLICIT NONE
TYPE(FIELDS), INTENT(INOUT)    :: FLD      !< Fields
INTEGER(KIND=JPIM), INTENT(IN) :: KFILE    !< File type to read
CHARACTER(LEN=4), OPTIONAL, INTENT(IN) :: CDMEXP

INTEGER(KIND=JPIM) :: JKGLO, ICEND, IBL
CHARACTER(LEN=9)   :: CLCONF
CHARACTER(LEN=4)   :: CLMEXP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "suinif.intfb.h"
#include "ctvtot.intfb.h"
#include "transinvh.intfb.h"
#include "inv_trans.h"
#include "sualspa.intfb.h"
#include "suarg.intfb.h"
#include "surip0.intfb.h"
#include "sucst.intfb.h"

IF (LHOOK) CALL DR_HOOK('FIELDS_IO_MOD:READ_FILE',0,ZHOOK_HANDLE)

LGRADSP=.TRUE.

IF (PRESENT(CDMEXP)) THEN
  CLMEXP = CNMEXP
  CNMEXP = CDMEXP
!J--hack
  YROPH%CFNISH(6:9) = CDMEXP(1:4)
  YROPH%CFNIGG(6:9) = CDMEXP(1:4)
!J--more hack
  CUNMEXP= CDMEXP
  CALL SUARG()
  CALL SURIP0(NULOUT) 
  CALL SUCST(NULOUT,NINDAT,NSSSSS,NPRINTLEV)
ENDIF

CALL FIELDS_SET(FLD)
CALL FIELDS_ZEROS(FLD)

CALL SUINIF(KFILE,FLD%SPEC)

! TOWIL hack: Set NSTEP=0 so that PGMV(:,:,YT9%MSGRTL,:) etc is initialized in TRANSINV_MDL.
NSTEP=0

CLCONF(1:9)='0AAX00000'
CALL SUALSPA
CALL TRANSINVH(CLCONF,FLD%SPEC)

!*       2.2 CONVERSION OF TTx ARRAY FROM 'TV' TO T (from scan2m.F90)

IF (LSPRT) THEN
  CALL GSTATS(1033,0)
!$OMP PARALLEL DO SCHEDULE(STATIC,1) PRIVATE(JKGLO,ICEND,IBL)
  DO JKGLO=1,YRGEM%NGPTOT,YRDIM%NPROMA
    ICEND=MIN(YRDIM%NPROMA,YRGEM%NGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/YRDIM%NPROMA+1
    CALL CTVTOT(1,ICEND,YRGMV%GMV(:,:,YRGMV%YT0%MT,IBL),YRGFL%GFL(:,:,:,IBL))
  ENDDO
!$OMP END PARALLEL DO
  CALL GSTATS(1033,1)
ENDIF

CALL FIELDS_UNSET(FLD)

IF (LHOOK) CALL DR_HOOK('FIELDS_IO_MOD:READ_FILE',1,ZHOOK_HANDLE)
END SUBROUTINE READ_FILE

! ------------------------------------------------------------------------------

SUBROUTINE WRITE_FILE(FLD)

USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMGRIB  , ONLY : NLOCGRB
USE YOMLUN   , ONLY : NULOUT
USE FIELDS_MOD,ONLY : FIELDS, FIELDS_SET, FIELDS_UNSET

IMPLICIT NONE
TYPE(FIELDS), INTENT(INOUT)   :: FLD      !< Fields
CHARACTER(LEN=1)   :: CLCONF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "gpnorm_gmv.intfb.h"
#include "spnorm.intfb.h"
#include "su_grib_api.intfb.h"
#include "supp.intfb.h"
#include "surip0.intfb.h"
#include "transdirh.intfb.h"
#include "wrmlppg.intfb.h"

IF (LHOOK) CALL DR_HOOK('FIELDS_IO_MOD:WRITE_FILE',0,ZHOOK_HANDLE)

NLOCGRB=1 !This is not good
CALL SURIP0(NULOUT)   ! Set up date and time
CALL SU_GRIB_API
CALL FIELDS_SET(FLD)

!-- transform to generate spectral fields

CALL GPNORM_GMV

CLCONF(1:1)='A'
CALL TRANSDIRH(CLCONF, FLD%SPEC)

CALL SUPP(' ')

CALL WRMLPPG(FLD%SPEC, LDOOPS=.true.)

CALL FIELDS_UNSET(FLD)

IF (LHOOK) CALL DR_HOOK('FIELDS_IO_MOD:WRITE_FILE',1,ZHOOK_HANDLE)
END SUBROUTINE WRITE_FILE

! ------------------------------------------------------------------------------

END MODULE FIELDS_IO_MOD
