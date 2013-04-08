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

USE FIELDS_MOD, ONLY : FIELDS, FIELDS_SET, FIELDS_SAVE, FIELDS_DOT_PROD, &
 & FIELDS_ZEROS
USE GEOMETRY_MOD
USE PARKIND1, ONLY : JPIM, JPRB
USE YOMLUN,   ONLY : NULOUT
USE YOMHOOK, ONLY : LHOOK, DR_HOOK

IMPLICIT NONE
PRIVATE

PUBLIC :: READ_FILE, WRITE_FILE

! ------------------------------------------------------------------------------
CONTAINS
! ------------------------------------------------------------------------------

SUBROUTINE READ_FILE(FLD, KFILE)
! Needs more interface clean-up here...
USE YOMCT0, ONLY : LSPRT
USE YOMDIM, ONLY : NPROMA
USE YOMGEM, ONLY : NGPTOT
USE YOMGFL, ONLY : GFL
USE YOMGMV, ONLY : GMV, YT0

IMPLICIT NONE
TYPE(FIELDS), INTENT(INOUT)    :: FLD      !< Fields
INTEGER(KIND=JPIM), INTENT(IN) :: KFILE    !< File type to read

INTEGER(KIND=JPIM) :: JKGLO, ICEND, IBL
CHARACTER(LEN=9)   :: CLCONF
REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRB) :: ZTMP

#include "suinif.intfb.h"
#include "ctvtot.intfb.h"
#include "transinvh.intfb.h"
#include "sualspa.intfb.h"
#include "sualspa1.intfb.h"
#include "dealspa.intfb.h"

IF (LHOOK) CALL DR_HOOK('FIELDS_IO_MOD:READ_FILE',0,ZHOOK_HANDLE)

CALL FIELDS_SET(FLD)
CALL FIELDS_ZEROS(FLD)

!     Allocate spectral arrays, from suyomb:446
WRITE(NULOUT,*) '-- Set up spectral arrays allocation-'
CALL SUALSPA
CALL SUALSPA1

CALL SUINIF(KFILE)

CLCONF(1:9)='0AAX00000'
CALL TRANSINVH(CLCONF)

!     Dellocate spectral arrays.
CALL DEALSPA

!*       2.2 CONVERSION OF TTx ARRAY FROM 'TV' TO T (from scan2m.F90)

IF (LSPRT) THEN
  CALL GSTATS(1033,0)
  IF (CLCONF(3:3)=='A'.OR.CLCONF(3:3)=='B'.OR.CLCONF(3:3)=='1') THEN
!$OMP PARALLEL DO SCHEDULE(STATIC,1) PRIVATE(JKGLO,ICEND,IBL)
    DO JKGLO=1,NGPTOT,NPROMA
      ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
      IBL=(JKGLO-1)/NPROMA+1
      CALL CTVTOT(1,ICEND,GMV(:,:,YT0%MT,IBL),GFL(:,:,:,IBL))
    ENDDO
!$OMP END PARALLEL DO
  ENDIF
  CALL GSTATS(1033,1)
ENDIF

CALL FIELDS_SAVE(FLD)
CALL FIELDS_DOT_PROD(FLD,FLD,ZTMP)

IF (LHOOK) CALL DR_HOOK('FIELDS_IO_MOD:READ_FILE',1,ZHOOK_HANDLE)

END SUBROUTINE READ_FILE

! ------------------------------------------------------------------------------

SUBROUTINE WRITE_FILE(FLD)

USE YOMGRIB  , ONLY : NLOCGRB
USE YOMLUN   , ONLY : NULOUT
USE YOMPPC   , ONLY : LRSUP
USE YOMDIM   , ONLY : NSPEC2, NPROMA
USE YOMMP0   , ONLY : MYSETV
USE YOMMP    , ONLY : NBSETLEV, NBSETSP
USE YOMSP    , ONLY : SPVOR, SPDIV, SPHV
USE YOM_YGFL , ONLY : YGFL
USE YOMGFL   , ONLY : GFL
USE YOMGMV   , ONLY : GMV,GMVS,YT0
USE YOMCT0   , ONLY : LSPRT

IMPLICIT NONE
TYPE(FIELDS), INTENT(INOUT)   :: FLD      !< Fields
LOGICAL, PARAMETER :: LPOOPS=.TRUE.
CHARACTER(LEN=9)   :: CLCONF
REAL(KIND=JPRB)    :: ZSP(1,NSPEC2)
INTEGER(KIND=JPIM) :: IVSETSC(1)
INTEGER(KIND=JPIM) :: IST,IOFF,IDIM3
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "sualspa.intfb.h"
#include "sualspa1.intfb.h"
#include "dealspa.intfb.h"
#include "wrmlppg.intfb.h"
#include "su_grib_api.intfb.h"
#include "surip.intfb.h"
#include "supp.intfb.h"
#include "spnorm.intfb.h"
#include "gpnorm_gmv.intfb.h"

INTERFACE
#include "dir_trans.h"
END INTERFACE

IF (LHOOK) CALL DR_HOOK('FIELDS_IO_MOD:WRITE_FILE',0,ZHOOK_HANDLE)

!     Allocate spectral arrays, from suyomb:446
WRITE(NULOUT,*) '-- Set up spectral arrays allocation-'
CALL SUALSPA
CALL SUALSPA1

NLOCGRB=1
CALL SURIP(NULOUT)
CALL SU_GRIB_API
CALL FIELDS_SET(FLD)

!-- transform to generate spectral fields

IVSETSC(1) = NBSETSP
IF(NBSETSP == MYSETV) THEN
  IST = 1
ELSE
  IST = 0
ENDIF

IF(YGFL%NUMSPFLDS > 0) THEN
  IOFF  = YGFL%NUMFLDS-YGFL%NUMSPFLDS
  IDIM3 = YGFL%NUMSPFLDS
ENDIF

CALL GPNORM_GMV

CALL DIR_TRANS(PSPVOR=SPVOR,PSPDIV=SPDIV,PSPSC2=ZSP(1:IST,:),PSPSC3A=SPHV, &
 & KPROMA=NPROMA,KVSETUV=NBSETLEV,KVSETSC2=IVSETSC(1:1),&
 & PGPUV=GMV(:,:,YT0%MU:YT0%MV,:),PGP2=GMVS(:,1:IST,:),PGP3A=GMV(:,:,YT0%MT:YT0%MT,:))  

CALL SPNORM(0)

CALL SUPP(' ')
LRSUP=.FALSE.

LSPRT=.false.

CALL WRMLPPG(LPOOPS)

!     Dellocate spectral arrays.
CALL DEALSPA

IF (LHOOK) CALL DR_HOOK('FIELDS_IO_MOD:WRITE_FILE',1,ZHOOK_HANDLE)

END SUBROUTINE WRITE_FILE

! ------------------------------------------------------------------------------

END MODULE FIELDS_IO_MOD
