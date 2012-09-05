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

module fields_io_mod

use fields_mod, only : fields, fields_set, fields_save
use geometry_mod

use parkind1, only : jpim, jprb
use yomlun,   only : nulout

implicit none
private

public :: read_file, write_file

! ------------------------------------------------------------------------------
contains
! ------------------------------------------------------------------------------

subroutine read_file(fld, kfile)
! Needs more interface clean-up here...
USE YOMCT0, ONLY : LSPRT, NCONF
USE YOMDIM, ONLY : NPROMA
USE YOMGEM, ONLY : NGPTOT
USE YOMGFL, ONLY : GFL
USE YOMGMV, ONLY : GMV, YT0

implicit none
type(fields), intent(inout)    :: fld      !< Fields
integer(kind=jpim), intent(in) :: kfile    !< File type to read

INTEGER(KIND=JPIM) :: JKGLO, ICEND, IBL
CHARACTER(LEN=9)   :: CLCONF

#include "suinif.intfb.h"
#include "ctvtot.intfb.h"
#include "transinvh.intfb.h"
#include "sualspa.intfb.h"
#include "sualspa1.intfb.h"
#include "dealspa.intfb.h"

call fields_set(fld)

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

call fields_save(fld)

return
end subroutine read_file

! ------------------------------------------------------------------------------

subroutine write_file(fld)

USE YOMGRIB  , ONLY : NLOCGRB
USE YOMLUN   , ONLY : NULOUT
USE YOMPPC   , ONLY : LRSUP
USE YOMDIM   , ONLY : NFTHER ,NSPEC2 , NPROMA
USE YOMMP    , ONLY : NBSETLEV,NBSETSP,MYSETV
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPHV     ,SPSP ,SPGFL ,  SPA3
USE YOM_YGFL , ONLY : YGFL
USE YOMGFL   , ONLY : GFL
USE YOMGMV   , ONLY : GMV,GMV,GMVS,YT0
USE YOMJG    , ONLY : JB_STRUCT
USE YOMCT0   , ONLY : LSPRT

implicit none
type(fields), intent(inout)   :: fld      !< Fields
LOGICAL, PARAMETER :: LPOOPS=.true.
CHARACTER(LEN=9)   :: CLCONF
REAL(KIND=JPRB)    :: ZSP(1,NSPEC2)
INTEGER(KIND=JPIM) :: IVSETSC(1)
INTEGER(KIND=JPIM) :: IST,IOFF,IDIM3

#include "sualspa.intfb.h"
#include "sualspa1.intfb.h"
#include "dealspa.intfb.h"
#include "wrmlppg.intfb.h"
#include "su_grib_api.intfb.h"
#include "surip.intfb.h"
#include "supp.intfb.h"
#include "spnorm.intfb.h"

INTERFACE
#include "dir_trans.h"
END INTERFACE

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

CALL DIR_TRANS(PSPVOR=SPVOR,PSPDIV=SPDIV,PSPSC2=ZSP(1:IST,:),PSPSC3A=SPHV, &
 & KPROMA=NPROMA,KVSETUV=NBSETLEV,KVSETSC2=IVSETSC(1:1),&
 & PGPUV=GMV(:,:,3:4,:),PGP2=GMVS(:,1:IST,:),PGP3A=GMV(:,:,7:7,:))  

CALL SPNORM(0)

CALL SUPP(' ')
LRSUP=.FALSE.

LSPRT=.false.

CALL WRMLPPG(LPOOPS)

!     Dellocate spectral arrays.
CALL DEALSPA

return
end subroutine write_file

! ------------------------------------------------------------------------------

end module fields_io_mod
