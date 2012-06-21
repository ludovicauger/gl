MODULE grib_header_def

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

PRIVATE
PUBLIC grib_header, allocate_grib_header, deallocate_grib_header, &
 & init_grib_header  

TYPE grib_header
INTEGER(KIND=JPIM) :: nsec0(2)
INTEGER(KIND=JPIM) :: nsec1(100)
INTEGER(KIND=JPIM) :: nsec2sp(22)
INTEGER(KIND=JPIM) :: nsec3(2)
INTEGER(KIND=JPIM) :: nsec4gg(59)
INTEGER(KIND=JPIM) :: nsec4sp(59)
REAL(KIND=JPRB) :: rsec3(2)
INTEGER(KIND=JPIM),POINTER :: nsec2gg(:)
REAL(KIND=JPRB),POINTER :: rsec2(:)
END TYPE grib_header

#include "abor1.intfb.h"

CONTAINS

! ----------------------------------------------------------------------

SUBROUTINE allocate_grib_header(handle)

USE YOMCT0, ONLY : LFPOS
USE YOMDIM, ONLY : NDGLG, NDGSUR
USE YOMGRB, ONLY : RSEC2, RSEC3, SSEC2, SSEC3

IMPLICIT NONE

TYPE (grib_header) :: handle
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('GRIB_HEADER_DEF:ALLOCATE_GRIB_HEADER',0,ZHOOK_HANDLE)
ALLOCATE(handle%nsec2gg( 22+NDGLG+2*NDGSUR ))

IF (LFPOS) THEN  ! How to remove ?
  ALLOCATE(handle%rsec2(SIZE(SSEC2)))
  handle%rsec2(:)=SSEC2(:)
  handle%rsec3(:)=SSEC3(:)
ELSE
  ALLOCATE(handle%rsec2(SIZE(RSEC2)))
  handle%rsec2(:)=RSEC2(:)
  handle%rsec3(:)=RSEC3(:)
ENDIF

IF (LHOOK) CALL DR_HOOK('GRIB_HEADER_DEF:ALLOCATE_GRIB_HEADER',1,ZHOOK_HANDLE)
END SUBROUTINE allocate_grib_header

! ----------------------------------------------------------------------

SUBROUTINE deallocate_grib_header(handle)

IMPLICIT NONE

TYPE (grib_header) :: handle
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('GRIB_HEADER_DEF:DEALLOCATE_GRIB_HEADER',0,ZHOOK_HANDLE)
DEALLOCATE(handle%nsec2gg)
DEALLOCATE(handle%rsec2)

IF (LHOOK) CALL DR_HOOK('GRIB_HEADER_DEF:DEALLOCATE_GRIB_HEADER',1,ZHOOK_HANDLE)
END SUBROUTINE deallocate_grib_header

! ----------------------------------------------------------------------

SUBROUTINE init_grib_header(CD_CFILE,ldgrid,YD_HANDLE)

!     Purpose.
!     --------
!       Initialise GRIB header from files.

!     Author.
!     -------
!        Y. Tremolet *ECMWF*

!     Modifications.
!     --------------
!        Original : 2001-11-08

!     ------------------------------------------------------------------

USE YOMMSC, ONLY : nintlen
USE YOMLUN, ONLY : NULERR
USE YOMDIM, ONLY : NSMAX
USE YOMGEM, ONLY : NGPTOTG

IMPLICIT NONE
CHARACTER(LEN=*),INTENT(IN) :: CD_CFILE
LOGICAL, INTENT(IN) :: ldgrid
TYPE(GRIB_HEADER), INTENT(OUT) :: YD_HANDLE

INTEGER(KIND=JPIM) :: jleng, ierr, ilen, iunit, ibyte
INTEGER(KIND=JPIM),ALLOCATABLE :: igrib(:)
REAL(KIND=JPRB) :: zdata
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('GRIB_HEADER_DEF:INIT_GRIB_HEADER',0,ZHOOK_HANDLE)
jleng=MAX(NSMAX*NSMAX, NGPTOTG)
ALLOCATE(igrib(jleng))

CALL PBOPEN(iunit,CD_CFILE,'r',ierr)
IF(ierr /= 0) THEN
  WRITE(nulerr,*) 'INIT_GRIB_HEADER: PROBLEM IN PBOPEN FOR FILE ''',&
   & CD_CFILE,''', ierr=',ierr  
  CALL ABOR1('INIT_GRIB_HEADER: PROBLEM IN PBOPEN')
ENDIF

ibyte=nintlen*jleng
CALL PBGRIB(iunit,igrib,ibyte,ilen,ierr)
IF(ierr /= 0) THEN
  WRITE(nulerr,*) 'INIT_GRIB_HEADER: PROBLEM IN PBGRIB'
  WRITE(nulerr,*) 'FILENAME=''',CD_CFILE,''', ierr=',ierr
  CALL ABOR1('INIT_GRIB_HEADER: PROBLEM IN PBGRIB')
ENDIF

CALL PBCLOSE(iunit,ierr)
IF(ierr /= 0) THEN
  WRITE(nulerr,'(A,I2)')'INIT_GRIB_HEADER: PROBLEM IN PBCLOSE, ierr=',ierr
  CALL ABOR1('INIT_GRIB_HEADER: PROBLEM IN PBCLOSE')
ENDIF

ilen = ilen/nintlen
! Header for grid point or spectral fields
! ----------------------------------------
IF (LDGRID) THEN
  CALL GRIBEX(YD_HANDLE%nsec0,YD_HANDLE%nsec1,YD_HANDLE%nsec2gg, &
   & YD_HANDLE%rsec2,YD_HANDLE%nsec3,YD_HANDLE%rsec3, &
   & YD_HANDLE%nsec4gg,zdata,1,igrib,jleng,ilen,'J',ierr)  
ELSE
  CALL GRIBEX(YD_HANDLE%nsec0,YD_HANDLE%nsec1,YD_HANDLE%nsec2sp, &
   & YD_HANDLE%rsec2,YD_HANDLE%nsec3,YD_HANDLE%rsec3, &
   & YD_HANDLE%nsec4sp,zdata,1,igrib,jleng,ilen,'J',ierr)  
ENDIF
IF (ierr /= 0) THEN
  write(nulerr,*) 'INIT_GRIB_HEADER: GRIBEX returned error code ',ierr
  CALL ABOR1 ('INIT_GRIB_HEADER: error in GRIBEX')
ENDIF

DEALLOCATE(igrib)

IF (LHOOK) CALL DR_HOOK('GRIB_HEADER_DEF:INIT_GRIB_HEADER',1,ZHOOK_HANDLE)
END SUBROUTINE init_grib_header

! ----------------------------------------------------------------------

END MODULE grib_header_def
