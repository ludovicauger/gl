MODULE grib_header_def

#include "tsmbkind.h"

IMPLICIT NONE

PRIVATE
PUBLIC grib_header, allocate_grib_header, deallocate_grib_header, &
     & init_grib_header

TYPE grib_header
  INTEGER_M :: nsec0(2)
  INTEGER_M :: nsec1(100)
  INTEGER_M :: nsec2sp(22)
  INTEGER_M :: nsec3(2)
  INTEGER_M :: nsec4gg(59)
  INTEGER_M :: nsec4sp(59)
  REAL_B :: rsec3(2)
  INTEGER_M,POINTER :: nsec2gg(:)
  REAL_B,POINTER :: rsec2(:)
END TYPE grib_header

CONTAINS

! ----------------------------------------------------------------------

SUBROUTINE allocate_grib_header(handle)

USE YOMCT0, ONLY : LFPOS
USE YOMDIM, ONLY : NDGLG, NDGSUR
USE YOMGRB, ONLY : RSEC2, RSEC3, SSEC2, SSEC3

IMPLICIT NONE

TYPE (grib_header) :: handle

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

RETURN
END SUBROUTINE allocate_grib_header

! ----------------------------------------------------------------------

SUBROUTINE deallocate_grib_header(handle)

IMPLICIT NONE

TYPE (grib_header) :: handle

DEALLOCATE(handle%nsec2gg)
DEALLOCATE(handle%rsec2)

RETURN
END SUBROUTINE deallocate_grib_header

! ----------------------------------------------------------------------

SUBROUTINE init_grib_header(cfile,ldgrid,handle)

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
CHARACTER(LEN=*),INTENT(IN) :: cfile
LOGICAL, INTENT(IN) :: ldgrid
TYPE(GRIB_HEADER), INTENT(OUT) :: handle

INTEGER_M :: jleng, ierr, ilen, iunit, ibyte
INTEGER_M,ALLOCATABLE :: igrib(:)
REAL_B :: zdata

jleng=MAX(NSMAX*NSMAX, NGPTOTG)
ALLOCATE(igrib(jleng))

CALL PBOPEN(iunit,cfile,'r',ierr)
IF(ierr /= 0) THEN
  WRITE(nulerr,*) 'INIT_GRIB_HEADER: PROBLEM IN PBOPEN FOR FILE ''',&
   &cfile,''', ierr=',ierr
  CALL ABOR1('INIT_GRIB_HEADER: PROBLEM IN PBOPEN')
ENDIF

ibyte=nintlen*jleng
CALL PBGRIB(iunit,igrib,ibyte,ilen,ierr)
IF(ierr /= 0) THEN
  WRITE(nulerr,*) 'INIT_GRIB_HEADER: PROBLEM IN PBGRIB'
  WRITE(nulerr,*) 'FILENAME=''',cfile,''', ierr=',ierr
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
  CALL GRIBEX(handle%nsec0,handle%nsec1,handle%nsec2gg, &
            & handle%rsec2,handle%nsec3,handle%rsec3, &
            & handle%nsec4gg,zdata,1,igrib,jleng,ilen,'J',ierr)
ELSE
  CALL GRIBEX(handle%nsec0,handle%nsec1,handle%nsec2sp, &
            & handle%rsec2,handle%nsec3,handle%rsec3, &
            & handle%nsec4sp,zdata,1,igrib,jleng,ilen,'J',ierr)
ENDIF
IF (ierr /= 0) THEN
  write(nulerr,*) 'INIT_GRIB_HEADER: GRIBEX returned error code ',ierr
  CALL ABOR1 ('INIT_GRIB_HEADER: error in GRIBEX')
ENDIF

DEALLOCATE(igrib)

RETURN
END SUBROUTINE init_grib_header

! ----------------------------------------------------------------------

END MODULE grib_header_def
