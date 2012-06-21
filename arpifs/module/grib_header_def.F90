MODULE grib_header_def

#include "tsmbkind.h"

IMPLICIT NONE

PRIVATE
PUBLIC grib_header, allocate_grib_header, init_grib_header

TYPE grib_header
  INTEGER_M :: nsec0(2)
  INTEGER_M :: nsec1(100)
  INTEGER_M :: nsec2sp(22)
  INTEGER_M :: nsec3(2)
  INTEGER_M :: nsec4(42)
  REAL_B :: rsec3(2)
  INTEGER_M :: nsize_n2, nsize_r2
  INTEGER_M,POINTER :: nsec2gg(:)
  REAL_B,POINTER :: rsec2(:)
END TYPE grib_header

CONTAINS

! ----------------------------------------------------------------------

SUBROUTINE allocate_grib_header(handle,klev)

USE YOMDIM, ONLY : NDGLG, NDGSUR

IMPLICIT NONE

INTEGER_M,INTENT(IN) :: klev
TYPE (grib_header) :: handle

handle%nsize_n2=22+NDGLG+2*NDGSUR
handle%nsize_r2=10+2*klev+2
ALLOCATE(handle%nsec2gg(handle%nsize_n2))
ALLOCATE(handle%rsec2(handle%nsize_r2))

RETURN
END SUBROUTINE allocate_grib_header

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

IMPLICIT NONE
CHARACTER(LEN=*),INTENT(IN) :: cfile
LOGICAL, INTENT(IN) :: ldgrid
TYPE(GRIB_HEADER), INTENT(OUT) :: handle

INTEGER_M :: jleng, ierr, ilen, iunit, ibyte
PARAMETER (jleng=50000)
INTEGER_M :: igrib(jleng)
REAL_B :: zdata

CALL PBOPEN(iunit,cfile,'r',ierr)
IF(ierr /= 0) THEN
  WRITE(nulerr,*) 'INIT_GRIB_TRAJ: PROBLEM IN PBOPEN FOR FILE ''',&
   &cfile,''', ierr=',ierr
  CALL ABOR1('INIT_GRIB_TRAJ: PROBLEM IN PBOPEN')
ENDIF

ibyte=nintlen*jleng
CALL PBGRIB(iunit,igrib,ibyte,ilen,ierr)
IF(ierr /= 0) THEN
  WRITE(nulerr,*) 'INIT_GRIB_TRAJ: PROBLEM IN PBGRIB'
  WRITE(nulerr,*) 'FILENAME=''',cfile,''', ierr=',ierr
  CALL ABOR1('INIT_GRIB_TRAJ: PROBLEM IN PBGRIB')
ENDIF

CALL PBCLOSE(iunit,ierr)
IF(ierr /= 0) THEN
  WRITE(nulerr,'(A,I2)')'INIT_GRIB_TRAJ: PROBLEM IN PBCLOSE, ierr=',ierr
  CALL ABOR1('INIT_GRIB_TRAJ: PROBLEM IN PBCLOSE')
ENDIF

ilen = ilen/nintlen
! Header for grid point or spectral fields
! ----------------------------------------
IF (LDGRID) THEN
  CALL GRIBEX(handle%nsec0,handle%nsec1,handle%nsec2gg, &
            & handle%rsec2,handle%nsec3,handle%rsec3, &
            & handle%nsec4,zdata,1,igrib,jleng,ilen,'J',ierr)
ELSE
  CALL GRIBEX(handle%nsec0,handle%nsec1,handle%nsec2sp, &
            & handle%rsec2,handle%nsec3,handle%rsec3, &
            & handle%nsec4,zdata,1,igrib,jleng,ilen,'J',ierr)
ENDIF
IF (ierr /= 0) THEN
  write(nulerr,*) 'INIT_GRIB_TRAJ: GRIBEX returned error code ',ierr
  CALL ABOR1 ('INIT_GRIB_TRAJ: error in GRIBEX')
ENDIF

RETURN
END SUBROUTINE init_grib_header

! ----------------------------------------------------------------------

END MODULE grib_header_def
