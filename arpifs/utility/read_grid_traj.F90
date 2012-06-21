SUBROUTINE READ_GRID_TRAJ(CDFILE,YDGRID,LDNEW)

!     Purpose.
!     --------
!     Read grid point fields and distribute them.

!     Arguments
!     ---------
!       CDFILE : Filename
!       YDGRID : Grid point fields to read
!       LDNEW  : Open new file for reading (or read from file already open)

!     Author.
!     -------
!       L. Isaksen and Y. Tremolet

!     Modifications.
!     --------------
!       Original : 09-Jun-2004
! ----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCT0, ONLY : NPROC
USE YOMLUN, ONLY : NULERR, nulout
USE YOMMP , ONLY : MYPROC
USE YOMMSC, ONLY : nintlen
USE PARDIM, ONLY : JPMXLE
USE MPL_MODULE
USE YOMGSTATS, ONLY : LSYNCSTATS
USE GRIDPOINT_FIELDS
USE GRIB_HEADER_DEF

IMPLICIT NONE

CHARACTER(LEN=*),      INTENT(IN)    :: CDFILE
TYPE(GRIDPOINT_FIELD), INTENT(INOUT) :: YDGRID
LOGICAL, INTENT(IN) :: LDNEW

INTEGER(KIND=JPIM) :: ii,jb,jj,jf,ioproc,ierr,iword,ibyte,ilen,jlev,ilev
INTEGER(KIND=JPIM), SAVE :: IUNITML(JPMXLE),IUNITSL
REAL(KIND=JPRB), ALLOCATABLE :: zbuf(:), zgrid(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: igrib(:)
TYPE(GRIB_HEADER) :: YLHEADER
CHARACTER(LEN=128) :: CLFILELEV
CHARACTER(LEN=3) :: CLEV
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "ircvgpf.intfb.h"
#include "isndgpf.intfb.h"

! ----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('READ_GRID_TRAJ',0,ZHOOK_HANDLE)

WRITE(nulout,*)'READ_GRID_TRAJ: reading file ',CDFILE

! Parallel io: The processors read all fields at one level
! in a round-robin fashion

ALLOCATE(zbuf(YDGRID%NPROMA*YDGRID%NGPBLKS))
ALLOCATE(zgrid(YDGRID%NGPTOTG))
ALLOCATE(igrib(YDGRID%NGPTOTG))
CALL allocate_grib_header(YLHEADER)

IF (YDGRID%NG3D>0) THEN

  DO jlev=1,YDGRID%NFLEVG

    ioproc=mod(jlev,NPROC)+1
  
    IF (MYPROC==ioproc) THEN

      WRITE(CLEV,'(I3.3)')JLEV
      clfilelev=CDFILE//'L'//CLEV

      IF (ldnew) THEN 
        IF (.NOT.LSYNCSTATS) CALL GSTATS(1754,0)
        CALL PBOPEN(iunitml(jlev),clfilelev,'r',ierr)
        IF (.NOT.LSYNCSTATS) CALL GSTATS(1754,1)
        IF(ierr /= 0) THEN
          WRITE(nulerr,*)'READ_GRID_TRAJ: PBOPEN returned error code',ierr
          CALL ABOR1('READ_GRID_TRAJ: error in PBOPEN')
        ENDIF
      ENDIF
    ENDIF

    DO jf=1,YDGRID%NG3D
      zbuf=0.0_JPRB
      IF (MYPROC==ioproc) THEN
        ibyte=nintlen*YDGRID%NGPTOTG
        IF (.NOT.LSYNCSTATS) CALL GSTATS(1754,0)
        CALL PBGRIB(iunitml(jlev),igrib,ibyte,ilen,ierr)
        IF (.NOT.LSYNCSTATS) CALL GSTATS(1754,1)
        IF(ierr /= 0) THEN
          WRITE(nulerr,*)'READ_GRID_TRAJ: PBGRIB returned error code',ierr
          WRITE(nulerr,*)'READ_GRID_TRAJ: file,jf,NG3D=',CDFILE,jf,YDGRID%NG3D
          CALL ABOR1('READ_GRID_TRAJ: error in PBGRIB')
        ENDIF
  
        ilen = ilen/nintlen
        IF (.NOT.LSYNCSTATS) CALL GSTATS(1703,0)
        CALL GRIBEX(YLHEADER%nsec0,YLHEADER%nsec1,YLHEADER%nsec2gg, &
         & YLHEADER%rsec2,YLHEADER%nsec3,YLHEADER%rsec3,YLHEADER%nsec4gg, &
         & zgrid,YDGRID%NGPTOTG,igrib,ilen,iword,'D',ierr)  
        IF (ierr /= 0) THEN
          write(nulerr,*) 'READ_GRID_TRAJ: GRIBEX returned error code ',ierr
          CALL ABOR1 ('READ_GRID_TRAJ: error in GRIBEX')
        ENDIF
      
        IF (.NOT.LSYNCSTATS) CALL GSTATS(1703,1)
        CALL ISNDGPF(zgrid,zbuf)
      ENDIF
  
      CALL IRCVGPF(zbuf,zgrid,ioproc)
     
      ii=0
      DO jb=1,YDGRID%NGPBLKS
        DO jj=1,YDGRID%NPROMA
          ii=ii+1
          YDGRID%GP3D(jj,jlev,jf,jb)=zbuf(ii)
        ENDDO
      ENDDO
      
      IF (NPROC>1) THEN
        IF (.NOT.LSYNCSTATS) CALL GSTATS(717,0)
        CALL MPL_BARRIER(CDSTRING='READ_GRID_TRAJ:')
        IF (.NOT.LSYNCSTATS) CALL GSTATS(717,1)
      ENDIF
  
    ENDDO
  
    IF (MYPROC==ioproc) THEN
      CALL PBCLOSE(iunitml(jlev),ierr)
      IF (ierr /= 0) THEN
        write(nulerr,*) 'READ_GRID_TRAJ: PBCLOSE returned error code ',ierr
        CALL ABOR1 ('READ_GRID_TRAJ: error in PBCLOSE')
      ENDIF
    ENDIF

  ENDDO

ENDIF


! Processor 1 handles the surface fields

IF (YDGRID%NG2D>0) THEN

  ioproc=1

  IF (MYPROC==ioproc) THEN

    IF (YDGRID%NG3D>0) THEN
      ILEV=0
      WRITE(CLEV,'(I3.3)')ILEV
      clfilelev=CDFILE//'L'//CLEV
    ELSE
      clfilelev=CDFILE
    ENDIF

    IF (.NOT.LSYNCSTATS) CALL GSTATS(1754,0)
    CALL PBOPEN(iunitsl,clfilelev,'r',ierr)
    IF (.NOT.LSYNCSTATS) CALL GSTATS(1754,1)
    IF(ierr /= 0) THEN
      WRITE(nulerr,*)'READ_GRID_TRAJ: PBOPEN returned error code',ierr
      CALL ABOR1('READ_GRID_TRAJ: error in PBOPEN')
    ENDIF
  ENDIF

  DO jf=1,YDGRID%NG2D
    zbuf=0.0_JPRB
    IF (MYPROC==ioproc) THEN
      ibyte=nintlen*YDGRID%NGPTOTG
      IF (.NOT.LSYNCSTATS) CALL GSTATS(1754,0)
      CALL PBGRIB(iunitsl,igrib,ibyte,ilen,ierr)
      IF (.NOT.LSYNCSTATS) CALL GSTATS(1754,1)
      IF(ierr /= 0) THEN
        WRITE(nulerr,*)'READ_GRID_TRAJ: PBGRIB returned error code',ierr
        WRITE(nulerr,*)'READ_GRID_TRAJ: file,jf,NG2D=',CDFILE,jf,YDGRID%NG2D
        CALL ABOR1('READ_GRID_TRAJ: error in PBGRIB')
      ENDIF

      ilen = ilen/nintlen
      IF (.NOT.LSYNCSTATS) CALL GSTATS(1703,0)
      CALL GRIBEX(YLHEADER%nsec0,YLHEADER%nsec1,YLHEADER%nsec2gg, &
       & YLHEADER%rsec2,YLHEADER%nsec3,YLHEADER%rsec3,YLHEADER%nsec4gg, &
       & zgrid,YDGRID%NGPTOTG,igrib,ilen,iword,'D',ierr)  
      IF (ierr /= 0) THEN
        write(nulerr,*) 'READ_GRID_TRAJ: GRIBEX returned error code ',ierr
        CALL ABOR1 ('READ_GRID_TRAJ: error in GRIBEX')
      ENDIF
    
      zbuf=0.0_JPRB
      IF (.NOT.LSYNCSTATS) CALL GSTATS(1703,1)
      CALL ISNDGPF(zgrid,zbuf)
    ENDIF

    CALL IRCVGPF(zbuf,zgrid,ioproc)
   
    ii=0
    DO jb=1,YDGRID%NGPBLKS
      DO jj=1,YDGRID%NPROMA
        ii=ii+1
        YDGRID%GP2D(jj,jf,jb)=zbuf(ii)
      ENDDO
    ENDDO
    
    IF (NPROC>1) THEN
      IF (.NOT.LSYNCSTATS) CALL GSTATS(717,0)
      CALL MPL_BARRIER(CDSTRING='READ_GRID_TRAJ:')
      IF (.NOT.LSYNCSTATS) CALL GSTATS(717,1)
    ENDIF

  ENDDO
  
  IF (MYPROC==ioproc) THEN
    CALL PBCLOSE(iunitsl,ierr)
    IF (ierr /= 0) THEN
      write(nulerr,*) 'READ_GRID_TRAJ: PBCLOSE returned error code ',ierr
      CALL ABOR1 ('READ_GRID_TRAJ: error in PBCLOSE')
    ENDIF
  ENDIF
ENDIF

DEALLOCATE(zbuf)
DEALLOCATE(zgrid)
DEALLOCATE(igrib)
CALL deallocate_grib_header(YLHEADER)

IF (LHOOK) CALL DR_HOOK('READ_GRID_TRAJ',1,ZHOOK_HANDLE)
END SUBROUTINE READ_GRID_TRAJ
