SUBROUTINE GRID_MINMAXAVG(kfld,PGRID)

!    Purpose.
!    --------
!      Print min, max and avg value of fields.

!    Input:
!    ------
!      KFLD  - numer of fields
!      PGRID - array containing grid point fields

!    Author.
!    -------
!      Y.Tremolet

!    Modifications.
!    --------------
!      Original: 29/03/01

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMLUN, ONLY : NULERR
USE YOMMP , ONLY : MYPROC
USE YOMDIM, ONLY : NPROMA, NGPBLKS
USE YOMGEM, ONLY : NGPTOTG
USE YOMCT0, ONLY : NPROC
USE MPL_MODULE

IMPLICIT NONE

INTEGER_M,INTENT(IN) :: kfld
REAL_B,INTENT(IN) :: pgrid(nproma,kfld,ngpblks)

INTEGER_M :: ii,jb,jj,jf,ioproc
REAL_B :: zbuf(nproma*ngpblks)
REAL_B :: zgrid(NGPTOTG)
REAL_B :: zmin, zmax, zavg, zz

!     ------------------------------------------------------------------

ioproc=1
DO jf=1,kfld
  ii=0
  DO jb=1,ngpblks
    DO jj=1,nproma
      ii=ii+1
      zbuf(ii)=pgrid(jj,jf,jb)
    ENDDO
  ENDDO

  CALL OSNDGPF(zbuf,ioproc)

  IF (MYPROC==ioproc) THEN
    CALL ORCVGPF(zgrid,zbuf)

    zmin=zgrid(1)
    zmax=zgrid(1)
    zavg=zgrid(1)
    DO ii=2,NGPTOTG
      zz=zgrid(ii)
      zmin=MIN(zz,zmin)
      zmax=MAX(zz,zmax)
      zavg=zavg+zz
    ENDDO
    zavg=zavg/ii
    write(nulerr,999)jf,zmin,zmax,zavg

  ENDIF
ENDDO

IF (NPROC>1) CALL MPL_BARRIER(CDSTRING='GRID_MINMAXAVG:')

999 FORMAT(I5,' MIN,MAX,AVG=',3(2X,ES8.1))

RETURN
END SUBROUTINE GRID_MINMAXAVG
