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
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K.Yessad (Oct 2009) Use DIWRGRID for DM communications.
!      R. El Khatib : 23-Apr-2010 use diwgrid_mod instead of diwgrid
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULERR
USE YOMMP0   , ONLY : NPROC, MYPROC
USE YOMDIM   , ONLY : YRDIM
USE YOMGEM   , ONLY : YRGEM
USE DIWRGRID_MOD, ONLY : DIWRGRID_SEND, DIWRGRID_RECV
USE MPL_MODULE

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KFLD 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGRID(YRDIM%NPROMA,KFLD,YRDIM%NGPBLKS) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: ii,jb,jj,jf,ioproc
REAL(KIND=JPRB) :: zbuf(YRDIM%nproma*YRDIM%ngpblks)
REAL(KIND=JPRB) :: zgrid(YRGEM%NGPTOTG)
REAL(KIND=JPRB) :: zmin, zmax, zavg, zz
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('GRID_MINMAXAVG',0,ZHOOK_HANDLE)
ASSOCIATE(NGPBLKS=>YRDIM%NGPBLKS, NPROMA=>YRDIM%NPROMA, &
 & NGPTOT=>YRGEM%NGPTOT, NGPTOTG=>YRGEM%NGPTOTG)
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

  IF (MYPROC /= ioproc) THEN
    CALL DIWRGRID_SEND(IOPROC,1,ZBUF(1:NGPTOT),JF)
  ELSE
    CALL DIWRGRID_RECV(1,ZBUF(1:NGPTOT),JF,ZGRID)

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

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('GRID_MINMAXAVG',1,ZHOOK_HANDLE)
END SUBROUTINE GRID_MINMAXAVG
