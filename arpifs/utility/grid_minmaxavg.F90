SUBROUTINE GRID_MINMAXAVG(KFLD,PGRID)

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

INTEGER(KIND=JPIM) :: II,JB,JJ,JF,IOPROC
REAL(KIND=JPRB) :: ZBUF(YRDIM%NPROMA*YRDIM%NGPBLKS)
REAL(KIND=JPRB) :: ZGRID(YRGEM%NGPTOTG)
REAL(KIND=JPRB) :: ZMIN, ZMAX, ZAVG, ZZ
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('GRID_MINMAXAVG',0,ZHOOK_HANDLE)
ASSOCIATE(NGPBLKS=>YRDIM%NGPBLKS, NPROMA=>YRDIM%NPROMA, &
 & NGPTOT=>YRGEM%NGPTOT, NGPTOTG=>YRGEM%NGPTOTG)
!     ------------------------------------------------------------------

IOPROC=1
DO JF=1,KFLD
  II=0
  DO JB=1,NGPBLKS
    DO JJ=1,NPROMA
      II=II+1
      ZBUF(II)=PGRID(JJ,JF,JB)
    ENDDO
  ENDDO

  IF (MYPROC /= IOPROC) THEN
    CALL DIWRGRID_SEND(IOPROC,1,ZBUF(1:NGPTOT),JF)
  ELSE
    CALL DIWRGRID_RECV(1,ZBUF(1:NGPTOT),JF,ZGRID)

    ZMIN=ZGRID(1)
    ZMAX=ZGRID(1)
    ZAVG=ZGRID(1)
    DO II=2,NGPTOTG
      ZZ=ZGRID(II)
      ZMIN=MIN(ZZ,ZMIN)
      ZMAX=MAX(ZZ,ZMAX)
      ZAVG=ZAVG+ZZ
    ENDDO
    ZAVG=ZAVG/II
    WRITE(NULERR,999)JF,ZMIN,ZMAX,ZAVG

  ENDIF
ENDDO

IF (NPROC>1) CALL MPL_BARRIER(CDSTRING='GRID_MINMAXAVG:')

999 FORMAT(I5,' MIN,MAX,AVG=',3(2X,ES8.1))

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('GRID_MINMAXAVG',1,ZHOOK_HANDLE)
END SUBROUTINE GRID_MINMAXAVG
