SUBROUTINE GRID_MINMAXAVG(YDGEOMETRY,KFLD,PGRID)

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
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULERR
USE YOMMP0   , ONLY : NPROC, MYPROC
USE DIWRGRID_MOD, ONLY : DIWRGRID_SEND, DIWRGRID_RECV
USE MPL_MODULE

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)       :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLD 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGRID(YDGEOMETRY%YRDIM%NPROMA,KFLD,YDGEOMETRY%YRDIM%NGPBLKS) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: II,JB,JJ,JF,IOPROC
REAL(KIND=JPRB) :: ZBUF(YDGEOMETRY%YRDIM%NPROMA*YDGEOMETRY%YRDIM%NGPBLKS)
REAL(KIND=JPRB) :: ZGRID(YDGEOMETRY%YRGEM%NGPTOTG)
REAL(KIND=JPRB) :: ZMIN, ZMAX, ZAVG, ZZ
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('GRID_MINMAXAVG',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NGPBLKS=>YDDIM%NGPBLKS, NPROMA=>YDDIM%NPROMA, &
 & NGPTOT=>YDGEM%NGPTOT, NGPTOTG=>YDGEM%NGPTOTG)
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
    CALL DIWRGRID_SEND(YDGEOMETRY%YRGEM,IOPROC,1,ZBUF(1:NGPTOT),JF)
  ELSE
    CALL DIWRGRID_RECV(YDGEOMETRY,1,ZBUF(1:NGPTOT),JF,ZGRID)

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
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('GRID_MINMAXAVG',1,ZHOOK_HANDLE)
END SUBROUTINE GRID_MINMAXAVG
