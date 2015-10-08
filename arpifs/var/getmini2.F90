SUBROUTINE GETMINI2(YDGEOMETRY,YDVAZX, CDFILE, KSTART, KEND, YD_JB_STRUCT)

!***  *GETMINI2* get starting point of minimisation.

!**   Purpose.
!     --------
!     this routine reads in the control variable.

!**   Interface.
!     *CALL* *GETMINI2* from CVA1

!        Explicit arguments :
!        --------------------
!        YDVAZX  : control variable
!        CDFILE : file name (optional)

!        Implicit arguments :
!        --------------------
!        none.

!     Method.
!     -------
!        See documentation : The modules M1QN2,N1QN2,M1QN3,N1QN3
!                            version 1.1.b (February 1989)
!                            J.C Gilbert and C. Lemarechal

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF research department documentation of the IFS

!     Author.
!     -------
!      Jean-Noel Thepaut *ECMWF*
!      Original : 93-03-04

!     Modifications.
!     --------------
!      Modified 01-02-07 by M.Fisher  : Combine GETMINC and GETMINI
!      Modified 01-02-12 by M.Fisher  : Arguments YDVAZX, CDFILE and KDIM
!      Modified 02-08-06 by Y.Tremolet: Use control_vectors, KDIM from file.
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Fisher 17-Mar-2004 Wavelet Jb
!      M.Hamrud      01-Dec-2005 Generalized IO scheme
!      D.Salmond     18-Apr-2007 Use multiple processors for I/O
!      T.Wilhelmsson 28-Aug-2009 Multiprocessor I/O moved here
!      P.Marguinaud  07-Nov-2012 Fix array bounds
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMMP0   , ONLY : NPROC, MYPROC
USE YOMJG    , ONLY: TYPE_JB_STRUCT
USE IOSTREAM_MIX , ONLY : SETUP_IOSTREAM, SETUP_IOREQUEST, IO_GET,&
 & CLOSE_IOSTREAM, TYPE_IOSTREAM , TYPE_IOREQUEST,CLOSE_IOREQUEST
USE YOMGETMINI , ONLY: MIOPROC, MBUF, RZVAZX, NUM_PROCS_PER_IO_PROC
USE CONTROL_VECTORS, ONLY : CONTROL_VECTOR, ALLOCATE_CTLVEC, DEALLOCATE_CTLVEC,&
                          & ASSIGNMENT(=)
USE CONTROL_VECTORS_COMM_MOD, ONLY : MULTISCATTER_CTLVEC
USE MPL_MODULE, ONLY : MPL_ALLGATHERV

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)         :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN)      :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)      :: KEND
TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YDVAZX(KSTART:KEND)
CHARACTER(LEN=*),INTENT(IN)        :: CDFILE 
TYPE(TYPE_JB_STRUCT), INTENT(IN)   :: YD_JB_STRUCT

TYPE(CONTROL_VECTOR) :: YL_ZVAZXD(KSTART:KEND)

CHARACTER :: CLFN*128
CHARACTER :: CLFS*128
CHARACTER :: CLFE*128

INTEGER(KIND=JPIM) :: INSCALES, IDIMS, JVEC, JROC
INTEGER(KIND=JPIM), DIMENSION(KSTART:KEND) :: ITLMAX, ITLERR, IVADIM
INTEGER(KIND=JPIM) :: IRECVCOUNTS(NPROC),IRECVBUF(3*(KEND-KSTART+1))
TYPE(TYPE_IOSTREAM) :: YL_IOSTREAM
TYPE(TYPE_IOREQUEST) :: YL_IOREQUEST
REAL(KIND=JPRB) :: ZHOOK_HANDLE


!     ------------------------------------------------------------------

!*       1   DEFINE FILE NAME.
!           --------------------

IF (LHOOK) CALL DR_HOOK('GETMINI2',0,ZHOOK_HANDLE)

CLFN = CDFILE

JVEC = KSTART

DO JROC = 1,NPROC,NUM_PROCS_PER_IO_PROC
  MIOPROC(JVEC) = JROC
  IF (MYPROC == MIOPROC(JVEC)) THEN
    WRITE(CLFN(7:9),'(I3.3)') JVEC
 ENDIF
 JVEC = JVEC + 1
 IF (JVEC > KEND) EXIT
ENDDO

CLFS=CLFN
CLFE=CLFN
WRITE(CLFS(7:9),'(I3.3)') KSTART
WRITE(CLFE(7:9),'(I3.3)') KEND
WRITE(NULOUT,*)'GETMINI2: Read control variable from files ',CLFS(1:9), ' to ', CLFE(1:9)
  

!     ------------------------------------------------------------------

!*    3.  OPEN FILES AND READ IN CONTROL VARIABLE
!     -------------------------------------------

!*       3.1   OPEN FILE
!              ---------

! write(0,*)'GETMINI2 - MIOPROC - READ',kstart,kend,MIOPROC(kstart:kend)

CALL SETUP_IOSTREAM(YL_IOSTREAM,'CIO',TRIM(CLFN),CDMODE='r',KIOPROCS=MIOPROC(KSTART:KEND))
CALL SETUP_IOREQUEST(YL_IOREQUEST,'RAW')
CALL IO_GET(YL_IOSTREAM,YL_IOREQUEST,KR1=MBUF)
  

!*       3.2   READ  CONTROL VARIABLE.
!              ----------------------

IRECVCOUNTS(1:NPROC) = 0
DO JVEC = KSTART, KEND
  IF(MYPROC == MIOPROC(JVEC)) THEN
    IDIMS = MBUF(1)
    DEALLOCATE(RZVAZX)
    ALLOCATE(RZVAZX(IDIMS))
  ENDIF
  IRECVCOUNTS(MIOPROC(JVEC)) = 3
ENDDO

CALL IO_GET(YL_IOSTREAM,YL_IOREQUEST,PR1=RZVAZX)
CALL CLOSE_IOREQUEST(YL_IOREQUEST)
CALL CLOSE_IOSTREAM(YL_IOSTREAM)

! write(0,*)'GETMINI2 - MIOPROC - SCATTER',kstart,kend,MIOPROC(kstart:kend)

CALL GSTATS(627,0)
CALL MPL_ALLGATHERV(MBUF (1:IRECVCOUNTS(MYPROC)),IRECVBUF,IRECVCOUNTS,CDSTRING='GETMINI2')
CALL GSTATS(627,1)

DO JVEC = KSTART, KEND 
  IVADIM(JVEC) = IRECVBUF(3*(JVEC-KSTART) + 1)
  ITLMAX(JVEC) = IRECVBUF(3*(JVEC-KSTART) + 2)
  ITLERR(JVEC) = IRECVBUF(3*(JVEC-KSTART) + 3)
ENDDO

DO JVEC = KSTART+1, KEND 
  IF (IVADIM(KSTART) /= IVADIM(JVEC))&
 &  CALL ABOR1('GETMINI2: cannot read differently sized control vectors.')
  IF (YDVAZX(KSTART)%NSIZEG /= YDVAZX(JVEC)%NSIZEG)&
 &  CALL ABOR1('GETMINI2: cannot handle differently sized control vectors.')
ENDDO

!*      MESSAGE-PASS THE CONTROL VARIABLE

IF (IVADIM(KSTART) == YDVAZX(KSTART)%NSIZEG) THEN
  CALL MULTISCATTER_CTLVEC(YDGEOMETRY,YDVAZX,MIOPROC(KSTART:KEND),RZVAZX,KSTART,KEND)
ELSE
  IF (YD_JB_STRUCT%WJBCONF%LJBWAVELET) THEN
    DO JVEC = KSTART, KEND
      INSCALES=COUNT(YD_JB_STRUCT%WJBDATA%N_WAVELET_CUTOFFS<=ITLMAX(JVEC))-1
      WRITE (NULOUT,*) 'INPUT CONTROL VECTOR HAS ',INSCALES,' WAVELET SCALES'
      CALL ALLOCATE_CTLVEC(YL_ZVAZXD(JVEC),KNSCALES=INSCALES+1,KSERR=ITLERR(JVEC))
    ENDDO
  ELSE
    DO JVEC = KSTART, KEND
      CALL ALLOCATE_CTLVEC(YL_ZVAZXD(JVEC),KSMAX=ITLMAX(JVEC),KSERR=ITLERR(JVEC))
    ENDDO
  ENDIF

  CALL MULTISCATTER_CTLVEC(YDGEOMETRY,YL_ZVAZXD,MIOPROC(KSTART:KEND),RZVAZX,KSTART,KEND)

  CALL GSTATS(1839,0)
  DO JVEC = KSTART, KEND
     YDVAZX(JVEC) = YL_ZVAZXD(JVEC) ! Change of resolution
     CALL DEALLOCATE_CTLVEC(YL_ZVAZXD(JVEC))
  ENDDO
  CALL GSTATS(1839,1)
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GETMINI2',1,ZHOOK_HANDLE)
END SUBROUTINE GETMINI2
