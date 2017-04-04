SUBROUTINE SAVMINI2(YDGEOMETRY,YDRIP,YDVAZX,CDFILE,KSTART,KEND)

!***  *SAVMINI2* save minimisation algorithm information.

!**   Purpose.
!     --------
!     this routine saves the control variable
!     for a subsequent minimisation.

!**   Interface.
!     *CALL* *SAVMINI2 (...)* from CVA1

!        Explicit arguments :
!        --------------------
!        YDVAZX  : control variable
!        CDFILE : file name (optional)

!        Implicit arguments :
!        --------------------
!        none.

!     Method.
!     -------
!        none.

!     Externals.
!     ----------
!      none

!     Reference.
!     ----------
!        ECMWF research department documentation of the IFS

!     Author.
!     -------
!      Jean-Noel Thepaut *ECMWF*  93-03-04

!     Modifications.
!     --------------
!      Modified : 2001-02-12 M. Fisher Optional argument CDFILE
!      Modified : 02-08-06 Y.Tremolet  Use control_vectors.
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      01-Dec-2005 Generalized IO scheme
!      D.Salmond     18-Apr-2007 Use multiple processors for I/O
!      T.Wilhelmsson 26-Aug-2009 Multi-processor I/O version moved here
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!     ------------------------------------------------------------------

USE YOMRIP       , ONLY : TRIP
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMMP0   , ONLY : NPROC, MYPROC
USE IOSTREAM_MIX, ONLY : SETUP_IOSTREAM, SETUP_IOREQUEST, IO_PUT,&
 & CLOSE_IOSTREAM, TYPE_IOSTREAM , TYPE_IOREQUEST,CLOSE_IOREQUEST
USE CONTROL_VECTORS, ONLY : CONTROL_VECTOR
USE CONTROL_VECTORS_COMM_MOD, ONLY : MULTIGATHER_CTLVEC
USE YOMGETMINI, ONLY : MIOPROC, MBUF, RZVAZX, NUM_PROCS_PER_IO_PROC

IMPLICIT NONE

TYPE(GEOMETRY)      ,INTENT(IN)    :: YDGEOMETRY
TYPE(TRIP)          ,INTENT(INOUT) :: YDRIP
INTEGER(KIND=JPIM)  ,INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM)  ,INTENT(IN)    :: KEND
TYPE(CONTROL_VECTOR),INTENT(IN)    :: YDVAZX(KSTART:KEND)
CHARACTER(LEN=*)    ,INTENT(IN)    :: CDFILE 

CHARACTER :: CLFN*128
CHARACTER :: CLFS*128
CHARACTER :: CLFE*128

INTEGER(KIND=JPIM) :: IDIMR, JVEC, JROC
TYPE(TYPE_IOSTREAM) :: YL_IOSTREAM
TYPE(TYPE_IOREQUEST) :: YL_IOREQUEST
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!*       0.1   DEFINE LENGTH OF BUFFER AND FILE NAME.
!              ---------------------------------------

IF (LHOOK) CALL DR_HOOK('SAVMINI2',0,ZHOOK_HANDLE)

CLFN = CDFILE

JVEC = KSTART

DO JROC = 1,NPROC,NUM_PROCS_PER_IO_PROC
  MIOPROC(JVEC) = JROC
  IF (MYPROC == MIOPROC(JVEC)) THEN
    WRITE(CLFN(7:),'(I3.3)') JVEC
  ENDIF
  JVEC = JVEC + 1
  IF (JVEC > KEND) EXIT
ENDDO

CLFS = CLFN
CLFE = CLFN
WRITE(CLFS(7:9),'(I3.3)') KSTART
WRITE(CLFE(7:9),'(I3.3)') KEND
WRITE(NULOUT,*) 'SAVMINI2 - I/O parallel - write to files :',CLFS(1:9),' to ',CLFE(1:9)

!     --------------------------------------------------


!*    1.  WRITE THE CONTROL VARIABLE
!     -------------------------------

! write(0,*)'SAVMINI2 - MIOPROC - GATHER',kstart,kend,MIOPROC(kstart:kend)

DO JVEC = KSTART, KEND
  IF(MYPROC == MIOPROC(JVEC)) THEN
    MBUF(1) = YDVAZX(JVEC)%NSIZEG
    MBUF(2) = YDVAZX(JVEC)%NSMAX
    MBUF(3) = YDVAZX(JVEC)%NSERR
    IDIMR   = YDVAZX(JVEC)%NSIZEG
    DEALLOCATE(RZVAZX)
    ALLOCATE(RZVAZX(IDIMR))
  ENDIF
ENDDO

CALL MULTIGATHER_CTLVEC(YDGEOMETRY,YDVAZX,MIOPROC(KSTART:KEND),RZVAZX,KSTART,KEND)


! write(0,*)'SAVMINI2 - MIOPROC - WRITE',kstart,kend,MIOPROC(kstart:kend)

CALL SETUP_IOSTREAM(YL_IOSTREAM,'CIO',TRIM(CLFN),CDMODE='w',KIOPROCS=MIOPROC(KSTART:KEND))
CALL SETUP_IOREQUEST(YL_IOREQUEST,'RAW')

CALL IO_PUT(YDGEOMETRY%YRDIM,YDRIP,YL_IOSTREAM,YL_IOREQUEST,KR1=MBUF)
CALL IO_PUT(YDGEOMETRY%YRDIM,YDRIP,YL_IOSTREAM,YL_IOREQUEST,PR1=RZVAZX)

CALL CLOSE_IOREQUEST(YL_IOREQUEST)
CALL CLOSE_IOSTREAM(YL_IOSTREAM)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SAVMINI2',1,ZHOOK_HANDLE)
END SUBROUTINE SAVMINI2
