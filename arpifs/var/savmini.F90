SUBROUTINE SAVMINI(YDVAZX,CDFILE,LDWRITE,kvec_start,kvec,kvec_end)

!***  *SAVMINI* save minimisation algorithm information.

!**   Purpose.
!     --------
!     this routine saves the control variable
!     for a subsequent minimisation.

!**   Interface.
!     *CALL* *SAVMINI (YVAZX)* from CVA1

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
!        Jean-Noel Thepaut *ECMWF*

!     Modifications.
!     --------------
!        Original : 93-03-04
!        Modified : 95-06-06 L.Isaksen   Reordering of spectral arrays
!        Modified : 96-02-20 L.Isaksen   Adapted for Message Passing
!        Modified : 96-10-11 F.Rabier    Do not use MIO if not on Cray
!        Modified : 98-01-10 M.Hamrud    Minimisation parallelized
!        Modified 97-05    by R. Randriamampianina 3DVAR ALADIN
!        Modified : 99-08-02 M.Fisher    Move M1QN3 stuff to SAVHESS
!        Modified : 00-08-09 Y.Tremolet  Cleaning
!        Modified : 2001-02-12 M. Fisher Optional argument CDFILE
!        Modified : 02-08-06 Y.Tremolet  Use control_vectors.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      01-Dec-2005 Generalized IO scheme
!        D.Salmond     18-Apr-2007 Use multiple processors for I/O
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : NCONF    ,NSTART   ,NPROC
USE YOMNMIA  , ONLY : NITNMI   ,LNMIRQ
USE YOMVAR   , ONLY : NUPTRA   ,LTRREF
USE YOMLUN   , ONLY : NULOUT
USE YOMMP    , ONLY : MYPROC
USE IOSTREAM_MIX , ONLY : SETUP_IOSTREAM, SETUP_IOREQUEST, IO_PUT, &
 & CLOSE_IOSTREAM, TYPE_IOSTREAM , TYPE_IOREQUEST,CLOSE_IOREQUEST
USE CONTROL_VECTORS_COMM_MOD
USE CONTROL_VECTORS
USE YOMGETMINI, ONLY : MIOPROC, MBUF, RZVAZX, NUM_PROCS_PER_IO_PROC

IMPLICIT NONE


TYPE(CONTROL_VECTOR),INTENT(IN)    :: YDVAZX 
CHARACTER(LEN=*)  ,OPTIONAL,INTENT(IN)    :: CDFILE 
LOGICAL,OPTIONAL,INTENT(IN)    :: LDWRITE
INTEGER(KIND=JPIM),OPTIONAL,INTENT(IN)    :: kvec_start
INTEGER(KIND=JPIM),OPTIONAL,INTENT(IN)    :: kvec
INTEGER(KIND=JPIM),OPTIONAL,INTENT(IN)    :: kvec_end

CHARACTER :: CLTIME*8
CHARACTER :: CLUPTRA*2
CHARACTER :: CLFN*128
CHARACTER :: CLFS*128
CHARACTER :: CLFE*128
REAL(KIND=JPRB), ALLOCATABLE :: ZBUF(:)
LOGICAL :: LLDISTWRITE, LLGATHR

INTEGER(KIND=JPIM) :: IDIMR, IOMASTER, ISTEP, IBUF(3), jvec, JROC
TYPE(TYPE_IOSTREAM) :: YL_IOSTREAM
TYPE(TYPE_IOREQUEST) :: YL_IOREQUEST
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!*       0.1   DEFINE LENGTH OF BUFFER AND FILE NAME.
!              ---------------------------------------

IF (LHOOK) CALL DR_HOOK('SAVMINI',0,ZHOOK_HANDLE)
IF (PRESENT(CDFILE)) THEN
  CLFN=CDFILE
ELSE
  IF(.NOT.LNMIRQ) THEN
    ISTEP=NSTART
  ELSE
    ISTEP=NSTART-NITNMI
  ENDIF
  IF(ISTEP >= 0) THEN
    WRITE(CLTIME,'(''+'',I7.7)') ISTEP
  ELSE
    WRITE(CLTIME,'(''-'',I7.7)') -ISTEP
  ENDIF
  WRITE(CLUPTRA,'(I2.2)') NUPTRA

  IF(LTRREF) THEN
    CLFN='tref'//CLTIME
  ELSEIF(NCONF == 131) THEN
    CLFN='traj'//CLUPTRA//CLTIME
  ELSE
    CLFN='traj'//CLTIME
  ENDIF
ENDIF

IF (PRESENT(LDWRITE)) THEN
  LLDISTWRITE=.TRUE.
  IF(.NOT.LDWRITE)THEN
    LLGATHR=.TRUE.
    jvec=kvec_start
    IF(kvec == kvec_start)THEN
      DO JROC=1,NPROC,NUM_PROCS_PER_IO_PROC
        MIOPROC(jvec)=JROC
        jvec=jvec+1
        IF(jvec > kvec_end)EXIT
      ENDDO
    ENDIF
  ELSE
    LLGATHR=.FALSE.
    DO jvec=kvec_start,kvec_end
      IF(MYPROC == MIOPROC(jvec)) THEN
         write(CLFN(7:),'(I3.3)') jvec
      ENDIF
    ENDDO
    CLFS=CLFN
    CLFE=CLFN
    write(CLFS(7:9),'(I3.3)') kvec_start
    write(CLFE(7:9),'(I3.3)') kvec_end
    WRITE(NULOUT,*) 'SAVMINI - I/O parallel - write to files :',CLFS(1:9),' to ',CLFE(1:9)
  ENDIF
ELSE
  LLDISTWRITE=.FALSE.
  LLGATHR=.FALSE.
  WRITE(NULOUT,*) 'SAVMINI - I/O not parallel - write to file :',CLFN
ENDIF


!     --------------------------------------------------


!*    10.  WRITE THE CONTROL VARIABLE
!     -------------------------------
IF(LLDISTWRITE.AND.LLGATHR)THEN

! write(0,*)'SAVMINI - MIOPROC - GATHER',MIOPROC(kvec),kvec

  IF(MYPROC == MIOPROC(kvec)) THEN
    MBUF(1) = YDVAZX%NSIZEG
    MBUF(2) = YDVAZX%NSMAX
    MBUF(3) = YDVAZX%NSERR
    IDIMR   = YDVAZX%NSIZEG
    DEALLOCATE(RZVAZX)
    ALLOCATE(RZVAZX(IDIMR))
  ENDIF

  CALL GATHER_CTLVEC(YDVAZX,MIOPROC(kvec),RZVAZX)

ELSEIF(LLDISTWRITE.AND..NOT.LLGATHR)THEN

! write(0,*)'SAVMINI - MIOPROC - WRITE',kvec_start,kvec_end,MIOPROC(kvec_start:kvec_end)

  CALL GSTATS(1724,0)
  CALL SETUP_IOSTREAM(YL_IOSTREAM,'CIO',TRIM(CLFN),CDMODE='w',KIOPROCS=MIOPROC(kvec_start:kvec_end))
  CALL SETUP_IOREQUEST(YL_IOREQUEST,'RAW')
  CALL GSTATS(1724,1)

  CALL GSTATS(1724,0)
  CALL IO_PUT(YL_IOSTREAM,YL_IOREQUEST,KR1=MBUF)
  CALL GSTATS(1724,1)

  CALL GSTATS(1724,0)
  CALL IO_PUT(YL_IOSTREAM,YL_IOREQUEST,PR1=RZVAZX)
  CALL GSTATS(1724,1)
  CALL GSTATS(1762,0)
  CALL CLOSE_IOREQUEST(YL_IOREQUEST)
  CALL CLOSE_IOSTREAM(YL_IOSTREAM)
  CALL GSTATS(1762,1)

ELSE

  IOMASTER = MIN(1,NPROC)
  CALL GSTATS(1724,0)
  CALL SETUP_IOSTREAM(YL_IOSTREAM,'CIO',TRIM(CLFN),CDMODE='w',KIOMASTER=IOMASTER)
  CALL SETUP_IOREQUEST(YL_IOREQUEST,'RAW')
  CALL GSTATS(1724,1)

  IF (MYPROC==IOMASTER) THEN
    IBUF(1) = YDVAZX%NSIZEG
    IBUF(2) = YDVAZX%NSMAX
    IBUF(3) = YDVAZX%NSERR
    IDIMR   = YDVAZX%NSIZEG
  ELSE
    IDIMR=1
  ENDIF
  CALL GSTATS(1724,0)
  CALL IO_PUT(YL_IOSTREAM,YL_IOREQUEST,KR1=IBUF)
  CALL GSTATS(1724,1)
  
  ALLOCATE(ZBUF(IDIMR))
  
  CALL GATHER_CTLVEC(YDVAZX,IOMASTER,ZBUF)

  CALL GSTATS(1724,0)
  CALL IO_PUT(YL_IOSTREAM,YL_IOREQUEST,PR1=ZBUF)
  CALL GSTATS(1724,1)
  CALL GSTATS(1762,0)
  CALL CLOSE_IOREQUEST(YL_IOREQUEST)
  CALL CLOSE_IOSTREAM(YL_IOSTREAM)
  CALL GSTATS(1762,1)
  DEALLOCATE(ZBUF)

ENDIF
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SAVMINI',1,ZHOOK_HANDLE)
END SUBROUTINE SAVMINI
