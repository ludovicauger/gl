SUBROUTINE GETMINI (YDVAZX, CDFILE)

!***  *GETMINI* get starting point of minimisation.

!**   Purpose.
!     --------
!     this routine reads in the control variable.

!**   Interface.
!     *CALL* *GETMINI* from CVA1

!        Explicit arguments :
!        --------------------
!        YDVAZX  : control variable
!        CDFILE : file name (optional)
!        KDIM   : dimension of vector to be read (optional)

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
!        Jean-Noel Thepaut *ECMWF*

!     Modifications.
!     --------------
!        Original : 93-03-04
!        Modified 95-06-06 by L.Isaksen : Reordering of spectral arrays
!        Modified 96-10-11 by F.Rabier  : do not use MIO if not on Cray
!        Modified 96-10-15 by F.Rabier  : move read tbmin to suhess
!        Modified 98-01-10 by M.Hamrud  : Minimisation parallelized
!        Modified 00-08-09 by Y.Tremolet: Cleaning
!        Modified 01-02-07 by M.Fisher  : Combine GETMINC and GETMINI
!        Modified 01-02-12 by M.Fisher  : Arguments YDVAZX, CDFILE and KDIM
!        Modified 02-08-06 by Y.Tremolet: Use control_vectors, KDIM from file.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Fisher 17-Mar-2004 Wavelet Jb
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0 , ONLY: NCONF    ,NSTART   ,NPROC
USE YOMNMIA, ONLY: NITNMI   ,LNMIRQ
USE YOMVAR , ONLY: NUPTRA   ,LTRREF
USE YOMLUN , ONLY: NULOUT   ,NULERR
USE YOMMP  , ONLY: MYPROC
USE YOMMSC , ONLY: NREALEN, NINTLEN
USE YOMTAG , ONLY: MTAGGETV
USE YOMWAVELET, ONLY: LJBWAVELET, N_WAVELET_CUTOFFS
USE CONTROL_VECTORS, ONLY : CONTROL_VECTOR, ALLOCATE_CTLVEC, DEALLOCATE_CTLVEC, &
                          & ASSIGNMENT(=)
USE CONTROL_VECTORS_COMM, ONLY : SCATTER_CTLVEC
USE MPL_MODULE, ONLY : MPL_BROADCAST

IMPLICIT NONE

TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YDVAZX 
CHARACTER(LEN=*)  ,OPTIONAL,INTENT(IN)    :: CDFILE 
! === END OF INTERFACE BLOCK ===

TYPE(control_vector) :: YL_ZVAZXD

CHARACTER :: CLTIME*8
CHARACTER :: CLUPTRA*2
CHARACTER :: CLFN*128
REAL(KIND=JPRB),ALLOCATABLE ::  ZVAZX(:)

INTEGER(KIND=JPIM) :: ICNTV, IDIMR, IERR, IOMASTER, IRET, ISTEP
INTEGER(KIND=JPIM) :: IBUF(3), itlmax, itlerr, idimi, ivadim, inscales
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

!*       1   DEFINE FILE NAME.
!           --------------------

IF (LHOOK) CALL DR_HOOK('GETMINI',0,ZHOOK_HANDLE)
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
  WRITE(CLUPTRA,'(I2.2)') NUPTRA-1
  
  IF(LTRREF) THEN
    CLFN='tref'//CLTIME
  ELSEIF(NCONF == 131)THEN
    CLFN='traj'//CLUPTRA//CLTIME
  ELSE
    CLFN='traj'//CLTIME
  ENDIF
ENDIF
  
WRITE(NULOUT,*)'GETMINI: Read control variable from file ',CLFN

!     ------------------------------------------------------------------

!     ------------------------------------------------------------------

!*    3.  OPEN FILES AND READ IN CONTROL VARIABLE
!     -------------------------------------------

!*       3.1   OPEN FILE
!              ---------
IOMASTER=MIN(1,NPROC)
IF(MYPROC == IOMASTER) THEN
  CALL GSTATS(1740,0)
  IRET=0
  CALL PBOPEN(ICNTV,CLFN,'R',IRET)
  IF(IRET /= 0) THEN
    WRITE(NULERR,'('' >> Sub GETMINI: PBOPEN FAILED on '',A)') CLFN
    WRITE(NULERR,'(''              IRET='',I10)') IRET
    CALL ABOR1('GETMINI: PBOPEN FAILED')
  ENDIF

  IDIMI=3*NINTLEN
  CALL PBREAD2(ICNTV,IBUF,IDIMI,IERR)
  IF(IERR < 0) THEN
    WRITE(NULERR,'('' >> Sub GETMINI: PBREAD2 FAILED on '',A20)') CLFN
    WRITE(NULERR,'(''              IERR='',I10)') IERR
    CALL ABOR1('GETMINI: PBREAD2 1 FAILED')
  ENDIF
  CALL GSTATS(1740,1)
ENDIF

CALL GSTATS(626,0)
CALL MPL_BROADCAST(IBUF,mtaggetv,KROOT=IOMASTER,CDSTRING='GETMINI')
CALL GSTATS(626,1)
ivadim=IBUF(1)
itlmax=IBUF(2)
itlerr=IBUF(3)

!*       3.2   READ  CONTROL VARIABLE.
!              ----------------------
IF(MYPROC == IOMASTER) THEN
  ALLOCATE(ZVAZX(ivadim))
  IDIMR=ivadim*NREALEN
  CALL GSTATS(1740,0)
  CALL PBREAD2(ICNTV,ZVAZX,IDIMR,IERR)
  CALL GSTATS(1740,1)
  IF(IERR < 0) THEN
    WRITE(NULERR,'('' >> Sub GETMINI: PBREAD2 FAILED on '',A20)') CLFN
    WRITE(NULERR,'(''              IERR='',I10)') IERR
    CALL ABOR1('GETMINI: PBREAD2 FAILED')
  ELSEIF(IERR /= IDIMR) THEN
    WRITE(NULERR,'('' >> Sub GETMINI:PBREAD2 inconsistent on '',A20)') CLFN
    WRITE(NULERR,'('' nb of bytes read in='',I10)') IERR
    WRITE(NULERR,'('' nb of bytes asked for='',I10)') IDIMR
    CALL ABOR1('GETMINI: PBREAD2 2 FAILED')
  ENDIF
ELSE
  ALLOCATE(ZVAZX(1))
ENDIF

!*      MESSAGE-PASS THE CONTROL VARIABLE

IF (ivadim == YDVAZX%nsizeg) THEN
  CALL SCATTER_CTLVEC(YDVAZX,IOMASTER,ZVAZX)
ELSE
  IF (LJBWAVELET) THEN
    inscales=COUNT(N_WAVELET_CUTOFFS<=itlmax)-1
    WRITE (NULOUT,*) 'INPUT CONTROL VECTOR HAS ',inscales,' WAVELET SCALES'
    CALL ALLOCATE_CTLVEC(YL_ZVAZXD,KNSCALES=inscales+1,KSERR=itlerr)
  ELSE
    CALL ALLOCATE_CTLVEC(YL_ZVAZXD,KSMAX=itlmax,KSERR=itlerr)
  ENDIF
  CALL SCATTER_CTLVEC(YL_ZVAZXD,IOMASTER,ZVAZX)
  CALL GSTATS(1839,0)
  YDVAZX = YL_ZVAZXD ! Change of resolution
  CALL DEALLOCATE_CTLVEC(YL_ZVAZXD)
  CALL GSTATS(1839,1)
ENDIF

DEALLOCATE(ZVAZX)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GETMINI',1,ZHOOK_HANDLE)
END SUBROUTINE GETMINI
