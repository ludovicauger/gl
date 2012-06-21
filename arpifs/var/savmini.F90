SUBROUTINE SAVMINI(YDVAZX,CDFILE)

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
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : NCONF    ,NSTART   ,NPROC
USE YOMNMIA  , ONLY : NITNMI   ,LNMIRQ
USE YOMVAR   , ONLY : NUPTRA   ,LTRREF
USE YOMLUN   , ONLY : NULOUT, NULERR
USE YOMMP    , ONLY : MYPROC
USE YOMMSC   , ONLY : NREALEN, NINTLEN
USE CONTROL_VECTORS_COMM
USE CONTROL_VECTORS
USE YOMGSTATS, ONLY : LSYNCSTATS

IMPLICIT NONE


TYPE(CONTROL_VECTOR),INTENT(IN)    :: YDVAZX 
CHARACTER(LEN=*)  ,OPTIONAL,INTENT(IN)    :: CDFILE 
! === END OF INTERFACE BLOCK ===

CHARACTER :: CLTIME*8
CHARACTER :: CLUPTRA*2
CHARACTER :: CLFN*128
REAL(KIND=JPRB), ALLOCATABLE :: ZBUF(:)

INTEGER(KIND=JPIM) :: ICNTV, IDIMR, IOMASTER, IRET, ISTEP, IBUF(3), IDIMI
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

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

WRITE(NULOUT,'(''    CLFN IN SAVMINI : '',A)')   CLFN

!     --------------------------------------------------

IOMASTER=MIN(1,NPROC)

!*    10.  WRITE THE CONTROL VARIABLE
!     -------------------------------
IF (MYPROC==IOMASTER) THEN
  IRET=0
  IF (.NOT.LSYNCSTATS) CALL GSTATS(1724,0)
  CALL PBOPEN(ICNTV,CLFN,'W',IRET)
  IF (.NOT.LSYNCSTATS) CALL GSTATS(1724,1)
  IF(IRET /= 0) THEN
    WRITE(NULERR,'('' >> Sub SAVMINI:PBOPEN FAILED on '',A)') CLFN
    WRITE(NULERR,'(''              IRET='',I10)') IRET
    CALL ABOR1('SAVMINI: PBOPEN FAILED')
  ENDIF

  IBUF(1)=YDVAZX%nsizeg
  IBUF(2)=YDVAZX%nsmax
  IBUF(3)=YDVAZX%nserr
  IDIMI=3*NINTLEN
  IF (.NOT.LSYNCSTATS) CALL GSTATS(1725,0)
  CALL PBWRITE(ICNTV,IBUF,IDIMI,IRET)
  IF (.NOT.LSYNCSTATS) CALL GSTATS(1725,1)
  IF(IRET < 0) THEN
    WRITE(NULERR,'('' >> Sub SAVMINI:PBWRITE FAILED on '',A20)') CLFN
    WRITE(NULERR,'(''              IRET='',I10)') IRET
    CALL ABOR1('SAVMINI: PBWRITE 1 FAILED')
  ENDIF
  idimr=YDVAZX%nsizeg
ELSE
  idimr=1
ENDIF

ALLOCATE(ZBUF(idimr))

CALL GATHER_CTLVEC(YDVAZX,IOMASTER,ZBUF)

IF (MYPROC==IOMASTER) THEN
  IDIMR=YDVAZX%nsizeg*NREALEN
  IF (.NOT.LSYNCSTATS) CALL GSTATS(1725,0)
  CALL PBWRITE(ICNTV,ZBUF,IDIMR,IRET)
  IF (.NOT.LSYNCSTATS) CALL GSTATS(1725,1)
  IF(IRET < 0) THEN
    WRITE(NULERR,'('' >> Sub SAVMINI:PBWRITE FAILED on '',A20)') CLFN
    WRITE(NULERR,'(''              IRET='',I10)') IRET
    CALL ABOR1('SAVMINI: PBWRITE 2 FAILED')
  ENDIF

  IRET=0
  IF (.NOT.LSYNCSTATS) CALL GSTATS(1762,0)
  CALL PBCLOSE(ICNTV,IRET)
  IF (.NOT.LSYNCSTATS) CALL GSTATS(1762,1)
  IF(IRET /= 0) THEN
    WRITE(NULERR,'('' >> Sub SAVMINI:PBCLOSE FAILED on '',A20)') CLFN
    WRITE(NULERR,'(''              IRET='',I10)') IRET
    CALL ABOR1('SAVMINI: PBCLOSE FAILED')
  ENDIF
ENDIF
DEALLOCATE(ZBUF)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SAVMINI',1,ZHOOK_HANDLE)
END SUBROUTINE SAVMINI
