SUBROUTINE SAVMINI (PVAZX, CDFILE)

!***  *SAVMINI* save minimisation algorithm information.

!**   Purpose.
!     --------
!     this routine saves the control variable
!     for a subsequent minimisation.

!**   Interface.
!     *CALL* *SAVMINI (VAZX)* from CVA1

!        Explicit arguments :
!        --------------------
!        PVAZX  : control variable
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
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : NCONF    ,NSTART   ,NPROC
USE YOMNMIA  , ONLY : NITNMI   ,LNMIRQ
USE YOMVAR   , ONLY : NUPTRA   ,LTRREF
USE YOMLUN   , ONLY : NULOUT
USE YOMMP    , ONLY : MYPROC
USE YOMMSC   , ONLY : NREALEN
USE YOM_DISTRIBUTED_VECTORS

IMPLICIT NONE

!     DUMMY INTEGER SCALARS

TYPE (DISTRIBUTED_VECTOR), INTENT(INOUT) :: PVAZX
CHARACTER(LEN=*), OPTIONAL, INTENT(IN) :: CDFILE

! === END OF INTERFACE BLOCK ===

CHARACTER CLTIME*8
CHARACTER CLUPTRA*2
CHARACTER CLFN*128
REAL_B,ALLOCATABLE ::  ZBUF2(:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: I1, ICNTV, IDIMR, IOMASTER, IRET, ISTEP

!     ------------------------------------------------------------------

!*       0.1   DEFINE LENGTH OF BUFFER AND FILE NAME.
!              ---------------------------------------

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
IF(MYPROC == IOMASTER) THEN
  IRET=0
  CALL PBOPEN(ICNTV,CLFN,'W',IRET)
  IF(IRET /= 0) THEN
    WRITE(NULOUT,'('' >> Sub SAVMINI:PBOPEN FAILED on '',A)') CLFN
    WRITE(NULOUT,'(''              IRET='',I10)') IRET
    CALL ABOR1('SAVMINI: PBOPEN FAILED')
  ENDIF

  ALLOCATE (ZBUF2(PVAZX%global_length))
  CALL GATHER_VECTOR(PVAZX,IOMASTER,PVEC=ZBUF2)
  IDIMR=PVAZX%global_length*NREALEN
  CALL PBWRITE(ICNTV,ZBUF2,IDIMR,IRET)
  IF(IRET < 0) THEN
    WRITE(NULOUT,'('' >> Sub SAVMINI:PBWRITE FAILED on '',A20)') CLFN
    WRITE(NULOUT,'(''              IRET='',I10)') IRET
    CALL ABOR1('SAVMINI: PBWRITE FAILED')
  ENDIF

  IRET=0
  CALL PBCLOSE(ICNTV,IRET)
  IF(IRET /= 0) THEN
    WRITE(NULOUT,'('' >> Sub SAVMINI:PBCLOSE FAILED on '',A20)') CLFN
    WRITE(NULOUT,'(''              IRET='',I10)') IRET
    CALL ABOR1('SAVMINI: PBCLOSE FAILED')
  ENDIF
  DEALLOCATE(ZBUF2)
  
ELSE
  CALL GATHER_VECTOR(PVAZX,IOMASTER)
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SAVMINI
