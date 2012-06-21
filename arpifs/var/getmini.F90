SUBROUTINE GETMINI (PVAZX, CDFILE, KDIM)

!***  *GETMINI* get starting point of minimisation.

!**   Purpose.
!     --------
!     this routine reads in the control variable.

!**   Interface.
!     *CALL* *GETMINI* from CVA1

!        Explicit arguments :
!        --------------------
!        PVAZX  : control variable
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
!        Modified 01-02-12 by M.Fisher  : Arguments PVAZX, CDFILE and KDIM
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : NCONF    ,NSTART   ,NPROC
USE YOMNMIA  , ONLY : NITNMI   ,LNMIRQ
USE YOMVAR   , ONLY : NUPTRA   ,LTRREF   ,LMULTINC
USE YOMCVA   , ONLY : NVADIM
USE YOMLUN   , ONLY : NULOUT   ,NULERR
USE YOMMP    , ONLY : MYPROC
USE YOMMSC   , ONLY : NREALEN
USE YOMDIM   , ONLY : NFLEVG   ,NS3D     ,NS2D
USE YOMRINC  , ONLY : NTLPEC2G ,NTLVADIM
USE YOM_DISTRIBUTED_VECTORS

IMPLICIT NONE

TYPE (DISTRIBUTED_VECTOR), INTENT(INOUT) :: PVAZX
CHARACTER(LEN=*), OPTIONAL, INTENT(IN) :: CDFILE
INTEGER_M, OPTIONAL, INTENT(IN) :: KDIM

! === END OF INTERFACE BLOCK ===

TYPE (DISTRIBUTED_VECTOR) :: ZVAZXD
REAL_B :: ZZSPA3(NFLEVG,NTLPEC2G,NS3D)
REAL_B :: ZZSPA2(NTLPEC2G,NS2D)

CHARACTER CLTIME*8
CHARACTER CLUPTRA*2
CHARACTER CLFN*128
REAL_B,ALLOCATABLE ::  ZVAZX(:)
INTEGER_M ::  IVADIM2

!     LOCAL INTEGER SCALARS
INTEGER_M :: I1, ICNTV, IDIMR, IERR, IOMASTER, IRET, ISTEP, JSCALE

INTERFACE
#include "emptb.h"
END INTERFACE

!     ------------------------------------------------------------------

!*       1   DEFINE FILE NAME.
!           --------------------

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

!*       2.1   COMPUTE IVADIM2
!              ---------------

IF (PRESENT(KDIM)) THEN
  IVADIM2 = KDIM
ELSE IF (LMULTINC) THEN
  IVADIM2 = NTLVADIM
ELSE
  IVADIM2 = NVADIM
ENDIF


!*       3.1   OPEN FILE
!              ---------
IOMASTER=MIN(1,NPROC)
IF(MYPROC == IOMASTER) THEN
  ALLOCATE(ZVAZX(IVADIM2))
  IRET=0
  CALL PBOPEN(ICNTV,CLFN,'R',IRET)
  IF(IRET /= 0) THEN
    WRITE(NULERR,'('' >> Sub GETMINI: PBOPEN FAILED on '',A)') CLFN
    WRITE(NULERR,'(''              IRET='',I10)') IRET
    CALL ABOR1('GETMINI: PBOPEN FAILED')
  ENDIF


!*       3.2   READ  CONTROL VARIABLE.
!              ----------------------
  IDIMR=IVADIM2*NREALEN
  CALL PBREAD2(ICNTV,ZVAZX,IDIMR,IERR)
  IF(IERR < 0) THEN
    WRITE(NULERR,'('' >> Sub GETMINI: PBREAD2 FAILED on '',A20)') CLFN
    WRITE(NULERR,'(''              IERR='',I10)') IERR
    CALL ABOR1('GETMINI: PBREAD2 FAILED')
  ELSEIF(IERR /= IDIMR) THEN
    WRITE(NULERR,'('' >> Sub GETMINI:PBREAD2 inconsistent on '',A20)') CLFN
    WRITE(NULERR,'('' nb of bytes read in='',I10)') IERR
    WRITE(NULERR,'('' nb of bytes asked for='',I10)') IDIMR
    CALL ABOR1('GETMINI: PBREAD2 FAILED')
  ENDIF
ENDIF

!*      MESSAGE-PASS THE CONTROL VARIABLE

IF (IVADIM2 == NVADIM) THEN

  IF (MYPROC == IOMASTER) THEN
    CALL SCATTER_VECTOR(PVAZX,IOMASTER,PVEC=ZVAZX)
    DEALLOCATE(ZVAZX)
  ELSE
    CALL SCATTER_VECTOR(PVAZX,IOMASTER)
  ENDIF

ELSE

  CALL ALLOCATE_VECTOR (ZVAZXD,IVADIM2)
  IF (MYPROC == IOMASTER) THEN
    CALL SCATTER_VECTOR(ZVAZXD,IOMASTER,PVEC=ZVAZX)
    DEALLOCATE(ZVAZX)
  ELSE
    CALL SCATTER_VECTOR(ZVAZXD,IOMASTER)
  ENDIF


!*      APPLY PSEUDO-INVERSE OF TRUNCATION TO CONTROL VARIABLE

  CALL CHANGE_CV_RESOLUTION (ZVAZXD,PVAZX)

  CALL DEALLOCATE_VECTOR(ZVAZXD)

ENDIF


!     ------------------------------------------------------------------

RETURN
END SUBROUTINE GETMINI
