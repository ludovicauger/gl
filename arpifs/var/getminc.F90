SUBROUTINE GETMINC

!***  *GETMINC* get starting point of minimisation (for Multi-incremental).

!**   Purpose.
!     --------
!     this routine reads in the control variable.

!**   Interface.
!     *CALL* *GETMINC* from CVA1

!        Explicit arguments :
!        --------------------
!        none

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
!       CAIMINC
!       CAINIMINC
!       PSMINC

!     Reference.
!     ----------
!        ECMWF research department documentation of the IFS

!     Author.
!     -------
!       M. TORKI (based on GETMINI)

!     Modifications.
!     --------------
!       Original : 99-05-20

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : NCONF    ,NSTART    ,NPROC
USE YOMIOMI  , ONLY : NMUPD
USE YOMNMIA  , ONLY : NITNMI   ,LNMIRQ
USE YOMVAR   , ONLY : NUPTRA   ,LTRREF    ,LN1CG1
USE YOMCVA   , ONLY : NVADIM   ,VAZX      ,NVA3D    ,NVA2D
USE YOMLUN   , ONLY : NULOUT   ,NULERR
USE YOMVWRK  , ONLY : CFVWRK
USE YOMMP    , ONLY : MYPROC
USE YOMMSC   , ONLY : NREALEN
USE YOMDIM   , ONLY : NFLEVG   ,NS3D     ,NS2D     ,NSPEC2G
USE YOMRINC  , ONLY : NTLMAX   ,NTLEFRE  ,NTLPEC2G
USE YOM_DISTRIBUTED_VECTORS


IMPLICIT NONE


TYPE (DISTRIBUTED_VECTOR) :: ZVAZX2
REAL_B :: ZZSPA3(NFLEVG,NTLPEC2G,NS3D)
REAL_B :: ZZSPA2(NTLPEC2G,NS2D)
REAL_B :: ZSPA3(NFLEVG,NSPEC2G,NS3D)
REAL_B :: ZSPA2(NSPEC2G,NS2D)
CHARACTER CLTIME*8
CHARACTER CLUPTRA*2
CHARACTER CLFN*128
REAL_B,ALLOCATABLE ::  ZBUF(:),ZVAZX(:)
INTEGER_M ::  IVADIM2

!     LOCAL INTEGER SCALARS
INTEGER_M :: I1, ICNTV, IDIMR, IERR, IOMASTER, IRET, ISTEP, IVATR
INTEGER_M :: IVAFIE, JFIE

INTERFACE
#include "emptb.h"
END INTERFACE

!     ------------------------------------------------------------------

!*    1.  DEFINE FILE NAME.
!     ---------------------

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

I1=INDEX(CFVWRK,' ')-1
IF(LTRREF) THEN
  CLFN=CFVWRK(1:I1)//'/tref'//CLTIME
ELSEIF(NCONF == 131)THEN
  CLFN=CFVWRK(1:I1)//'/traj'//CLUPTRA//CLTIME
ELSE
  CLFN=CFVWRK(1:I1)//'/traj'//CLTIME
ENDIF

WRITE(NULOUT,*)'GETMINC: Read controlvariable from file ',CLFN

!     ------------------------------------------------------------------

!*    2.  OPEN FILES AND READ IN CONTROL VARIABLE WITHOUT MIO
!     -------------------------------------------------------

!*       2.1   COMPUTE IVADIM2
!              ---------------
IVAFIE=0
DO JFIE=1,NS3D
  IVAFIE = IVAFIE + NVA3D(JFIE)*NFLEVG
ENDDO
DO JFIE=1,NS2D
  IVAFIE = IVAFIE + NVA2D(JFIE)
ENDDO
IVADIM2 = IVAFIE*(NTLMAX+1)*(NTLMAX+1)

IOMASTER=MIN(1,NPROC)
IF(MYPROC == IOMASTER) THEN
  ALLOCATE(ZVAZX(IVADIM2))
  IRET=0
  CALL PBOPEN(ICNTV,CLFN,'R',IRET)
  IF(IRET /= 0) THEN
    WRITE(NULERR,'('' >> Sub GETMINC:PBOPEN FAILED on '',A)') CLFN
    WRITE(NULERR,'(''              IRET='',I10)') IRET
    CALL ABOR1('GETMINC: PBOPEN FAILED')
  ENDIF


!*       2.2   READ CONTROL VARIABLE.
!              ---------------------
  IDIMR=IVADIM2*NREALEN
  CALL PBREAD2(ICNTV,ZVAZX,IDIMR,IERR)
  IF(IERR < 0) THEN
    WRITE(NULERR,'('' >> Sub GETMINC:PBREAD2 FAILED on '',A20)') CLFN
    WRITE(NULERR,'(''              IERR='',I10)') IERR
    CALL ABOR1('GETMINC: PBREAD2 FAILED')
  ELSEIF(IERR /= IDIMR) THEN
    WRITE(NULERR,'('' >> Sub GETMINC:PBREAD2 inconsistent on '',A20)') CLFN
    WRITE(NULERR,'('' nb of bytes read in='',I10)') IERR
    WRITE(NULERR,'('' nb of bytes asked for='',I10)') IDIMR
    CALL ABOR1('GETMINC: PBREAD2 FAILED')
  ENDIF
ENDIF

!*       2.3   MESSAGE PASSING FOR CONTROL VARIABLE
!              ------------------------------------
CALL ALLOCATE_VECTOR (ZVAZX2,IVADIM2)
IF (MYPROC == IOMASTER) THEN
  CALL SCATTER_VECTOR(ZVAZX2,PVEC=ZVAZX)
  DEALLOCATE(ZVAZX)
ELSE
  CALL SCATTER_VECTOR(ZVAZX2)
ENDIF

!     ------------------------------------------------------------------

!*    3.  APPLY PSEUDO-INVERSE OF TRUNCATION TO CONTROL VARIABLE
!     ----------------------------------------------------------

CALL CAIMINC  (IVADIM2,ZVAZX2,ZZSPA3,ZZSPA2)
CALL PSMINC (ZZSPA3,ZZSPA2,ZSPA3,ZSPA2)
CALL CAINIMINC(ZSPA3,ZSPA2,VAZX)
CALL DEALLOCATE_VECTOR(ZVAZX2)

RETURN
END SUBROUTINE GETMINC




