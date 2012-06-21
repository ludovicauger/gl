SUBROUTINE SAVMINI (PVAZX)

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
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGSA    ,NFLEVL   ,NFPASS   ,NPROMA   ,&
            &NFLSUR   ,NSPEC2   ,NS3D     ,NS2D
USE YOMCT0   , ONLY : NCONF    ,NSTART   ,NSTOP    ,NPROC    ,LCRAYPVP
USE YOMCT1   , ONLY : NTRAJE
USE YOMDPHY  , ONLY : NGPP     ,NVPD
USE YOMSP    , ONLY : SPA3     ,SPA2
USE YOMNMIA  , ONLY : NITNMI   ,LNMIRQ
USE YOMVAR   , ONLY : NUPTRA   ,LTRREF
USE YOMLUN   , ONLY : NULOUT   ,NULUSR3
USE YOMIOMI  , ONLY : CFVATRA  ,NMUPD
USE YOMVWRK  , ONLY : CFVWRK   ,NPCKFTR  ,NEXPBTR
USE YOMSC2   , ONLY : NSLBR
USE YOMVRTL  , ONLY : L131TL
USE YOMMP    , ONLY : MYPROC
USE YOMMSC   , ONLY : NREALEN,NINTLEN
USE YOMJG    , ONLY : LSUBFG
USE YOM_DISTRIBUTED_VECTORS


IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: MIOGETFB



!     DUMMY INTEGER SCALARS


TYPE (DISTRIBUTED_VECTOR), INTENT(INOUT) :: PVAZX
CHARACTER CLTIME*8
CHARACTER CLUPTRA*2
CHARACTER CLFN*128
REAL_B,ALLOCATABLE ::  ZBUF2(:)
REAL_B,ALLOCATABLE ::  ZBUF3(:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: I1, IB, IBLEN, IBUFLEN, ICNTV,&
             &IDIMR, IEXPB, IIOTRAJ, ILEN, IMAXRECS, &
             &INUMB, IOMASTER, IPACK, IREC, IRET, ISTA, &
             &ISTEP, IUSERS, IWRDS, IZBUFF, JLEV, &
             &JNM, JVAR, IDPROB

!     LOCAL LOGICAL SCALARS


INTERFACE
#include "emptb.h"
#include "fillb.h"
END INTERFACE

!     ------------------------------------------------------------------

!*       0.1   DEFINE LENGTH OF BUFFER AND FILE NAME.
!              ---------------------------------------

IDPROB=PVAZX%global_length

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

I1=INDEX(CFVWRK,' ')-1
IF(LTRREF) THEN
  CLFN=CFVWRK(1:I1)//'/tref'//CLTIME
ELSEIF(NCONF == 131) THEN
  CLFN=CFVWRK(1:I1)//'/traj'//CLUPTRA//CLTIME
ELSE
  CLFN=CFVWRK(1:I1)//'/traj'//CLTIME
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
  CALL GATHER_VECTOR(PVAZX,PVEC=ZBUF2)
  IDIMR=IDPROB*NREALEN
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
  CALL GATHER_VECTOR(PVAZX)
ENDIF


!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SAVMINI
