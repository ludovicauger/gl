SUBROUTINE INICOU(KASTP,KEXCH,KSTEP)

!**** *INICOU*  - Initialize coupled mode communication

!     Purpose.
!     --------
!     Exchange process id and timestep information
!     between AGCM, OGCM and COUPLER.

!**   Interface.
!     ----------
!       *CALL*  *INICOU(KASTP,KEXCH,KSTEP)*

!     Input:
!     -----
!       KASTP  : total number of timesteps in atmospheric model
!       KEXCH  : frequency of exchange for the fluxes (in time steps)
!       KSTEP  : time step

!     Output:
!     ------

!     Method:
!     ------
!     Depends on value of NOACOMM

!     Externals:
!     ---------
!     GETPID, PBOPEN, PBREAD, PBWRITE,
!     SVIPC_OPEN, SVIPC_READ, SVIPC_WRITE

!     Reference:
!     ---------
!     See Epicoa 0803 (1992)

!     Author:
!     -------
!     Laurent Terray  92-09-01
!     Modified 93-12-01 by L. Terray (compatibility with C90)
!     T. Stockdale  14-02-95  Unformatted i/o and pipe open statements
!     T. Stockdale  11-10-95  Proper unit numbers for pipes
!     T. Stockdale  16-04-96  Re-written for OASIS2, with C i/o
!     T. Stockdale  24-07-98  Add SVIPC option  (needs ifsaux routines)

!     -----------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMMSC   , ONLY : NINTLEN
USE YOMCOU   , ONLY : NCULF    ,NPIAT    ,NCULMR   ,NCULMW
USE YOMMCC   , ONLY : NOACOMM
USE YOMLUN   , ONLY : NULOUT   ,NCMAFL
USE YOMMP    , ONLY : MYPROC

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KASTP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEXCH 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTEP 
LOGICAL :: LLFILE, LLDONE

INTEGER(KIND=JPIM) :: IMESS(4)
INTEGER(KIND=JPIM) :: ICSTEP
!        SORRY DOCTOR, THE NEXT LINE IS A CRAY/FUJITSU FUNCTION
INTEGER(KIND=JPIM) :: GETPID

INTEGER(KIND=JPIM) :: IA, ICOUNT, IRET, IRET1, IRET2, ISST1, ISST2
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     -----------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('INICOU',0,ZHOOK_HANDLE)
IF(MYPROC == 1) THEN

!*    1. Open statements with correct read/write attributes
!        --------------------------------------------------

!  With either pipe method, the pipes must be created by the script 
!  before the coupled model is started, to guarantee their existence.

  IF(NOACOMM == 1) THEN

!  Use unit numbers reserved for atmosphere DA, for full Fortran 90 
!  compatibility.  Note that due to a FORTRAN i/o bug, this option
!  does not work on Fujitsu machines (yet).
    OPEN(UNIT=NCMAFL(1),FILE='Preadm01',ACTION='WRITE',FORM='FORMATTED')
    OPEN(UNIT=NCMAFL(2),FILE='Pwritm01',ACTION='READ',FORM='FORMATTED')

  ELSEIF((NOACOMM == 2).OR.(NOACOMM == 4)) THEN

    CALL PBOPEN(NCULMR,'Preadm01','w',IRET1)
    CALL PBOPEN(NCULMW,'Pwritm01','r',IRET2)
    IF((IRET1 < 0).OR.(IRET2 < 0)) THEN
      WRITE(NULOUT,*) 'Problems opening C pipes'
      CALL ABOR1('ABORT in INICOU')
    ENDIF

  ELSEIF(NOACOMM == 3) THEN

!  Wait for OASIS to signal creation of shared memory pool before we 
!  attempt to attach to it.
    LLFILE = .FALSE.
    ICOUNT = 0
    DO WHILE (.NOT.LLFILE )
      INQUIRE(FILE='DUMMY_SIPC',EXIST=LLFILE)
      CALL sleep(2)
      ICOUNT=ICOUNT+1
      IF(ICOUNT  ==  120) THEN
        WRITE(NULOUT,*) 'DUMMY_SIPC file not found'
        WRITE(NULOUT,*) 'Time out after waiting 240 seconds'
        CALL ABOR1('ABORT in INICOU')
      ENDIF
    ENDDO
    CALL SVIPC_OPEN(NCULMR,'ifs   R',0,IRET1)
    CALL SVIPC_OPEN(NCULMW,'ifs   W',0,IRET2)
    IF((IRET1 < 0).OR.(IRET2 < 0)) THEN
      WRITE(NULOUT,*) 'Problems attaching to memory pool'
      CALL ABOR1('ABORT in INICOU')
    ENDIF

  ELSE
    WRITE(NULOUT,*) 'Ocean-atmosphere communication method not known'
    WRITE(NULOUT,*) 'NOACOMM = ',NOACOMM
    CALL ABOR1('ABORT in INICOU')
  ENDIF

!*    2. Send timestep and pid info to coupler
!        -------------------------------------

  NPIAT = GETPID()
  IMESS(1) = KASTP
  IMESS(2) = KEXCH
  IMESS(3) = KSTEP
  IMESS(4) = NPIAT

  IF(NOACOMM == 1) THEN
    WRITE(NCMAFL(1),*) IMESS
    CALL FLUSH(NCMAFL(1))
  ELSEIF((NOACOMM == 2).OR.(NOACOMM == 4)) THEN
    CALL PBWRITE(NCULMR,IMESS,4*NINTLEN,IRET)
    CALL PBFLUSH(NCULMR)
  ELSEIF(NOACOMM == 3) THEN
    CALL SVIPC_WRITE(NCULMR,IMESS,4*NINTLEN,IRET)
  ENDIF
  IF(IRET < 0) THEN
    WRITE(NULOUT,*) 'Problems sending timestep to coupler'
    CALL ABOR1('ABORT in INICOU')
  ENDIF

!*    3. Read timestep and pid info from coupler
!        ---------------------------------------

  IF(NOACOMM == 1) THEN
    READ(NCMAFL(2),*) IMESS
  ELSEIF(NOACOMM == 2) THEN
    CALL PBREAD(NCULMW,IMESS,4*NINTLEN,IRET)
  ELSEIF(NOACOMM == 3) THEN
    CALL SVIPC_READ(NCULMW,IMESS,4*NINTLEN,IRET)
  ELSEIF(NOACOMM == 4) THEN
    LLDONE=.FALSE.
    IA=0
    DO WHILE (.NOT.LLDONE)
      CALL PBREAD(NCULMW,IMESS,4*NINTLEN,IRET)
      IF(IRET <= 0) THEN
        IA=IA+1
        WRITE(NULOUT,*) 'IRET is ',IRET
        WRITE(NULOUT,*) 'Sleep ',IA,' seconds'
        CALL FLUSH(NULOUT)
        CALL SLEEP(IA)
        IF(IA > 40) THEN
          WRITE(NULOUT,*) 'Timed out waiting for coupler'
          CALL ABOR1('ABORT in INICOU')
        ENDIF
      ELSE
        LLDONE=.TRUE.
      ENDIF
    ENDDO
  ENDIF
  IF(IRET < 0) THEN
    WRITE(NULOUT,*) 'Problems receiving info from coupler'
    CALL ABOR1('ABORT in INICOU')
  ENDIF

  WRITE(NULOUT,FMT='('' INICOU printout: '')')
  WRITE(NULOUT,FMT='('' Communication established with OASIS '')')
  WRITE(NULOUT,FMT='('' OASIS pid is : '',I6)')  IMESS(4)
  CALL FLUSH(NULOUT)

!*    4. OPEN PIPES FOR SIGNALLING FIELD TRANSFERS
!     --------------------------------------------

!  In the case NOACOMM=2, the order of the open statements is
!  important: it must match the order of the fields given in
!  the OASIS namelist input.

  IF(NOACOMM == 1) THEN
    OPEN(UNIT=NCMAFL(3),FILE='SSTATMOS',FORM='FORMATTED')
    OPEN(UNIT=NCMAFL(4),FILE='ICEATMOS',FORM='FORMATTED')
    OPEN(UNIT=NCMAFL(5),FILE='QNET_ATM',FORM='FORMATTED')
    OPEN(UNIT=NCMAFL(6),FILE='QSOL_ATM',FORM='FORMATTED')
    OPEN(UNIT=NCMAFL(7),FILE='TAUX_ATM',FORM='FORMATTED')
    OPEN(UNIT=NCMAFL(8),FILE='TAUY_ATM',FORM='FORMATTED')
    OPEN(UNIT=NCMAFL(9),FILE='PMEV_ATM',FORM='FORMATTED')
  ELSEIF((NOACOMM == 2).OR.(NOACOMM == 4)) THEN
    CALL PBOPEN(NCULF(1),'SSTATMOS','r',IRET)
    CALL PBOPEN(NCULF(2),'ICEATMOS','r',IRET)
    CALL PBOPEN(NCULF(3),'QNET_ATM','w',IRET)
    CALL PBOPEN(NCULF(4),'QSOL_ATM','w',IRET)
    CALL PBOPEN(NCULF(5),'TAUX_ATM','w',IRET)
    CALL PBOPEN(NCULF(6),'TAUY_ATM','w',IRET)
    CALL PBOPEN(NCULF(7),'PMEV_ATM','w',IRET)
  ELSEIF(NOACOMM == 3) THEN
    CALL SVIPC_OPEN(NCULF(1),'PSSTATMOS',0,IRET)
    CALL SVIPC_OPEN(NCULF(2),'PICEATMOS',0,IRET)
    CALL SVIPC_OPEN(NCULF(3),'PQNET_ATM',0,IRET)
    CALL SVIPC_OPEN(NCULF(4),'PQSOL_ATM',0,IRET)
    CALL SVIPC_OPEN(NCULF(5),'PTAUX_ATM',0,IRET)
    CALL SVIPC_OPEN(NCULF(6),'PTAUY_ATM',0,IRET)
    CALL SVIPC_OPEN(NCULF(7),'PPMEV_ATM',0,IRET)
  ENDIF
  IF(IRET < 0) THEN
    WRITE(NULOUT,*) 'Problems opening field communication'
    CALL ABOR1('ABORT in INICOU')
  ENDIF

!*    5. Wait for OASIS2 signal that SST is ready
!     -------------------------------------------

  IF(NOACOMM == 1) THEN
    READ(NCMAFL(3),*) ICSTEP
    READ(NCMAFL(4),*) ICSTEP
  ELSEIF(NOACOMM == 2) THEN
    CALL PBREAD(NCULF(1),ICSTEP,NINTLEN,IRET)
    CALL PBREAD(NCULF(2),ICSTEP,NINTLEN,IRET)
  ELSEIF(NOACOMM == 3) THEN
!  Read of SST will be semaphored automatically
  ELSEIF(NOACOMM == 4) THEN
    IA=0
    ISST1=0
    ISST2=0
    LLDONE=.FALSE.
    DO WHILE (.NOT.LLDONE)
      IF(ISST1 == 0) CALL PBREAD(NCULF(1),ICSTEP,NINTLEN,IRET)
      IF(IRET > 0) ISST1=1
      IF(ISST2 == 0) CALL PBREAD(NCULF(2),ICSTEP,NINTLEN,IRET)
      IF(IRET > 0) ISST2=1
      IF(ISST1*ISST2 == 0) THEN
        IA=IA+1
        WRITE(NULOUT,*) 'Sleep ',IA*2,' seconds'
        CALL FLUSH(NULOUT)
        CALL SLEEP(IA*2)
        IF(IA > 30) THEN
          WRITE(NULOUT,*) 'Timed out waiting for coupler'
          CALL ABOR1('ABORT in INICOU')
        ENDIF
      ELSE
        LLDONE=.TRUE.
      ENDIF
    ENDDO
  ENDIF

ENDIF

IF (LHOOK) CALL DR_HOOK('INICOU',1,ZHOOK_HANDLE)
END SUBROUTINE INICOU
