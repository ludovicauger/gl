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

!      Explicit arguments:
!      ------------------
!        None

!      Implicit arguments:
!      ------------------
!        COMMON
!              /CPIDAT/NPIAT     : AGCM process id
!                      NPICP     : COUPLER process id
!                      NPIOC     : OGCM process id

!     Method:
!     ------
!     Use named pipes(FIFO) to exchange process id between the
!     3 programs

!     Externals:
!     ---------
!     GETPID

!     Reference:
!     ---------
!     See Epicoa 0803 (1992)

!     Author:
!     -------
!     Laurent Terray  92-09-01
!     Modified 93-12-01 by L. Terray (compatibility with C90)
!     T. Stockdale  14-02-95  Unformatted i/o and pipe open statements
!     T. Stockdale  11-10-95  Proper unit numbers for pipes

!     -----------------------------------------------------------

      USE YOMCOU   , ONLY : NPIAT    ,NPICP
      USE YOMLUN   , ONLY : NCMAFL

      INTEGER IMESS(2),ISTEP(4)
!        SORRY DOCTOR, THE NEXT LINE INVOLVES CRAY FUNCTIONS
      INTEGER GETPID
!     -----------------------------------------------------------

!*    1. Initializations
!        ---------------

      IME=1

!*    1a open statements with correct read/write attributes
!        --------------------------------------------------

!     Use unit numbers reserved for atmosphere DA, for full
!     Fortran 90 compatibility.

      OPEN(UNIT=NCMAFL(1),FILE='wrtatcp',ACTION='WRITE',
     &     FORM='UNFORMATTED')
      OPEN(UNIT=NCMAFL(2),FILE='ridatcp',ACTION='READ',
     &     FORM='UNFORMATTED')

!*    2. Get and give AGCM pid to COUPLER
!        ----------------

      NPIAT = GETPID()
      IMESS(1) = IME
      IMESS(2) = NPIAT
      WRITE(NCMAFL(1))IMESS

!*    3. Read OGCM and COUPLER pid's
!        ---------------------------

      READ(NCMAFL(2)) IMESS
      WRITE(0,*)'PROCESS ',IME,' : PID=',NPIAT,', From ',IMESS(1),
     &  ' : its PID is: ',IMESS(2)
      IF(IMESS(1).EQ.2) NPICP = IMESS(2)

!*    4. Give timestep information to COUPLER
!        ------------------------------------

      ISTEP(1) = IME
      ISTEP(2) = KASTP
      ISTEP(3) = KEXCH
      ISTEP(4) = KSTEP
      WRITE(NCMAFL(1))ISTEP

!*    6. End of program
!        --------------

      RETURN
      END SUBROUTINE INICOU
