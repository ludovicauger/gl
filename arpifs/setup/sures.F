      SUBROUTINE SURES(KULOUT)

!**** *SURES*   - Routine to initialize restart control

!     Purpose.
!     --------
!           Initialize restart control common
!**   Interface.
!     ----------
!        *CALL* *SURES(KULOUT)

!        Explicit arguments :
!        --------------------
!        KULOUT : Logical unit for the output

!        Implicit arguments :
!        --------------------
!        COMMON YOMRES

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        David Dent     *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-06-01
!        Modified by R. El Khatib : 93-04-09 : time stamp controlled by LSDHM
!        Modified by R. El Khatib : 93-04-02 Set-up defaults controlled by LECMWF
!        Modified by D.Dent       : 96-07-29 Initialise signal handler
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULNAM
      USE YOMCT0   , ONLY : LSMSSIG
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMMP    , ONLY : MYPROC
      USE YOMDYN   , ONLY : TSTEP
      USE YOMRES   , ONLY : JPNWST   ,JPNRF    ,NRESTS   ,NUMRFS   ,
     &            N1RFS    ,N2RFS    ,NFRRES   ,NFLSTOP  ,NFLREST  ,
     &            LSDHM

      IMPLICIT LOGICAL(L)
#include "namres.h"
!      ----------------------------------------------------------------

!*       1.    SET DEFAULT VALUES.
!              -------------------


!        1.1 Set implicit default values

!     ZUNIT  : NUMBER OF SECONDS IN TIME UNIT
      ZUNIT=3600.

      NFRRES=-48
      NUMRFS =1
      N1RFS  =1
      N2RFS  =1
      DO J=0,JPNWST
        NRESTS(J)=0
      ENDDO
      LSDHM=.TRUE.


!        1.2 Modify default values according to LECMWF


      IF (LECMWF) THEN
      ELSE
        LSDHM=.FALSE.
        NFRRES=1
        NRESTS(0)=-11
        NRESTS(1)=-6
        NRESTS(2)=-12
        NRESTS(3)=-18
        NRESTS(4)=-24
        NRESTS(5)=-30
        NRESTS(6)=-36
        NRESTS(7)=-42
        NRESTS(8)=-48
        NRESTS(9)=-54
        NRESTS(10)=-60
        NRESTS(11)=-66
      ENDIF
!      ----------------------------------------------------------------

!*       2.    Modifies default values.
!              ------------------------

      CALL POSNAM(NULNAM,'NAMRES')
      READ(NULNAM,NAMRES)

      IF(NUMRFS.GT.JPNRF) NUMRFS=JPNRF
!  allow for restart frequency to be in hours
      IF(NFRRES.LT.0.AND.TSTEP.GT.0.) THEN
        NFRRES= (REAL(-NFRRES)*ZUNIT+0.5)/TSTEP
      ENDIF

!      -----------------------------------------------------------

!*       3.    Print final values.
!              -------------------

      WRITE(UNIT=KULOUT,FMT='('' NRESTS = '',40(1X,I1,1X))')NRESTS
      WRITE(UNIT=KULOUT,FMT='('' NFRRES = '',1X,I6)')NFRRES
      WRITE(UNIT=KULOUT,FMT='('' LSDHM = '',L2 )') LSDHM

!      -----------------------------------------------------------

!*       4.    Call signal handler 
!              -------------------

      NFLSTOP=0
      NFLREST=0
      IF(LSMSSIG) CALL IFSSIG(NFLSTOP,NFLREST,MYPROC)

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SURES

