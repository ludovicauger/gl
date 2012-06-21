      SUBROUTINE STEPOTL(CDCONF)


      USE YOMLUN   , ONLY : NULOUT
      USE YOMTIM   , ONLY : RSTART   ,RVSTART  ,RTIMEF
      USE YOMCT0   , ONLY : NCONF    ,NSTART   ,NSTOP    ,LCRAYPVP ,
     &            LOPDIS   ,LOBS     ,LMESSP   ,LELAM    ,LNHDYN
      USE YOMCT3   , ONLY : NSTEP
      USE YOMECTAB , ONLY : NTSLOTNO
      USE YOMCUN   , ONLY : CMAFILES
      USE YOMVRTL  , ONLY : LOBSTL
      USE YOMDYN   , ONLY : NSITER

#ifdef DOC

!**** *STEPOTL*  - Controls tangent linear integration at lowest level

!     Purpose.
!     --------
!     Controls the tangent linear integration.

!**   Interface.
!     ----------
!        *CALL* *STEPOTL(CDCONF)

!        Explicit arguments :
!        --------------------
!     CHARACTER*9 CDCONF
!   1 : configuration of IOPACK      write the trajectory
!   2 : configuration of LTINV      inverse Legendre transform
!   3 : configuration of FTINV      inverse Fourier transform
!   4 : configuration of CPCTL      lin. tan. grid point computations
!   5 : configuration of POSTL      post processing
!   6 : configuration of OBSVTL      comparison to observations
!   7 : configuration of FTDIR      direct Fourier transform
!   8 : configuration of LTDIR      direct Legendre transform
!   9 : configuration of SPC        spectral space computations


!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Called by CNT4TL and NNMI2TL,NNMI3TL.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original    : 87-10-15
!        J N Thepaut : allow for obs in TL configuration.
!        M.Hamrud    : 95-10-30 New form for CDCONF
!        F. Bouttier : 95-12-28 Clean calls to OBSV using config string
!        M.Hamrud    : 97-02-24 Use OBSVTL instead of OBSV
!        Modified : 98-06-09 P. LeMoigne  - Phasing with CY19 of Arpege/Ifs
!        D.Dent      : 97-10-02 Replace SECOND by USER_CLOCK 
!     --------------------------------------------------- 
#endif
      IMPLICIT LOGICAL(L)

      INTERFACE
#include "user_clock.h"
      END INTERFACE

      CHARACTER*9 CDCONF
!   1 : configuration of IOPACK      write the trajectory
!   2 : configuration of LTINV      inverse Legendre transform
!   3 : configuration of FTINV      inverse Fourier transform
!   4 : configuration of GPCTL      lin. tan. grid point computations
!   5 : configuration of POSTL      post processing
!   6 : configuration of OBSVTL      comparison to observations
!   7 : configuration of FTDIR      direct Fourier transform
!   8 : configuration of LTDIR      direct Legendre transform
!   9 : configuration of SPC        spectral space computations

      CHARACTER*65 CLDAYF
      CHARACTER*8 CLINFO

!     ------------------------------------------------------------------

!*       0.    VARIOUS INITIALIZATIONS
!              -----------------------

      CALL USER_CLOCK(PELAPSED_TIME=ZWT,PVECTOR_CP=ZVT,PTOTAL_CP=ZCT)
      ZCT=ZCT-RSTART
      ZVT=ZVT-RVSTART
      ZWT=ZWT-RTIMEF
      RSTART=RSTART+ZCT
      RVSTART=RVSTART+ZVT
      RTIMEF=RTIMEF+ZWT
      IF(NCONF/100.NE.3)THEN
        ZJUM=10.**(INT(LOG10(REAL(MAX(NSTOP-NSTART,1))))+1)
        IJUM=NINT(MAX(ZJUM/100.,1.))
        IF(NSTEP-NSTART.LE.10.OR.MOD(NSTEP,IJUM).EQ.0)THEN
          IF(LCRAYPVP) THEN
            WRITE(NULOUT,'('' NSTEP ='',I6,'' STEPOTL '',A9,4F8.3)')
     &       NSTEP,CDCONF,ZVT,ZCT,ZWT,ZCT/ZWT
          ELSE
            WRITE(NULOUT,'('' NSTEP ='',I6,'' STEPOTL '',A9,3F8.3)')
     &       NSTEP,CDCONF,ZVT,ZCT,ZWT
          ENDIF
        ENDIF
      ENDIF

      IF (LOPDIS) THEN
        CALL OPDIS(CDCONF,'STEPOTL ',ZCT,ZVT,ZWT,RSTART,RVSTART,RTIMEF)
      ENDIF
!     ------------------------------------------------------------------

!*       1.    WRITE TRAJECTORY
!              ----------------

      IF(CDCONF(1:1).NE.'0')THEN

        CALL IOPACK(CDCONF(1:1))

      ENDIF
!     ------------------------------------------------------------------

!*       2.    INVERSE LEGENDRE TRANSFORMS.
!              ----------------------------

      IF(CDCONF(2:2).NE.'0')THEN

        IF(.NOT.LELAM) THEN
          CALL LTINVH(CDCONF(2:2))
        ELSE
          CALL ELINVH(CDCONF(2:2))
        ENDIF

      ENDIF
!     ------------------------------------------------------------------

!*       3.   FOURIER TRANSFORMS AND GRIDPOINT COMPUTATIONS.
!             ----------------------------------------------

      IF(CDCONF(3:7).NE.'00000') THEN

        CALL SCAN2HTL(CDCONF)

      ENDIF
!     ------------------------------------------------------------------

!*       4.    JO COMPUTATION
!              --------------

      IF (LOBS.AND.(CDCONF(6:6).EQ.'V'.AND..NOT.LMESSP)) THEN
!       Decide on whether to do direct or TL Jo computations
        IF(NCONF.EQ.131)THEN
          IF(LOBSTL)THEN
            IF(.NOT.LMESSP) THEN
              CALL OBSVTL
            ENDIF
          ELSE
            CALL OBSV('DI')
          ENDIF
        ELSE
          CALL ABOR1('STEPOTL:UNKNOWN WAY TO USE OBSERVATIONS')
        ENDIF

        WRITE(NULOUT,'(''    WE HAVE DONE FILE NAME    : '',A)')
     &        CMAFILES(NTSLOTNO)
      ENDIF
!     ------------------------------------------------------------------

!*       8.    DIRECT LEGENDRE TRANSFORMS.
!              ---------------------------

      IF(CDCONF(8:8).NE.'0')THEN

        IF(.NOT.LELAM) THEN
          CALL LTDIRH(CDCONF(8:8))
        ELSE
          CALL ELDIRH(CDCONF(8:8))
        ENDIF

      ENDIF
!     ------------------------------------------------------------------

!*       9.    SPECTRAL COMPUTATIONS.
!              ----------------------

      IF(CDCONF(9:9).NE.'0')THEN

        IF(.NOT.LELAM) THEN
          CALL SPCH(CDCONF(9:9))
        ELSE
!*      iteration of S.-I. solver if required
          IF (LNHDYN.AND.(NSITER.GT.0)) THEN
            IF (CDCONF(9:9).EQ.'N') THEN
              CALL ESPAWR
            ELSEIF (CDCONF(4:4).EQ.'N') THEN
              CALL ESPAY(CDCONF(9:9))
            ENDIF
          ENDIF
!*      standard spectral computations
          CALL ESPCH(CDCONF(9:9))
        ENDIF

      ENDIF
!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE STEPOTL
