      SUBROUTINE STEPOTL(CDCONF)


      USE YOMLUN   , ONLY : NULOUT
      USE YOMTIM   , ONLY : RSTART   ,RTIMEF
      USE YOMCT0   , ONLY : NCONF    ,NSTART   ,NSTOP    ,LCRAYPVP ,
     &            LOPDIS   ,LOBS
      USE YOMCT3   , ONLY : NSTEP
      USE YOMECTAB , ONLY : NTSLOTNO
      USE YOMCUN   , ONLY : CMAFILES
      USE YOMVRTL  , ONLY : LOBSTL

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
!     --------------------------------------------------- 
#endif
      IMPLICIT LOGICAL(L)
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

      ZCT=SECOND()-RSTART
      ZWT=TIMEF()/1000. -RTIMEF
      RSTART=RSTART+ZCT
      RTIMEF=RTIMEF+ZWT
      IF(NCONF/100.NE.3)THEN
        ZJUM=10.**(INT(LOG10(REAL(MAX(NSTOP-NSTART,1))))+1)
        IJUM=NINT(MAX(ZJUM/100.,1.))
        IF(NSTEP-NSTART.LE.10.OR.MOD(NSTEP,IJUM).EQ.0)THEN
          IF(LCRAYPVP) THEN
            WRITE(NULOUT,'('' NSTEP ='',I6,'' STEPOTL '',A9,3F8.3)')
     &       NSTEP,CDCONF,ZCT,ZWT,ZCT/ZWT
          ELSE
            WRITE(NULOUT,'('' NSTEP ='',I6,'' STEPOTL '',A9,2F8.3)')
     &       NSTEP,CDCONF,ZCT,ZWT
          ENDIF
        ENDIF
      ENDIF

      IF (LOPDIS) THEN
        CALL OPDIS(CDCONF,'STEPOTL',ZCT,ZWT,RSTART,RTIMEF)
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

        CALL LTINVH(CDCONF(2:2))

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

      IF (LOBS.AND.(CDCONF(6:6).EQ.'V')) THEN
!       Decide on whether to do direct or TL Jo computations
        IF(NCONF.EQ.131)THEN
          IF(LOBSTL)THEN
            CALL OBSVTL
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

        CALL LTDIRH(CDCONF(8:8))

      ENDIF
!     ------------------------------------------------------------------

!*       9.    SPECTRAL COMPUTATIONS.
!              ----------------------

      IF(CDCONF(9:9).NE.'0')THEN

        CALL SPCH(CDCONF(9:9))

      ENDIF
!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE STEPOTL
