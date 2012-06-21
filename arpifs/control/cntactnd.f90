      SUBROUTINE CNTACTND


      USE YOMDIM   , ONLY : NDGL     ,NFLEVG
      USE YOMDYN   , ONLY : TSTEP    ,TDT
      USE YOMCT0   , ONLY : NOPGMR   ,LTWOTL   ,LSIDG    ,LMESSP   ,
     &            LSITRIC
      USE YOMCT2   , ONLY : NSTAR2   ,NSTOP2
      USE YOMCT3   , ONLY : NSTEP    ,NSPLI
      USE YOMZDI   , ONLY : LZDIFF
      USE YOMNMIA  , ONLY : NACUMTF  ,RTACUMT
      USE YOMLUN   , ONLY : NULOUT   ,NULERR
      USE YOEPHY   , ONLY : LEPHYS

#ifdef DOC

!**** *CNTACTND*  - ACCUMULATION OF DIABATIC TENDENCIES

!     Purpose.
!     --------

!        To control the accumulation of diabatic tendencies for use
!        within the initialization.

!**   Interface.
!     ----------
!        *CALL* *CNTACTND

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        A short forcast of NACUMTF timesteps is carried out, the
!        first NACUMTS timesteps are ignored. Physical tendencies
!        are accumulated over the subsequent timesteps.
!        During this integration the model time is kept at its initial
!        value, as physical tendencies appropriate to the initial time
!        of the forecast (the analysis time) are desired.

!--------Within *STEPO* 4. Grid point computations......

!  CPACTND0 :
!  --------
!        At each time step, after the call to physical parametrisations,
!        the tendencies for U, V, T, Ps due to the physics alone are
!        computed (if not done in CPTEND).
!        CPACTND0 is called by CPG.

!  CPACTND1 :
!  --------
!        At each time step, after the call to CPACTND0 the tendencies
!        due to the physics alone are accumulated in ZGTN Fourier buffers
!        ( ZGTN=(ZTTN, ZUTN, ZVTN, ZSPTN) ) and stored in YOMGTNB.
!        The first few time steps (NACUMTS) are ignored, to avoid
!        contributions from rapid adjustments in the first few steps.
!        CPACTND1 is called by CPG.

!  CPACTND2 :
!  --------
!        At the final timestep (NACUMTF) the model variables TT1, UT1, VT1,
!        SPT1 are replaced by the averaged tendencies TTN, UTN, VTN, SPTN
!        (QT1=0).
!        CPACTND2 is called by CPGLAG.

!--------Within *STEPO* 9. Spectral computations......

!        Also at the last time step the final spectral computations (diffusion,
!        semi-implicit-time-scheme adjustment) are not carried out. This is
!        accomplished through CLCONF. On transformation to spectral space
!        the spectral arrays then contain only the physical tendencies.

!--------Finally....

!        These spectral arrays
!        can then be projected onto the model normal-modes in the usual manner.

!     Externals.
!     ----------
!        *STEPO*    -  CONTROL THE ACCUMULATION OF PHYSICAL TENDENCIES
!        *SUHEG*    -  INITIALIZE HELMHOLTZ SOLVER
!        *SUHDU*    -  INITIALIZE UNIFIED HORIZONTAL DIFFUSION
!        *UPDTIM*   -  UPDATE THE MODEL TIME
!        *ZODIF0*   -  INITIALIZE ZONAL DIAGNOSTICS
!        Called by CNMI.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Bill Heckley  *ECMWF*

!     Modifications.
!     --------------
!        Original : 90-04-11
!      P. MARQUET : 91-04-01 : GPC --> CPG. Physic is called before dynamic.
!      F. Rabier and P.Courtier 91-08-28 : change of calls to STEPO
!      P. Marquet and P.Courtier 91-11-14 : change of calls to STEPO  :CLCONF(7)
!      D. Giard : 92-09-03 : calls to REMARK2
!      K. YESSAD: 09/03/1993: call to SUHDG.
!      D. Giard : 93-05-24 : CACUMTND--> CNTACTND to avoid confusion with CANAI
!      K. YESSAD: 20/02/1994: call to SUHEG.
!      D. Giard : 94-01-24 : zonal diagnostics
!      K. YESSAD (APRIL 1994): Unified horizontal diffusion scheme.
!      C. Temperton : 95-02-06 : two-time-level scheme
!      M. Hamrud : 95-10-30 : New form for CLCONF
!      K. YESSAD (NOV 1995): removal of HDC horizontal diffusion scheme.
!      Modified by C. Temperton 96-05-16: new semi-implicit solver
!      Modified by D. Dent      97-10-02: replace SECOND with USER_CLOCK
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)

!      ----------------------------------------------------------------

      INTERFACE
#include "user_clock.h"
      END INTERFACE

      CHARACTER*9 CLCONF
      CHARACTER*39 CLMARK,CLTIME
      CHARACTER*10 CLTIMEOD
!   1 : configuration of WRTRA      write the trajectory
!   2 : configuration of LTINV      inverse Legendre transform
!   3 : configuration of FTINV      inverse Fourier transform
!   4 : configuration of GPC        grid point computations
!   5 : configuration of POS        post processing
!   6 : configuration of OBS        comparison to observations
!   7 : configuration of FTDIR      direct Fourier transform
!   8 : configuration of LTDIR      direct Legendre transform
!   9 : configuration of SPC        spectral space computations

!      -----------------------------------------------------------------

!*       1.    SET SWITCHES FOR ACCUMULATION OF TENDENCIES.
!              --------------------------------------------


!     STORE ORIGINAL SETTINGS OF MODEL CONTROL VARIABLES
      ISTEP  = NSTEP
      ISTART = NSTAR2
      ISTOP  = NSTOP2
      ZTIME  = TSTEP

!     SET TIME STEP AND NUMBER OF TIME STEPS
      NSTAR2 = 0
      NSTOP2 = NACUMTF
      TSTEP  = RTACUMT

!      -----------------------------------------------------------

!*       2.    START FORECAST, DO NSTOP TIMESTEPS, ACCUMULATING TENDENCIES.
!              ------------------------------------------------------------

!*    2.0   zonal diagnostics
      IF (LZDIFF) THEN
        IF (LMESSP) THEN
          CALL ABOR1('CNTACTND: ZODIF0 NOT IMPLEMENTED FOR LMESSP=.T.')
        ELSE
          CALL ZODIF0(NFLEVG,1,NDGL)
        ENDIF
      ENDIF

!*    2.1   prints
      WRITE(UNIT=NULOUT,FMT='( ''  '' )')
      WRITE(UNIT=NULOUT,FMT='( ''  '' )')
      WRITE(UNIT=NULOUT,FMT='(
     &        '' **********************************************'')')
      WRITE(UNIT=NULOUT,FMT='(
     &        ''  START OF ACCUMULATION OF DIABATIC TENDENCIES'')')
      WRITE(UNIT=NULOUT,FMT='(
     &        '' ****                                      ****'')')

!*    2.2   Direct integration.
      DO JSTEP=0,NSTOP2-1
        CALL USER_CLOCK(PTOTAL_CP=ZT1)
        IF (JSTEP.EQ.0.OR.LTWOTL) THEN
          TDT=TSTEP
        ELSE
          TDT=2.*TSTEP
        ENDIF

!     The time of the model is kept at its initial value
!     in order to ensure constant solar zenith angle etc.
        CALL UPDTIM(0,TDT,TSTEP,.FALSE.)

        IF (LSIDG) THEN
          CALL SUHEG
        ENDIF
        IF (LSITRIC.AND.
     &   (JSTEP.EQ.0.OR.(JSTEP.EQ.1.AND..NOT.LTWOTL))) THEN
          CALL SUTRIC
        ENDIF
        IF (NOPGMR.EQ.2) CALL SUHDU

        NSTEP=JSTEP
        NSPLI=1
        IF (LEPHYS.AND.JSTEP.EQ.0) CALL ECRADFR

        CLCONF(1:8)='0AAA00AA'

!     Do not carry out the final spectral computations (diffusion,
!     semi-implict) at the last time step, as the fields at this time
!     contain acummulated physical tendencies.
        IF (JSTEP.EQ.NSTOP2-1) THEN
          CLCONF(9:9)='0'
        ELSE
          CLCONF(9:9)='A'
        ENDIF

        CALL STEPO(CLCONF)

!     Timing
        CALL USER_CLOCK(PTOTAL_CP=ZT2)
        CALL DATE_AND_TIME(TIME=CLTIMEOD)
        WRITE (UNIT=CLTIME,FMT=998)
     &   CLTIMEOD(1:2),CLTIMEOD(3:4),CLTIMEOD(5:6),ZT2-ZT1
        WRITE (UNIT=CLMARK,FMT=999) JSTEP,NSTOP2-1
        WRITE(NULERR,*) CLTIME
        WRITE(NULERR,*) CLMARK

      ENDDO

!*    2.3   prints
      WRITE(UNIT=NULOUT,FMT='(
     &        '' ****                                      ****'')')
      WRITE(UNIT=NULOUT,FMT='(
     &        ''   END  OF ACCUMULATION OF DIABATIC TENDENCIES'')')
      WRITE(UNIT=NULOUT,FMT='(
     &        '' **********************************************'')')
      WRITE(UNIT=NULOUT,FMT='( ''  '' )')
      WRITE(UNIT=NULOUT,FMT='( ''  '' )')

!      -----------------------------------------------------------

!*       3.    RESTORE ORIGINAL MODEL-SWITCH SETTINGS.
!              ---------------------------------------

      NSTEP  = ISTEP
      NSTAR2 = ISTART
      NSTOP2 = ISTOP
      TSTEP  = ZTIME

 998  FORMAT (1X,A,'':'',A,'':'',A,1X,F11.5,' CPU S IN STEP')
 999  FORMAT (' INIT., ACC.DIAB.TEND. : STEP : ',I2,' / ',I2)

!      -----------------------------------------------------------

      RETURN
      END SUBROUTINE CNTACTND
