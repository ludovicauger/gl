      SUBROUTINE EDFI3(LDIAB,KDIGLST,KDFI,LDIFH,PTSTEP,LDMPHYS,LDEPHYS,
     &                 KNINDAT,KNSSSSS,PSPA3,PSPA2,PSPA1)


      USE YOMDIM   , ONLY : NDGL     ,NFLEVL   ,NFLEVG   ,NFD2D    ,
     &            NFLSUR   ,NSPEC2   ,NS3D
      USE YOMLUN   , ONLY : NULOUT   ,NULERR
      USE YOMCT0   , ONLY : NOPGMR   ,LFROG    ,LTWOTL   ,LELAM    ,
     &            LSIDG    ,LNHDYN   ,LRUBC
      USE YOMCT2   , ONLY : NSTAR2   ,NSTOP2
      USE YOMCT3   , ONLY : NSTEP    ,NSPLI
      USE YOMDYN   , ONLY : TSTEP    ,TDT      ,RKROMA   ,NSITER
      USE YOMPHY   , ONLY : LMPHYS
      USE YOEPHY   , ONLY : LEPHYS
      USE YOMZDI   , ONLY : LZDIFF
      USE YOMFHD   , ONLY : LFGPHD

#ifdef DOC

!**** *EDFI3*  - Controls integration for digital filter initialization
!                   on lowest level

!     Purpose.
!     --------
!     CONTROLS  DIGITAL FILTER INITIALIZATION ON LEVEL 3 (LOWEST LEVEL)

!**   Interface.
!     ----------
!        *CALL* *EDFI3(...)*

!        Explicit arguments :
!        --------------------
!        LDIAB: controls if filter is diabatic
!        KDIGLST: number of integration steps in one direction
!        KDFI   : indicates type of integration session (backw.,
!                   forw./1 , forw./2 , forw./1+2 )
!        LDIFH: controls horizontal diffusion backwards
!        KNINDAT,KNSSSSS: original starting model time (date,second)
!        PSTEP  : time-step
!        LDMPHYS,LDEPHYS: original values of physics switches
!        PSPA3...: accumulation arrays of spectral state variables

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------

!     Externals.
!     ----------
!       EREAST  : resets astronomical constants after each integration session
!       EDIGFIL : executes one accumulation step on arrays
!       UPDTIM , ECRADFR
!       SUEHEL , SUHEG
!       SUHDU , SUFGPHD
!       STEPO , ELSRW
!       ZODIF0
!       USER_CLOCK

!     Reference.
!     ----------
!     ARPEGE/ALADIN DOCUMENTATION

!     Author.
!     -------
!       Gabor Radnoti GMAP/MICECO

!     Modifications.
!     --------------
!        Original : 92-12-24
!        D. Giard : 93-07-28 horizontal diffusion handled with CLCONF(9)
!        D. Giard : 93-09-17 correction of diabatic integrations
!        D. Giard : 94-01-24 : zonal diagnostics
!        K. YESSAD (APRIL 1994): unified horizontal diffusion scheme.
!        V. Ivanovici, D. Giard : 95-01-19 backward+forward filtering
!        Modified 95-06-06 by L.Isaksen : Reordering of spectral arrays
!        K. YESSAD (NOV 1995): removal of HDC horizontal diffusion scheme.
!        M.Hamrud : 95-10-20 Changed CLCONF
!        M. TOLSTYKH (OCT 1996) Fourier space horizontal diffusion
!        D.Dent   : 97-10-03 replace SECOND by USER_CLOCK
!        D. Giard : 98-01-29 : non-hydrostatic
!        D. Giard : 98-01-29 : horizontal diffusion for adiabatic time-steps
!        D. Giard : 98-08-27 : modifications for finalisation
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)

      INTERFACE
#include "user_clock.h"
      END INTERFACE

      REAL PSPA3(NFLSUR,NSPEC2,NS3D),PSPA2(NSPEC2,NFD2D),PSPA1(NFLEVL,2)
      CHARACTER CLCONF*9, CLDAYF*39, CLTIMEOD*10, CL4*1, CL9*1, CLWR*9

!* 1.  Set up for different DFI sessions
!      ---------------------------------

      CLCONF(1:1)='0'
      CLCONF(2:2)='A'
      CLCONF(3:3)='A'
      CLCONF(4:4)='A'
      CLCONF(5:5)='0'
      CLCONF(6:6)='0'
      CLCONF(7:7)='A'
      CLCONF(8:8)='A'
! CLCONF(9:9)='A' if horizontal diffusion required, 'I' else

      LLWRITE=.FALSE.
      CLWR='A00000000'

!                              *********************************
!        1.1   DFI session:    *        BACKWARD               *
!                              *********************************

      IF (KDFI.EQ.1) THEN
        ISTART= 0
        TSTEP=-PTSTEP
        LMPHYS=.FALSE.
        LEPHYS=.FALSE.
        CLCONF(9:9)='I'
        IF (LDIAB) THEN
          ISTOP= KDIGLST-1
        ELSE
          ISTOP= KDIGLST
        ENDIF
!                              *********************************
!        1.2   DFI session:    *          FORWARD/1:           *
!                              *********************************
      ELSEIF (KDFI.EQ.2) THEN
        ISTART= 0
        TSTEP=PTSTEP
        LMPHYS=LDMPHYS
        LEPHYS=LDEPHYS
        CLCONF(9:9)='A'
        IF (LDIAB) THEN
          ISTOP= KDIGLST-1
        ELSE
          ISTOP= KDIGLST
        ENDIF
!                              *********************************
!        1.3   DFI session:    *        FORWARD/2:             *
!                              *********************************
      ELSEIF (KDFI.EQ.3) THEN
        ISTART= 0
        ISTOP= KDIGLST
        TSTEP=PTSTEP
        IF (LDIAB) THEN
          LMPHYS=LDMPHYS
          LEPHYS=LDEPHYS
          CLCONF(9:9)='A'
        ELSE
          LMPHYS=.FALSE.
          LEPHYS=.FALSE.
          CLCONF(9:9)='I'
        ENDIF
!                              *********************************
!        1.4   DFI session:    *        FORWARD/1 & 2:         *
!                              *********************************
      ELSEIF (KDFI.EQ.4) THEN
        ISTART= 0
        ISTOP= 2*KDIGLST
        TSTEP=PTSTEP
        IF (LDIAB) THEN
          LMPHYS=LDMPHYS
          LEPHYS=LDEPHYS
          CLCONF(9:9)='A'
        ELSE
          LMPHYS=.FALSE.
          LEPHYS=.FALSE.
          CLCONF(9:9)='I'
        ENDIF
        LLWRITE=.TRUE.
!                              *********************************
!        1.5   DFI session:    *   ONE STEP FORWARD FOR MDDFI  *
!                              *********************************
      ELSEIF (KDFI.EQ.5) THEN
        ISTART= 0
        ISTOP= 0
        TSTEP=PTSTEP
        LMPHYS=.FALSE.
        LEPHYS=.FALSE.
        CLCONF(9:9)='I'
!                              *********************************
!        1.6   DFI session:    *   BACKWARD AND FORWARD        *
!                              *********************************
      ELSEIF (KDFI.EQ.6) THEN
        ISTART=0
        ISTOP=2*KDIGLST
        IF (LDIAB) THEN
          TSTEP=PTSTEP
          LMPHYS=LDMPHYS
          LEPHYS=LDEPHYS
          ISIGN=1
          CLCONF(9:9)='A'
        ELSE
          TSTEP=-PTSTEP
          LMPHYS=.FALSE.
          LEPHYS=.FALSE.
          ISIGN=-1
          CLCONF(9:9)='I'
        ENDIF

      ELSE
        CALL ABOR1(' UNKNOWN OPTION FOR EDFI3')
      ENDIF
      IF (LDIFH) CLCONF(9:9)='A'

      CL4=CLCONF(4:4)
      CL9=CLCONF(9:9)
      IF (CL9.EQ.'A') THEN
        LFGPHD = .TRUE.
      ELSEIF (CL9.EQ.'I') THEN
        LFGPHD = .FALSE.
      ELSE
        CALL ABOR1(' UNKNOWN CHOICE FOR SPECTRAL COMPUT. IN EDFI3 !')
      ENDIF

      CALL EREAST(KDFI,KDIGLST,KNINDAT,KNSSSSS,IDEC)
      IF (LZDIFF) CALL ZODIF0(NFLEVG,1,NDGL)

!-----------------------------------------------------------------

!* 2.  Temporal loop
!      -------------

      NSTAR2=ISTART
      NSTOP2=ISTOP
      DO JSTEP=ISTART,ISTOP
        CALL USER_CLOCK(PTOTAL_CP=ZT1)

!        2.1  Filter accumulation if necessary

        JST = JSTEP
        IF (KDFI.EQ.1)                                 JST=-JSTEP
        IF ((KDFI.EQ.2.AND.LDIAB).OR.(KDFI.EQ.4).OR.(KDFI.EQ.6))
     &   JST=JSTEP-KDIGLST
        IF ((KDFI.EQ.2.AND..NOT.LDIAB).OR.(KDFI.EQ.5)) JST=JSTEP-
     &   KDIGLST-1
        IF ( (KDFI.EQ.1.AND..NOT.LDIAB) .OR.
     &   (KDFI.EQ.2.AND.(LDIAB.OR.JSTEP.GT.0)) .OR.
     &   (KDFI.EQ.3.AND.(LDIAB.OR.JSTEP.GT.0)) .OR.
     &   (KDFI.EQ.4) .OR. (KDFI.EQ.6) )
     &   CALL  EDIGFIL(JST,KDIGLST,PSPA3,PSPA2,PSPA1,LDIAB)

!        2.2  Coupling

        IF (LELAM) THEN
          IF (KDFI.EQ.4) THEN
            NSTEP=JSTEP
          ELSEIF (KDFI.EQ.6) THEN
            NSTEP=ISIGN*JSTEP+MAX(0,ISIGN)*IDEC
          ELSE
            NSTEP=JST
          ENDIF
          NSTAR2=0
          CALL ELSRW(.TRUE.)
          NSTAR2=ISTART
        ENDIF

!        2.3  Current value of the time step length

        IF (JSTEP.EQ.0 .OR. LTWOTL) THEN
          TDT=TSTEP
        ELSE
          TDT=(1.+RKROMA)*TSTEP
        ENDIF
        CALL UPDTIM(JSTEP,TDT,TSTEP,.FALSE.)

!        2.4  Reset semi-implicit solver in the multilevel model
!             Reset horizontal diffusion

        IF (LELAM) THEN
          IF (NFLEVG.GT.1) CALL SUEHEL(JSTEP)
        ELSE
          IF (LSIDG) CALL SUHEG
          IF (CL9.EQ.'A') THEN
            IF (NOPGMR.EQ.2) CALL SUHDU
            IF (NOPGMR.EQ.4) CALL SUFGPHD
          ENDIF
        ENDIF

!        2.5  Time step

!       Reset YOMCT3
        NSTEP=JSTEP
        NSPLI=1
!       Non-hydrostatic time-step
        IF ((LNHDYN.OR.LRUBC) .AND. NSITER.GT.0) THEN
          CLCONF(9:9)='N'
          CALL STEPO(CLCONF)
          DO JSITER=1,NSITER
            CLCONF(4:4)='N'
            IF (JSITER.LT.NSITER) THEN
              CLCONF(9:9)='Y'
            ELSE
              CLCONF(9:9)=CL9
            ENDIF
            CALL STEPO(CLCONF)
          ENDDO
          CLCONF(4:4)=CL4
          CLCONF(9:9)=CL9
        ELSE
!       Ordinary time step
          CALL STEPO(CLCONF)
        ENDIF
!       Second part of Matsuno scheme.
        IF (.NOT.LFROG) THEN
          NSPLI=2
          CALL STEPO(CLCONF)
        ENDIF
!       Writing fields at half the time-span for finalisation
        IF (LLWRITE.AND.NSTEP.EQ.IDEC) CALL STEPO(CLWR)

!        2.6  Printings

        IF (KDFI.EQ.1) THEN
          ISTEP=-NSTEP
        ELSEIF (KDFI.EQ.2) THEN
          ISTEP=NSTEP
        ELSEIF (KDFI.EQ.3) THEN
          ISTEP=NSTEP+KDIGLST
        ELSEIF (KDFI.EQ.4) THEN
          ISTEP=NSTEP
        ELSEIF (KDFI.EQ.5) THEN
          ISTEP=-1
        ELSEIF (KDFI.EQ.6) THEN
          ISTEP=ISIGN*NSTEP
        ENDIF

        CALL USER_CLOCK(PTOTAL_CP=ZT2)
        CALL DATE_AND_TIME(TIME=CLTIMEOD)
        IF ((KDFI.EQ.1).AND.(ISTEP.EQ.0)) THEN
          WRITE (UNIT=CLDAYF,FMT=
     &     '(1X,A,'':'',A,'':'',A,1X,''DFI STEP   -'',I1,
     &     ''/'',I3,'' +CPU='',F6.3)')
     &     CLTIMEOD(1:2),CLTIMEOD(3:4),CLTIMEOD(5:6),
     &     ISTEP,2*KDIGLST,ZT2-ZT1
        ELSE
          WRITE (UNIT=CLDAYF,FMT=
     &     '(1X,A,'':'',A,'':'',A,1X,''DFI STEP '',SP,I4,SS,
     &     ''/'',I3,'' +CPU='',F6.3)')
     &     CLTIMEOD(1:2),CLTIMEOD(3:4),CLTIMEOD(5:6),
     &     ISTEP,2*KDIGLST,ZT2-ZT1
        ENDIF
        WRITE(NULERR,*) CLDAYF
        WRITE (UNIT=NULOUT, FMT='(A39)') CLDAYF

      ENDDO

!-----------------------------------------------------------------

!* 3.  Reset YOMCT3
!      ------------

      NSTEP=0
      NSPLI=1

      RETURN
      END SUBROUTINE EDFI3
