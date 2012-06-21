      SUBROUTINE MO3DPRJ(KMODE,KSPACE,KVMOD,KVMODPP,KUMVMO,PVORDI,
     &                   PDIVDI,PTDI,PSPDI,PC,PB,PUP,PDIAG,PLOW,PFQ,PFP)


      USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NSMAX    ,NCMAX    ,
     &            NCPEC    ,NCPEC2   ,NXMAX    ,NTMAX    ,NTPEC2   ,
     &            NUMP     ,NUMCP    ,NUMTP
      USE YOMGEM   , ONLY : NSTTYP   ,RLOCEN
      USE YOMLUN   , ONLY : NULOUT   ,NULDILA  ,NULCONT  ,NULROTC
      USE YOMLAP   , ONLY : NACM0    ,NATM0    ,NCVALUE  ,NTVALUE  ,
     &            MYMS     ,RLAPIN   ,RCAPDI   ,RCAPIN   ,RTAPDI   ,
     &            RTAPIN
      USE YOMDYN   , ONLY : SIVP
      USE YOMNMIA  , ONLY : NVMODM   ,NVMODJB  ,LNMIRQ   ,LTIDEDG  ,
     &            LTIDCEP  ,LFLTBAL  ,LIFILT   ,LTRANS   ,LRGENE
      USE YOMLFI   , ONLY : LOPDIL   ,LOPROT
      USE YOMCT0   , ONLY : NTASKS   ,NPROC    ,NPRTRV   ,NMESSP   ,
     &            LMLTSK   ,LIOHOU   ,LMESSP
      USE YOMMUL   , ONLY : NTSKCA   ,N        ,NSTKSZ   ,NSTKINC
      USE YOMIOS   , ONLY : NIOSPH   ,NIOHOU
      USE YOMMP    , ONLY : MYPROC   ,MYSETV   ,NPTRCV   ,NPTRTV   ,
     &            NVMODIST ,NCPEC2V  ,NTPEC2V

#ifdef DOC

!**** *MO3DPRJ*  - PROJECTION ONTO NORMAL MODES

!     Purpose.
!     --------
!         Projection of fields, according to options (KMODE,KSPACE)

!**   Interface.
!     ----------
!        *CALL* *MO3DPRJ(...)

!        Explicit arguments :
!        --------------------
!          KMODE : describes the mode of projection
!                  0 = NO PROJECTION REQUIRED
!                  1 = PROJECTION ON ROSSBY MODES
!                  2 = PROJECTION ON GRAVITY MODES
!                  3 = PROJECTION ON GRAV. MODES AND DIVIDE BY FREQ.
!                      (COMPUTATION OF MACHENHAUER NNMI INCREMENTS)

!          KSPACE: describes the space where the proj. will be used :
!                1 = USED IN SPECTRAL SPACE (VOR, DIV and HGT spectral arrays)
!                2 = USED IN HOUGH SPACE (result in FILT in YOMNMI, see FLTMODE)

!          KVMOD   : Total number of vertical modes
!          KVMODPP : Number of vertical modes on this PE
!          KUMVMO  : Number of vertical modes on each B-set

!          PVORDI,PDIVDI,PTDI,PSPDI    : spectral arrays
!          PC,PB,PUP,PDIAG,PLOW,PFQ,PFP: help arrays for implicit NMI

!        Implicit arguments :  Logical switches in YOMNMI and YOMLFI
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------  VTRANM  - MACRO TASKING INTERFACE FOR VERTICAL TRANSFORMS
!                 TRAGEO  - TRANSFORMS TO GEOGRAPHICAL SPHERE
!                 MIO..   - IO ROUTINES
!                 MOPRJM  - MACRO TASKING INTERFACE FOR VERTICAL PROJECTIONS

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        F. Rabier      *Meteo France*

!     Modifications.
!     --------------
!        Original : 91-08-28 (mixing between ex-FLTMODE and ex-NNMI3)
!                   (authors: C. Temperton,B. Heckley,P.Marquet)
!        Modified : Bill Heckley 27:02:92 Vertical projection made optional
!        Modified : Bill Heckley 10:09:92 bug-fix in call to MOPRJ
!        Modified : Bill Heckley 02:02:93 Vertical projection now always done.
!                                Extra filtering control for variational
!                                analysis under control of LFLTBAL.
!        Modified : D. Giard 93-01-22  new solution for stretching
!        Modified : D. Giard 93-03-19  NTMAX instead of NSMAX; call to VTRAN;
!                        LTRANS checked in SUGEM1; diagnostics for increments
!        Modified : D. Giard 93-04-08  ISPORTS=NSTTYP-1
!        Modified : D. Giard 94-07-26  previous opening of matrixes or not
!        Modified : L. Isaksen 94-11-11 Macro tasking over wavenumbers and modes
!        Modified : L. Isaksen 95-01-20 Reproducible calculation of energy diagnostics
!        Modified : L. Isaksen 95-06-06 Reordering of spectral arrays
!        Modified : D. Giard   95-08-30 corrections 
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)

      INTEGER KUMVMO(NPRTRV)

!*******************************************************
!**  ARRAYS ON THE T"NTMAX" OF THE TRANSFORMED SPHERE **
!*******************************************************
      REAL PVORDI(NFLEVL,NTPEC2),PDIVDI(NFLEVL,NTPEC2)
      REAL PTDI(NFLEVL,NTPEC2),PSPDI(NTPEC2)
      REAL ZVDTT(NTPEC2,KVMODPP,3)
      REAL ZVDTT1(NTPEC2V,KVMOD,3)
      REAL ZVORDIG(NFLEVG,NCPEC2V*NMESSP),ZDIVDIG(NFLEVG,NCPEC2V*NMESSP)
      REAL ZTDIG(NFLEVG,NCPEC2V*NMESSP),ZSPDIG(NCPEC2V*NMESSP)
!***********************************************************
!**  ARRAYS ON THE T"NCMAX" OF THE REAL GEOGRAPHIC SPHERE **
!***********************************************************
      REAL ZVDTR(NCPEC2,KVMODPP,3)
      REAL ZVDTR1(NCPEC2V*NMESSP,KVMOD,3)
      REAL PC(NCPEC2,NVMODM),PDIAG(NCPEC2,NVMODM)
      REAL PFP(NCPEC),PFQ(NCPEC)
      REAL PB(NCPEC2),PLOW(NCPEC2),PUP(NCPEC2)

      REAL ZENERT(KVMOD), ZENERTL(NUMCP,KVMODPP)
      REAL ZENERI(KVMOD), ZENERIL(NUMCP,KVMODPP)
      EXTERNAL MOPRJM

      IOMASTER=MIN(NPROC,1)
      LLPRINT=MYPROC.EQ.IOMASTER
!      -----------------------------------------------------------------
!           The subroutine TRAGEO is likely to be used if LLTRAGEO=TRUE :
!                    if RSTRET.NE.1 or if NSTTYP.NE.1
!              -----------------------------------------------

!   LTRANS : NNMI is required and possible on the transformed sphere
!   LLTRAGEO : FALSE if already on the geographic sphere
      LLTRAGEO = (NSMAX.NE.NCMAX) .OR. (NSTTYP.NE.1)

!*    1.   PROJECT FIELDS ONTO VERTICAL MODES
!          ----------------------------------

      IF (LFLTBAL) THEN
        IMODE = 1
      ELSE
        IMODE = 2
      ENDIF

      IF (LTRANS.OR.(.NOT.LLTRAGEO)) THEN
        IF (NPRTRV.GT.1) THEN

!         transposition to vertical spectral columns   :PxxxDI-->ZxxxDIG

          IBUFLEN=MAX((3*NFLEVL+1)*NCPEC2,(3*NFLEVG+1)*NCPEC2V)
          CALL TRMTOV(NCPEC2,NCPEC2V,NPTRCV,PVORDI,PDIVDI,PTDI,PSPDI,
     &                ZVORDIG,ZDIVDIG,ZTDIG,ZSPDIG,IBUFLEN,-1,IMODE)

!         vertical transform (on the current sphere)   :ZxxDIG-->ZVDTR1

          CALL VTRANM(NCPEC2V,ZVORDIG,ZDIVDIG,ZTDIG,ZSPDIG,
     &                ZVDTR1(1,1,1),ZVDTR1(1,1,2),ZVDTR1(1,1,3),
     &                KVMOD,-1,IMODE)

!         transposition to subset of normal modes      :ZVDTR1-->ZVDTR

          IBUFLEN=MAX(3*NCPEC2*KVMODPP,3*NCPEC2V*KVMOD)
          CALL TRVTOH(NCPEC2,NCPEC2V,NPTRCV,KVMOD,KVMODPP,KUMVMO,
     &                ZVDTR(1,1,1),ZVDTR(1,1,2),ZVDTR(1,1,3),
     &                ZVDTR1(1,1,1),ZVDTR1(1,1,2),ZVDTR1(1,1,3),
     &                IBUFLEN,-1)
        ELSE

!         vertical transform (on the current sphere)   :ZVDTR-->PxxDI

          CALL VTRANM(NCPEC2,PVORDI,PDIVDI,PTDI,PSPDI,
     &                ZVDTR(1,1,1),ZVDTR(1,1,2),ZVDTR(1,1,3),
     &                KVMOD,-1,IMODE)
        ENDIF
      ELSE
        IF (NPRTRV.GT.1) THEN

!         transposition to vertical spectral columns   :PxxDI-->ZxxDIG

          IBUFLEN=MAX((3*NFLEVL+1)*NTPEC2,(3*NFLEVG+1)*NTPEC2V)
          CALL TRMTOV(NTPEC2,NTPEC2V,NPTRTV,PVORDI,PDIVDI,PTDI,PSPDI,
     &                ZVORDIG,ZDIVDIG,ZTDIG,ZSPDIG,IBUFLEN,-1,IMODE)

!         vertical transform (on the current sphere)   :ZxxDIG-->ZVDTT1

          CALL VTRANM(NTPEC2V,ZVORDIG,ZDIVDIG,ZTDIG,ZSPDIG,
     &                ZVDTT1(1,1,1),ZVDTT1(1,1,2),ZVDTT1(1,1,3),
     &                KVMOD,-1,IMODE)

!         transposition to subset of normal modes      :ZVDTT1-->ZVDTT

          IBUFLEN=MAX(3*NTPEC2*KVMODPP,3*NTPEC2V*KVMOD)
          CALL TRVTOH(NTPEC2,NTPEC2V,NPTRTV,KVMOD,KVMODPP,KUMVMO,
     &                ZVDTT(1,1,1),ZVDTT(1,1,2),ZVDTT(1,1,3),
     &                ZVDTT1(1,1,1),ZVDTT1(1,1,2),ZVDTT1(1,1,3),
     &                IBUFLEN,-1)
        ELSE

!         vertical transform (on the current sphere)   :PxxDI-->ZVDTT

          CALL VTRANM(NTPEC2,PVORDI,PDIVDI,PTDI,PSPDI,
     &                ZVDTT(1,1,1),ZVDTT(1,1,2),ZVDTT(1,1,3),
     &                KVMOD,-1,IMODE)
        ENDIF

!      -----------------------------------------------------------------

!*    2.   GO FROM TRANSFORMED TO GEOGRAPHIC SPHERE (ZVDTT--> ZVDTR)
!*         (include the case of a real geographic sphere with  higher
!*         truncation -NCMAX- used to realize the LNMI or the NLNMI)
!          ----------------------------------------------------------

        WRITE(NULOUT,'('' GOTO THE REAL GEOGRAPHIC SPHERE :'')')

!*    2.1   Vort. and Div. (transformed sphere) are transformed into
!*          Stream Fct and Velocity Potential before the call to TRAGEO.

        WRITE(NULOUT,'(''   COMPUTE STREAM FONCTION AND VELOCITY'',
     &     '' POTENTIAL ON THE TRANSFORMED SPHERE'')')
        DO JK=1,KVMODPP
          DO J=1,NTPEC2
            ZVDTT(J,JK,1)=RTAPIN(NTVALUE(J))*ZVDTT(J,JK,1)
            ZVDTT(J,JK,2)=RTAPIN(NTVALUE(J))*ZVDTT(J,JK,2)
          ENDDO
        ENDDO

!*    2.2   goto the real geographic sphere : ZVDTT --> ZVDTR

        IFIELD  = KVMODPP*3
        IFLDSUR = 2*INT(IFIELD/2) + 1
        ISPORTS = NSTTYP-1
        ITYPFLD = 2
        IDIRTR  = 1
        WRITE(NULOUT,'(''   CALL TO TRAGEO, IDIR = +1 '')')

        CALL TRAGEO(NULROTC,LOPROT,NULDILA,LOPDIL,NULOUT,LMESSP,IFIELD,
     &              IFLDSUR,NTMAX,NATM0,NTPEC2,NUMTP,NCMAX,NACM0,
     &              NCPEC2,NUMCP,MYMS,ISPORTS,ITYPFLD,IDIRTR,RLOCEN,
     &              0.,ZVDTT,ZVDTR)

!*    2.3   Vort. and Div. on the real sphere are obtained using the
!*          Stream Fct and the Velocity Potential after  TRAGEO.

        WRITE(NULOUT,'(''   COMPUTE VORTICITY AND DIVERGENCE'',
     &     '' ON THE REAL SPHERE'')')
        DO JK=1,KVMODPP
          DO J=1,NCPEC2
            ZVDTR(J,JK,1)=RCAPDI(NCVALUE(J))*ZVDTR(J,JK,1)
            ZVDTR(J,JK,2)=RCAPDI(NCVALUE(J))*ZVDTR(J,JK,2)
          ENDDO
        ENDDO

      ENDIF

!     ------------------------------------------------------------------

!*    3.   PROJECT ONTO SELECTED MODES DEFINED BY LTYPDB AND KMODE
!          -------------------------------------------------------

      IF (LFLTBAL) THEN
        IVMOD2 = NVMODJB
      ELSE
        IVMOD2 = KVMOD
      ENDIF

!*    3.1   diagnostics if LRGENE : energy in gravity mode tendencies.
!*          (only ADIABATIC part,  or "ADIAB.+DIAB." if LNMIDB,
!*           or "ADIAB.+DIAB.-TIDES" if LNMIDB and LEXTIDE)

      IF ((KSPACE.EQ.1) .AND. (KMODE.GE.2)
     &                  .AND. LRGENE .AND. .NOT.LFLTBAL) THEN

        IF (LLPRINT) WRITE(NULOUT,
     &   '('' ***************************************************'',/,
     &     '' ****** COMPUTE THE ENERGY IN GRAVITY MODES : ******'',/,
     &     '' ***************************************************'')')

        IF (LTIDEDG.AND.LTIDCEP.AND.LLPRINT) THEN
          WRITE(NULOUT,
     &     '(''  MO3DPRJ ASKS MOPRJ TO DIAGNOSE THE TIDAL 
     &  COMPONENTS'')')
        ENDIF

        ZENERTL(:,:)=0.

        IF (LIOHOU) THEN
          IMAXRECS=NVMODM*(NXMAX+1)
          IREADS=0
          CALL MIOBUFR(NIOSPH,1,ZDUM,ZDUM,1)
          CALL MIOSREC(NIOSPH,IREADS,0,IMAXRECS,0,0)
          CALL MIOBUFR(NIOHOU,1,ZDUM,ZDUM,1)
          CALL MIOSREC(NIOHOU,IREADS,0,IMAXRECS,0,0)
        ENDIF

        N=-1
        IFLAG=1

        IF (LMLTSK) THEN
          DO JROC=1,NTASKS-1
            NTSKCA(3,JROC)=JROC
            NTSKCA(5,JROC)=NSTKSZ/2
            NTSKCA(7,JROC)=NSTKINC
            CALL TSKSTART(NTSKCA(1,JROC),MOPRJM,
     &                    ZVDTR,PC,PB,PUP,PDIAG,PLOW,PFQ,PFP,ZENERTL,
     &                    KVMOD,KVMODPP,2,KSPACE,IFLAG)
          ENDDO

          CALL MOPRJM(ZVDTR,PC,PB,PUP,PDIAG,PLOW,PFQ,PFP,ZENERTL,
     &                KVMOD,KVMODPP,2,KSPACE,IFLAG)

          DO JROC=1,NTASKS-1
            CALL TSKWAIT(NTSKCA(1,JROC))
          ENDDO
        ELSE
          CALL MOPRJM(ZVDTR,PC,PB,PUP,PDIAG,PLOW,PFQ,PFP,ZENERTL,
     &                KVMOD,KVMODPP,2,KSPACE,IFLAG)
        ENDIF

!   Gather vertical mode energy in a reproducible manner

        CALL VMODEENERGY(IOMASTER,KVMOD,KVMODPP,NCMAX,NUMCP,
     &                   KUMVMO,ZENERTL,ZENERT)

        IF (LTIDCEP) THEN
          LTIDEDG = .FALSE.
        ENDIF

      ENDIF

!*    3.2   projection

      IF (LNMIRQ .AND. (.NOT.LIFILT).AND.LLPRINT) THEN
        WRITE(NULOUT,
     &  '('' ***************************************************'',/,
     &    '' ******  COMPUTE NMI INCREMENTS (MACHENHAUER ) *****'',/,
     &    '' ***************************************************'')')
      ENDIF

      IF (LTIDEDG.AND.LTIDCEP.AND.LLPRINT) THEN
        WRITE(NULOUT,
     &  '(''  MO3DPRJ ASKS MOPRJ TO DIAGNOSE THE TIDAL COMPONENTS'')')
      ENDIF

      ZENERIL(:,:)=0.

      IF (LIOHOU) THEN
        IMAXRECS=NVMODM*(NXMAX+1)
        IREADS=0
        CALL MIOBUFR(NIOSPH,1,ZDUM,ZDUM,1)
        CALL MIOSREC(NIOSPH,IREADS,0,IMAXRECS,0,0)
        CALL MIOBUFR(NIOHOU,1,ZDUM,ZDUM,1)
        CALL MIOSREC(NIOHOU,IREADS,0,IMAXRECS,0,0)
      ENDIF

      N=-1
      IFLAG=2

      IF (LMLTSK) THEN
        DO JROC=1,NTASKS-1
          NTSKCA(3,JROC)=JROC
          NTSKCA(5,JROC)=NSTKSZ/2
          NTSKCA(7,JROC)=NSTKINC
          CALL TSKSTART(NTSKCA(1,JROC),MOPRJM,
     &                  ZVDTR,PC,PB,PUP,PDIAG,PLOW,PFQ,PFP,ZENERIL,
     &                  KVMOD,KVMODPP,KMODE,KSPACE,IFLAG)
        ENDDO

        CALL MOPRJM(ZVDTR,PC,PB,PUP,PDIAG,PLOW,PFQ,PFP,ZENERIL,
     &              KVMOD,KVMODPP,KMODE,KSPACE,IFLAG)

        DO JROC=1,NTASKS-1
          CALL TSKWAIT(NTSKCA(1,JROC))
        ENDDO
      ELSE
        CALL MOPRJM(ZVDTR,PC,PB,PUP,PDIAG,PLOW,PFQ,PFP,ZENERIL,
     &              KVMOD,KVMODPP,KMODE,KSPACE,IFLAG)
      ENDIF


!     ------------------------------------------------------------------

!*    4.   FROM GEOGRAPHIC TO TRANSFORMED SPHERE (ZVDTR --> ZVDTT)
!*         (include the case of a real geographic sphere with higher
!*         truncation - NCMAX - used to realize a LNMI or a NLNMI)
!          ---------------------------------------------------------

      IF (KSPACE.NE.2) THEN
        IF (LLTRAGEO.AND.(.NOT.LTRANS)) THEN
!         goto the transformed sphere : ZVDTR --> ZVDTT

          WRITE(NULOUT,'('' COME BACK TO THE TRANSFORMED SPHERE :'')')

!*    4.1   Vort. and Div. on the real sphere are transformed into
!*          Stream Fct and Velocity Potential before the call to TRAGEO.

          WRITE(NULOUT,'(''  COMPUTE STREAM FONCTION AND VELOCITY'',
     &           '' POTENTIAL ON THE REAL SPHERE'')')
          DO JK=1,KVMODPP
            DO J=1,NCPEC2
              ZVDTR(J,JK,1)=RCAPIN(NCVALUE(J))*ZVDTR(J,JK,1)
              ZVDTR(J,JK,2)=RCAPIN(NCVALUE(J))*ZVDTR(J,JK,2)
            ENDDO
          ENDDO

!*    4.2   goto the transformed sphere : ZVDTR --> ZVDTT

          WRITE(NULOUT,'(''  CALL TO TRAGEO, DIR = -1 '')')
          IDIRTR = -1
          CALL TRAGEO(NULROTC,LOPROT,NULCONT,LOPDIL,NULOUT,LMESSP,
     &                IFIELD,IFLDSUR,NTMAX,NATM0,NTPEC2,NUMTP,NCMAX,
     &                NACM0,NCPEC2,NUMCP,MYMS,ISPORTS,ITYPFLD,IDIRTR,
     &                RLOCEN,0.,ZVDTT,ZVDTR)

!*    4.3 Vort. and Div. (transformed sphere) are obtained using the
!*        Stream Fct and the Velocity Potential after TRAGEO.

          WRITE(NULOUT,'(''  COMPUTE VORTICITY AND DIVERGENCE'',
     &          '' ON THE TRANSFORMED SPHERE'')')
          DO JK=1,KVMODPP
            DO J=1,NTPEC2
              ZVDTT(J,JK,1)=RTAPDI(NTVALUE(J))*ZVDTT(J,JK,1)
              ZVDTT(J,JK,2)=RTAPDI(NTVALUE(J))*ZVDTT(J,JK,2)
            ENDDO
          ENDDO

!     ------------------------------------------------------------------

!*    5.     PROJECTION ONTO VERTICAL MODES
!            ------------------------------

!*    5.1 Case LLTRAGEO.AND..NOT.LTRANS (TRAGEO is used).

!  diagnostics
          IF ((KSPACE.EQ.1).AND.(KMODE.GE.3)
     &                     .AND. LRGENE .AND. .NOT.LFLTBAL) THEN
            DO JK=1,KVMODPP
              IK=NVMODIST(JK,MYSETV)
              ZENERIL(:,JK)=0.
              DO JMLOC=1,NUMP
                IM=MYMS(JMLOC)
                IF (IM.EQ.0) THEN
                  DO JN=0,NSMAX
                    I=NATM0(0)+JN*2
                    ZENERIL(JMLOC,JK)=ZENERIL(JMLOC,JK) +
     &                    .5*ZVDTT(I,JK,3)**2 - .5*SIVP(IK)*RTAPIN(JN)*
     &                      (ZVDTT(I,JK,1)**2+ZVDTT(I,JK,2)**2)
                  ENDDO
                ELSE
                  DO JN=IM,NSMAX
                    I=NATM0(IM)+(JN-IM)*2
                    ZENERIL(JMLOC,JK)=ZENERIL(JMLOC,JK) +
     &                ZVDTT(I,JK,3)**2+ZVDTT(I+1,JK,3)**2
     &                - SIVP(IK)*RTAPIN(JN)*
     &                (ZVDTT(I,JK,1)**2+ZVDTT(I+1,JK,1)**2+
     &                 ZVDTT(I,JK,2)**2+ZVDTT(I+1,JK,2)**2)
                  ENDDO
                ENDIF
              ENDDO
            ENDDO

!   Gather vertical mode energy in a reproducible manner

            CALL VMODEENERGY(IOMASTER,KVMOD,KVMODPP,NCMAX,NUMCP,
     &                       KUMVMO,ZENERIL,ZENERI)
          ENDIF

          IF (NPRTRV.GT.1) THEN

!           transposition to subset of normal modes         :ZVDTT-->ZVDTT1

            IBUFLEN=MAX(3*NTPEC2*KVMODPP,3*NTPEC2V*KVMOD)
            CALL TRVTOH(NTPEC2,NTPEC2V,NPTRTV,KVMOD,KVMODPP,KUMVMO,
     &                  ZVDTT(1,1,1),ZVDTT(1,1,2),ZVDTT(1,1,3),
     &                  ZVDTT1(1,1,1),ZVDTT1(1,1,2),ZVDTT1(1,1,3),
     &                  IBUFLEN,-1)

!           vertical transform (on the transformed sphere)  :ZVDTT1-->ZxxDIG

            CALL VTRANM(NTPEC2V,ZVORDIG,ZDIVDIG,ZTDIG,ZSPDIG,
     &                  ZVDTT1(1,1,1),ZVDTT1(1,1,2),ZVDTT1(1,1,3),
     &                  KVMOD,+1,IMODE)

!           vertical transform (on the current sphere)      :ZxxDIG-->PxxDI

            IBUFLEN=MAX((3*NFLEVL+1)*NTPEC2,(3*NFLEVG+1)*NTPEC2V)
            CALL TRMTOV(NTPEC2,NTPEC2V,NPTRTV,PVORDI,PDIVDI,PTDI,PSPDI,
     &                  ZVORDIG,ZDIVDIG,ZTDIG,ZSPDIG,IBUFLEN,-1,IMODE)
          ELSE

!           vertical transform (on the transformed sphere)  :ZVDTT-->PxxDI

            CALL VTRANM(NTPEC2,PVORDI,PDIVDI,PTDI,PSPDI,
     &                  ZVDTT(1,1,1),ZVDTT(1,1,2),ZVDTT(1,1,3),
     &                  KVMOD,+1,IMODE)

          ENDIF
        ELSE

!*    5.2  Case LTRANS.OR.NOT.LLTRAGEO (TRAGEO is not used).

!  diagnostics
          IF ((KSPACE.EQ.1).AND.(KMODE.GE.3)
     &                     .AND. LRGENE .AND. .NOT.LFLTBAL) THEN
            DO JK=1,KVMODPP
              ZENERIL(:,JK)=0.
              DO JMLOC=1,NUMP
                IM=MYMS(JMLOC)
                IK=NVMODIST(JK,MYSETV)
                IF (IM.EQ.0) THEN
                  DO JN=IM,NSMAX
                    I = NACM0(IM)+(JN-IM)*2
                    ZENERIL(JMLOC,JK)=ZENERIL(JMLOC,JK) + 
     &              .5*ZVDTR(I,JK,3)**2 - .5*SIVP(IK)*RLAPIN(JN)*
     &              (ZVDTR(I,JK,1)**2+ZVDTR(I,JK,2)**2)
                  ENDDO
                ELSE
                  DO JN=IM,NSMAX
                    I = NACM0(IM)+(JN-IM)*2
                    ZENERIL(JMLOC,JK)=ZENERIL(JMLOC,JK) +
     &              ZVDTR(I,JK,3)**2+ZVDTR(I+1,JK,3)**2
     &                              - SIVP(IK)*RLAPIN(JN)*
     &              (ZVDTR(I,JK,1)**2+ZVDTR(I+1,JK,1)**2+
     &               ZVDTR(I,JK,2)**2+ZVDTR(I+1,JK,2)**2)
                  ENDDO
                ENDIF
              ENDDO
            ENDDO

!   Gather vertical mode energy in a reproducible manner

            CALL VMODEENERGY(IOMASTER,KVMOD,KVMODPP,NCMAX,NUMCP,
     &                       KUMVMO,ZENERIL,ZENERI)
          ENDIF

          IF (NPRTRV.GT.1) THEN

!           transposition from subset of normal modes    :ZVDTR-->ZVDTR1

            IBUFLEN=MAX(3*NCPEC2*KVMODPP,3*NCPEC2V*KVMOD)
            CALL TRVTOH(NCPEC2,NCPEC2V,NPTRCV,KVMOD,KVMODPP,KUMVMO,
     &                  ZVDTR(1,1,1),ZVDTR(1,1,2),ZVDTR(1,1,3),
     &                  ZVDTR1(1,1,1),ZVDTR1(1,1,2),ZVDTR1(1,1,3),
     &                  IBUFLEN,+1)

!           vertical transform (on the current sphere)   :ZVDTR1-->ZVORDIG

            CALL VTRANM(NCPEC2V,ZVORDIG,ZDIVDIG,ZTDIG,ZSPDIG,
     &                  ZVDTR1(1,1,1),ZVDTR1(1,1,2),ZVDTR1(1,1,3),
     &                  KVMOD,+1,IMODE)

!           transposition from vertical spectral columns  :ZVORDIG-->PxxxDI

            IBUFLEN=MAX((3*NFLEVL+1)*NCPEC2,(3*NFLEVG+1)*NCPEC2V)
            CALL TRMTOV(NCPEC2,NCPEC2V,NPTRCV,PVORDI,PDIVDI,PTDI,
     &                  PSPDI,ZVORDIG,ZDIVDIG,ZTDIG,ZSPDIG,IBUFLEN,
     &                  +1,IMODE)
          ELSE

!           vertical transform (on the current sphere)    :ZVDTR-->PxxDI

            CALL VTRANM(NCPEC2,PVORDI,PDIVDI,PTDI,PSPDI,
     &                  ZVDTR(1,1,1),ZVDTR(1,1,2),ZVDTR(1,1,3),
     &                  KVMOD,+1,IMODE)
          ENDIF
        ENDIF

        IF (MYPROC.EQ.IOMASTER .AND. (KSPACE.EQ.1) .AND. (KMODE.EQ.2)
     &                     .AND. LRGENE .AND. .NOT.LFLTBAL) THEN
          WRITE(NULOUT,
     &       '(/,'' ENERGY IN PROJECTED TENDENCIES :''
     &       ,/,('' VERTICAL MODE'',I3,2X,E25.18))')
     &              (JK,ZENERT(JK),JK=1,KVMOD)
          WRITE(NULOUT,'( ''  '')')
        ENDIF
        IF (MYPROC.EQ.IOMASTER .AND.
     &      (KSPACE.EQ.1) .AND. (KMODE.EQ.3.OR.KMODE.EQ.4)
     &                    .AND. LRGENE .AND. .NOT.LFLTBAL) THEN
          WRITE(NULOUT,
     &       '(/,'' ENERGY IN PROJECTED TENDENCIES AND INCREMENTS :''
     &       ,/,('' VERTICAL MODE'',I3,2X,E25.18,3X,E25.18))')
     &              (JK,ZENERT(JK),ZENERI(JK),JK=1,KVMOD)
          WRITE(NULOUT,'( ''  '')')
        ENDIF

      ENDIF

      RETURN
      END SUBROUTINE MO3DPRJ
