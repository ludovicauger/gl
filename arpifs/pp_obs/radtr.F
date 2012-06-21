      SUBROUTINE RADTR(
     & PLASAT,PLOSAT,PANGL,KTIMOB
     &,KSAT,KNCH,PRCH
     &,KDPROF,KPROF
     &,PTSAT,PHUSAT,PO3SAT,PPSSAT,PTSSAT,PORSAT,PLSSAT
     &,PALSAT,PSNSAT,PWSSAT,PT2SAT,PH2SAT
     &,PEM,POZON,PCLDP,PCLDA
     &,PRADM)

!**** *RADTR* - INTERFACE TO TOVS RAD. TRANSFER CODE

!     AUTHOR: TONY MCNALLY     DATE  : 90-11-05

!     PURPOSE.
!     -------
!     SET UP REASONABLE CHUNKS OF WORK FOR THE TOVS RADIANCE
!     CALCULATION.
!     EXTRAPOLATE PROFILES ABOVE TOP OF MODEL IF REQUIRED.
!     CALL THE RT-CODE.

!**   INTERFACE.
!**   ---------
!**   *CALL* * RADTR( )*  (FROM TOVCLR)
!     WHERE PLASAT : Latitude (Not used)
!           PLOSAT : Longitude (Not used)
!           PANGL  : Satellite View Angle
!           KTIMOB : Time (Not used)
!           KSAT   : NOAA-sateliite id
!           KNCH   : Number of channels to be computed
!           PRCH   : List of channels to be computed
!           KDPROF : First dimension of arrays
!           KPROF  : Actual number of TOVS points
!           PTSAT(etc) : Model values at TOVS locations, T/Q/O3
!           PEM    : Microwave surface emissivity
!           POZON  : Total column ozone
!           PCLDP  : Cloud top pressure
!           PCLDA  : Cloud amount
!           PRADM  : Radiances    (output)

!**   EXTERNALS
!     ---------
!        RTTOV   - RT-CODE

!     MODIFICATIONS
!     -------------
!     Erik Andersson 920304 : DOCTORize and multi-task.
!     Erik Andersson 920818 : New version of RT-code
!     Erik Andersson 921216 : Remove regression extrapolation
!     Erik Andersson 970220 : F90, simplify code.
!     Roger Saunders 970811 : Made surface emissivity, cloud and ozone
!                               variables
!     Erik Andersson 971117 : Add ozone profile input
!     Rose Munro     980108 : Add satellite view angle input
!     ------------------------------------------------------------------

      USE YOMDIMO  , ONLY : NLSAT    ,NMXTCH   ,NMXTCHU
      USE YOMTVRAD , ONLY : TMINRT   ,TMAXRT   ,QMINRT   ,NJPPF

      IMPLICIT LOGICAL (L)

!*    0.1  Global arrays

      INTEGER, INTENT(IN), DIMENSION(KDPROF)
     &      :: KNCH
      REAL, INTENT(IN), DIMENSION(KDPROF,NMXTCH)
     &      :: PRCH
      REAL, INTENT(IN), DIMENSION(KDPROF,NLSAT)
     &      :: PTSAT,PHUSAT,PO3SAT
      REAL, INTENT(IN), DIMENSION(KDPROF)
     &      :: PPSSAT,PTSSAT,PLSSAT,PT2SAT,PH2SAT
     &        ,PEM,POZON,PCLDP,PCLDA,PANGL
      REAL, INTENT(OUT), DIMENSION(KDPROF,NMXTCH)
     &      :: PRADM

!*    0.2  Local arrays

      INTEGER, DIMENSION(NJPPF*NMXTCHU) :: ICHID,IPFID
      INTEGER, DIMENSION(NJPPF)         :: ISURF
      REAL, DIMENSION(NJPPF*NMXTCHU)    :: ZTB,ZRAD
      REAL, DIMENSION(67,NJPPF)         :: ZPROF
      REAL, DIMENSION(NJPPF)            :: ZANGL,ZANGS

!*    1.0  Number of packets
!*    ------------------------------------------------------------------

      IPACK=KPROF/NJPPF+1
      IFIN=MOD(KPROF,NJPPF)
      IF(IFIN.EQ.0) THEN
        IPACK=IPACK-1
        IFIN=NJPPF
      ENDIF

!*    2.0  Make packets, Call RT-code.
!*    ------------------------------------------------------------------

      IDONE=0
      PACKET_LOOP: DO JJPACK=1,IPACK

        IF(JJPACK.EQ.IPACK) THEN
          IEND=IFIN
        ELSE
          IEND=NJPPF
        ENDIF

!*    2.1  Temperature 1000-0.1hPa

        IEL=0
        T_LOOP: DO J=1,NLSAT
          IEL=IEL+1
          PF_LOOP_T: DO JJPF=1,IEND
            ZT=PTSAT(JJPF+IDONE,J)
            IF(ZT.GT.TMAXRT(J)) THEN
              ZPROF(IEL,JJPF)=TMAXRT(J)
            ELSEIF(ZT.LT.TMINRT(J)) THEN
              ZPROF(IEL,JJPF)=TMINRT(J)
            ELSE
              ZPROF(IEL,JJPF)=ZT
            ENDIF
          ENDDO PF_LOOP_T
        ENDDO T_LOOP

!*    2.2  Log(q)g/Kg, 1000-300hPa

        INH=15
        Q_LOOP: DO J=1,INH
          IEL=IEL+1
          PF_LOOP_Q: DO JJPF=1,IEND
            ZQ=PHUSAT(JJPF+IDONE,J+NLSAT-INH)
            ZLOGQ=LOG(ZQ*1000.)
            IF(ZLOGQ.LT.QMINRT(J+NLSAT-INH)) THEN
              ZPROF(IEL,JJPF)=QMINRT(J+NLSAT-INH)
            ELSE
              ZPROF(IEL,JJPF)=ZLOGQ
            ENDIF
          ENDDO PF_LOOP_Q
        ENDDO Q_LOOP

!*    2.3  Surface, T2m, q2m, Ts and Ps.
!*         Ozon, cloud pressure and amount, emissivity
!*         Surface indicators and angles

        PF_LOOP_S: DO JJPF=1,IEND
          ZPROF(IEL+1,JJPF)=PT2SAT(JJPF+IDONE)
          ZPROF(IEL+2,JJPF)=LOG(PH2SAT(JJPF+IDONE)*1000.)
          ZPROF(IEL+3,JJPF)=PTSSAT(JJPF+IDONE)
          ZPROF(IEL+4,JJPF)=PPSSAT(JJPF+IDONE)/100.

          ZPROF(IEL+5,JJPF)=POZON(JJPF+IDONE)
          ZPROF(IEL+6,JJPF)=PCLDP(JJPF+IDONE)
          ZPROF(IEL+7,JJPF)=PCLDA(JJPF+IDONE)
          ZPROF(IEL+8,JJPF)=PEM(JJPF+IDONE)
          ZANGL(JJPF)      =PANGL(JJPF+IDONE)

          ISURF(JJPF)=1
          ZANGS(JJPF)=0.0
        ENDDO PF_LOOP_S

!*    2.4  Set indices of TOVS channels
!*         Perform radtiative transfer calculations

        ICHPF=0
        PF_LOOP_RI: DO JJPF=1,IEND
          DO JCH=1,KNCH(JJPF+IDONE)
            ICHPF=ICHPF+1
            ICHID(ICHPF)=NINT(PRCH(JJPF+IDONE,JCH))
            IPFID(ICHPF)=JJPF
          ENDDO
        ENDDO PF_LOOP_RI

        CALL RTTOV(ZPROF,IEND,67,ZANGL,ZANGS,ISURF
     &            ,ICHID,IPFID,ICHPF
     &            ,ZRAD,ZTB,KSAT)

!*    2.5  Construct output array containing model radiances

        ICHPF=0
        PF_LOOP_RO: DO JJPF=1,IEND
          DO JCH=1,KNCH(JJPF+IDONE)
            ICHPF=ICHPF+1
            PRADM(JJPF+IDONE,JCH)=ZTB(ICHPF)
          ENDDO
        ENDDO PF_LOOP_RO

        IDONE=IDONE+IEND
      ENDDO PACKET_LOOP

!*    3.0  Return
!*    ------------------------------------------------------------------

      RETURN
      END SUBROUTINE RADTR
