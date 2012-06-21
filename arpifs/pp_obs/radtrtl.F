      SUBROUTINE RADTRTL (
     & PLASAT,PLOSAT,PANGL,KTIMOB
     &,KSAT,KNCH,PRCH
     &,KDPROF,KPROF
     &,PTSAT,PHUSAT,PO3SAT,PPSSAT,PTSSAT,PORSAT,PLSSAT
     &,PALSAT,PSNSAT,PWSSAT,PT2SAT,PH2SAT
     &,PEM,POZON,PCLDP,PCLDA      
     &,PTSAT5,PHUSAT5,PO3SAT5,PPSSAT5,PTSSAT5,PORSAT5,PLSSAT5
     &,PALSAT5,PSNSAT5,PWSSAT5,PT2SAT5,PH2SAT5
     &,PEM5,POZON5,PCLDP5,PCLDA5
     &,PRADM)

!**** *RADTRTL* - INTERFACE TO TL TOVS RAD. TRANSFER CODE

!     AUTHOR: Mike Fisher (based on RADTR)     DATE  : 95-05-23

!     PURPOSE.
!     -------
!     SET UP REASONABLE CHUNKS OF WORK FOR THE TOVS RADIANCE
!     CALCULATION.
!     EXTRAPOLATE PROFILES ABOVE TOP OF MODEL IF REQUIRED.
!     CALL THE RT-CODE.

!**   INTERFACE.
!**   ---------
!**   *CALL* * RADTRTL( )*  (FROM TOVCLR)
!     WHERE PLASAT : Latitude (Not used)
!           PLOSAT : Longitude (Not used)
!           PANGL  : Satellite View Angle
!           KTIMOB : Time (Not used)
!           KSAT   : NOAA-sateliite id
!           KNCH   : Number of channels to be computed
!           PRCH   : List of channels to be computed
!           KDPROF : First dimension of arrays
!           KPROF  : Actual number of TOVS points
!           PTSAT(etc) : Model values at TOVS locations - perturbations
!           PTSAT5(etc) : Model values at TOVS locations - trajectory
!           PRADM  : Radiance perturbations (output)

!**   EXTERNALS
!     ---------
!        RTTOVTL - RT-CODE

!     MODIFICATIONS
!     -------------
!     Erik Andersson : 970220 - F90, simplify code.
!     Roger Saunders : 970811 - Include ozone, emissivity & cloud as 
!                               variables
!     Rose Munro     : 980108 - Include satellite view angle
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
     &      :: PTSAT5,PHUSAT5,PO3SAT5
     &        ,PTSAT ,PHUSAT ,PO3SAT
      REAL, INTENT(IN), DIMENSION(KDPROF)
     &      :: PPSSAT5,PTSSAT5,PLSSAT5,PT2SAT5,PH2SAT5
     &        ,PEM5,POZON5,PCLDP5,PCLDA5
     &        ,PPSSAT ,PTSSAT ,PLSSAT ,PT2SAT, PH2SAT
     &        ,PEM,POZON,PCLDP,PCLDA,PANGL     
      REAL, INTENT(OUT), DIMENSION(KDPROF,NMXTCH)
     &      :: PRADM

!*    0.2  Local arrays

      INTEGER, DIMENSION(NJPPF*NMXTCHU) :: ICHID,IPFID
      INTEGER, DIMENSION(NJPPF)         :: ISURF
      REAL, DIMENSION(NJPPF*NMXTCHU)    :: ZTB,ZRAD
      REAL, DIMENSION(67,NJPPF)         :: ZPROF5,ZPROF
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
            ZT5=PTSAT5(JJPF+IDONE,J)
            ZT =PTSAT (JJPF+IDONE,J)
            IF(ZT5.GT.TMAXRT(J)) THEN
              ZPROF5(IEL,JJPF)=TMAXRT(J)
              ZPROF (IEL,JJPF)=0.
            ELSEIF(ZT5.LT.TMINRT(J)) THEN
              ZPROF5(IEL,JJPF)=TMINRT(J)
              ZPROF (IEL,JJPF)=0.
            ELSE
              ZPROF5(IEL,JJPF)=ZT5
              ZPROF (IEL,JJPF)=ZT
            ENDIF
          ENDDO PF_LOOP_T
        ENDDO T_LOOP

!*    2.2  Log(q)g/Kg, 1000-300hPa

        INH=15
        Q_LOOP: DO J=1,INH
          IEL=IEL+1
          PF_LOOP_Q: DO JJPF=1,IEND
            ZQ5=PHUSAT5(JJPF+IDONE,J+NLSAT-INH)
            ZQ =PHUSAT (JJPF+IDONE,J+NLSAT-INH)
            ZLOGQ5=LOG(ZQ5*1000.)
            ZLOGQ =ZQ/ZQ5
            IF(ZLOGQ5.LT.QMINRT(J+NLSAT-INH)) THEN
              ZPROF5(IEL,JJPF)=QMINRT(J+NLSAT-INH)
              ZPROF (IEL,JJPF)=0.
            ELSE
              ZPROF5(IEL,JJPF)=ZLOGQ5
              ZPROF (IEL,JJPF)=ZLOGQ
            ENDIF
          ENDDO PF_LOOP_Q
        ENDDO Q_LOOP

!*    2.3  Surface, T2m, q2m, Ts and Ps.
!*         Ozon, cloud pressure and amount, emissivity
!*         Surface indicators and angles

        PF_LOOP_S: DO JJPF=1,IEND
          ZPROF5(IEL+1,JJPF)=PT2SAT5(JJPF+IDONE)
          ZPROF (IEL+1,JJPF)=PT2SAT (JJPF+IDONE)
          ZPROF5(IEL+2,JJPF)=LOG(PH2SAT5(JJPF+IDONE)*1000.)
          ZPROF (IEL+2,JJPF)=PH2SAT(JJPF+IDONE)/PH2SAT5(JJPF+IDONE)
          ZPROF5(IEL+3,JJPF)=PTSSAT5(JJPF+IDONE)
          ZPROF (IEL+3,JJPF)=PTSSAT (JJPF+IDONE)
          ZPROF5(IEL+4,JJPF)=PPSSAT5(JJPF+IDONE)/100.
          ZPROF (IEL+4,JJPF)=PPSSAT (JJPF+IDONE)/100.
          ZPROF5(IEL+5,JJPF)=POZON5(JJPF+IDONE)
          ZPROF (IEL+5,JJPF)=POZON (JJPF+IDONE)
          ZPROF5(IEL+6,JJPF)=PCLDP5(JJPF+IDONE)
          ZPROF (IEL+6,JJPF)=PCLDP (JJPF+IDONE)
          ZPROF5(IEL+7,JJPF)=PCLDA5(JJPF+IDONE)
          ZPROF (IEL+7,JJPF)=PCLDA (JJPF+IDONE)
          ZPROF5(IEL+8,JJPF)=PEM5(JJPF+IDONE)
          ZPROF (IEL+8,JJPF)=PEM (JJPF+IDONE)
          ZANGL(JJPF)       =PANGL(JJPF+IDONE)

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

        CALL RTTOVTL(ZPROF,ZPROF5,IEND,67,ZANGL,ZANGS,ISURF
     &              ,ICHID,IPFID,ICHPF
     &              ,ZRAD,ZTB,KSAT)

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
      END SUBROUTINE RADTRTL
