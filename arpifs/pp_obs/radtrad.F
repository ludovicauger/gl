      SUBROUTINE RADTRAD(
     & PLASAT,PLOSAT,KTIMOB
     &,KSAT,KNCH,PRCH
     &,KDPROF,KPROF
     &,PTSAT,PHUSAT,PPSSAT,PTSSAT,PORSAT,PLSSAT
     &,PALSAT,PSNSAT,PWSSAT,PT2SAT,PH2SAT
     &,PTSAT5,PHUSAT5,PPSSAT5,PTSSAT5,PORSAT5,PLSSAT5
     &,PALSAT5,PSNSAT5,PWSSAT5,PT2SAT5,PH2SAT5
     &,PRADM)

!**** *RADTRAD* - INTERFACE TO TOVS RAD. TRANSFER CODE - ADJOINT

!     AUTHOR: TONY MCNALLY     DATE  : 90-11-05

!     PURPOSE.
!     -------
!     SET UP REASONABLE CHUNKS OF WORK FOR THE TOVS RADIANCE
!     CALCULATION.

!**   INTERFACE.
!**   ---------
!**   *CALL* * RADTRAD( )*  (FROM TOVCLR)
!     WHERE PLASAT : Latitude (Not used)
!           PLOSAT : Longitude (Not used)
!           KTIMOB : Time (Not used)
!           KSAT   : NOAA-sateliite id
!           KNCH   : Number of channels to be computed
!           PRCH   : List of channels to be computed
!           KDPROF : First dimension of arrays
!           KPROF  : Actual number of TOVS points
!           PTSAT(etc) : Model values at TOVS locations - gradients
!           PTSAT5(etc): Model values at TOVS locations - trajectory
!           PRADM  : Radiance gradients    (output)

!**   EXTERNALS
!     ---------
!        RTTOVAD - RT-CODE, ADJOINT

!     MODIFICATIONS
!     -------------
!     Erik Andersson : 920304 - DOCTORize and multi-task.
!     Erik Andersson : 920818 - New version of RT-code
!     Erik Andersson : 921216 - Remove regression extrapolation
!     Erik Andersson : 970220 - F90, simplify code.

!     ------------------------------------------------------------------

      USE YOMDIMO  , ONLY : NLSAT    ,NMXTCH   ,NMXTCHU
      USE YOMTVRAD , ONLY : TMINRT   ,TMAXRT   ,QMINRT   ,NJPPF    ,
     &            EMIS     ,RCLAMT   ,RCLPRES  ,OZON

      IMPLICIT LOGICAL (L)

!*    0.1  Global arrays

      INTEGER, INTENT(IN), DIMENSION(KDPROF)
     &      :: KNCH
      REAL, INTENT(IN), DIMENSION(KDPROF,NMXTCH)
     &      :: PRCH
      REAL, INTENT(IN), DIMENSION(KDPROF,NLSAT)
     &      :: PTSAT5,PHUSAT5
      REAL, INTENT(INOUT), DIMENSION(KDPROF,NLSAT)
     &      :: PTSAT ,PHUSAT
      REAL, INTENT(IN), DIMENSION(KDPROF)
     &      :: PPSSAT5,PTSSAT5,PLSSAT5,PT2SAT5,PH2SAT5
      REAL, INTENT(INOUT), DIMENSION(KDPROF)
     &      :: PPSSAT ,PTSSAT ,PLSSAT ,PT2SAT ,PH2SAT
      REAL, INTENT(IN), DIMENSION(KDPROF,NMXTCH)
     &      :: PRADM

!*    0.2  Local arrays

      INTEGER, DIMENSION(NJPPF*NMXTCHU) :: ICHID,IPFID
      INTEGER, DIMENSION(NJPPF)         :: ISURF
      REAL, DIMENSION(NJPPF*NMXTCHU)    :: ZTB,ZRAD
      REAL, DIMENSION(67,NJPPF)         :: ZPROF5,ZPROF
      REAL, DIMENSION(NJPPF)            :: ZANGL,ZANGS

!*    1.0 Number of packets
!*    ------------------------------------------------------------------

      IPACK=KPROF/NJPPF+1
      IFIN=MOD(KPROF,NJPPF)
      IF(IFIN.EQ.0) THEN
        IPACK=IPACK-1
        IFIN=NJPPF
      ENDIF

      ZRAD(:)=0.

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
            IF(ZT5.GT.TMAXRT(J)) THEN
              ZPROF5(IEL,JJPF)=TMAXRT(J)
            ELSEIF(ZT5.LT.TMINRT(J)) THEN
              ZPROF5(IEL,JJPF)=TMINRT(J)
            ELSE
              ZPROF5(IEL,JJPF)=ZT5
            ENDIF
          ENDDO PF_LOOP_T
        ENDDO T_LOOP

!*    2.2  Log(q)g/Kg, 1000-300hPa

        INH=15
        Q_LOOP: DO J=1,INH
          IEL=IEL+1
          PF_LOOP_Q: DO JJPF=1,IEND
            ZQ5=PHUSAT5(JJPF+IDONE,J+NLSAT-INH)
            ZLOGQ5=LOG(ZQ5*1000.)
            IF(ZLOGQ5.LT.QMINRT(J+NLSAT-INH)) THEN
              ZPROF5(IEL,JJPF)=QMINRT(J+NLSAT-INH)
            ELSE
              ZPROF5(IEL,JJPF)=ZLOGQ5
            ENDIF
          ENDDO PF_LOOP_Q
        ENDDO Q_LOOP

!*    2.3  Surface, T2m, q2m, Ts and Ps.
!*         Ozon, cloud pressure and amount, emissivity
!*         Surface indicators and angles

        PF_LOOP_S: DO JJPF=1,IEND
          ZPROF5(IEL+1,JJPF)=PT2SAT5(JJPF+IDONE)
          ZPROF5(IEL+2,JJPF)=LOG(PH2SAT5(JJPF+IDONE)*1000.)
          ZPROF5(IEL+3,JJPF)=PTSSAT5(JJPF+IDONE)
          ZPROF5(IEL+4,JJPF)=PPSSAT5(JJPF+IDONE)/100.

          ZPROF5(IEL+5,JJPF)=OZON
          ZPROF5(IEL+6,JJPF)=RCLPRES
          ZPROF5(IEL+7,JJPF)=RCLAMT
          ZPROF5(IEL+8,JJPF)=EMIS

          ISURF(JJPF)=1
          ZANGS(JJPF)=0.0
          ZANGL(JJPF)=0.0
        ENDDO PF_LOOP_S

!*    2.4  Indices of TOVS channels and profiles
!*         Construct input array containing grad(J)-radiance
!*         Perform radtiative transfer calculations, adjoint.

        ICHPF=0
        PF_LOOP_RI: DO JJPF=1,IEND
          DO JCH=1,KNCH(JJPF+IDONE)
            ICHPF=ICHPF+1
            ICHID(ICHPF)=NINT(PRCH(JJPF+IDONE,JCH))
            IPFID(ICHPF)=JJPF
            ZTB(ICHPF)=PRADM(JJPF+IDONE,JCH)
          ENDDO
        ENDDO PF_LOOP_RI

        CALL RTTOVAD(ZPROF,ZPROF5,IEND,67,ZANGL,ZANGS,ISURF
     &              ,ICHID,IPFID,ICHPF
     &              ,ZRAD,ZTB,2,KSAT)

!*    2.5  Temperature gradient 1000-0.1hPa

        IEL=0
        TG_LOOP: DO J=1,NLSAT
          IEL=IEL+1
          PF_LOOP_TG: DO JJPF=1,IEND
            ZT5=PTSAT5(JJPF+IDONE,J)
            IF(ZT5.GT.TMAXRT(J)) THEN
              PTSAT(JJPF+IDONE,J)=PTSAT(JJPF+IDONE,J)+0.0
            ELSEIF(ZT5.LT.TMINRT(J)) THEN
              PTSAT(JJPF+IDONE,J)=PTSAT(JJPF+IDONE,J)+0.0
            ELSE
              PTSAT(JJPF+IDONE,J)=PTSAT(JJPF+IDONE,J)+ZPROF(IEL,JJPF)
            ENDIF
          ENDDO PF_LOOP_TG
        ENDDO TG_LOOP

!*    2.6  Log(q)g/Kg gradient, 1000-300hPa

        INH=15
        QG_LOOP: DO J=1,INH
          IEL=IEL+1
          PF_LOOP_QG: DO JJPF=1,IEND
            ZQ5=PHUSAT5(JJPF+IDONE,J+NLSAT-INH)
            ZLOGQ5=LOG(ZQ5*1000.)
            IF(ZLOGQ5.LT.QMINRT(J+NLSAT-INH)) THEN
              PHUSAT(JJPF+IDONE,J+NLSAT-INH)=0.0
            ELSE
              PHUSAT(JJPF+IDONE,J+NLSAT-INH)=
     &        PHUSAT(JJPF+IDONE,J+NLSAT-INH)+ZPROF(IEL,JJPF)/ZQ5
            ENDIF
          ENDDO PF_LOOP_QG
        ENDDO QG_LOOP

        PF_LOOP_SG: DO JJPF=1,IEND
          PT2SAT(JJPF+IDONE)=PT2SAT(JJPF+IDONE)+ZPROF(IEL+1,JJPF)
          PH2SAT(JJPF+IDONE)=PH2SAT(JJPF+IDONE)+
     &         ZPROF(IEL+2,JJPF)/PH2SAT5(JJPF+IDONE)
          PTSSAT(JJPF+IDONE)=PTSSAT(JJPF+IDONE)+ZPROF(IEL+3,JJPF)
          PPSSAT(JJPF+IDONE)=PPSSAT(JJPF+IDONE)+ZPROF(IEL+4,JJPF)/100.
        ENDDO PF_LOOP_SG

        IDONE=IDONE+IEND
      ENDDO PACKET_LOOP

!*    3.0  Return
!*    ------------------------------------------------------------------

      RETURN
      END SUBROUTINE RADTRAD
