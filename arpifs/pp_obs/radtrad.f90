      SUBROUTINE RADTRAD(
     & PLASAT,PLOSAT,PZENANG,KTIMOB
     &,KSAT,KNCH,PRCH
     &,KDPROF,KPROF
     &,PTSAT,PHUSAT,PO3SAT,PPSSAT,PTSSAT,PORSAT,PLSSAT
     &,PALSAT,PSNSAT,PWSSAT,PT2SAT,PH2SAT
     &,PEMIS,POZON,PCLDP,PCLDA     
     &,PTSAT5,PHUSAT5,PO3SAT5,PPSSAT5,PTSSAT5,PORSAT5,PLSSAT5
     &,PALSAT5,PSNSAT5,PWSSAT5,PT2SAT5,PH2SAT5
     &,PEMIS5,POZON5,PCLDP5,PCLDA5     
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
!           PZENANG: Satellite View Angle
!           KTIMOB : Time (Not used)
!           KSAT   : NOAA-sateliite id
!           KNCH   : Number of channels to be computed
!           PRCH   : List of channels to be computed
!           KDPROF : First dimension of arrays
!           KPROF  : Actual number of TOVS points
!           PTSAT(etc) : Model values at TOVS locations - gradients
!           PTSAT5(etc): Model values at TOVS locations - trajectory
!           PLSSAT : MODEL SURFACE TYPE
!           PEMIS5 : Surface emissivity for each channel
!           PRADM  : Radiance gradients    (output)

!**   EXTERNALS
!     ---------
!        RTTOVAD - RT-CODE, ADJOINT

!     MODIFICATIONS
!     -------------
!     Erik Andersson 920304 : DOCTORize and multi-task.
!     Erik Andersson 920818 : New version of RT-code
!     Erik Andersson 921216 : Remove regression extrapolation
!     Erik Andersson 970220 : F90, simplify code.
!     Roger Saunders 970811 : Include ozone, emissivity & cloud as 
!                               variables
!     Erik Andersson 971117 : Add ozone profile input
!     Rose Munro     980108 : Add satellite view angle
!     Rose Munro     980108 : Alter tests on max/min regression profiles for new RT
!     Roger Saunders 980821 : Changes for RTTOV5 interfACE
!     -----------------------------------------------------------------------------

      USE YOMDIMO  , ONLY : NLNPF    ,NLSAT    ,NMXTCH   ,NMXTCHU,
     &                      NPNAV    ,NPNSAV   ,NPNSSV   ,NPNCV          
      USE YOMTVRAD , ONLY : TMINRT   ,TMAXRT   ,QMINRT   ,QMAXRT,
     &                      O3MAXRT  ,O3MINRT  ,NJPPF    ,NJPNSAT,
     &                      RADPRE 
      USE YOMLUN   , ONLY : NULOUT   ,NULERR

      IMPLICIT NONE

!*    0.1  Global arrays

      INTEGER, INTENT(IN) :: KDPROF,KPROF,KSAT
      INTEGER, INTENT(IN), DIMENSION(KDPROF) ::
     &         KNCH,KTIMOB
      REAL, INTENT(IN), DIMENSION(KDPROF,NMXTCH) ::
     &         PRCH,PEMIS5
      REAL, INTENT(IN), DIMENSION(KDPROF,NLSAT) ::
     &         PTSAT5,PHUSAT5,PO3SAT5
      REAL, INTENT(INOUT), DIMENSION(KDPROF,NLSAT) ::
     &         PTSAT ,PHUSAT ,PO3SAT
      REAL, INTENT(INOUT), DIMENSION(KDPROF,NMXTCH) ::
     &         PEMIS
      REAL, INTENT(IN), DIMENSION(KDPROF) ::
     &         PPSSAT5,PTSSAT5,PLSSAT5,PT2SAT5,PH2SAT5
     &        ,POZON5,PCLDP5,PCLDA5,PZENANG
     &        ,PALSAT5,PLASAT,PLOSAT,PORSAT5,PSNSAT5,PWSSAT5
      REAL, INTENT(INOUT), DIMENSION(KDPROF) ::
     &         PPSSAT ,PTSSAT ,PLSSAT ,PT2SAT ,PH2SAT
     &        ,POZON,PCLDP,PCLDA
     &        ,PALSAT               ,PORSAT ,PSNSAT ,PWSSAT
      REAL, INTENT(IN), DIMENSION(KDPROF,NMXTCH) ::
     &         PRADM

!*    0.2  Local arrays

      INTEGER, DIMENSION(NJPPF*NMXTCHU) :: ICHID,IPFID
      INTEGER, DIMENSION(NJPPF)         :: ISURF
      INTEGER, DIMENSION(NJPPF,NJPNSAT) :: IFAIL 
      REAL, DIMENSION(NJPPF*NMXTCHU)    :: ZTB,ZRAD,ZEM5,ZEM
      REAL, DIMENSION(NLSAT)            :: ZPPRES
      REAL, DIMENSION(NLSAT,NPNAV,NJPPF):: ZPROF5,ZPROF
      REAL, DIMENSION(NPNSAV,NJPPF)     :: ZPROFS5,ZPROFS
      REAL, DIMENSION(NPNSSV,NJPPF)     :: ZPROFSS5,ZPROFSS
      REAL, DIMENSION(NPNCV,NJPPF)      :: ZPROFCV5,ZPROFCV
      REAL, DIMENSION(6,NJPPF)          :: ZGRODY 
      REAL, DIMENSION(NJPPF)            :: ZANGL,ZANGS,ZANGA,ZANGSA

      INTEGER IPACK,IFIN,IEND,IDONE,ICHPF,INH,IEL
     &       ,JJPACK,J,JJPF,JCH,JJ,JOFF,JN
      INTEGER INAV,INSAV,INSSV,INCV,INPF,ILENPF,ILEV,INRAD
      REAL ZT5,ZQ5,ZLOGQ5,ZO3,ZO35
      INTEGER I,IPROF

!*    1.0 Number of packets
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
!
        ISURF(:)=0
        IFAIL(:,:)=0
        ZPROF5(:,:,:)=0.0
        ZPROFS5(:,:)=0.0
        ZPROFCV5(:,:)=0.0
        ZPROFSS5(:,:)=0.0
        ICHID(:)=0.0
        IPFID(:)=0.0
        ZTB(:)=0.0
        ZRAD(:)=0.0
!
        IF(JJPACK.EQ.IPACK) THEN
          IEND=IFIN
        ELSE
          IEND=NJPPF
        ENDIF

!*    2.0  Pressure Pa--> hPa

        ZPPRES(:)=RADPRE(:)/100.  
      

!*    2.1  Temperature K

        T_LOOP: DO J=1,NLSAT
          PF_LOOP_T: DO JJPF=1,IEND
            ZT5=PTSAT5(JJPF+IDONE,J)
            IF(ZT5.GT.TMAXRT(J)) THEN
              ZPROF5(J,1,JJPF)=TMAXRT(J)
            ELSEIF(ZT5.LT.TMINRT(J)) THEN
              ZPROF5(J,1,JJPF)=TMINRT(J)
            ELSE
              ZPROF5(J,1,JJPF)=ZT5
            ENDIF
          ENDDO PF_LOOP_T
        ENDDO T_LOOP

!*    2.2  Q Kg/Kg

        Q_LOOP: DO J=1,NLSAT
          PF_LOOP_Q: DO JJPF=1,IEND
            ZQ5=PHUSAT5(JJPF+IDONE,J)
            IF(ZQ5.GT.QMAXRT(J)) THEN
              ZPROF5(J,2,JJPF)=QMAXRT(J)
            ELSEIF(ZQ5.LT.QMINRT(J)) THEN
              ZPROF5(J,2,JJPF)=QMINRT(J)
            ELSE
              ZPROF5(J,2,JJPF)=ZQ5
            ENDIF
          ENDDO PF_LOOP_Q
        ENDDO Q_LOOP

!*    2.3  O3 Kg/Kg

        O3_LOOP: DO J=1,NLSAT
          PF_LOOP_O3: DO JJPF=1,IEND
            ZO35=PO3SAT5(JJPF+IDONE,J)
            IF(ZO35.GT.O3MAXRT(J)) THEN
              ZPROF5(J,3,JJPF)=O3MAXRT(J)
            ELSEIF(ZO35.LT.O3MINRT(J)) THEN
              ZPROF5(J,3,JJPF)=O3MINRT(J)
            ELSE
              ZPROF5(J,3,JJPF)=ZO35
            ENDIF
          ENDDO PF_LOOP_O3
        ENDDO O3_LOOP
        
!*    2.3  LWC

        LW_LOOP: DO J=1,NLSAT
          PF_LOOP_LW: DO JJPF=1,IEND
              ZPROF5(J,4,JJPF)=0.0
          ENDDO PF_LOOP_LW
        ENDDO LW_LOOP

!*    2.5  Surface, T2m, q2m, Ts and Ps.
!*         Ozon, cloud pressure and amount, emissivity
!*         Surface indicators and angles

        PF_LOOP_S: DO JJPF=1,IEND

          ZPROFS5(1,JJPF)=PT2SAT5(JJPF+IDONE)
          ZPROFS5(2,JJPF)=PH2SAT5(JJPF+IDONE)
          ZPROFS5(3,JJPF)=PPSSAT5(JJPF+IDONE)/100.
          ZPROFS5(4,JJPF)=1.0 !PUSSAT5(JJPF+IDONE)
          ZPROFS5(5,JJPF)=1.0 !PVSSAT5(JJPF+IDONE)
          ZPROFSS5(1,JJPF)=PTSSAT5(JJPF+IDONE)
          ZPROFCV5(1,JJPF)=500.     ! cloud top pressure
          ZPROFCV5(2,JJPF)=0.0      ! cloud amount
  
          ZANGL(JJPF)=      PZENANG(JJPF+IDONE) 
          ZANGA(JJPF)=      0.0               
          ZANGS(JJPF)=      0.0
          ZANGSA(JJPF)=     0.0
          ZGRODY(:,JJPF)=   1.0
          IF (PLSSAT5(JJPF+IDONE) .LE. 0.5)THEN
            ISURF(JJPF)=1  
          ELSE
            ISURF(JJPF)=0  
          ENDIF    
          ENDDO PF_LOOP_S

!*    2.5  Indices of TOVS channels and profiles
!*         Construct input array containing grad(J)-radiance
!*         Perform radtiative transfer calculations, adjoint.

        ICHPF=0
        PF_LOOP_RI: DO JJPF=1,IEND
          DO JCH=1,KNCH(JJPF+IDONE)
            ICHPF=ICHPF+1
            ICHID(ICHPF)=NINT(PRCH(JJPF+IDONE,JCH))
            IPFID(ICHPF)=JJPF
            ZEM5(ICHPF)=PEMIS5(JJPF+IDONE,JCH)             
            ZTB(ICHPF)=PRADM(JJPF+IDONE,JCH)
          ENDDO
        ENDDO PF_LOOP_RI
!  
        INAV=4
        INSAV=5
        INSSV=1
        INCV=2 
        INPF=IEND
        ILENPF=NLSAT
        INRAD = 2
!
        CALL RTTOVAD(INPF,ILENPF,INAV,INSAV,INSSV,INCV,
     * ZPPRES,ZANGL,ZANGA,ZANGS,ZANGSA,ZGRODY,ISURF,KSAT,ICHPF,ICHID,
     * IPFID,ZPROF,ZPROFS,ZPROFSS,ZPROFCV,ZEM,ZPROF5,
     * ZPROFS5,ZPROFSS5,ZPROFCV5,ZEM5,ZRAD,ZTB,INRAD,IFAIL)
!     
!*    2.6  Temperature K gradient

        TG_LOOP: DO J=1,NLSAT
          PF_LOOP_TG: DO JJPF=1,IEND
            ZT5=PTSAT5(JJPF+IDONE,J)
            IF(ZT5.GT.TMAXRT(J)) THEN
              PTSAT(JJPF+IDONE,J)=PTSAT(JJPF+IDONE,J)+0.0
            ELSEIF(ZT5.LT.TMINRT(J)) THEN
              PTSAT(JJPF+IDONE,J)=PTSAT(JJPF+IDONE,J)+0.0
            ELSE
              PTSAT(JJPF+IDONE,J)=PTSAT(JJPF+IDONE,J)+ZPROF(J,1,JJPF)
            ENDIF
          ENDDO PF_LOOP_TG
        ENDDO TG_LOOP

!*    2.7  Q Kg/Kg gradient

        QG_LOOP: DO J=1,NLSAT
          PF_LOOP_QG: DO JJPF=1,IEND
            ZQ5=PHUSAT5(JJPF+IDONE,J)
            IF(ZQ5.GT.QMAXRT(J)) THEN
              PHUSAT(JJPF+IDONE,J)=PHUSAT(JJPF+IDONE,J)+0.0
            ELSEIF(ZQ5.LT.QMINRT(J)) THEN
              PHUSAT(JJPF+IDONE,J)=PHUSAT(JJPF+IDONE,J)+0.0
            ELSE
              PHUSAT(JJPF+IDONE,J)=PHUSAT(JJPF+IDONE,J)+ZPROF(J,2,JJPF)
            ENDIF
          ENDDO PF_LOOP_QG
        ENDDO QG_LOOP

!*    2.8  O3 Kg/Kg

        O3G_LOOP: DO J=1,NLSAT
          PF_LOOP_O3G: DO JJPF=1,IEND
            ZO35=PO3SAT5(JJPF+IDONE,J)
            IF(ZO35.GT.O3MAXRT(J)) THEN
              PO3SAT(JJPF+IDONE,J)=PO3SAT(JJPF+IDONE,J)+0.0
            ELSEIF(ZO35.LT.O3MINRT(J)) THEN
              PO3SAT(JJPF+IDONE,J)=PO3SAT(JJPF+IDONE,J)+0.0
            ELSE
              PO3SAT(JJPF+IDONE,J)=PO3SAT(JJPF+IDONE,J)+ZPROF(J,3,JJPF)
            ENDIF
          ENDDO PF_LOOP_O3G
        ENDDO O3G_LOOP

!*    2.3  Surface, T2m, q2m, Ts and Ps.
!*         cloud pressure and amount, emissivity
!*         Surface indicators and angles

        PF_LOOP_SG: DO JJPF=1,IEND
          PT2SAT(JJPF+IDONE)=PT2SAT(JJPF+IDONE)+ZPROFS(1,JJPF)
          PH2SAT(JJPF+IDONE)=PH2SAT(JJPF+IDONE)+ZPROFS(2,JJPF)
          PPSSAT(JJPF+IDONE)=PPSSAT(JJPF+IDONE)+ZPROFS(3,JJPF)/100.
          PTSSAT(JJPF+IDONE)=PTSSAT(JJPF+IDONE)+ZPROFSS(1,JJPF)
          PCLDP(JJPF+IDONE)=PCLDP(JJPF+IDONE)+ZPROFCV(1,JJPF)
          PCLDA(JJPF+IDONE)=PCLDA(JJPF+IDONE)+ZPROFCV(2,JJPF)
        ENDDO PF_LOOP_SG

        ICHPF=0
        PF_LOOP_EG: DO JJPF=1,IEND
          DO JCH=1,KNCH(JJPF+IDONE)
            ICHPF=ICHPF+1
            PEMIS(JJPF+IDONE,JCH) = PEMIS(JJPF+IDONE,JCH)+ZEM(ICHPF)
          ENDDO
        ENDDO PF_LOOP_EG

        IDONE=IDONE+IEND
      ENDDO PACKET_LOOP

!*    3.0  Return
!*    ------------------------------------------------------------------

      RETURN
      END SUBROUTINE RADTRAD
