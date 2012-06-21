      SUBROUTINE RADTRTL (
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
!           PZENANG: Satellite Zenith Angle
!           KTIMOB : Time (Not used)
!           KSAT   : NOAA-sateliite id
!           KNCH   : Number of channels to be computed
!           PRCH   : List of channels to be computed
!           KDPROF : First dimension of arrays
!           KPROF  : Actual number of TOVS points
!           PTSAT(etc) : Model values at TOVS locations - perturbations
!           PTSAT5(etc) : Model values at TOVS locations - trajectory
!           PLSSAT : MODEL SURFACE TYPE
!           PEMIS  : Surface emissivity for each channel
!           POZON  : Total column ozone
!           PCLDP  : Cloud top pressure
!           PCLDA  : Cloud amount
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
!     Rose Munro     : 980620 - Alter tests on max/min regr. prof. for new RT
!     Roger Saunders : 980821 - Changes for RTTOV5 interface
!*    ------------------------------------------------------------------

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
     &         PRCH,PEMIS5,PEMIS
      REAL, INTENT(IN), DIMENSION(KDPROF,NLSAT) ::
     &         PTSAT5,PHUSAT5,PO3SAT5
     &        ,PTSAT ,PHUSAT ,PO3SAT
      REAL, INTENT(IN), DIMENSION(KDPROF) ::
     &         PPSSAT5,PTSSAT5,PLSSAT5,PT2SAT5,PH2SAT5
     &        ,PPSSAT ,PTSSAT ,PLSSAT ,PT2SAT, PH2SAT
     &        ,POZON5,PCLDP5,PCLDA5
     &        ,POZON,PCLDP,PCLDA,PZENANG 
     &        ,PALSAT5,PLASAT,PLOSAT,PORSAT5,PSNSAT5,PWSSAT5      
     &        ,PALSAT               ,PORSAT ,PSNSAT ,PWSSAT
      REAL, INTENT(OUT), DIMENSION(KDPROF,NMXTCH) ::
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
      REAL ZT5,ZT,ZQ5,ZQ,ZO3,ZO35,ZLOGQ5,ZLOGQ
      INTEGER INAV,INSAV,INSSV,INCV,INPF,ILENPF,ILEV
      INTEGER I,IPROF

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
            ZT =PTSAT (JJPF+IDONE,J)
            IF(ZT5.GT.TMAXRT(J)) THEN
              ZPROF5(J,1,JJPF)=TMAXRT(J)
              ZPROF (J,1,JJPF)=0.
            ELSEIF(ZT5.LT.TMINRT(J)) THEN
              ZPROF5(J,1,JJPF)=TMINRT(J)
              ZPROF (J,1,JJPF)=0.
            ELSE
              ZPROF5(J,1,JJPF)=ZT5
              ZPROF (J,1,JJPF)=ZT
            ENDIF
          ENDDO PF_LOOP_T
        ENDDO T_LOOP

!*    2.2  Q Kg/Kg

        Q_LOOP: DO J=1,NLSAT
          PF_LOOP_Q: DO JJPF=1,IEND
            ZQ5=PHUSAT5(JJPF+IDONE,J)
            ZQ =PHUSAT (JJPF+IDONE,J)
            IF(ZQ5.GT.QMAXRT(J)) THEN
              ZPROF5(J,2,JJPF)=QMAXRT(J)
              ZPROF (J,2,JJPF)=0.
            ELSEIF(ZQ5.LT.QMINRT(J)) THEN
              ZPROF5(J,2,JJPF)=QMINRT(J)
              ZPROF (J,2,JJPF)=0.
            ELSE
              ZPROF5(J,2,JJPF)=ZQ5
              ZPROF (J,2,JJPF)=ZQ
            ENDIF
          ENDDO PF_LOOP_Q
        ENDDO Q_LOOP

!*    2.3  O3 Kg/Kg

        O3_LOOP: DO J=1,NLSAT
          PF_LOOP_O3: DO JJPF=1,IEND
            ZO35=PO3SAT5(JJPF+IDONE,J)
            ZO3 =PO3SAT(JJPF+IDONE,J)
            IF(ZO35.GT.O3MAXRT(J)) THEN
              ZPROF5(J,3,JJPF)=O3MAXRT(J)
              ZPROF (J,3,JJPF)=0.
            ELSEIF(ZO35.LT.O3MINRT(J)) THEN
              ZPROF5(J,3,JJPF)=O3MINRT(J)
              ZPROF (J,3,JJPF)=0.
            ELSE
              ZPROF5(J,3,JJPF)=ZO35
              ZPROF (J,3,JJPF)=ZO3
            ENDIF
          ENDDO PF_LOOP_O3
        ENDDO O3_LOOP
        
!*    2.4  LWC

        LW_LOOP: DO J=1,NLSAT
          PF_LOOP_LW: DO JJPF=1,IEND
              ZPROF5(J,4,JJPF)=0.0
              ZPROF (J,4,JJPF)=0.0
          ENDDO PF_LOOP_LW
        ENDDO LW_LOOP

!*    2.5  Surface, T2m, q2m, Ts and Ps.
!*         cloud pressure and amount, emissivity
!*         Surface indicators and angles

        PF_LOOP_S: DO JJPF=1,IEND
        
          ZPROFS5(1,JJPF)=PT2SAT5(JJPF+IDONE)
          ZPROFS(1,JJPF)=PT2SAT(JJPF+IDONE)
          ZPROFS5(2,JJPF)=PH2SAT5(JJPF+IDONE)
          ZPROFS(2,JJPF)=PH2SAT(JJPF+IDONE)
          ZPROFS5(3,JJPF)=PPSSAT5(JJPF+IDONE)/100.
          ZPROFS(3,JJPF)=PPSSAT(JJPF+IDONE)/100.
          ZPROFS5(4,JJPF)=1.0 !PUSSAT(JJPF+IDONE)
          ZPROFS(4,JJPF)=0.0 !PUSSAT(JJPF+IDONE)
          ZPROFS5(5,JJPF)=1.0 !PVSSAT(JJPF+IDONE)
          ZPROFS(5,JJPF)=0.0 !PVSSAT(JJPF+IDONE)
          ZPROFSS5(1,JJPF)=PTSSAT5(JJPF+IDONE)
          ZPROFSS(1,JJPF)=PTSSAT(JJPF+IDONE)
          ZPROFCV5(1,JJPF)=500.     ! cloud top pressure
          ZPROFCV(1,JJPF)=0.     ! cloud top pressure
          ZPROFCV5(2,JJPF)=0.0      ! cloud amount
          ZPROFCV(2,JJPF)=0.0      ! cloud amount
  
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

!*    2.4  Set indices of TOVS channels
!*         Perform radtiative transfer calculations

        ICHPF=0
        PF_LOOP_RI: DO JJPF=1,IEND
          DO JCH=1,KNCH(JJPF+IDONE)
            ICHPF=ICHPF+1
            ICHID(ICHPF)=NINT(PRCH(JJPF+IDONE,JCH))
            IPFID(ICHPF)=JJPF
            ZEM5(ICHPF)=PEMIS5(JJPF+IDONE,JCH)   
            ZEM(ICHPF)=PEMIS(JJPF+IDONE,JCH)      
          ENDDO
        ENDDO PF_LOOP_RI
!  
        INAV=4
        INSAV=5
        INSSV=1
        INCV=2 
        INPF=IEND
        ILENPF=NLSAT
        
        CALL RTTOVTL(INPF,ILENPF,INAV,INSAV,INSSV,INCV,
     & ZPPRES,ZANGL,ZANGA,ZANGS,ZANGSA,ZGRODY,ISURF,KSAT,ICHPF,
     & ICHID,IPFID,ZPROF,ZPROFS,ZPROFSS,ZPROFCV,ZEM,ZPROF5,
     & ZPROFS5,ZPROFSS5,ZPROFCV5,ZEM5,ZRAD,ZTB,IFAIL)
!     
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
