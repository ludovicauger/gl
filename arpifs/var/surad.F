      SUBROUTINE SURAD

!**** *SURAD  - Set up all the logistic for TOVS/SATEM cost function
!****           computation in the 3D VAR.

!     Purpose.
!     -------
!           Prepare the logistic parameters needed:
!     (1) For the radiative transfer model used in the computation of
!     TOVS radiances, and its adjoint;
!     (2) For the cost function computation in the radiance space:
!     these are basically the std deviations and correlation describing
!     the statistical structure of radiance errors.
!     (3) Same for SATEM thickness and PWC

!**   Interface.
!**   ---------
!**   *CALL* * SURAD *
!**         The common YOMTVRAD is an implicit output of SURAD because
!**         it contains all these logical parameters, which are needed
!**         in the observation operators for clear radiances (routines
!**         TOVCLR, RADTR and below..., and for thicknesses and PWC in
!**         routine SATEM.

!     Author: Jean Pailleux
!     Date  : 91-01-10


!     Externals.
!     ----------
!              RTSETUP  - SET-UP ROUTINE OF THE RT-CODE
!              SUADVAR  - SET-UP ROUTINE FOR ADVAR
!              GETSATID - GET SATELLITE IDS
!              MATRIXIN - MATRIX INVERSE

!     Modifications
!     -------------
!     Erik Andersson : 91-12-17 Use less chan. over land
!     Erik Andersson : 92-07-15 Thickness and PWC
!     Erik Andersson : 92-08-18 New version of RT-code
!     Erik Andersson : 92-09-17 SATEM thickn. vertical correlations
!     Erik Andersson : 93-03-18 Use SSU
!     Erik Andersson : 94-03-25 Optionally, use NESDIS above 100 hPa
!                               + reduced No of channels
!     Erik Andersson : 95-11-14 Deal with satellite ID in this routine
!                               only. Nowhere else!!
!     Heikki Jarvinen: 96-02-06 Setup ADVAR here
!     Per Unden      : 96-03-11 Set up default sat id:s when <2 present
!     Roger Saunders : 96-07-24 Restructure to allow more than 2 sats
!                               sat id part now done in GETSATID
!     Ph. Caille     : 96-10-08 Let SATEM Lannion in!
!     Erik Andersson : 96-10-16 Manage TOVS data usage through black list
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT   ,NULERR
      USE YOMDIMO  , ONLY : NMXSOBT  ,NMXAREA  ,NOBFNUM  ,NLSAT    ,
     &            NMXTCH   ,NMXTCHU  ,NDZLAY
      USE YOMOBA   , ONLY : MOBDD2
      USE YOMCT0   , ONLY : LCANARI  ,LSCREEN
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMCMDDR , ONLY : NCD2SAI1 ,NCD2SAT1 ,NCD2SAI2 ,NCD2SAT2 ,
     &            NCD2SAI3 ,NCD2SAT3 ,NCD2SAI4 ,NCD2SAT4 ,NCD2SAI5 ,
     &            NCD2SAT5 ,NCD2SAI6 ,NCD2SAT6
      USE YOMTVRAD , ONLY : RADPRE   ,MNRCH    ,MCHNUM   ,VCOINV   ,
     &            MNDZL    ,MDZLNH   ,MDZLNL   ,VDZCOR   ,OERRDZ   ,
     &            MNPWCL   ,MPWCLNH  ,MPWCLNL  ,JPSATID  ,NIDSAT   ,
     &            NIDSATS  ,CIDSAT   ,CIDSATS  ,NJPPF    ,OERRPWCREL,
     &            ORERPWC  ,JPFLAY   ,JPSLAY   ,JPSRET   ,JPSATL
      USE YOMCST   , ONLY : RG
      USE YOMANCS  , ONLY : NMDI

      IMPLICIT LOGICAL (L)


      REAL ZPRTV(NLSAT)
     &    ,ZVCOR(NMXTCH,NMXTCH)
     &    ,ZVCODZ(JPSLAY,JPSLAY,JPSRET)
     &    ,ZERRDZ(JPSLAY,2*JPSRET)
     &    ,ZFCODZ(JPFLAY,JPFLAY)
      SAVE ZVCODZ
      CHARACTER*9  CLMETHOD
      INTEGER IDD2SAT(JPSATID,NOBFNUM)    ! No. of observations for satellite
      INTEGER IDD2SAI(JPSATID,NOBFNUM)    ! sat id in CMA
      INTEGER IDD2TYP(JPSATID,NOBFNUM)    ! sat data type in CMA 
      INTEGER ISAT(JPSATL,2),IFOUND(JPSATID)
      INTEGER INOAAID(5,3),IMETEOID(5,3),IDMSPID(5,3)  ! Output arrays 
      INTEGER IGOESID(5,3),IGMSID(5,3)                ! of satids found

!     ------------------------------------------------------------------

!*       1. SET UP LOGISTIC PARAMETRES FOR TOVS RAD COMPUTATIONS.
!           -----------------------------------------------------

      MNRCH(:,:)=0

!*          1.1 CMA DDR-2 TELLS YOU WHICH SATELLITES EXIST
!*              IN A GIVEN CMA FILE. LOOP TIME SLOTS.
!*              IN FUTURE NEED TO ADD DATA TYPE FROM BUFR MESSAGE
      DO JT=1,NOBFNUM
        IDD2SAI(1,JT)=MOBDD2(NCD2SAI1,JT)    ! BUFR id numbers
        IDD2SAT(1,JT)=MOBDD2(NCD2SAT1,JT)    ! No. of observations
        IDD2TYP(1,JT)=1                      ! Type of sat data (Drasko
        IDD2SAI(2,JT)=MOBDD2(NCD2SAI2,JT)    ! to add this)
        IDD2SAT(2,JT)=MOBDD2(NCD2SAT2,JT)
        IDD2TYP(2,JT)=1                     
        IDD2SAI(3,JT)=MOBDD2(NCD2SAI3,JT)
        IDD2SAT(3,JT)=MOBDD2(NCD2SAT3,JT)
        IDD2TYP(3,JT)=1                       
        IDD2SAI(4,JT)=MOBDD2(NCD2SAI4,JT)
        IDD2SAT(4,JT)=MOBDD2(NCD2SAT4,JT)
        IDD2TYP(4,JT)=1                       
        IDD2SAI(5,JT)=MOBDD2(NCD2SAI5,JT)
        IDD2SAT(5,JT)=MOBDD2(NCD2SAT5,JT)
        IDD2TYP(5,JT)=1                       
        IDD2SAI(6,JT)=MOBDD2(NCD2SAI6,JT)
        IDD2SAT(6,JT)=MOBDD2(NCD2SAT6,JT)
        IDD2TYP(6,JT)=1
        IF(MOD(IDD2SAI(1,JT)/100,10).EQ.0 .AND. 
     &         IDD2SAT(1,JT).NE.0) IDD2SAT(1,JT) = 0
        IF(MOD(IDD2SAI(2,JT)/100,10).EQ.0 .AND. 
     &         IDD2SAT(2,JT).NE.0) IDD2SAT(2,JT) = 0
        IF(MOD(IDD2SAI(3,JT)/100,10).EQ.0 .AND. 
     &         IDD2SAT(3,JT).NE.0) IDD2SAT(3,JT) = 0
        IF(MOD(IDD2SAI(4,JT)/100,10).EQ.0 .AND. 
     &         IDD2SAT(4,JT).NE.0) IDD2SAT(4,JT) = 0
        IF(MOD(IDD2SAI(5,JT)/100,10).EQ.0 .AND. 
     &         IDD2SAT(5,JT).NE.0) IDD2SAT(5,JT) = 0
        IF(MOD(IDD2SAI(6,JT)/100,10).EQ.0 .AND. 
     &         IDD2SAT(6,JT).NE.0) IDD2SAT(6,JT) = 0
      ENDDO

!*          1.2 CALL OF GETSATID WHICH IS THE ROUTINE SETTING UP THE
!*              Satids which are in CMA

      CALL GETSATID(NOBFNUM,NMDI,IDD2SAI,IDD2SAT,IDD2TYP
     &             ,INNOAA,INDMSP,INMET,INGOES,INGMS
     &             ,INOAAID,IDMSPID,IMETEOID,IGOESID,IGMSID)

      WRITE(NULOUT,*) ' ASSIGNED NOAA SATELLITES ',
     &               (INOAAID(JN,1),JN=1,INNOAA)
      WRITE(NULOUT,*) ' ASSIGNED DMSP SATELLITES ',
     &               (IDMSPID(JN,1),JN=1,INDMSP)
      WRITE(NULOUT,*) ' ASSIGNED METEOSAT SATELLITES ',
     &               (IMETEOID(JN,1),JN=1,INMET)
      WRITE(NULOUT,*) ' ASSIGNED GOES SATELLITES ',
     &               (IGOESID(JN,1),JN=1,INGOES)
      WRITE(NULOUT,*) ' ASSIGNED GMS SATELLITES ',
     &               (IGMSID(JN,1),JN=1,INGMS)

      NIDSAT(:)=0
      DO JN=1,INNOAA
        NIDSAT(JN) = INOAAID(JN,2)
        WRITE(CIDSAT(JN,1),'(I8)') INOAAID(JN,1)
        WRITE(CIDSAT(JN,2),'(I8)') INOAAID(JN,2)
      ENDDO

      WRITE(NULOUT,*) ' INITIALISING ',INNOAA
     &  ,' NOAA SATELLITES: ',
     & (NIDSAT(JN),CIDSAT(JN,1),CIDSAT(JN,2),'  ',JN=1,INNOAA)

!*          1.3 CALL OF RTSETUP WHICH IS THE ROUTINE SETTING UP THE
!*              CONSTANTS FOR THE RADIATIVE TRANSFER CODE AND CALLS
!*              to ROUTINES TO set satellite specific parameters 
!*              Could add METEOSAT, GOES, SSM/I setup routines here....      

      IF(LECMWF) THEN
        IF(LSCREEN) THEN
          CALL SUADVAR(INLEV,ZPRTV,INNOAA,NIDSAT,NJPPF)! TOVS 1DVAR setup
        ELSE
          CALL RTSETUP(INNOAA,NIDSAT,INLEV,ZPRTV)
        ENDIF
        WRITE(NULOUT,*) ' SURAD NJPPF= ',NJPPF

        IF(INLEV.NE.NLSAT) THEN
          WRITE(NULERR,'('' INLEV = '',I10,2X
     &     ,''IS INCONSISTENT WITH NLSAT = '',I10)') INLEV,NLSAT
          CALL ABOR1('SURAD: INLEV IS INCONSISTENT WITH NLSAT')
        ELSE
          RADPRE(1:NLSAT) = ZPRTV(1:NLSAT)
        ENDIF
      ELSE
        INLEV=NLSAT
        RADPRE(:)=0.
      ENDIF

!*          1.4 REPEAT FOR OLD-STYLE SATEM SAT ID

      ISAT(1:5,1)=(/235,236,237,239,038/)
      ISAT(1:5,2)=(/ 10, 11, 12, 14, 14/)
      INSATEM=0
      IFOUND(:)=0
      DO JT=1,NOBFNUM
        DO JS=1,6
          IX=ISRCHEQ(JPSATL,ISAT(1,1),1,IDD2SAI(JS,JT))
          IXF=ISRCHEQ(JPSATID,IFOUND,1,IX)
          IN=IDD2SAT(JS,JT)
          IF(IX.LE.JPSATL .AND. IN.NE.NMDI .AND. IN.GT.0
     &      .AND. INSATEM.LT.JPSATID .AND. IXF.GT.JPSATID) THEN
            INSATEM=INSATEM+1
            IFOUND(INSATEM)=IX
          ENDIF
        ENDDO
      ENDDO
      WRITE(CIDSATS(1),'(I8)') ISAT(1,1)
      WRITE(CIDSATS(2),'(I8)') ISAT(2,1)
      DO JN=1,INSATEM
        NIDSATS(JN)=MOD(ISAT(IFOUND(JN),2),100)
        WRITE(CIDSATS(JN),'(I8)') ISAT(IFOUND(JN),1)
        IF ( CIDSATS(JN)(6:6).EQ.' ' ) CIDSATS(JN)(6:6) = '0'
      ENDDO
      WRITE(NULOUT,*) ' INITIALISING ',INSATEM
     &  ,' NOAA SATEM SATELLITES: ',
     & (NIDSATS(JN),CIDSATS(JN),' ',JN=1,INSATEM)

      IF ( LCANARI ) RETURN

!     ------------------------------------------------------------------

!*       2. SET UP LOGISTIC PARAMETRES FOR TOVS RAD COST FUNCTIONS
!           ------------------------------------------------------

!*          2.1. LIST OF TOVS CHANNELS (NOT ALL WILL BE USED)

      MNRCH(1,1)=19
      MCHNUM(1:MNRCH(1,1),1,1)=
     &   (/1,2,3,4,5,6,7,10,11,12,13,14,15,22,23,24,25,26,27/)

!*  All other areas, same as first area.

      DO JAREA=1,NMXAREA
        DO JS=1,NMXSOBT
          IF(JS.EQ.1 .AND. JAREA.EQ.1) CYCLE
          MNRCH(JS,JAREA)=MNRCH(1,1)
          DO JCH=1,MNRCH(JS,JAREA)
            MCHNUM(JCH,JS,JAREA) = MCHNUM(JCH,1,1)
          ENDDO
        ENDDO
      ENDDO

      WRITE(NULOUT,*) ' LIST OF TOVS CHANNELS: '
      DO JAREA = 1,NMXAREA
        DO JS= 1,NMXSOBT
          WRITE(NULOUT,'(1x,3(A,I3),A,25I3)')
     &     ' NO: ',MNRCH(JS,JAREA)
     &    ,' AREA: ',JAREA,' SUB-TYPE: ',JS
     &    ,' CHAN: ',(MCHNUM(JCH,JS,JAREA),JCH=1,MNRCH(JS,JAREA))
          IF(MNRCH(JS,JAREA).GT.NMXTCHU)
     &      CALL ABOR1('SURAD:TOO MANY TOVS CHANNELS!') 
        ENDDO
      ENDDO

!*          2.2  INTERCHANNEL CORRELATION MATRICES FOR
!*               RAD OBS ERRORS (BRIGHTNESS TEMPERATURES).

!   IDENTITY MATRIX FOR INTERCHANNEL CORRELATION MATRIX (FOR ALL
!   TOVS CATEGORIES) TO START WITH.
      ZVCOR(:,:)=0.
      DO JCH = 1,NMXTCH
        ZVCOR(JCH,JCH) = 1.
      ENDDO

      CLMETHOD = 'CHOLESKI'
      LLCHECK  = .FALSE.

      DO JAREA = 1,NMXAREA
        DO JS= 1,NMXSOBT

          DO JCH = 1,MNRCH(JS,JAREA)
            ICH=MCHNUM(JCH,JS,JAREA)
            DO JCHB= 1,MNRCH(JS,JAREA)
              ICHB=MCHNUM(JCHB,JS,JAREA)
              VCOINV(JCH,JCHB,JS,JAREA) = ZVCOR(ICH,ICHB)
            ENDDO
          ENDDO

          IF(MNRCH(JS,JAREA).NE.0) THEN
            CALL MATRIXIN(CLMETHOD,LLCHECK,VCOINV(1,1,JS,JAREA)
     &       ,MNRCH(JS,JAREA),NMXTCHU,0.00000001)
          ENDIF

        ENDDO
      ENDDO

!*    ------------------------------------------------------------------

!*       3. SET UP LOGISTIC PARAMETRES FOR SATEM DZ COST FUNCTIONS
!           ------------------------------------------------------

!*          3.1. WHAT LAYERS TO USE.
!*               First French OI, then ECMWF and French 3D-Var.
      IF(NDZLAY.EQ.JPFLAY) THEN
        DO JAREA = 1,NMXAREA
          DO JS = 1,NMXSOBT
            MNDZL(JS,JAREA) = NDZLAY

            MDZLNH(1:14,JS,JAREA)=
     &        (/ 1000, 2000, 3000, 5000, 7000,10000,15000,20000,25000
     &         ,30000,40000,50000,70000, 85000/)
            MDZLNL(1:14,JS,JAREA)=
     &        (/ 2000, 3000, 5000, 7000,10000,15000,20000,25000,30000
     &         ,40000,50000,70000,85000,100000/)
          ENDDO
        ENDDO
      ELSEIF(LECMWF) THEN
!*  Details of data usage decided by blacklist file
        MNDZL(1,1) = JPSLAY
        MDZLNH(1:JPSLAY,1,1)=
     &    (/ 1000, 3000, 5000,10000,30000,50000, 70000/)
        MDZLNL(1:JPSLAY,1,1)=
     &    (/ 3000, 5000,10000,30000,50000,70000,100000/)

        DO JAREA = 1,NMXAREA
          DO JS = 1,NMXSOBT
            IF(JS.EQ.1 .AND. JAREA.EQ.1) CYCLE
            MNDZL(JS,JAREA)=MNDZL(1,1)
            DO JLAY=1,MNDZL(JS,JAREA)
              MDZLNH(JLAY,JS,JAREA) = MDZLNH(JLAY,1,1)
              MDZLNL(JLAY,JS,JAREA) = MDZLNL(JLAY,1,1)
            ENDDO
          ENDDO
        ENDDO
      ELSE
        DO JAREA = 1,NMXAREA
          IF(MOD(JAREA,2).NE.0) THEN
!*  SATEM over sea, all layers, French 3D-Var
            DO JS = 1,NMXSOBT
              MNDZL(JS,JAREA) = JPSLAY
              MDZLNH(1:JPSLAY,JS,JAREA)=
     &          (/ 1000, 3000, 5000,10000,30000,50000, 70000/)
              MDZLNL(1:JPSLAY,JS,JAREA)=
     &          (/ 3000, 5000,10000,30000,50000,70000,100000/)
            ENDDO
          ELSE
!*  SATEM over land, three layers, French 3D-Var
            DO JS = 1,NMXSOBT
              MNDZL(JS,JAREA) = 3
              MDZLNH(1:3,JS,JAREA)=(/ 1000, 3000, 5000/)
              MDZLNL(1:3,JS,JAREA)=(/ 3000, 5000,10000/)
            ENDDO
          ENDIF
        ENDDO
      ENDIF

      WRITE(NULOUT,*) ' NO. OF SATEM THICKNESS LAYERS TO BE USED: '
      DO JS= 1,NMXSOBT
        DO JAREA = 1,NMXAREA
          WRITE(NULOUT,'(1x,3(A,I3),A,7(I4,A,I4,A))')
     &       ' NO: ',MNDZL(JS,JAREA)
     &      ,' AREA: ',JAREA,' SUB-TYPE: ',JS
     &      ,' LAYER: ',(MDZLNH(JLAY,JS,JAREA)/100,'/'
     &          ,MDZLNL(JLAY,JS,JAREA)/100,','
     &          ,JLAY=1,MNDZL(JS,JAREA))
          IF(MNDZL(JS,JAREA).GT.NDZLAY)
     &       CALL ABOR1('SURAD: TOO MANY SATEM LAYERS!')
        ENDDO
      ENDDO

!*          3.2  VERTICAL CORRELATION MATRICES FOR DZ
!                CORRELATIONS TAKEN FROM OI (SUBROUTINE SETERR)


!*          3.20  JUST IDENTITY TO START WITH

      VDZCOR(:,:,:,:) = 0.
      DO JLAY = 1,NDZLAY
        VDZCOR(JLAY,JLAY,:,:) = 1.
      ENDDO

!*          3.21  SATEM 7-LAYER CLEAR AIR VERTICAL CORRELATIONS

      DATA
     & ((ZVCODZ(I,J,1),I=JPSLAY,1,-1),J=JPSLAY,1,-1)/
     & 1.00, 0.22,-0.18, 0.00, 0.00, 0.00, 0.00,
     & 0.22, 1.00, 0.27, 0.00, 0.00, 0.00, 0.00,
     & -0.18, 0.27, 1.00,-0.16, 0.16, 0.00, 0.00,
     & 0.00, 0.00,-0.16, 1.00, 0.00, 0.15, 0.00,
     & 0.00, 0.00, 0.16, 0.00, 1.00, 0.00, 0.00,
     & 0.00, 0.00, 0.00, 0.15, 0.00, 1.00, 0.27,
     & 0.00, 0.00, 0.00, 0.00, 0.00, 0.27, 1.00/

!*          3.22  SATEM 7-LAYER CLOUDY AIR VERTICAL CORRELATIONS

      DATA
     & ((ZVCODZ(I,J,2),I=JPSLAY,1,-1),J=JPSLAY,1,-1)/
     & 1.00, 0.22,-0.34, 0.00, 0.00, 0.00, 0.00,
     & 0.22, 1.00, 0.22,-0.25, 0.00, 0.00, 0.00,
     & -0.34, 0.22, 1.00,-0.29, 0.00, 0.00, 0.00,
     & 0.00,-0.25,-0.29, 1.00, 0.00, 0.20, 0.00,
     & 0.00, 0.00, 0.00, 0.00, 1.00, 0.00, 0.00,
     & 0.00, 0.00, 0.00, 0.20, 0.00, 1.00, 0.27,
     & 0.00, 0.00, 0.00, 0.00, 0.00, 0.27, 1.00/

!*          3.23  SATEM 7-LAYER MICROWAVE VERTICAL CORRELATIONS

      DATA
     & ((ZVCODZ(I,J,3),I=JPSLAY,1,-1),J=JPSLAY,1,-1)/
     & 1.00, 0.22,-0.34, 0.00, 0.00, 0.00, 0.00,
     & 0.22, 1.00, 0.22,-0.25, 0.00, 0.00, 0.00,
     & -0.34, 0.22, 1.00,-0.29, 0.00, 0.00, 0.00,
     & 0.00,-0.25,-0.29, 1.00, 0.00, 0.20, 0.00,
     & 0.00, 0.00, 0.00, 0.00, 1.00, 0.00, 0.00,
     & 0.00, 0.00, 0.00, 0.20, 0.00, 1.00, 0.27,
     & 0.00, 0.00, 0.00, 0.00, 0.00, 0.27, 1.00/

!*          3.21  SATEM 14-LAYER VERTICAL CORRELATIONS (PROVISOIRE)

      IF(NDZLAY.EQ.JPFLAY)THEN
        ZRR=0.2
        WRITE(0,*) '    '
        WRITE(0,*) '  MATRICE DE CORRELATIONS VERTICALES D ERREUR ',
     &             ' D OBS POUR LES SATEMs '
        WRITE(0,*) '    '
        DO JL1=1,JPFLAY
          ZM1=LOG( SQRT( REAL( MDZLNL(JL1,1,1) * MDZLNH(JL1,1,1))))
          DO JL2=1,JL1
            ZM2=LOG( SQRT( REAL( MDZLNL(JL2,1,1) * MDZLNH(JL2,1,1))))
            ZM12=ABS(ZM1-ZM2)
            ZFCODZ(JL1,JL2)=EXP(-ZM12/ZRR)
            ZFCODZ(JL2,JL1)=ZFCODZ(JL1,JL2)
          ENDDO
          WRITE(0,1009) MDZLNH(JL1,1,1)/100,'-',MDZLNL(JL1,1,1)/100,
     &     (ZFCODZ(JL1,JL2),JL2=1,JL1)
        ENDDO
        WRITE(0,*) '    '
        WRITE(0,1008) (MDZLNH(JL2,1,1)/100,JL2=1,JPFLAY)
        WRITE(0,1008) (MDZLNL(JL2,1,1)/100,JL2=1,JPFLAY)
        WRITE(0,*) '    '
      ENDIF
 1009 FORMAT(1X,I3,A1,I4,1X,14(1X,F4.2))
 1008 FORMAT(10X,14(1X,I4))

!*          3.25  REPLACE WITH NUMBERS FROM DATA STATEMENT

      DO JAREA = 1,NMXAREA
        DO JS= 1,JPSRET
          DO JLAY = 1,MNDZL(JS,JAREA)
            ILAY=JLAY
            DO JLAYB= 1,MNDZL(JS,JAREA)
              ILAYB=JLAYB
              IF(NDZLAY.EQ.JPSLAY .OR. LSCREEN) THEN
                VDZCOR(JLAY,JLAYB,JS,JAREA) = ZVCODZ(ILAY,ILAYB,JS)
              ELSEIF(NDZLAY.EQ.JPFLAY)THEN
                VDZCOR(JLAY,JLAYB,JS,JAREA) = ZFCODZ(ILAY,ILAYB)
              ENDIF
            ENDDO
          ENDDO
        ENDDO
      ENDDO

!*          3.3  SATEM DZ OBSERVATION ERRORS (In meters)
!                THESE WERE TAKEN FROM OI (SUBROUTINE SETERR) AND THEY
!                ARE SET HERE (NOT IN COH) BECAUSE THIS IS WHERE THE
!                SATEM LAYERS ARE DEFINED

!*               1 - NESDIS 7-LAYER CLEAR AIR ERRORS
!*               2 - NESDIS 7-LAYER CLOUDY ERRORS
!*               3 - NESDIS 7-LAYER MICROWAVE ERRORS
!*               4 - 1D-VAR 7-LAYER CLEAR AIR ERRORS
!*               5 - 1D-VAR 7-LAYER CLOUDY ERRORS
!*               6 - 1D-VAR 7-LAYER MICROWAVE ERRORS

      DATA
     & (ZERRDZ(I,1),I=JPSLAY,1,-1)
     &     /27.00,17.00,25.00,53.00,33.00,36.00,74.00/
     &,(ZERRDZ(I,2),I=JPSLAY,1,-1)
     &     /33.00,20.00,31.00,56.00,33.00,36.00,74.00/
     &,(ZERRDZ(I,3),I=JPSLAY,1,-1)
     &     /33.00,20.00,31.00,56.00,33.00,36.00,74.00/
     &,(ZERRDZ(I,4),I=JPSLAY,1,-1)
     &     / 8.81, 7.70,13.23,19.62,33.00,36.00,74.00/
     &,(ZERRDZ(I,5),I=JPSLAY,1,-1)
     &     / 9.53, 8.39,13.61,20.22,33.00,36.00,74.00/
     &,(ZERRDZ(I,6),I=JPSLAY,1,-1)
     &     /12.77,11.70,18.31,22.86,33.00,36.00,74.00/

!*          3.3.1 COPY DZ OBSERVATION ERRORS TO yomtvrad.h
!*                Convert to geopotential units.

      IF(NDZLAY.EQ.JPSLAY .OR. LSCREEN) THEN
        DO JRET = 1,2*JPSRET
          DO JLAY = 1,JPSLAY
            OERRDZ(JLAY,JRET)=ZERRDZ(JLAY,JRET)*RG
          ENDDO
        ENDDO
      ENDIF

!*          3.3.2 PWC OBSERVATION ERRORS IN yomtvrad.h
!                 OERRPWCREL=15% times Saturation PWC (see PWCOERR)
!                 ORERPWC= round off error

      OERRPWCREL=0.15
      ORERPWC=0.5

!*    ------------------------------------------------------------------

!*       4. SET UP LOGISTIC PARAMETRES FOR SATEM PWC COST FUNCTIONS
!           ------------------------------------------------------

!*          4.1. WHAT LAYERS TO USE.
      DO JAREA = 1,NMXAREA
        IF(LSCREEN .OR. LECMWF) THEN
          DO JS = 1,NMXSOBT
            MNPWCL(JS,JAREA) = 3
            MPWCLNH(1:3,JS,JAREA) =(/ 30000, 50000, 70000 /)
            MPWCLNL(1:3,JS,JAREA) =(/ 50000, 70000,100000 /)
          ENDDO
        ELSE
          DO JS = 1,NMXSOBT
            MNPWCL(JS,JAREA) = 0
          ENDDO
        ENDIF
      ENDDO

      WRITE(NULOUT,*) ' NO. OF SATEM PWC LAYERS TO BE USED: '
      DO JS= 1,NMXSOBT
        DO JAREA = 1,NMXAREA
          WRITE(NULOUT,'(1x,3(A,I3),A,7(I4,A,I4,A))')
     &       ' NO: ',MNPWCL(JS,JAREA)
     &      ,' AREA: ',JAREA,' SUB-TYPE: ',JS
     &      ,' LAYER: ',(MPWCLNH(JLAY,JS,JAREA)/100,'/'
     &          ,MPWCLNL(JLAY,JS,JAREA)/100,','
     &          ,JLAY=1,MNPWCL(JS,JAREA))

          IF(MNPWCL(JS,JAREA).GT.JPSLAY)
     &       CALL ABOR1('SURAD:TOO MANY PWC LAYERS!') 
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SURAD
