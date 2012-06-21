      SUBROUTINE SUSWN (KTSW,KSW)

!**** *SUSW*   - INITIALIZE COMMON YOESW

!     PURPOSE.
!     --------
!           INITIALIZE YOESW, THE COMMON THAT CONTAINS COEFFICIENTS
!           NEEDED TO RUN THE SHORTWAVE RADIATION SUBROUTINES

!**   INTERFACE.
!     ----------
!        *CALL* *SUSW

!        EXPLICIT ARGUMENTS :
!        --------------------
!        NONE

!        IMPLICIT ARGUMENTS :
!        --------------------
!        COMMON YOESW

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS

!     AUTHOR.
!     -------
!        JEAN-JACQUES MORCRETTE *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 88-12-15
!        97-04-16 JJ Morcrette  2 and 4 interval spectral resolution

!     ------------------------------------------------------------------

      USE YOMCST   , ONLY : RG
      USE YOERAD   , ONLY : NTSW     ,LONEWSW
      USE YOESW    , ONLY : APAD     ,BPAD     ,RRAY     ,RSUN     ,
     &            RPDH1    ,RPDU1    ,RPNH     ,RPNU     ,RSWCE    ,
     &            RSWCP    ,RTDH2O   ,RTDUMG   ,RTH2O    ,RTUMG    ,
     &            D        ,RROMA    ,RROMB    ,RRASY    ,RHSRA    ,
     &            RHSRB    ,RHSRC    ,RHSRD    ,RHSRE    ,RHSRF    ,
     &            RHSRTA   ,RHSRTB   ,RSNOALB  ,RSNOMEL  ,RWEIGS   ,
     &            RWEIGV

      IMPLICIT LOGICAL (L)

!     ----------------------------------------------------------------
      REAL ZAPAD2(2,3,7)  , ZBPAD2(2,3,7)  , ZD2(2,3)
     &  ,  ZRAY2(2,6)     , ZSUN2(2)       , ZSWCE2(2)  ,   ZSWCP2(2)
     &  ,  ZSNAL2(2)      , ZSNML2(2)      , ZWEIS2(2)  ,   ZWEIV2(2)
     &  ,  ZROMA2(2)      , ZROMB2(2)      , ZRASY2(2)
     &  ,  ZRA2(2)        , ZRB2(2)        , ZRC2(2)
     &  ,  ZRD2(2)        , ZRE2(2)        , ZRF2(2)
     
      REAL ZAPAD4(4,3,7)  , ZBPAD4(4,3,7)  , ZD4(4,3)
     &  ,  ZRAY4(4,6)     , ZSUN4(4)       , ZSWCE4(4)  ,   ZSWCP4(4)
     &  ,  ZSNAL4(4)      , ZSNML4(4)      , ZWEIS4(4)  ,   ZWEIV4(4)
     &  ,  ZROMA4(4)      , ZROMB4(4)      , ZRASY4(4)
     &  ,  ZRA4(4)        , ZRB4(4)        , ZRC4(4)
     &  ,  ZRD4(4)        , ZRE4(4)        , ZRF4(4)
      
!     ----------------------------------------------------------------

!*        1.  CLEAR-SKY ABSORPTION COEFFICIENTS FOR N SPECTRAL INTERVALS
!             --------------------------------------------------------


!     ----------------------------------------------------------------

!*        1.1  COEFFICIENTS FOR TWO SPECTRAL INTERVALS
!              ---------------------------------------


!* DERIVED FROM HITRAN APRIL 1992 with LOWTRAN P AND T SCALING
!       H2O:  Pref=1000hPa, Tref=296K, Pdep=0.9
!       UMG:  Pref=1000hPa, Tref=296K, Pdep=0.75 (CO2+N2O+CO+CH4+O2)
!       O3 :  unchanged in interval 1, from HITRAN 92 in interval 4

      ZTDH2IS = 0.450
      ZTDU2IS = 0.375
      ZTH2IS  = 296.
      ZTU2IS  = 296.
      ZPDH2IS = 0.90
      ZPDU2IS = 0.75
      ZPRH2IS = 100000.
      ZPRU2IS = 100000.

!* 1st spectral interval: U.V. and Visible (0.25 - 0.69 Micron)

      ZSUN2(1) = 0.459760

      ZD2(1,:)= (/ 0.000000000, 0.000000000, 0.000000000 /)

      ZAPAD2(1,1:3,1:7) = RESHAPE((/
     & 0.184678379E+06, 0.715303869E+01, 0.925887084E-04,
     & 0.553080884E+05, 0.219386847E+03, 0.129353723E-01,
     & 0.248143712E+04, 0.830001089E+03, 0.800821928E+00,
     & 0.000000000E-00, 0.000000000E-00, 0.242715973E+02,
     & 0.000000000E-00, 0.000000000E-00, 0.878331486E+02,
     & 0.000000000E-00, 0.000000000E-00, 0.191559725E+02,
     & 0.000000000E-00, 0.000000000E-00, 0.000000000E+00 /)
     & ,(/3,7/))

      ZBPAD2(1,1:3,1:7) = RESHAPE((/
     & 0.184678379E+06, 0.715303869E+01, 0.925887084E-04,
     & 0.555188347E+05, 0.219441875E+03, 0.131812683E-01,
     & 0.253257443E+04, 0.831119997E+03, 0.812706117E+00,
     & 0.100000000E+01, 0.100000000E+01, 0.249863591E+02,
     & 0.000000000E-00, 0.000000000E-00, 0.931071925E+02,
     & 0.000000000E-00, 0.000000000E-00, 0.252233437E+02,
     & 0.000000000E-00, 0.000000000E-00, 0.100000000E+01 /)
     & ,(/3,7/))

      ZRAY2(1,:)= (/
     & .428937E-01, .890743E+00,-.288555E+01,
     & .522744E+01,-.469173E+01, .161645E+01/)

      ZSWCE2(1) = 0.
      ZSWCP2(1) = 0.

!     ----------------------------------------------------------------

!* Near-Infrared (0.69 - 4.0 Microns) is not sub-divided

!     ----------------------------------------------------------------

!* 0.68 - 4.00 Micron

      ZSUN2(2) = 0.540240

      ZD2(2,:)= (/ 0.000000000, 0.000000000, 0.000000000/)

      ZAPAD2(2,1:3,1:7) = RESHAPE((/
     & 0.577160808E-06, 0.422874202E-09, 0.932012720E+02,
     & 0.681760991E-02, 0.257499477E-05, 0.437866983E+03,
     & 0.502416370E+01, 0.349570458E-02, 0.000000000E-00,
     & 0.209771270E+03, 0.917758876E+00, 0.000000000E-00,
     & 0.644493139E+03, 0.327669989E+02, 0.000000000E-00,
     & 0.120654163E+03, 0.874155115E+02, 0.000000000E-00,
     & 0.000000000E+00, 0.000000000E+00, 0.000000000E+00 /)
     & ,(/3,7/))

      ZBPAD2(2,1:3,1:7) = RESHAPE((/
     & 0.577160808E-06, 0.422874202E-09, 0.932012720E+02,
     & 0.682595589E-02, 0.257567242E-05, 0.439078599E+03,
     & 0.508797283E+01, 0.349912408E-02, 0.100000000E+01,
     & 0.223901000E+03, 0.920770481E+00, 0.000000000E+00,
     & 0.770640908E+03, 0.330990960E+02, 0.000000000E+00,
     & 0.186812480E+03, 0.903249595E+02, 0.000000000E+00,
     & 0.100000000E+01, 0.100000000E+01, 0.000000000E+00 /)
     & ,(/3,7/))

      ZRAY2(2,:)= (/
     & .697200E-02, .173297E-01,-.850903E-01,
     & .248261E+00,-.302031E+00, .129662E+00/)

      ZSWCE2(2) = 0.
      ZSWCP2(2) = 0.

!=====================================================================

!*        1.2  COEFFICIENTS FOR FOUR SPECTRAL INTERVALS
!              ----------------------------------------


!* DERIVED FROM HITRAN APRIL 1992 with LOWTRAN P AND T SCALING
!       H2O:  Pref=1000hPa, Tref=296K, Pdep=0.9
!       UMG:  Pref=1000hPa, Tref=296K, Pdep=0.75 (CO2+N2O+CO+CH4+O2)
!       O3 :  unchanged in interval 1, from HITRAN 92 in interval 4

      ZTDH4IS = 0.450
      ZTDU4IS = 0.375
      ZTH4IS  = 296.
      ZTU4IS  = 296.
      ZPDH4IS = 0.90
      ZPDU4IS = 0.75
      ZPRH4IS = 100000.
      ZPRU4IS = 100000.

!* 1st spectral interval: U.V. and Visible (0.25 - 0.69 Micron)

      ZSUN4(1) = 0.459760

      ZD4(1,:)= (/ 0.000000000, 0.000000000, 0.000000000 /)

      ZAPAD4(1,1:3,1:7) = RESHAPE((/
     & 0.184678379E+06, 0.715303869E+01, 0.925887084E-04,
     & 0.553080884E+05, 0.219386847E+03, 0.129353723E-01,
     & 0.248143712E+04, 0.830001089E+03, 0.800821928E+00,
     & 0.000000000E-00, 0.000000000E-00, 0.242715973E+02,
     & 0.000000000E-00, 0.000000000E-00, 0.878331486E+02,
     & 0.000000000E-00, 0.000000000E-00, 0.191559725E+02,
     & 0.000000000E-00, 0.000000000E-00, 0.000000000E+00 /)
     & ,(/3,7/))

      ZBPAD4(1,1:3,1:7) = RESHAPE((/
     & 0.184678379E+06, 0.715303869E+01, 0.925887084E-04,
     & 0.555188347E+05, 0.219441875E+03, 0.131812683E-01,
     & 0.253257443E+04, 0.831119997E+03, 0.812706117E+00,
     & 0.100000000E+01, 0.100000000E+01, 0.249863591E+02,
     & 0.000000000E-00, 0.000000000E-00, 0.931071925E+02,
     & 0.000000000E-00, 0.000000000E-00, 0.252233437E+02,
     & 0.000000000E-00, 0.000000000E-00, 0.100000000E+01 /)
     & ,(/3,7/))

      ZRAY4(1,:)= (/
     & .428937E-01, .890743E+00,-.288555E+01,
     & .522744E+01,-.469173E+01, .161645E+01/)

      ZSWCE4(1) = 0.
      ZSWCP4(1) = 0.

!     ----------------------------------------------------------------

!* Near-Infrared (0.69 - 4.0 Microns) is sub-divided into:

!     ----------------------------------------------------------------

!* 0.69 - 1.19 Micron

      ZSUN4(2) = 0.326158

      ZD4(2,:)= (/ 0.000000000, 0.000000000, 1.000000000 /)

      ZAPAD4(2,1:3,1:7) = RESHAPE((/
     & 0.690730834E-02, 0.863790752E-03, 0.000000000E+00,
     & 0.151704275E+01, 0.448762291E+00, 0.000000000E+00,
     & 0.751477543E+02, 0.332530367E+02, 0.000000000E+00,
     & 0.759770236E+03, 0.190914146E+03, 0.000000000E+00,
     & 0.109800326E+04, 0.000000000E+00, 0.000000000E+00,
     & 0.148407574E+03, 0.000000000E+00, 0.000000000E+00,
     & 0.000000000E+00, 0.000000000E+00, 0.000000000E+00 /)
     & ,(/3,7/))

      ZBPAD4(2,1:3,1:7) = RESHAPE((/
     & 0.690730834E-02, 0.863790752E-03, 1.000000000E+00,
     & 0.151954406E+01, 0.448948107E+00, 0.000000000E+00,
     & 0.756512527E+02, 0.333186750E+02, 0.000000000E+00,
     & 0.779384997E+03, 0.192727216E+03, 0.000000000E+00,
     & 0.121113108E+04, 0.100000000E+01, 0.000000000E+00,
     & 0.207678436E+03, 0.000000000E+00, 0.000000000E+00,
     & 0.100000000E+01, 0.000000000E+00, 0.000000000E+00 /)
     & ,(/3,7/))

      DATA (ZRAY4(2,K),K=1,6) /
     & .164261E-01, .000000E+00, .000000E+00,
     & .000000E+00, .000000E+00, .000000E+00/

      ZSWCE4(2) = 0.
      ZSWCP4(2) = 0.

!     ----------------------------------------------------------------

!* 1.19 - 2.38 Microns

      ZSUN4(3) = 0.180608

      ZD4(3,:)= (/ 0.000000000, 0.000000000, 1.000000000 /)

      ZAPAD4(3,1:3,1:7) = RESHAPE((/
     & 0.837531303E-05, 0.657978575E-02, 0.000000000E+00,
     & 0.173886341E-01, 0.752617872E+00, 0.000000000E+00,
     & 0.518852799E+01, 0.158209734E+02, 0.000000000E+00,
     & 0.159078416E+03, 0.410274915E+02, 0.000000000E+00,
     & 0.493273523E+03, 0.000000000E+00, 0.000000000E+00,
     & 0.102567293E+03, 0.000000000E+00, 0.000000000E+00,
     & 0.000000000E+00, 0.000000000E+00, 0.000000000E+00 /)
     & ,(/3,7/))

      ZBPAD4(3,1:3,1:7) = RESHAPE((/
     & 0.837531303E-05, 0.657978575E-02, 1.000000000E+00,
     & 0.174882536E-01, 0.753752065E+00, 0.000000000E+00,
     & 0.534536580E+01, 0.159286262E+02, 0.000000000E+00,
     & 0.180351767E+03, 0.424278450E+02, 0.000000000E+00,
     & 0.673126838E+03, 0.100000000E+01, 0.000000000E+00,
     & 0.182718543E+03, 0.000000000E+00, 0.000000000E+00,
     & 0.100000000E+01, 0.000000000E+00, 0.000000000E+00 /)
     & ,(/3,7/))

      ZRAY4(3,:)= (/
     & .180438E-02, .000000E+00, .000000E+00,
     & .000000E+00, .000000E+00, .000000E+00/)

      ZSWCE4(3) = 0.
      ZSWCP4(3) = 0.

!     ----------------------------------------------------------------

!* 2.38 - 4.00 Microns

      ZSUN4(4) = 0.033474

      ZD4(4,:)= (/ 0.000000000, 0.000000000, 0.000000000 /)

      ZAPAD4(4,1:3,1:7) = RESHAPE((/
     & 0.122118185E-06, 0.364233560E-10, 0.263068898E+02,
     & 0.154042531E-02, 0.217340835E-06, 0.146425875E+03,
     & 0.141152193E+01, 0.292623386E-03, 0.860137809E+02,
     & 0.685368761E+02, 0.797100631E-01, 0.000000000E+00,
     & 0.216522281E+03, 0.319103672E+01, 0.000000000E+00,
     & 0.421228746E+02, 0.110530283E+02, 0.000000000E+00,
     & 0.000000000E+00, 0.000000000E+00, 0.000000000E+00 /)
     & ,(/3,7/))

      ZBPAD4(4,1:3,1:7) = RESHAPE((/
     & 0.122118185E-06, 0.364233560E-10, 0.263068898E+02,
     & 0.156287582E-02, 0.218265806E-06, 0.152569217E+03,
     & 0.156994562E+01, 0.297085917E-03, 0.976791971E+02,
     & 0.102304103E+03, 0.834253403E-01, 0.100000000E+01,
     & 0.475479878E+03, 0.358290002E+01, 0.000000000E+00,
     & 0.188714799E+03, 0.139206164E+02, 0.000000000E+00,
     & 0.100000000E+01, 0.100000000E+01, 0.000000000E+00 /)
     & ,(/3,7/))

      ZRAY4(4,:)= (/
     & .136020E-03, .000000E+00, .000000E+00,
     & .000000E+00, .000000E+00, .000000E+00/)

      ZSWCE4(4) = 0.
      ZSWCP4(4) = 0.

!=====================================================================

!*    2.2   SPECTRAL ALBEDO OF SNOW
!           Fresh and Melting Snow (Warren, 1982)

      ZSNAL2(1:2)= (/ 0.920, 0.537 /)
      ZSNML2(1:2)= (/ 0.860, 0.432 /)
      
      ZSNAL4(1:4)= (/ 0.920, 0.798 , 0.159, 0.010 /)
      ZSNML4(1:4)= (/ 0.860, 0.664 , 0.092, 0.010 /)

!     ----------------------------------------------------------------

!*    2.3   WEIGHTS FOR SPECTRAL ALBEDO OF SOIL AND VEGETATION
!           a la Briegleb and Ramanathan (1982)

      ZWEIS2(1:2)= (/ 1., 2. /)
      ZWEIV2(1:2)= (/ 1., 3. /)
      
      ZWEIS4(1:4)= (/ 1., 2., 2., 1. /)
      ZWEIV4(1:4)= (/ 1., 4., 2., 1. /)

!     ----------------------------------------------------------------

!*    2.4   OPTICAL PARAMETERS FOR RAIN DROPS
!           Savijarvi et al. (1996)

      ZRTO1 =  0.003
      ZRTO2 = -0.22
! CAUTION JUST TEMPORARY PARAMETERS      
      ZROMA2(1:2)= (/ 0.00008 , 0.264  /)
      ZROMB2(1:2)= (/ 0.23    , 0.09   /)
      ZRASY2(1:2)= (/ 0.88    , 0.94   /)
      
      ZRA2(1:2)= (/ 1.5     , 1.5    /)
      ZRB2(1:2)= (/ 0.50    , 1.13   /)
      ZRC2(1:2)= (/ 5.58E-7 , 8.55E-4/)
      ZRD2(1:2)= (/ 1.25E-7 , 1.28E-3/)
      ZRE2(1:2)= (/ 0.841   , 0.786  /)
      ZRF2(1:2)= (/ 2.08E-3 , 5.32E-3/) 
      
      ZROMA4(1:4)= (/ 0.00008 , 0.0105 , 0.264  , 0.465   /)
      ZROMB4(1:4)= (/ 0.23    , 0.22   , 0.09   , 0.001   /)
      ZRASY4(1:4)= (/ 0.88    , 0.89   , 0.94   , 0.97    /)
      
      ZRA4(1:4)= (/ 1.5     , 1.5    , 1.5    , 1.5     /)
      ZRB4(1:4)= (/ 0.50    , 0.78   , 1.13   , 2.00    /)
      ZRC4(1:4)= (/ 5.58E-7 , 2.18E-5, 8.55E-4, 1.94E-1 /)
      ZRD4(1:4)= (/ 1.25E-7 , 2.25E-5, 1.28E-3, 8.04E-3 /)
      ZRE4(1:4)= (/ 0.841   , 0.821  , 0.786  , 0.820   /)
      ZRF4(1:4)= (/ 2.08E-3 , 3.06E-3, 5.32E-3, 5.59E-3 /)


!=====================================================================

!*       2.    SET VALUES.
!              -----------


      IF (LONEWSW) THEN
        IF (KSW.EQ.2) THEN
          ZPDH2O = ZPDH2IS
          ZPDUMG = ZPDU2IS
          ZPRH2O = ZPRH2IS
          ZPRUMG = ZPRU2IS
          RTDH2O = ZTDH2IS
          RTDUMG = ZTDU2IS
          RTH2O  = ZTH2IS
          RTUMG  = ZTU2IS
        ELSEIF (KSW.EQ.4) THEN
          ZPDH2O = ZPDH4IS
          ZPDUMG = ZPDU4IS
          ZPRH2O = ZPRH4IS
          ZPRUMG = ZPRU4IS
          RTDH2O = ZTDH4IS
          RTDUMG = ZTDU4IS
          RTH2O  = ZTH4IS
          RTUMG  = ZTU4IS
        ENDIF   
      ENDIF   

      RPDH1=ZPDH2O+1.
      RPDU1=ZPDUMG+1.
      ZH2O=1./( 10.* RG * RPDH1 )
      ZUMG=1./( 10.* RG * RPDU1 )
      RPNU = ZUMG/(ZPRUMG**ZPDUMG)
      RPNH = ZH2O/(ZPRH2O**ZPDH2O)

      DO JW=1,NTSW
        RSUN(JW)=0.
        RSWCE(JW)=0.
        RSWCP(JW)=0.
        RSNOALB(JW)=0.
        RSNOMEL(JW)=0.
        RWEIGS(JW)=0.
        RWEIGV(JW)=0.
        DO JC3=1,3
          D(JW,JC3)=0.
        ENDDO
        DO JC6=1,6
          RRAY(JW,JC6)=0.
        ENDDO
        DO JI=1,3
          DO JJ=1,7          
            APAD(JW,JI,JJ)=0.
            BPAD(JW,JI,JJ)=0.
          ENDDO
        ENDDO
      ENDDO

      IF (KSW.EQ.2) THEN
        RHSRTA=ZRTO1
        RHSRTB=ZRTO2
        DO JW=1,KSW
          RSUN (JW)=ZSUN2(JW)
         
          RSWCE(JW)=ZSWCE2(JW)
          RSWCP(JW)=ZSWCP2(JW)
         
          RSNOALB(JW)=ZSNAL2(JW)
          RSNOMEL(JW)=ZSNML2(JW)
         
          RWEIGS(JW)=ZWEIS2(JW)
          RWEIGV(JW)=ZWEIV2(JW)
         
          RROMA(JW)=ZROMA2(JW)
          RROMB(JW)=ZROMB2(JW)
          RRASY(JW)=ZRASY2(JW)
          RHSRA(JW)=ZRA2(JW)
          RHSRB(JW)=ZRB2(JW)
          RHSRC(JW)=ZRC2(JW)
          RHSRD(JW)=ZRD2(JW)
          RHSRE(JW)=ZRE2(JW)
          RHSRF(JW)=ZRF2(JW)
         
          DO JC3=1,3
            D(JW,JC3)=ZD2(JW,JC3)
          ENDDO
          DO JC6=1,6
            RRAY(JW,JC6)=ZRAY2(JW,JC6)
          ENDDO
          DO JI=1,3
            DO JJ=1,7
              APAD(JW,JI,JJ)=ZAPAD2(JW,JI,JJ)       
              BPAD(JW,JI,JJ)=ZBPAD2(JW,JI,JJ)  
            ENDDO
          ENDDO
        ENDDO
      ELSEIF (KSW.EQ.4) THEN
        RHSRTA=ZRTO1
        RHSRTB=ZRTO2
        DO JW=1,KSW
          RSUN (JW)=ZSUN4(JW)
         
          RSWCE(JW)=ZSWCE4(JW)
          RSWCP(JW)=ZSWCP4(JW)
         
          RSNOALB(JW)=ZSNAL4(JW)
          RSNOMEL(JW)=ZSNML4(JW)
         
          RWEIGS(JW)=ZWEIS4(JW)
          RWEIGV(JW)=ZWEIV4(JW)
         
          RROMA(JW)=ZROMA4(JW)
          RROMB(JW)=ZROMB4(JW)
          RRASY(JW)=ZRASY4(JW)
          RHSRA(JW)=ZRA4(JW)
          RHSRB(JW)=ZRB4(JW)
          RHSRC(JW)=ZRC4(JW)
          RHSRD(JW)=ZRD4(JW)
          RHSRE(JW)=ZRE4(JW)
          RHSRF(JW)=ZRF4(JW)
         
          DO JC3=1,3
            D(JW,JC3)=ZD4(JW,JC3)
          ENDDO
          DO JC6=1,6
            RRAY(JW,JC6)=ZRAY4(JW,JC6)
          ENDDO
          DO JI=1,3
            DO JJ=1,7
              APAD(JW,JI,JJ)=ZAPAD4(JW,JI,JJ)       
              BPAD(JW,JI,JJ)=ZBPAD4(JW,JI,JJ)  
            ENDDO
          ENDDO
        ENDDO
      ELSE 
        CALL ABOR1('SUSWN: WRONG NUMBER OF SW INTERVALS')
      ENDIF

!     ----------------------------------------------------------------

!*       7.    PRINT VALUES.
!              ------------


!     PRINT 9700,RPDH1,RPDU1,RPNU,RPNH
!9700 FORMAT(1X,'RPDH1,RPDU1,RPNU,RPNH ',4F10.5)      
!     DO JW=1,KSW      
!       PRINT *,' SW INTERVAL ',JW
!       PRINT 9701,JW,RSUN(JW),RSWCE(JW),RSWCP(JW)
!9701   FORMAT(1X,I3,F10.7,2F10.5)
!       PRINT 9702,JW,(D(JW,JC3),JC3=1,3)
!9702   FORMAT(1X,I3,3F10.5)
!       PRINT 9703,JW,(RRAY(JW,JC6),JC6=1,6)
!9703   FORMAT(1X,I3,6E15.8)
!       PRINT 9704,JW,(JABS,(APAD(JW,JABS,JJ),JJ=1,7),JABS=1,3)
!9704   FORMAT(1X,I3,(I3,7E15.8))
!       PRINT 9705,JW,RSNOALB(JW),RSNOMEL(JW)
!9705   FORMAT(1X,I3,' Snow Albedo Fresh/Aged: ',2F10.4)
!       PRINT 9706,JW,RROMA(JW),RROMB(JW),RRASY(JW),RHSRTA,RHSRTB
!9706   FORMAT(1X,I3,' Rain Optics from Rain Rate: ',F8.5,F6.3,3F6.3)
!       PRINT 9707,JW,RHSRA(JW),RHSRB(JW),RHSRC(JW),RHSRD(JW)
!    &   ,RHSRE(JW),RHSRF(JW)  
!9707   FORMAT(1X,I3,' Rain Optics as function of Reff: ',6E11.4)
!     ENDDO

!     ----------------------------------------------------------------

      RETURN
      END SUBROUTINE SUSWN
