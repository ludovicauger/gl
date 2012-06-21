      MODULE YOMCOSJO

      USE PARDIMO

      IMPLICIT NONE

!*
!      /YOMCOSJO/ - JO RELEVANT PARAMETERS

!     D. VASILJEVIC    90/02/21  ECMWF


!     WORD NO./ VARIABLE / TYPE /                MEANING               /
!     --------  --------   ----                  -------
!         "     NSYNMXAR     I     MAX. NO. OF AREAS FOR SYNOP
!         "     NAIRMXAR     I     MAX. NO. OF AREAS FOR AIREP
!         "     NSAOMXAR     I     MAX. NO. OF AREAS FOR SATOB
!         "     NDRIMXAR     I     MAX. NO. OF AREAS FOR DRIBU
!         "     NTEMMXAR     I     MAX. NO. OF AREAS FOR TEMP
!         "     NPILMXAR     I     MAX. NO. OF AREAS FOR PILOT
!         "     NSATMXAR     I     MAX. NO. OF AREAS FOR SATEM
!         "     NPAOMXAR     I     MAX. NO. OF AREAS FOR PAOB
!         "     NSCAMXAR     I     MAX. NO. OF AREAS FOR SCATTER.
!         "     NRRDMXAR     I     MAX. NO. OF AREAS FOR RAW RAD.
!         "     NAREA( 5)    I     AREA POINTER ARRAY
!         "     NOTAREA(5,10)I     DESCRIPTION IS AS FOLLOWS:
!                                  1. OBS. TYPE  1; *SYNOP*
!                                    NOTAREA( 1, 1)=SYNOP NH
!                                    NOTAREA( 2, 1)=SYNOP TROP
!                                    NOTAREA( 3, 1)=SYNOP SH
!                                    NOTAREA( 4, 1)=SYNOP UNKNOWEN
!                                    NOTAREA( 5, 1)=SYNOP UNKNOWEN
!                                  2. OBS. TYPE  2; *AIREP*
!                                    NOTAREA( 1, 2)=AIREP NH
!                                    NOTAREA( 2, 2)=AIREP TROP
!                                    NOTAREA( 3, 2)=AIREP SH
!                                    NOTAREA( 4, 2)=AIREP UNKNOWEN
!                                    NOTAREA( 5, 2)=AIREP UNKNOWEN
!                                  3. OBS. TYPE  3; *SATOB*
!                                    NOTAREA( 1, 3)=METEOSAT
!                                    NOTAREA( 2, 3)=INDSAT
!                                    NOTAREA( 3, 3)=HIMAWARI
!                                    NOTAREA( 4, 3)=GOES W
!                                    NOTAREA( 5, 3)=GOES E
!                                  4. OBS. TYPE  4; *DRIBU*
!                                    NOTAREA( 1, 4)=DRIBU NH
!                                    NOTAREA( 2, 4)=DRIBU TROP
!                                    NOTAREA( 3, 4)=DRIBU SH
!                                    NOTAREA( 4, 4)=DRIBU UNKNOWEN
!                                    NOTAREA( 5, 4)=DRIBU UNKNOWEN
!                                  5. OBS. TYPE  5; *TEMP*
!                                    NOTAREA( 1, 5)=TEMP NH
!                                    NOTAREA( 2, 5)=TEMP TROP
!                                    NOTAREA( 3, 5)=TEMP SH
!                                    NOTAREA( 4, 5)=TEMP UNKNOWEN
!                                    NOTAREA( 5, 5)=TEMP UNKNOWEN
!                                  6. OBS. TYPE  6; *PILOT*
!                                    NOTAREA( 1, 6)=PILOT NH
!                                    NOTAREA( 2, 6)=PILOT TROP
!                                    NOTAREA( 3, 6)=PILOT SH
!                                    NOTAREA( 4, 6)=PILOT UNKNOWEN
!                                    NOTAREA( 5, 6)=PILOT UNKNOWEN
!                                  7. OBS. TYPE  7; *SATEM*
!                                    NOTAREA( 1, 7)=NOAA10 SEA
!                                    NOTAREA( 2, 7)=NOAA10 LAND
!                                    NOTAREA( 3, 7)=NOAA11 SEA
!                                    NOTAREA( 4, 7)=NOAA11 LAND
!                                    NOTAREA( 5, 7)=SATEM UNKNOWEN
!                                  8. OBS. TYPE  8; *PAOB*
!                                    NOTAREA( 1, 8)=PAOB NH
!                                    NOTAREA( 2, 8)=PAOB TROP
!                                    NOTAREA( 3, 8)=PAOB SH
!                                    NOTAREA( 4, 8)=PAOB UNKNOWEN
!                                    NOTAREA( 5, 8)=PAOB UNKNOWEN
!                                  9. OBS. TYPE  9; *SCATTER.*
!                                    NOTAREA( 1, 9)=SCATTER. NH
!                                    NOTAREA( 2, 9)=SCATTER. TROP
!                                    NOTAREA( 3, 9)=SCATTER. SH
!                                    NOTAREA( 4, 9)=SCATTER. UNKNOWEN
!                                    NOTAREA( 5, 9)=SCATTER. UNKNOWEN
!                                 10. OBS. TYPE 10; *RAWRAD.*
!                                    NOTAREA( 1,10)=NOAA10 SEA
!                                    NOTAREA( 2,10)=NOAA10 LAND
!                                    NOTAREA( 3,10)=NOAA11 SEA
!                                    NOTAREA( 4,10)=NOAA11 LAND
!                                    NOTAREA( 5,10)=RAW RAD. UNKNOWEN
!         "     NSYNMXVR     I     MAX. NO. OF VARIABLES FOR SYNOP
!         "     NAIRMXVR     I     MAX. NO. OF VARIABLES FOR AIREP
!         "     NSAOMXVR     I     MAX. NO. OF VARIABLES FOR SATOB
!         "     NDRIMXVR     I     MAX. NO. OF VARIABLES FOR DRIBU
!         "     NTEMMXVR     I     MAX. NO. OF VARIABLES FOR TEMP
!         "     NPILMXVR     I     MAX. NO. OF VARIABLES FOR PILOT
!         "     NSATMXVR     I     MAX. NO. OF VARIABLES FOR SATEM
!         "     NPAOMXVR     I     MAX. NO. OF VARIABLES FOR PAOB
!         "     NSCAMXVR     I     MAX. NO. OF VARIABLES FOR SCATTER.
!         "     NRRDMXVR     I     MAX. NO. OF VARIABLES FOR RAW RAD.
!         "     NVAR(20)     I     VARIABLE POINTER ARRAY
!                                  NVAR( 1) =  U COMP.
!                                  NVAR( 2) =  V COMP.
!                                  NVAR( 3) =  D WIND DIRECTION
!                                  NVAR( 4) =  F WIND FORCE
!                                  NVAR( 5) = DU WIND SHEAR
!                                  NVAR( 6) = DV WIND SHEAR
!                                  NVAR( 7) =  T TEMPERATURE
!                                  NVAR( 8) = ZP GEOP./PRESS.
!                                  NVAR( 9) = DZ THICKNESS
!                                  NVAR(10) = RH REL. HUMIDITY
!                                  NVAR(11) = WC WATER CONTENT
!                                  NVAR(12) = TD DEW-POINT
!                                  NVAR(13) = CR CLEAR RADIANCE
!                                  NVAR(14) = S0 SIGMA 0
!                                  NVAR(15) = RR RAW RADIANCE
!                                  NVAR(16) = COMBINATION OF SEVERAL
!                                             VARIABLES OR X1
!                                  NVAR(17) = X2
!                                  NVAR(18) = X3
!                                  NVAR(19) = X4
!                                  NVAR(20) = X5
!         "     NOTVAR(20,10)I     OBS. TYPE VARIABLES RELATIONSHIP (TO
!                                  BE USED WITH THE NVAR)
!                           1,1,0,0,0,0,1,1,0,1,0,0,0,0,0,0,0,0,0,0 ! SY
!                           1,1,0,0,0,0,1,0,0,0,0,0,0,0,0,0,0,0,0,0 ! AI
!                           1,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0 ! SO
!                           1,1,0,0,0,0,1,1,0,0,0,0,0,0,0,0,0,0,0,0 ! DR
!                           1,1,0,0,0,0,0,1,0,1,0,0,0,0,0,0,0,0,0,0 ! TE
!                           1,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0 ! PI
!                           0,0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,0,0,0 ! SM
!                           0,0,0,0,0,0,0,1,0,0,0,0,0,0,0,0,0,0,0,0 ! PA
!                           0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0 ! SC
!                           0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0 ! RR
!         "     NSYNMXSO     I     MAX. NO. OF SUB-OBS. TYPES FOR SYNOP
!         "     NAIRMXSO     I     MAX. NO. OF SUB-OBS. TYPES FOR AIREP
!         "     NSAOMXSO     I     MAX. NO. OF SUB-OBS. TYPES FOR SATOB
!         "     NDRIMXSO     I     MAX. NO. OF SUB-OBS. TYPES FOR DRIBU
!         "     NTEMMXSO     I     MAX. NO. OF SUB-OBS. TYPES FOR TEMP
!         "     NPILMXSO     I     MAX. NO. OF SUB-OBS. TYPES FOR PILOT
!         "     NSATMXSO     I     MAX. NO. OF SUB-OBS. TYPES FOR SATEM
!         "     NPAOMXSO     I     MAX. NO. OF SUB-OBS. TYPES FOR PAOB
!         "     NSCAMXSO     I     MAX. NO. OF SUB-OBS. TYPES FOR SCATT
!         "     NRRDMXSO     I     MAX. NO. OF SUB-OBS. TYPES FOR RRADI
!         "     NSOBT( 3)    I     SUB-OBS. TYPE POINTER ARRAY
!         "     NOTSOBT(3,10)I     DESCRIPTION IS AS FOLLOWS:
!                                  1. OBS. TYPE  1; *SYNOP*
!                                    NOTSOBT( 1, 1)=LAND SYNOP
!                                    NOTSOBT( 2, 1)=SHIP
!                                    NOTSOBT( 3, 1)=N/A
!                                  2. OBS. TYPE  2; *AIREP*
!                                    NOTSOBT( 1, 2)=NORMAL AIREP
!                                    NOTSOBT( 2, 2)=ASDAR
!                                    NOTSOBT( 3, 2)=N/A
!                                  3. OBS. TYPE  3; *SATOB*
!                                    NOTSOBT( 1, 3)=P.GE.500MB
!                                    NOTSOBT( 2, 3)=P.LT.500MB
!                                    NOTSOBT( 3, 3)=W. VAPOUR
!                                  4. OBS. TYPE  4; *DRIBU*
!                                    NOTSOBT( 1, 4)=NORMAL DRIBU
!                                    NOTSOBT( 2, 4)=N/A
!                                    NOTSOBT( 3, 4)=N/A
!                                  5. OBS. TYPE  5; *TEMP*
!                                    NOTSOBT( 1, 5)=GOOD QUALITY
!                                    NOTSOBT( 2, 5)=MEDIUM QUALITY
!                                    NOTSOBT( 3, 5)=POOR QUALITY
!                                  6. OBS. TYPE  6; *PILOT*
!                                    NOTSOBT( 1, 6)=GOOD QUALITY
!                                    NOTSOBT( 2, 6)=MEDIUM QUALITY
!                                    NOTSOBT( 3, 6)=POOR QUALITY
!                                  7. OBS. TYPE  7; *SATEM*
!                                    NOTSOBT( 1, 7)=CLEAR
!                                    NOTSOBT( 2, 7)=PARTLY CLOUDY
!                                    NOTSOBT( 3, 7)=CLOUDY
!                                  8. OBS. TYPE  8; *PAOB*
!                                    NOTSOBT( 1, 8)=NORMAL PAOB
!                                    NOTSOBT( 2, 8)=N/A
!                                    NOTSOBT( 3, 8)=N/A
!                                  9. OBS. TYPE  9; *SCATTER.*
!                                    NOTSOBT( 1, 9)=NORMAL SCATT.
!                                    NOTSOBT( 2, 9)=N/A
!                                    NOTSOBT( 3, 9)=N/A
!                                 10. OBS. TYPE 10; *RAWRAD.*
!                                    NOTSOBT( 1,10)=NORMAL RAW RAD.
!                                    NOTSOBT( 2,10)=N/A
!                                    NOTSOBT( 3,10)=N/A
!         "     LVARQCG      L     SWITCH VARIATIONAL QC ON/OFF GLOBALLY
!         "     LVARQC       L     SWITCH VARIATIONAL QC ON/OFF
!                                    BY VARIABLE AND OBS-TYPE
!         "     RAQC         R     VAR QC, PROB. FOR GROSS ERROR
!                                    BY VARIABLE AND OBS-TYPE
!         "     RLQC         R     VAR QC, RANGE
!                                    BY VARIABLE AND OBS-TYPE
!         "     NITERQC      I     ITERATION NO. AT WHICH VARQC KICKS IN
!         "     NODRQC1      I     HIGHEST ORDER TERM IN VARQC FOR CORR DATA
!         "     NODRQC2      I        " -           , SECOND SCAN
!         "     RQCPRTL      R     QC PRINT LIMIT
!         "     NQCPRTF      I     QC PRINT FREQUENCY

!               LQSCATT      L     .T.=>Scatterometer cost is quadratic.
!                                  Only the ambiguous wind nearer the
!                                  high resolution first guess is used.

!*
!        1.    DEFINE INNER STUCTURE OF FJO (SECOND PART)
!              ------------------------------------------


!*       1.1   OBSERVATION TYPES - AREAS RELATIONSHIP


!*       1.1.1 MAX. OF AREAS PER OBS. TYPES

      INTEGER:: NSYNMXAR=3 
      INTEGER:: NAIRMXAR=3 
      INTEGER:: NSAOMXAR=5 
      INTEGER:: NDRIMXAR=3 
      INTEGER:: NTEMMXAR=3 
      INTEGER:: NPILMXAR=3 
      INTEGER:: NSATMXAR=4 
      INTEGER:: NPAOMXAR=3 
      INTEGER:: NSCAMXAR=3 
      INTEGER:: NRRDMXAR=4 

!*       1.1.2 ARRAY HOLDING AREA POINTERS

      INTEGER , DIMENSION(JPXAREA) :: NAREA=(/
     &          1, 2, 3, 4, 5, -99 , -99 , -99 , -99 , -99 /)

      INTEGER , DIMENSION(JPXAREA,JPNOTP) :: NOTAREA=RESHAPE((/ 
!
!*       1.1.3 STRUCTURE OF VARIABLES PER OBS. TYPES
!
!    SYNOP (NH,TROP,SH,N/A,N/A)
     &           0, 0, 0,-1,-1, 0, 0, 0, 0, 0
!    AIREP (NH,TROP,SH,N/A,N/A)
     &,          0, 0, 0,-1,-1, 0, 0, 0, 0, 0
!    SATOB (METSAT,INDSAT,HIMW,GOESW,GOESE)
     &,          0,-1, 0, 0, 0, 0, 0, 0, 0, 0
!    DRIBU (NH,TROP,SH,N/A,N/A)
     &,          0, 0, 0,-1,-1, 0, 0, 0, 0, 0
!    TEMP  (NH,TROP,SH,N/A,N/A)
     &,          0, 0, 0,-1,-1, 0, 0, 0, 0, 0
!    PILOT (NH,TROP,SH,N/A,N/A)
     &,          0, 0, 0,-1,-1, 0, 0, 0, 0, 0
!    SATEM (NoaaEven Sea/Land,NoaaOdd Sea/Land)
     &,          0, 0, 0, 0, 0, 0, 0, 0, 0, 0
!    PAOB  (NH,TROP,SH,N/A,N/A)
     &,          0, 0, 0,-1,-1, 0, 0, 0, 0, 0
!    SCATT (NH,TROP,SH,G,N/A)
     &,          0, 0, 0,-1,-1, 0, 0, 0, 0, 0
!    R.RAD (NOAA10 S/L,NOAA11 S/L)
     &,          0, 0, 0, 0,-1, 0, 0, 0, 0, 0/)
     &,SHAPE=(/JPXAREA,JPNOTP/))


!                1  2  3  4  5
!*       1.2   OBSERVATION TYPES - VARIABLES RELATIONSHIP


!*       1.2.1 MAX. OF VARIABLES PER OBS. TYPES

      INTEGER:: NSYNMXVR=5 
      INTEGER:: NAIRMXVR=3 
      INTEGER:: NSAOMXVR=2 
      INTEGER:: NDRIMXVR=4 
      INTEGER:: NTEMMXVR=4 
      INTEGER:: NPILMXVR=2 
      INTEGER:: NSATMXVR=1 
      INTEGER:: NPAOMXVR=1 
      INTEGER:: NSCAMXVR=0 
      INTEGER:: NRRDMXVR=0 

!*       1.2.2 ARRAY HOLDING VARIABLE POINTERS

      INTEGER , DIMENSION(JPXVAR) :: NVAR=(/
     &       1, 2, 3, 4, 5, 6, 7, 8, 9,10,11,12,13,14,15,16,17,18,19,
!           UU VV DD FF DU DV TT ZP DZ RH WC TD CR S0 RR Ps CC LW QQ
     &      20, 21, 22, 23, 24, 25/)
!           uv , X,  X,   X,  X,  X
!         uv: ambigous scat wind
!

      INTEGER , DIMENSION(JPXVAR  ,JPNOTP  ) :: NOTVAR=RESHAPE((/
!    SYNOP
     &       0, 0,-1,-1,-1,-1,-1, 0,-1, 0,-1,-1,-1,-1,-1, 0,-1,-1,-1,-1
     &,     -1,-1,-1,-1,-1
!    AIREP
     &,      0, 0,-1,-1,-1,-1, 0,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
     &,     -1,-1,-1,-1,-1
!    SATOB
     &,      0, 0,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
     &,     -1,-1,-1,-1,-1
!    DRIBU
     &,      0, 0,-1,-1,-1,-1,-1, 0,-1,-1,-1,-1,-1,-1,-1, 0,-1,-1,-1,-1
     &,     -1,-1,-1,-1,-1
!    TEMP
     &,      0, 0,-1,-1,-1,-1, 0, 0,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1, 0,-1
     &,     -1,-1,-1,-1,-1
!    PILOT
     &,      0, 0,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
     &,     -1,-1,-1,-1,-1
!    SATEM
     &,     -1,-1,-1,-1,-1,-1,-1,-1, 0,-1, 0,-1, 0,-1,-1,-1,-1,-1,-1,-1
     &,     -1,-1, 0,-1,-1
!    PAOB
     &,     -1,-1,-1,-1,-1,-1,-1, 0,-1,-1,-1,-1,-1,-1,-1, 0,-1,-1,-1,-1
     &,     -1,-1,-1,-1,-1
!    SCATT
     &,     -1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1, 0
     &,     -1,-1,-1,-1,-1
!    R.RAD
     &,     -1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
     &,     -1,-1,-1,-1,-1/)
     &,SHAPE=(/JPXVAR  ,JPNOTP/))

!*       1.3   OBSERVATION TYPES - SUB-OBS. TYPES RELATIONSHIP


!*       1.3.1 MAX. OF SUB OBS.TYPES PER OBS. TYPES

      INTEGER:: NSYNMXSO=2 
      INTEGER:: NAIRMXSO=2 
      INTEGER:: NSAOMXSO=3 
      INTEGER:: NDRIMXSO=1 
      INTEGER:: NTEMMXSO=3 
      INTEGER:: NPILMXSO=3 
      INTEGER:: NSATMXSO=3 
      INTEGER:: NPAOMXSO=1 
      INTEGER:: NSCAMXSO=0 
      INTEGER:: NRRDMXSO=0 

!*       1.3.2 ARRAY HOLDING SUB-OBS. TYPES POINTERS

      INTEGER,DIMENSION(JPXSOBT):: NSOBT=(/1,2,3/) 


!*       1.3.3 STRUCTURE OF VARIABLES PER OBS. TYPES

      INTEGER , DIMENSION(JPXSOBT ,JPNOTP  ) :: NOTSOBT=RESHAPE((/ 
!    SYNOP  (LAND SYNOP,SHIP,N/A)
     &           0, 0,-1
!    AIREP  (NORMAL AIREP,ASDAR,N/A)
     &,          0, 0,-1
!    SATOB  (P.GE.500MB,P.LT.500MB,W VAPOUR)
     &,          0, 0, 0
!    DRIBU
     &,          0,-1,-1
!    TEMP   (GOOD,MEDIUM,POOR)
     &,          0, 0, 0
!    PILOT  (GOOD,MEDIUM,POOR)
     &,          0, 0, 0
!    SATEM  (CLEAR,PARTLY CLOUDY,MW)
     &,          0, 0, 0
!    PAOB
     &,          0,-1,-1
!    SCATT
     &,          0,-1,-1
!    R.RAD
     &,         -1,-1,-1/)
     &,SHAPE=(/JPXSOBT ,JPNOTP/))
!*
      INTEGER NITERQC 
      INTEGER NODRQC1 
      INTEGER NODRQC2 
      INTEGER NQCPRTF 

      REAL RAQC(JPXVAR,JPNOTP) 
      REAL RLQC(JPXVAR,JPNOTP) 

      REAL RQCPRTL 

      LOGICAL LVARQCG 
      LOGICAL LVARQC(JPXVAR,JPNOTP) 

      LOGICAL LQSCATT 

!     ------------------------------------------------------------------
      END MODULE YOMCOSJO












