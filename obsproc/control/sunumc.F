      SUBROUTINE SUNUMC(KOUT,LDRNAML)

!**** SUBROUTINE SUNUMC - SET NUMERICAL CONSTANTS

!        D. VASILJEVIC    ECMWF   06/09/1994

!**   PURPOSE
!     -------

!        SET NUMERICAL CONSTANTS

!**   INTERFACE
!     ---------

!        CALL SUNUMC(KOUT,LDRNAML)
!     WHERE:
!           KOUT = OUTPUT UNIT
!           LDRNAML = NAMELIST READ SWITCH

!        SUNUMC IS CALLED BY

!**   METHOD
!     ------

!        NECESSARY NUMERICAL CONSTANTS ARE SET.
!**   HISTORY
!     -------

!     Per Unden - 97-03-04  Use new Tetens formula as in IFS/ECMWF

!-----------------------------------------------------------------------


      USE YOMNUMC  , ONLY : NOBITS   ,NOBYTES  ,NCMBYTES ,NTMPLC   ,
     &            NSATMC   ,NMDX     ,NMDI     ,NMDISIM  ,MBLOLN   ,
     &            NBITS    ,NI4CON   ,NCURCEN  ,NNEXCEN  ,NHOUPDAY ,
     &            NMINPHOU ,NSECPMIN ,NDAYFINH ,RPI      ,RADIANS  ,
     &            RDEGREE  ,REARTH   ,OMEGA    ,RG       ,RPAPM    ,
     &            RKELVN   ,RT0      ,RTT      ,R2ES     ,R3LES    ,
     &            R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,
     &            RRD      ,RRV      ,RMDB     ,RMDI     ,RMDISIM  ,
     &            RUPMLIM  ,RDWMLIM  ,EPSMAC   ,EPSBUFR  ,RDAYPYEA ,
     &            RHOUPDAY ,RMINPHOU ,RSECPMIN ,RDAYFINH ,RREDPERR ,
     &            RREDPEW1 ,RREDPEW2 ,RGWOSW   ,RAIRDEN  ,RSHPCO   ,
     &            RSINAG   ,RCOSAG   ,RNLATLIM ,RSLATLIM ,RWLONLIM ,
     &            RELONLIM ,RTIMDIFL ,RALPHA   ,RBETA    ,RGAMA
      USE YOMSORT  , ONLY : NMODE    ,NWORKL   ,NRECLN   ,NKEYLN   ,
     &            NRADIX

#include "implic.h"

!*       1.       NUMERICAL CONSTANTS (FIRST ORDER)
!                 ---------------------------------


!*          1.1   NO. OF BITS IN A COMPUTER WORD AND MASKING CONSTANTS


!*          1.1.1 NO. OF BITS/BYTES IN A COMPUTER WORD
!                 AND MASKING CONSTANTS

      NOBITS      =  32
      NOBYTES     =   8
      NCMBYTES    =   8

!*          1.1.2 OVERWRITE VALUES

!     CALL READNL('NAMNUMC')

!*          1.1.3 MASKING CONSTANTS

      DO JS0 = 1    , NOBITS
        NBITS  (JS0   ) = 0
      ENDDO

      DO JS1 = 0    , NOBITS-1
        IOFF = JS1
        DO JS2 = IOFF , NOBITS-1
          NBITS  (JS2+1) = IBSET(NBITS  (JS2+1),JS1)
        ENDDO
      ENDDO

!*          1.2   MATHEMATICAL/PHYSICAL CONSTANTS

      RPI    =2.*ASIN(1.)
      RADIANS=RPI/180.
      RDEGREE=180./RPI
      RG     =  9.80665
      REARTH =  6.371E6
      OMEGA  =   .7292E-4
      RPAPM  =  1.225

      RKELVN =273.16
      RT0    =273.16
      RRD    =287.0597
      RRV    =461.5250
      RTT=RT0
      R2ES=611.21*RRD/RRV
      R3LES=17.502
      R3IES=22.587
      R4LES=32.19
      R4IES=-0.7
      RTWAT=RTT
      RTICE=RTT-23.

!*          1.3   MISSING INDICATORS

      RMDB   =1.7E38
      NMDX   =9999999
!     NMDI   =2**31-1
      NMDI   =2147483647
      RMDI   =-NMDI
      RMDISIM=-99999.
      NMDISIM=-99999
#ifdef CRAY
      RMDIOCM=-1.E321
      NMDIOCM=37777777777777777777B
#endif

!*          1.4   MBLOLN - UNBLOCKED I/O BLOCK LENGTH

      MBLOLN =512

!*          1.5   EPSMAC - MACHINE PRECISION

      EPSMAC =1.E-14

!*          1.6   EPSBUFR- BUFR EPS

      EPSBUFR=1.E-10
      RUPMLIM = RMDB+EPSBUFR
      RDWMLIM = RMDB-EPSBUFR

!*          1.7   CORRELATION TYPE NUMBERS

      NTMPLC=      1 
      NSATMC=      2 

!*          1.8   DEFINE NI4CON

      NI4CON( 1) = 1
      NI4CON( 2) = 2
      NI4CON( 3) = 4
      NI4CON( 4) = 5

!*          1.9   SORTING PARAMETERS

      NMODE =      0
      NWORKL=  65537
      NRECLN=      2
      NKEYLN=      8
      NRADIX=      2

!*          1.10  TIME CONSTANTS

      NCURCEN = 1900
      NNEXCEN = 2000
      RDAYPYEA=  365.2425
      RHOUPDAY=   24.
      NHOUPDAY=   24
      RMINPHOU=   60.
      NMINPHOU=   60
      RSECPMIN=   60.
      NSECPMIN=   60
      RDAYFINH=    6.
      NDAYFINH=    6

!*          1.11  PERSISTENCE ERROR REDUCTION FACTOR AND WEIGHTS

      RREDPERR=    6.
      RREDPEW1=    4.
      RREDPEW2=    2.

!*          1.12  RATIO OF GEOSTROPHIC TO SURFACE WIND OVER SEA,
!                 DENSITY OF AIR AND CONSTANT FOR SHIP TENDENCY
!                 CORECTION

      RGWOSW  =    1.25
      RAIRDEN =    0.11 
      RSHPCO  =    2.*RGWOSW*RAIRDEN*OMEGA

!*          1.13  SIN AND COS OF ANGLE BETWEEN ACTUAL AND GEOSTROPHIC
!                 WINDS

      RSINAG  =    0.34
      RCOSAG  =    0.94

!*          1.14  LAT./LON LIMITS

      RNLATLIM=   90.00+EPSMAC
      RSLATLIM=  -90.00-EPSMAC
      RWLONLIM= -180.00-EPSMAC
      RELONLIM=  180.00+EPSMAC

!*          1.15  TIME LIMITS

      RTIMDIFL=  180.+EPSMAC

!*          1.16  CONVERGENCE TEST COOEFICIENTS

      RALPHA   = 0.1
      RBETA    = 1.0
      RGAMA    = 0.0

!*
!-----------------------------------------------------------------------

!        2.       OVERWRITE SOME VALUES
!                 ---------------------

      IF(LDRNAML)   THEN
        CALL READNL('NAMNUMC')
      ENDIF
!*
!-----------------------------------------------------------------------

!        3.       SETUP DONE
!                 ----------

      WRITE(KOUT,'(''0NUMERICAL CONSTANTS SETUP'')')
!*
!-----------------------------------------------------------------------

!        4.       RETURN
!                 ------

      RETURN
      END SUBROUTINE SUNUMC
