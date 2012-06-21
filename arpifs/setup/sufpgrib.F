      SUBROUTINE SUFPGRIB

!**** *SUFPGRIB* - Routine to intitialize parameters for GRIB coding
!                - used for full-pos output file

!     Purpose.
!     --------
!         Set up parameters for GRIB coding including GRIB codes
!     for all parameters.

!**   Interface.
!     ----------
!        *CALL* *SUFPGRIB*

!        Explicit arguments :  None.
!        --------------------

!        Implicit arguments :  COMMON YOMGRB.
!        --------------------

!     Method.  
!     -------  

!     Externals.
!     ----------
!        IYMD2C (ECLIB routine)
!        IC2YMD (ECLIB routine)

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 88-03-01
!        Modified : 93-04-15 L.Labbe - NCONF=821 : 2D model
!        Modified : 93-12-02 M.Hamrud - ECMWF extended GRIB
!        Modified : 94-04-26 M.Hamrud - NSTEPLPP
!        Modified : 95-10-01 N. Wedi - full-pos use 
!        Modified : MARCH 1997 by K. YESSAD: parallelisation of FULL-POS.
!          - RFPLA(1) becomes RFPLA1.
!          - RFPLA(NLAT(1)) becomes RFPLANLAT1.
!        Modified : 98-10-06 R. El Khatib - replace RFPLA1, RFPLANLAT1 by
!                   ArcSin (RFPMU(1)), ArcSin(RFPMU(NLAT(1)))
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT   ,NULNAM
      USE YOMCT0   , ONLY : CNMEXP   ,CFCLASS  ,NCONF    ,NCYCLE
      USE YOMGRB   , ONLY : JPN3SP   ,JPN2SP   ,MSEC1    ,MSEC2SPP ,
     &            MSEC2SPM ,MSEC3    ,MSEC4    ,MGRBS3   ,MGRBS2   ,
     &            MSTEPLPP ,SSEC3    ,MSEC2GG  ,SSEC2    ,NLOCGRB  ,
     &            NTOTENS  ,NENSFNB  ,NSMAXNP  ,NBITSSH  ,NBITSGG  ,
     &            NJDIAG   ,NJDOMAI  ,NJITER   ,MLOCGRB  ,
     &            MSMAXNP  ,MBITSSH  ,MBITSGG  ,MJDIAG   ,
     &            MJDOMAI  ,MJITER   ,NGRBZ    ,NGRBT    ,NGRBQ    ,
     &            NGRBVO   ,NGRBLNSP ,NGRBD
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
      USE YOMCST   , ONLY : RPI      ,RDAY     ,RD
      USE YOMFPD   , ONLY : NLAT     ,NLON
      USE YOMFPG   , ONLY : NFPMAX   ,NFPRGRI  ,FPVALH   ,FPVBH    ,
     &            NFPLEV   ,NFPHTYP  ,NFPTTYP  ,FPMUCEN  ,FPLOCEN  ,
     &            FPSTRET  ,RFPMU

      IMPLICIT LOGICAL(L)

#include "namgrib.h"

      CHARACTER*8 CLWORD
#include "fcttim.h"

!     ------------------------------------------------------------------

!*       0.    READ NAMELIST
!              -------------
 
      MLOCGRB=1
      NENSFNB=0
      NTOTENS=0
      MBITSSH=16
      MBITSGG=16
      MJDIAG =99
      MJDOMAI=99
      MJITER=0
      IF(NFPMAX(1).GE.213) THEN
        MSMAXNP=20
      ELSE
        MSMAXNP=MIN(10,NFPMAX(1))
      ENDIF         
      CALL POSNAM(NULNAM,'NAMGRIB')
      READ(NULNAM,NAMGRIB)
      CALL POSNAM(NULNAM,'NAMGRIB')
      
      MSMAXNP=MIN(MSMAXNP,NFPMAX(1))


!     ------------------------------------------------------------------

!*       1.    SET DEFAULTS FOR INPUT TO GRIBEX.
!              ---------------------------------


!*       1.1   INTEGER BLOCK 1.
      MSEC1(2)= 98
      MSEC1(3)=NCYCLE
      MSEC1(4)=255
      MSEC1(5)=128
      MSEC1(22)=0
      MSEC1(23)=0
      IYEAR=NAA(NINDAT)
      ICENT=NCCAA(NINDAT)/100+1
      IF(IYEAR.EQ.0) THEN
        IYEAR=100
        ICENT=ICENT-1
      ENDIF
      IF(NLOCGRB.EQ.0) THEN
        MSEC1(1)=128
        MSEC1(10)=IYEAR      
        MSEC1(11)=NMM(NINDAT)
        MSEC1(12)=NDD(NINDAT)
        MSEC1(13)=NCTH(NSSSSS)
        MSEC1(14)=0
        MSEC1(21)=ICENT              

        DO J=24,43
          MSEC1(J)=0
        ENDDO
      ELSEIF (MLOCGRB.EQ.7) THEN
        MSEC1(1) = 129
        MSEC1(10)=IYEAR      
        MSEC1(11)=NMM(NINDAT)
        MSEC1(12)=NDD(NINDAT)
        MSEC1(13)=NCTH(NSSSSS)
        MSEC1(14)=0
        MSEC1(21)=ICENT              
        MSEC1(24)=1
        DO J=25,36
          MSEC1(J)=0
        ENDDO
        MSEC1(37)=NLOCGRB
        IF(CFCLASS.EQ.'rd') THEN
          MSEC1(38)=2
        ELSE
          MSEC1(38)=1
        ENDIF
        IF (IABS(NCONF)/100.EQ.8) THEN
          MSEC1(39)=50
        ELSE
          MSEC1(39)=52
        ENDIF
        MSEC1(40)=1036
        CLWORD='    '//CNMEXP(1:4)
        READ(CLWORD,'(A8)') MSEC1(41)
        MSEC1(42)=MJITER
        MSEC1(43)=0
        MSEC1(44)=MJDOMAI
        MSEC1(45)=MJDIAG
      ELSEIF (NLOCGRB.EQ.9) THEN

!     singular vectors (conf=601)

        MSEC1(1) = 128
        MSEC1(10)=IYEAR      
        MSEC1(11)=NMM(NINDAT)
        MSEC1(12)=NDD(NINDAT)
        MSEC1(13)=NCTH(NSSSSS)
        MSEC1(14)=0
        MSEC1(21)=ICENT              
        MSEC1(24)=1
        DO J=25,36
          MSEC1(J)=0
        ENDDO
        MSEC1(37)=NLOCGRB
        IF(CFCLASS.EQ.'rd') THEN
          MSEC1(38)=2
        ELSE
          MSEC1(38)=1
        ENDIF
        MSEC1(39)=62
        MSEC1(40)=1035
        CLWORD='    '//CNMEXP(1:4)
        READ(CLWORD,'(A8)') MSEC1(41)

!        Sectors 42:54 will be set in SULCZ or NALAN1:
!        MSEC1(42) = singular vector number (set in NALAN1)
!        MSEC1(43) = number of iterations (NITERL from NAMLCZ,
!                    set in SULCZ)
!        MSEC1(44) = number of SVs computed (set in NALAN1)
!        MSEC1(45) = norm used at initial time (NEWNORMT0 from YOMLCZ,
!                    set in SULCZ)
!        MSEC1(46) = norm used at final time (NLANNORM from YOMLCZ,
!                    set in SULCZ)
!        MSEC1(47) = mutiplication factor to convert lat-lon and xkapa
!                    from real to integer (set in SULCZ)  
!        MSEC1(48) = lat in deg of NW corner of LPO area multiplied by MSEC1(47)
!                    (MSEC1(47)*ALAT1 from YOMLCZ, set in SULCZ)
!        MSEC1(49) = lon in deg of NW corner of LPO area multiplied by MSEC1(47)
!                    (MSEC1(47)*ALAT1 from YOMLCZ, set in SULCZ)
!        MSEC1(50) = lat in deg of SE corner of LPO area multiplied by MSEC1(47)
!                    (MSEC1(47)*ALAT1 from YOMLCZ, set in SULCZ)
!        MSEC1(51) = lon in deg of SE corner of LPO area multiplied by MSEC1(47)
!                    (MSEC1(47)*ALAT1 from YOMLCZ, set in SULCZ)
!        MSEC1(52) = accuracy  multiplied by MSEC1(47)
!                    (MSEC1(47)*XKAPA from YOMLCZ, set in SULCZ)
!        MSEC1(53) = number of SVs evolved (NEIGEVO from YOMLCZ,
!                    set in SULCZ)
!        MSEC1(54-55) = they are used to store the ritz numbers (set in
!                       NALAN1). Given RITZ, then:
!                       MSEC1(54)=NINT( LOG10(RITZ)-5 )
!                       MSEC1(55)=NINT( RITZ/( EXP(LOG(10.)*MSEC1(54) )
!                       Thus: RITZ=MSEC1(55)*EXP( LOG(10.)*MSEC1(54) )
      ELSE
        MSEC1(1)=128
        MSEC1(10)=IYEAR      
        MSEC1(11)=NMM(NINDAT)
        MSEC1(12)=NDD(NINDAT)
        MSEC1(13)=NCTH(NSSSSS)
        MSEC1(14)=0
        MSEC1(21)=ICENT              
        MSEC1(24)=1
        DO J=25,36
          MSEC1(J)=0
        ENDDO
        MSEC1(37)=MLOCGRB
        IF(CFCLASS.EQ.'rd') THEN
          MSEC1(38)=2
        ELSE
          MSEC1(38)=1
        ENDIF
        IF(NTOTENS.EQ.0) THEN
          MSEC1(39)=9
        ELSE
          IF(NENSFNB.EQ.0) THEN
            MSEC1(39)=10
          ELSE                  
            MSEC1(39)=11
          ENDIF
        ENDIF
        IF(NTOTENS.EQ.0) THEN
          MSEC1(40)=1025
        ELSE   
          MSEC1(40)=1035
        ENDIF
        CLWORD='    '//CNMEXP(1:4)
        READ(CLWORD,'(A8)') MSEC1(41)
        MSEC1(42)=NENSFNB
        MSEC1(43)=NTOTENS
      ENDIF     
      

!*       1.2   INTEGER BLOCK 2, SPECTRAL REPRESENTATION
!*             PRESSURE/POT. TEMPERATURE/POT.VORTICITY LEVELS
      IF(NFPTTYP.GE.2) THEN
        MSEC2SPP(1)=80
      ELSEIF(ABS(FPSTRET-1.).GE.1.E-14) THEN
        MSEC2SPP(1)=70
      ELSE
        MSEC2SPP(1)=50
      ENDIF
      MSEC2SPP(2)=NFPMAX(1)
      MSEC2SPP(3)=NFPMAX(1)
      MSEC2SPP(4)=NFPMAX(1)
      MSEC2SPP(5)=1
      MSEC2SPP(6)=2
      DO J=7,11
        MSEC2SPP(J)=0
      ENDDO
      MSEC2SPP(12)=0
      MSEC2SPP(13)=0
      MSEC2SPP(14)=0
      IF(NFPTTYP.GE.2) THEN
        MSEC2SPP(15)=180./RPI*1000.*ASIN(FPMUCEN)
        MSEC2SPP(16)=180./RPI*1000.*FPLOCEN
      ELSE
        MSEC2SPP(15)=0
        MSEC2SPP(16)=0
      ENDIF
      DO J=17,22
        MSEC2SPP(J)=0
      ENDDO

!*       1.3   INTEGER BLOCK 2, SPECTRAL REPRESENTATION,MODEL LEVELS.
      IF(NFPTTYP.GE.2) THEN
        MSEC2SPM(1)=80
      ELSEIF(ABS(FPSTRET-1.).GE.1.E-14) THEN
        MSEC2SPM(1)=70
      ELSE
        MSEC2SPM(1)=50
      ENDIF
      MSEC2SPM(2)=NFPMAX(1)
      MSEC2SPM(3)=NFPMAX(1)
      MSEC2SPM(4)=NFPMAX(1)
      MSEC2SPM(5)=1
      MSEC2SPM(6)=2
      DO J=7,11
        MSEC2SPM(J)=0
      ENDDO
      MSEC2SPM(12)=2*(NFPLEV+1)
      MSEC2SPM(13)=0
      MSEC2SPM(14)=0
      IF(NFPTTYP.GE.2) THEN
        MSEC2SPM(15)=180./RPI*1000.*ASIN(FPMUCEN)
        MSEC2SPM(16)=180./RPI*1000.*FPLOCEN
      ELSE
        MSEC2SPM(15)=0
        MSEC2SPM(16)=0
      ENDIF
      DO J=17,22
        MSEC2SPM(J)=0
      ENDDO

!*       1.4   INTEGER BLOCK 2, GAUSSIAN GRID REPRESENTATION.
      IF(NFPTTYP.GE.2) THEN
        MSEC2GG(1)=34
      ELSEIF(ABS(FPSTRET-1.).GE.1.E-14) THEN
        MSEC2GG(1)=24
      ELSE
        MSEC2GG(1)=4
      ENDIF
      MSEC2GG(1)=4
      MSEC2GG(2)=NLON(1)
      ILAT=NLAT(1)
      MSEC2GG(3)=ILAT
      MSEC2GG(4)=180./RPI*1000.*ASIN(RFPMU(1))
      MSEC2GG(5)=0
      MSEC2GG(6)=0
      MSEC2GG(7)=180./RPI*1000.*ASIN(RFPMU(NLAT(1)))
      MSEC2GG(8)=(360*1000*NLON(1))/(NLON(1)+1)
      MSEC2GG(9)=360*1000/(NLON(1)+1)
      IDGNH =(ILAT+1)/2
      MSEC2GG(10)=IDGNH
      MSEC2GG(11)=0
      MSEC2GG(12)=0
      MSEC2GG(13)=0
      MSEC2GG(14)=0
      IF(NFPTTYP.GE.2) THEN
        MSEC2GG(15)=180./RPI*1000.*ASIN(FPMUCEN)
        MSEC2GG(16)=180./RPI*1000.*FPLOCEN
      ELSE
        MSEC2GG(15)=0
        MSEC2GG(16)=0
      ENDIF
      MSEC2GG(17)=MIN(NFPHTYP,1)
      MSEC2GG(18)=0
!     MSEC2GG(19)=????
      MSEC2GG(19)=0
      MSEC2GG(20)=0
      MSEC2GG(21)=0
      MSEC2GG(22)=0
    
! Poles not added in reduced grid table 
! use NFPRGRI(1) for NPole and SPole  
        
      DO J=1,NLAT(1)
        MSEC2GG(22+J)=NFPRGRI(J)
      ENDDO

!*       1.5   INTEGER BLOCK 3
      MSEC3(1)=0
      MSEC3(2)=0

!*       1.6   INTEGER BLOCK 4
      DO J=1,42
        MSEC4(J)=0
      ENDDO

!*       1.7   REAL BLOCK 2

      ALLOCATE(SSEC2  (10+2*(NFPLEV+1)))
      WRITE(NULOUT,9990) 'SSEC2    ',SIZE(SSEC2),SHAPE(SSEC2)
 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

      SSEC2(1)=0.0
      SSEC2(2)=FPSTRET
      DO J=3,10
        SSEC2(J)=0.0
      ENDDO

      DO J=0,NFPLEV
        SSEC2(J+11)=FPVALH(J)
        SSEC2(J+11+NFPLEV+1)=FPVBH(J)
      ENDDO

!*       1.8   REAL BLOCK 3
      SSEC3(1)=0.0
      SSEC3(2)=0.0


!     ------------------------------------------------------------------

!*       2.    SET UP GRIB FIELD CODES.
!              ------------------------


!*       2.1   SPECTRAL FIELDS.
      DO J=0,JPN3SP
        MGRBS3(J)=0
      ENDDO
      MGRBS3(1)=NGRBVO
      MGRBS3(2)=NGRBD
      MGRBS3(3)=NGRBT
      MGRBS3(4)=NGRBQ
      DO J=0,JPN2SP
        MGRBS2(J)=0
      ENDDO
      IF(NCONF.EQ.201.OR.NCONF.EQ.121.OR.NCONF.EQ.321
     &               .OR.NCONF.EQ.421.OR.NCONF.EQ.521
     &               .OR.NCONF.EQ.621.OR.NCONF.EQ.821
     &               .OR.NCONF.EQ.921.OR.NCONF.EQ.922) THEN
        MGRBS2(1)=NGRBZ
      ELSE
        MGRBS2(1)=NGRBLNSP
      ENDIF

!     ------------------------------------------------------------------

!*       3.    SET TIME OF PREVIOUS P.P. TO 0 FOR ALL GRIB CODES.
!              --------------------------------------------------

      DO J=128,255
        MSTEPLPP(J)=0
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUFPGRIB
