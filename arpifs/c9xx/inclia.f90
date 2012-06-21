      SUBROUTINE INCLIA


      USE PARCLI   , ONLY : JPNAV    ,JPPOCP   ,JPAUT    ,JPINT    ,
     &            JPJNT    ,JPNFIN   ,JPNFIS   ,JPNMOS   ,JPNFIF   ,
     &            JPNMOF   ,JPNMOI   ,JPNFCS   ,JPNFCF   ,PPTSHT   ,
     &            PPWSHT   ,JPLDAT
      USE PARCLIMF , ONLY : JPNCHS   ,JPNCHF
      USE YOMDIL   , ONLY : NPOTYP   ,SLAPO    ,GLAPO    ,SLOPO    ,
     &            GLOPO    ,FACDI
      USE YOMCLA   , ONLY : NPNPP    ,NFLIS    ,FACZ0    ,FENVN    ,
     &            FENVS    ,LNORO    ,LNLSM
      USE YOMDIM   , ONLY : NDGL     ,NDGNH    ,NDLON    ,NFLEV    ,
     &            NSMAX    ,NSEFRE
      USE YOMLEG   , ONLY : RW       ,RMU
      USE YOMGEM   , ONLY : NLOEN    ,NMEN     ,VALH     ,VBH      ,
     &            NSTTYP   ,RMUCEN   ,RLOCEN   ,RSTRET   ,VP00
      USE YOMCST   , ONLY : RPI      ,RA       ,RG       ,RV       ,
     &            RCPV     ,RETV     ,RCW      ,RCS      ,RLVTT    ,
     &            RLSTT    ,RTT      ,RALPW    ,RBETW    ,RGAMW    ,
     &            RALPS    ,RBETS    ,RGAMS    ,RALPD    ,RBETD    ,
     &            RGAMD
      USE YOMPHY1  , ONLY : ALCRIN   ,TMERGL
      USE PTRSPOR  , ONLY : XRNM

#ifdef DOC
!**** *INCLIA*

!     PURPOSE.
!     --------

!       This routine calculates first 11 fixed fields :land(1)/water(0)
!     mask, surface geopotential (grid point and spectral)
!     -including enveloppe effect, if asked-,
!     G times the standard deviation of the orography,the anisotropy coefficient
!     and the direction of principal axis of topography (radian), G times the
!     roughness length -with the possibility of scaling it by an
!     arbitrary parameter- with and without vegetation, the fraction of land,
!     the fraction of vegetation covered area, the
!     albedo and the emissivity.
!     It calculates also for each of the 12 months five
!     fields : climatological surface temperature, climatological deep
!     soil temperature -the "depth" being a model parameter to be
!     accounted for in the parameterization of the routine-,
!     climatological surface relative moisture content, climatological
!     deep soil relative moisture content -same remark as above- and an
!     empirically estimated equivalent water depth snow climatology).
!       It also calculates the relaxation values for deep temperature and soil
!     moisture in the same way as the deep soil values.
!       The target grid is a Gaussian grid with rotation of the pole,
!     and "Schmidt" stretching as well as -if
!     asked- reduction of the number of grid points towards the poles of
!     the final representation.
!       Input data are coming from the *USNAVY* tape and from two *N108*
!     intermediate storage tapes for all fields defined at a coarser
!     resolution (fixed or monthly dependent).

!**   INTERFACE.
!     ----------

!     CALL INCLIA

!     METHOD.
!     -------

!       The *USNAVY* dataset is read on unit 1.
!       A subgrid of the gaussian grid is introduced, and a value on
!     this subgrid is the value of the nearest point on the initial
!     grid.
!       The "fixed" N108 dataset is read on unit 2.
!       The "month-dependent" N108 dataset are read on unit n, n=11,22.
!       The values on the subgrid for this part of the information is
!     obtained by a 12-point interpolation operator applied on the N108
!     grid.
!       The values on the gaussian grid are the averages of the values
!     in the boxes (a box is the part of the subgrid corresponding to a
!     point of the gaussian grid).
!       The 11 "fixed" output fields
!     and the 5 "month-dependent" fields are written
!     on unit n, n=41,52 (one output unit per month).
!       This program may be used for the Operational Model (*OM*) or the
!     Climate Version (*CV*).

!     EXTERNALS.
!     ----------

!        USNUNP
!        LOCMAX
!        INTER1
!        INTER2
!        INTER6
!        RELSPE
!        LISLAP
!        INCLAG
!        POLADD
!        FACADE
!        FAITOU
!        FANDAR
!        FAVEUR
!        FAGOTE
!        FAIENC
!        FACOCH
!        LFILAF
!        FAIRME
!        GTOPT
!        GANISO
!        RELNEW

!     AUTHORS.
!     --------

!         J.F. GELEYN  M. DEQUE  J. CLOCHARD  Y. BOUTELOUP  1 FEB 91.

!     MODIFICATIONS.
!     --------------

!  Modified by M. Deque 91-06-01 : adds relaxation deep values, takes new SST 
!          data on fort.3, makes use of standard thermodynamics, and longitude
!          is in radian
!  Modified by E. Cordoneanu 92-02-01 : adds two fields for anisotropic
!          orography variance
!  Modified by M. Deque 92-02-15 : adds the roughness length of the bare surface
!          and reads on unit 'Neworog' a new orography (when LNORO=.T.)
!  Modified by R. El Khatib 93-03-26 : envelope orography shifting from the pole
!          of interest to the antipode ; smoothing oe roughness lgenth.
!  Modified by R. EL Khatib 94-03-08 : comdecks YOMCLA and PTRSPOR
!  Modified by D. Giard 97-03-13 from P. Le Moigne 95-09-05 : reading of a new
!          landsea mask (when LNLSM and LNORO)
!  Modified by D. Giard 97-10-22 : call to EINTER6 (one argument suppressed)

#endif
      IMPLICIT LOGICAL(L)

      REAL ZS((NDGL+2)*NDLON,JPNCHF),ZBO(NDGL+1),ZLONG(NDGL)
     &,ZCMP(NDGL*NDLON,JPNCHS),ZSINLA(NDGNH+1),ZSLAC(NDGL*NPNPP)
     &,ZSLOC(NDLON*NPNPP,NDGL),ZCLOC(NDLON*NPNPP,NDGL)
      REAL ZMU((NDGL+2)*NDLON)
      INTEGER INIP(NDGL+2),INOZPA(NDGNH+1)

      REAL,ALLOCATABLE :: ZVA (:,:,:)
      REAL,ALLOCATABLE :: ZFLD(:,:,:)
      REAL
     & ZPS(JPNAV*2),ZHH(JPNAV*2),ZHP(JPNAV*2),ZHM(JPNAV*2),ZTT(JPNAV*2)
     &,ZRR(JPNAV*2),ZUR(JPNAV*2)
      INTEGER IV(JPNAV*2),IDATEF(JPLDAT)
      CHARACTER CLNOMC*16, CLNOMF*14, CLSTTO*7, CLSTTF*6
      CHARACTER CLPREF (0:JPNMOF+JPNFIF)*8, CLSUFF (0:JPNMOF+JPNFIF)*20
      LOGICAL LLTOUT,LLIMST,LLCOSP,LLGARD,LLNOMM,LLERFA

#include "fcttrm.h"

!     Relative humidity function (from Td and T).
      FOHU(PTDARG,PTARG)=ES(PTDARG)/ES(PTARG)

!     Soil relative water content function (from surface relative
!     humidity).
      FOWR(PHUARG)=ACOS(1.-2.*PHUARG)/RPI

!     Empirical snow climatology function.
      FOSN(PXARG,PYARG)=MAX(0.,(ZNEI2*PXARG)/(ZNEI3-PXARG)
     &                         +ZNEI4*(1.-COS(RPI*PYARG)))

!     ------------------------------------------------------------------
!*
!     1. SET INITIAL VALUES.
!        -------------------

      IREP=0
      INBARI=0
      INGRIB=0
      INBPDG=0
      INBCSP=0
      ISTRON=0
      IPUILA=0
      IDMOPL=0

!     Standard vertical gradient of temperature.
      ZGST=0.0065

!     Sea albedo.
      ZALMER=0.07

!     Floating ice albedo.
      ZALGLA=0.65

!     Sea emissivity.
      ZEMMER=0.96

!     Floating ice emissivity.
      ZEMGLA=0.97

!     1./ZNEI1 indicates the temperature deficit time soil relative
!     wetness to saturate the quantity of non-permanent snow.
      ZNEI1=0.04

!     Relative snow equivalent for a small partial permanent ice cover.
      ZNEI2=10.

!     ZNEI2/(ZNEI3-1.) gives the maximum snow equivalent for total
!     permanent ice cover.
      ZNEI3=1.0001

!     Maximum non-permanent snow value halved.
      ZNEI4=500.

!     Sea roughness length (for the first model time step only).
      ZZ0MER=0.001

!     Floating ice roughness length.
      ZZ0GLA=0.001

!     Minimum value for continental roughness length.
      ZZ0MIN=0.001

!     Potential scaling factor for orographic roughness length.
      ZFZ0OR=1.

!     Roughness length of urban areas.
      ZZ0URB=2.5

!     Threshold defining the ocean (ZS(.,1).GT.ZSPCM) ; should be 0.5 .
      ZSPCM=.5

      ZLAPOD=ASIN(RMUCEN)
      ZLOPOD=RLOCEN
      FACDI=RSTRET
      NPOTYP=NSTTYP

      ICO=NPNPP*NPNPP
      INJQ=NDGL*NPNPP
      INIQ=NDLON*NPNPP
      ZEPS=1.E-06
!*
!     1.5 ALLOCATE TEMPORARY SPACE
!         ------------------------

      ALLOCATE ( ZVA (JPNAV*2,JPNAV,JPNFIN) )
      ALLOCATE ( ZFLD(JPINT  ,JPJNT,JPNCHS) )


!     ------------------------------------------------------------------
!*
!     2. DEFINITION OF THE SUBGRID.
!        --------------------------


      SLAPO=SIN(ZLAPOD)
      GLAPO=COS(ZLAPOD)
      SLOPO=SIN(ZLOPOD)
      GLOPO=COS(ZLOPOD)

!     ZBO = Sine of the boundary latitudes of the NDGL boxes.

      ZBO(1)=1.
      DO JJ=1,NDGL-1
        INDICE=MIN(JJ,NDGL+1-JJ)
        ZBO(JJ+1)=ZBO(JJ)-RW(INDICE)*2.
      ENDDO
      ZBO(NDGL+1)=-1.

!     ZLONG = Cosine of latitude on the computation grid.

      DO JJ=1,NDGL
        INDICE=MIN(JJ,NDGL+1-JJ)
        ZLONG(JJ)=SQRT(1.-RMU(INDICE)**2)
      ENDDO

!     ZSLAC = Sine of the latitudes of the subgrid.
!     ZSLOC = Sine of the longitudes of the subgrid.
!     ZCLOC = Cosine of the longitudes of the subgrid.

      ITOGOS=0

      ZCONOR=1./REAL(NPNPP)

      DO JJ=1,NDGL
        DO JL=1,NPNPP
          ZSLAC((JJ-1)*NPNPP+JL)=ZBO(JJ)+(ZBO(JJ+1)-ZBO(JJ))*(JL-0.5)
     &     *ZCONOR
        ENDDO
        DO JKL=1,NLOEN(JJ)
          ZMU(JKL+ITOGOS)=RMU(JJ)
        ENDDO

        ITOGOS=ITOGOS+NLOEN(JJ)
        ZCONOJ=2.*RPI/REAL(NLOEN(JJ)*NPNPP)

        DO JI=1,NLOEN(JJ)*NPNPP
          ZSLOC(JI,JJ)=SIN(ZCONOJ*(JI-REAL(1+NPNPP)*0.5))
          ZCLOC(JI,JJ)=COS(ZCONOJ*(JI-REAL(1+NPNPP)*0.5))
        ENDDO
      ENDDO

!     ------------------------------------------------------------------
!*
!     3. READING, UNPACKING AND PREPARING DATA.
!        --------------------------------------


!     3.1 *USNAVY* tape.


      DO JJ=1,JPNAV

!     Data reading.

        READ (1) IV

!     Data unpacking.

        CALL USNUNP(IV,ZPS,ZHH,ZHP,ZHM,ZRR,ZUR,ZTT)

        DO JI=1,JPNAV*2
          ZVA(JI,JJ,1)=ZPS(JI)
          ZVA(JI,JJ,2)=ZHH(JI)
          ZVA(JI,JJ,3)=ZUR(JI)
          ZVA(JI,JJ,4)=.25*(ZHP(JI)-ZHH(JI))*(ZHH(JI)-ZHM(JI))
          ZVA(JI,JJ,6)=ZRR(JI)
          ZVA(JI,JJ,7)=ZTT(JI)
        ENDDO
      ENDDO

!     Search for local maxima.

      INAV=JPNAV
      IPOCP=JPPOCP
      CALL LOCMAX(INAV,INAV*2,IPOCP,ZVA(1,1,2),ZVA(1,1,5))

!     Combined fields.

      DO JJ=1,JPNAV
        ZSURF=RPI*RA**2*(COS(RPI*(JJ-1)/REAL(JPNAV))
     &   -COS(RPI*JJ/REAL(JPNAV)))/REAL(JPNAV)
        DO JI=1,JPNAV*2
          ZVA(JI,JJ,5)=ZVA(JI,JJ,5)/ZSURF
          ZVA(JI,JJ,6)=ZVA(JI,JJ,4)*SQRT(ZVA(JI,JJ,6)/ZSURF)
        ENDDO
      ENDDO

!     3.2 "Fixed values" *N108* tape.


!     Data reading.

      DO JFL=1,JPNFIS
        DO JJ=3,JPAUT+2
          READ (2) (ZFLD(JI,JJ,JFL),JI=3,2*JPAUT+2)
        ENDDO
      ENDDO

!     3.3 "Monthly dependent" *N108* tape.


!     Data reading.

      DO JMOIS=1,JPNMOI
        IDEC=JPNFIS+JPNMOS*(JMOIS-1)
        DO JJ=3,JPAUT+2
          DO JJF=IDEC+1,IDEC+JPNMOS
            READ (10+JMOIS) (ZFLD(JI,JJ,JJF),JI=3,2*JPAUT+2)
          ENDDO
!              New SST data
          READ (3) (ZFLD(JI,JJ,IDEC+5),JI=3,2*JPAUT+2)
          DO JI=3,2*JPAUT+2
            IF (ZFLD(JI,JJ,IDEC+5).GT.140.) THEN

!               Floating ice : ZFLD was in Kelvin, but we take air temperature
              ZFLD(JI,JJ,IDEC+5)=MIN(ZFLD(JI,JJ,IDEC+1)+RTT,
     &         TMERGL-ZEPS)
            ELSE

!               Sea : ZFLD was in Celsius and is transformed to Kelvin
              ZFLD(JI,JJ,IDEC+5)=MAX(ZFLD(JI,JJ,IDEC+5)+RTT,
     &         TMERGL+ZEPS)
            ENDIF
          ENDDO
        ENDDO
      ENDDO

!     ------------------------------------------------------------------
!*
!     4. INTERPOLATION.
!        --------------


!     4.1 Interpolation 1


!     *USNAVY* origin :ZVA to ZS

!     JFL=1 fraction of water covered area
!        =2 mean orography
!        =3 orographycal and urbanisation roughness length (part three)
!        =4 orography standard deviation (part two)
!        =5 orographical and urbanisation roughness length (part one)
!        =6 orographical and urbanisation roughness length (part two)

!     *N108* origin :ZFLD to ZCMP
!         Monthly non dependent values.

!     JFL=1 fraction of water covered area
!        =2 mean orography
!        =3 orography standard deviation (part one)
!        =4 orography standard deviation (part two)
!        =5 orographical and urbanisation roughness length (part one)
!        =6 orographical and urbanisation roughness length (part two)
!        =7 orographical and urbanisation roughness length (part three)
!        =8 vegetation roughness length
!        =9 fraction of vegetation covered area
!        =10 fraction of permanent ice covered area
!        =11 fraction of bare soil area (1.-(1)-(9)-(10))
!        =12 solar albedo
!        =13 thermal emissivity.

!         Monthly dependent values.

!     JFL=14,19,... T at mean orography level (Celsius)
!        =15,20,... dT/dz at mean orography level
!        =16,21,... Td at mean orography level (Celsius)
!        =17,22,... dTd/dz at mean orography level
!        =18,23,... SST rapported at mean orography level.

      ITNAV=2*INAV*INAV
      ILEN=NDGL*NDLON
      ILEN1=(NDGL+2)*NDLON
      INFL=JPNCHS
      INFL1=2
      INFL2=INFL-JPNFCS
      INFIN1=6
      IINT=JPINT
      IJNT=JPJNT

!        Interpolation of Navy data (nearest point)
      CALL INTER1 (NDGL,NDLON,INAV,2*INAV,INFIN1,NPNPP,ITOGOS,ITNAV
     &,ICO,INJQ,INIQ,NLOEN(1),ILEN1,ZS,ZVA,ZSLAC,ZSLOC,ZCLOC)

!        Interpolation of N108 data without land/sea contrast (12 points)
      CALL INTER2 (NDGL,NDLON,IJNT,IINT,INFL1,NPNPP,ITOGOS
     &,ICO,INJQ,INIQ,NLOEN(1),ILEN,ZCMP,ZFLD,ZSLAC,ZSLOC,ZCLOC)

!        Interpolation of N108 data with land/sea contrast (12 or 4 points)
      CALL INTER6 (NDGL,NDLON,IJNT,IINT,INFL2,NPNPP,ITOGOS
     &,ICO,INJQ,INIQ,NLOEN(1),ILEN,ZCMP(1,JPNFCS+1),ZFLD(1,1,JPNFCS+1)
     &,ZSLAC,ZSLOC,ZCLOC,ZFLD(1,1,1),ZS(1,1),ZSPCM)

!     4.2 Preparing data for interpolation 2;ZVA is overwriten


!        Preparing data for topographic gradient correlation tensor(TGCT)-part
!        one
      CALL GTOPT(INAV,INAV*2,ZVA(1,1,2),ZVA(1,1,3),ZVA(1,1,5)
     &          ,ZVA(1,1,6))

!        Preparing data for TGCT-part two.The component 22 will be calculated
!        after the interpolation,using the normalisation.Square mean orography
!        is also saved.

      DO JJ=1,JPNAV
        DO JI=1,JPNAV*2
          ZVA(JI,JJ,1)=ZVA(JI,JJ,2)**2
          IF(ZVA(JI,JJ,7).EQ.0.) THEN
!             local isotropy
            ZVA(JI,JJ,2)=ZVA(JI,JJ,4)
            ZVA(JI,JJ,4)=0.
          ELSE
!             max.local anisotropy
            Z=SIN(ZVA(JI,JJ,7))
            ZVA(JI,JJ,2)=ZVA(JI,JJ,4)*2.*Z**2
            ZVA(JI,JJ,4)=-ZVA(JI,JJ,4)*2.*Z*COS(ZVA(JI,JJ,7))
          ENDIF
        ENDDO
      ENDDO

!     4.3 Interpolation 2

!     *USNAVY* origin: ZVA to ZS

!     JFL=1 square mean orography
!         2 TGCT-part two-11
!         3 TGCT-part one-11
!         4 TGCT-part two-12
!         5 TGCT-part one-22
!         6 TGCT-part one-12

      INFIN2=6
      CALL INTER1(NDGL,NDLON,INAV,INAV*2,INFIN2,NPNPP,ITOGOS,ITNAV,ICO
     &  ,INJQ,INIQ,NLOEN(1),ILEN1,ZS(1,INFIN1+1),ZVA,ZSLAC,ZSLOC,ZCLOC)

!     ------------------------------------------------------------------
!*
!     5. FINAL CALCULATIONS AND WRITING.
!        -------------------------------


!     5.1 Physical computations on the reduced gaussian grid.


!     Monthly non-dependent values.

!      1 Land/Sea index (1=land, but only at the end of the routine)
!      2 Orography (times g, idem)
!      3 Standard deviation of orography (times g, idem)
!      4 Anisotropy coefficient of topography
!      5 Direction of the pricipal axis of the topography
!      6 Roughness length (times g, idem))
!      7 Fraction of land
!      8 Fraction of vegetation
!      9 Albedo
!     10 Emissivity
!     11 Roughness length of the bare surface (times g, idem)

      DO J=1,ITOGOS
        Z=ZS(J,3)
        ZS(J,3)=ZS(J,7)-ZS(J,2)**2
        ZS(J,7)=Z
        Z=ZS(J,9)+ZS(J,11)
        IF(Z.EQ.0) THEN
          ZS(J,9)=ZS(J,4)*2.-ZS(J,8)
        ELSE
          Z=2.*ZS(J,3)/Z
          Z8=ZS(J,8)
          ZS(J,8)=ZS(J,8)+Z*ZS(J,9)
          ZS(J,9)=ZS(J,4)*2.+Z*ZS(J,11)-Z8
          ZS(J,10)=ZS(J,10)+Z*ZS(J,12)
        ENDIF
      ENDDO

!        Calculation of the degree of anisotropy and principal axis of
!        topography
      CALL GANISO(ITOGOS,ZS(1,8),ZS(1,9),ZS(1,10),ZS(1,12),ZS(1,13))

      DO J=1,ITOGOS
        ZS(J,6)=ZS(J,6)+SQRT(MAX(0.,ZS(J,5)))*ZS(J,3)
        ZS(J,6)=SQRT((ZFZ0OR*ZS(J,6))**2+ZZ0URB**2*ZS(J,7))
        ZS(J,3)=SQRT(MAX(0.,ZS(J,3)+ZS(J,4)))
        ZS(J,2)=ZS(J,2)+((FENVN-FENVS)*ZMU(J)+FENVN+FENVS)*0.5
     &   *ZS(J,3)*(1.-ZS(J,1))
        ZS(J,7)=ZS(J,1)

        IF (ZS(J,1).LE.ZSPCM) THEN
          ZS(J,11)=MAX(FACZ0*ZS(J,6),ZZ0MIN)
          ZS(J,6)=SQRT(ZS(J,6)**2+MAX(0.,MIN(1.,ZCMP(J,9)))
     &     *(MAX(0.,ZCMP(J,8)))**2)
          ZS(J,6)=MAX(FACZ0*ZS(J,6),ZZ0MIN)
          ZS(J,8)=MAX(0.,MIN(1.,ZCMP(J,9)/MAX(ZEPS,1.-ZCMP(J,1))))
          ZS(J,9)=MAX(ZALMER,MIN(ALCRIN,ZCMP(J,12)))
          ZS(J,10)=MAX(0.,MIN(1.,ZCMP(J,13)))
        ELSE
          ZS(J,8)=0.
          IF (ZCMP(J,12).LE.0.36) THEN
            ZS(J,11)=ZZ0MER
            ZS(J,6)=ZZ0MER
            ZS(J,9)=ZALMER
            ZS(J,10)=ZEMMER
          ELSE
            ZS(J,11)=ZZ0GLA
            ZS(J,6)=ZZ0GLA
            ZS(J,9)=ZALGLA
            ZS(J,10)=ZEMGLA
          ENDIF
        ENDIF
        ZS(J,4)=ZS(J,12)
        ZS(J,5)=ZS(J,13)
      ENDDO

      IF (LNORO) THEN

!     In this case another orography and a new land-sea mask -if asked- is used.
!     It is read on an ARPEGE file and, after checking the *CADRE*, it undergoes
!     a spectral truncation
        CALL RELNEW(LNLSM,ITOGOS,ZS(1,2),ZS(1,1))
      ELSE

!     Spectral fit to the orography. The ZS(.,2) field, still in meters,
!     will be overwriten by its spectrally fitted equivalent.
!     The spectral coefficients are in *XRNM*

        CALL RELSPE(ITOGOS,ZS(1,1),ZS(1,2),ZSPCM)
      ENDIF

!     Smoothing of roughness lengths.
!     The ZS(.,6) and ZS(.,11) fields, still in
!     meters, will be overwriten by their smoothed equivalent. Sea and
!     floating ice values will be preserved during the process.

!     ZBO is overwritten.

      DO JJ=1,NDGL
        INDICE=MIN(JJ,NDGL+1-JJ)
        INSIGN=SIGN(1,NDGNH-JJ)
        ZBO(JJ)=REAL(INSIGN)*ASIN(RMU(INDICE))
      ENDDO

      DO JIRY=1,NFLIS
        CALL LISLAP(ZS(1,6),NLOEN(1),NDGL,NDLON,ITOGOS,ZLONG,ZBO,FACDI,
     &   ZS(1,1),ZSPCM)
        CALL LISLAP(ZS(1,11),NLOEN(1),NDGL,NDLON,ITOGOS,ZLONG,ZBO,FACDI,
     &   ZS(1,1),ZSPCM)
      ENDDO

!     Monthly dependent values.

!     JPNFIF+(JMOIS-1)*JPNMOF+1  Surface Temperature
!     JPNFIF+(JMOIS-1)*JPNMOF+2  Deep Temperature
!     JPNFIF+(JMOIS-1)*JPNMOF+3  Relaxation deep Temperature
!     JPNFIF+(JMOIS-1)*JPNMOF+4  Soil moisture
!     JPNFIF+(JMOIS-1)*JPNMOF+5  Deep soil moisture
!     JPNFIF+(JMOIS-1)*JPNMOF+6  Relaxation deep soil moisture
!     JPNFIF+(JMOIS-1)*JPNMOF+7  Snow depth

      DO JMOIS=1,JPNMOI
        IDECF=JPNFIF+(JMOIS-1)*JPNMOF
        IDECS=JPNFIS+(JMOIS-1)*JPNMOS
        DO J=1,ITOGOS
          IF (ZS(J,1).LE.ZSPCM) THEN

!     Continent.

            ZS(J,IDECF+1)=ZCMP(J,IDECS+1)+RTT+ZCMP(J,IDECS+2)*(ZS(J,2)
     &                  -ZCMP(J,2))
            ZS(J,IDECF+3)=ZCMP(J,IDECS+3)+RTT+ZCMP(J,IDECS+4)*(ZS(J,2)
     &                  -ZCMP(J,2))
            ZS(J,IDECF+3)=MIN(ZS(J,IDECF+3),ZS(J,IDECF+1))
            ZS(J,IDECF+3)=FOHU(ZS(J,IDECF+3),ZS(J,IDECF+1))
            ZS(J,IDECF+3)=FOWR(MAX(0.,MIN(1.,ZS(J,IDECF+3))))
            ZXSN=MAX(0.,MIN(1.,ZCMP(J,10)/MAX(ZEPS,1.-ZCMP(J,1))))
            ZYSN=MAX(0.,MIN(1.,ZNEI1*ZS(J,IDECF+3)*(RTT
     &          -ZS(J,IDECF+1))))
            ZS(J,IDECF+7)=FOSN(ZXSN,ZYSN)
            ZS(J,IDECF+2)=ZS(J,IDECF+1)
            ZS(J,IDECF+4)=ZS(J,IDECF+3)
            ZS(J,IDECF+3)=ZS(J,IDECF+1)
            ZS(J,IDECF+5)=ZS(J,IDECF+4)
            ZS(J,IDECF+6)=ZS(J,IDECF+4)
          ELSE
            IF(ZCMP(J,IDECS+5).LT.TMERGL) THEN

!     Floating ice : SST.LT.TMERGL

              ZS(J,IDECF+1)=MIN(TMERGL-ZEPS,
     &         ZCMP(J,IDECS+5)-ZGST*(ZS(J,2)-ZCMP(J,2)))
            ELSE

!     Sea.

              ZS(J,IDECF+1)=MAX(TMERGL+ZEPS,
     &         ZCMP(J,IDECS+5)-ZGST*(ZS(J,2)-ZCMP(J,2)))
            ENDIF
            ZS(J,IDECF+4)=1.
            ZS(J,IDECF+7)=0.
            ZS(J,IDECF+2)=ZS(J,IDECF+1)
            ZS(J,IDECF+3)=ZS(J,IDECF+1)
            ZS(J,IDECF+5)=ZS(J,IDECF+4)
            ZS(J,IDECF+6)=ZS(J,IDECF+4)
          ENDIF
        ENDDO
      ENDDO

!     Time lag and attenuation of deep soil values.

      IF(JPNMOI.EQ.12) THEN
        ZTSHT=PPTSHT
        ZWSHT=PPWSHT
        INMOF=JPNMOF
        ILEN2=JPNMOF*(JPNMOI-1)+2
        CALL INCLAG(ZS(1,JPNFIF+1),ZTSHT,ITOGOS,ILEN1,ILEN2,INMOF)
        CALL INCLAG(ZS(1,JPNFIF+4),ZWSHT,ITOGOS,ILEN1,ILEN2,INMOF)

!     Time lag and attenuation of deep relaxation values.

        ZTSHT=4.*PPTSHT
        ZWSHT=4.*PPWSHT
        CALL INCLAG(ZS(1,JPNFIF+2),ZTSHT,ITOGOS,ILEN1,ILEN2,INMOF)
        CALL INCLAG(ZS(1,JPNFIF+5),ZWSHT,ITOGOS,ILEN1,ILEN2,INMOF)

        DO JMOIS=1,JPNMOI
          IDEC=JPNFIF+JPNMOF*(JMOIS-1)
          DO J=1,ITOGOS
            IF(ZS(J,1).GT.ZSPCM) THEN
              ZS(J,IDEC+2)=ZS(J,IDEC+1)
              ZS(J,IDEC+3)=ZS(J,IDEC+1)
              ZS(J,IDEC+5)=ZS(J,IDEC+4)
              ZS(J,IDEC+6)=ZS(J,IDEC+4)
            ENDIF
          ENDDO
        ENDDO

      ENDIF

!     5.2 Addition of "polar" values



      INFCF=JPNFCF
      INCHF=JPNCHF
!      ITOGOS and ZS are overwritten
      CALL POLADD(INCHF,INFCF,NDGL,ITOGOS,ILEN1,NLOEN(1),INIP,ZS,ZSPCM)
!     At the poles, the orography variance is isotropic
      DO JI=1,NLOEN(1)
        ZS(JI,4)=1.
        ZS(JI,5)=0.
        ZS(ITOGOS-NLOEN(1)+JI,4)=1.
        ZS(ITOGOS-NLOEN(1)+JI,5)=0.
      ENDDO

!     5.3 Translation into final units.




      DO J=1,ITOGOS
        ZS(J,1)=MAX(0.,SIGN(1.,ZSPCM-ZS(J,1)))
        ZS(J,2)=RG*ZS(J,2)
        ZS(J,3)=RG*ZS(J,3)
        ZS(J,11)=RG*ZS(J,11)
        ZS(J,6)=RG*ZS(J,6)
        ZS(J,7)=1.-ZS(J,7)
      ENDDO
      DO J=1,NSEFRE
        XRNM(J)=RG*XRNM(J)
      ENDDO

!     5.4 Final writing on ARPEGE files as results.


!     Field identifiers

      CLPREF( 1)='SURF    '
      CLPREF( 2)='SURF    '
      CLPREF( 3)='SURF    '
      CLPREF( 4)='SURF    '
      CLPREF( 5)='SURF    '
      CLPREF( 6)='SURF    '
      CLPREF( 7)='SURF    '
      CLPREF( 8)='SURF    '
      CLPREF( 9)='SURF    '
      CLPREF(10)='SURF    '
      CLPREF(11)='SURF    '
      CLPREF(12)='SURF    '
      CLPREF(13)='PROF    '
      CLPREF(14)='RELA    '
      CLPREF(15)='SURF    '
      CLPREF(16)='PROF    '
      CLPREF(17)='RELA    '
      CLPREF(18)='SURF    '
      CLPREF( 0)='SPECSURF'
      CLSUFF( 1)='IND.TERREMER'
      CLSUFF( 2)='GEOPOTENTIEL'
      CLSUFF( 3)='ET.GEOPOTENTIEL'
      CLSUFF( 4)='VAR.GEOP.ANISO'
      CLSUFF( 5)='VAR.GEOP.DIREC'
      CLSUFF( 6)='Z0.FOIS.G'
      CLSUFF( 7)='PROP.TERRE'
      CLSUFF( 8)='PROP.VEGETATION'
      CLSUFF( 9)='ALBEDO'
      CLSUFF(10)='EMISSIVITE'
      CLSUFF(11)='Z0REL.FOIS.G'
      CLSUFF(12)='TEMPERATURE'
      CLSUFF(13)='TEMPERATURE'
      CLSUFF(14)='TEMPERATURE'
      CLSUFF(15)='PROP.RMAX.EAU'
      CLSUFF(16)='PROP.RMAX.EAU'
      CLSUFF(17)='PROP.RMAX.EAU'
      CLSUFF(18)='RESERV.NEIGE'
      CLSUFF( 0)='GEOPOTENTIEL'

!        Definition of the "CADRE" of ARPEGE files.

      CLNOMC='Const.Clim.Surfa'
      ITYPTR=NSTTYP
      ITRONC=NSMAX
      LLGARD=.TRUE.

      INOZPA(1)=NMEN(1)
      ZSINLA(1)=1.
      DO J=2,NDGNH+1
        INOZPA(J)=NMEN(J-1)
        ZSINLA(J)=RMU(J-1)
      ENDDO

      CALL FACADE (CLNOMC,ITYPTR,SLAPO,GLOPO,SLOPO,FACDI,
     &             ITRONC,NDGL+2,NDLON,INIP(1),INOZPA(1),ZSINLA(1),
     &             NFLEV,VP00,VALH,VBH,LLGARD)

      LLNOMM=.TRUE.
      CLSTTO='NEW'
      CLSTTF='KEEP'
      LLERFA=.TRUE.
      LLIMST=.TRUE.
      INIMES=1
      INBARP=JPNFIF+JPNMOF+1
      LLTOUT=.TRUE.

      DO J=2,JPLDAT
        IDATEF(J)=0
      ENDDO

      IDATEF(1)=1
      IDATEF(3)=15
      IDATEF(6)=1

!     First of all, writing of constant fields on the first file.

      INUME1=41
      CLNOMF='Const.Clim.01'
      IDATEF(2)=1
      INIVAU=0
      LLCOSP=.FALSE.

      CALL FAITOU (IREP,INUME1,LLNOMM,CLNOMF,CLSTTO,LLERFA,LLIMST,
     &             INIMES,INBARP,INBARI,CLNOMC)

      CALL FANDAR (IREP,INUME1,IDATEF)

!        Get GRIB options valid for first file.

      CALL FAVEUR (IREP,INUME1,INGRIB,INBPDG,INBCSP,ISTRON,IPUILA,
     &             IDMOPL)

      DO JFL=1,JPNFIF

        IF (CLPREF(JFL).EQ.'SURF'.AND.CLSUFF(JFL).EQ.'GEOPOTENTIEL') 
     &   THEN

!        Orography is not packed at all, in order to keep the 2 repre-
!     sentations of this field in spectral agreement.

!     Change GRIB level of coding to "none"

          INGRIG=0
          CALL FAGOTE (IREP,INUME1,INGRIG,INBPDG,INBCSP,ISTRON,IPUILA,
     &     IDMOPL)

!     Grid-point orography

          CALL FAIENC (IREP,INUME1,CLPREF(JFL),INIVAU,CLSUFF(JFL),
     &     ZS(1,JFL),LLCOSP)

!     Spectral orography

          IPRSUF=0
          CALL FAIENC (IREP,INUME1,CLPREF(IPRSUF),INIVAU,CLSUFF(IPRSUF),
     &     XRNM,.TRUE.)

!     Reset previous GRIB options

          CALL FAGOTE (IREP,INUME1,INGRIB,INBPDG,INBCSP,ISTRON,IPUILA,
     &     IDMOPL)
        ELSE

!     Standard case.

          CALL FAIENC (IREP,INUME1,CLPREF(JFL),INIVAU,CLSUFF(JFL),
     &     ZS(1,JFL),LLCOSP)
        ENDIF

      ENDDO

!     Now, loop over months to complete the work.

      DO JMOIS=1,JPNMOI
        INUMER=40+JMOIS

        IF (JMOIS.NE.1) THEN

!     Open ARPEGE file, and copy constant records from first file.
!     ( Thus, no extra decoding/recoding occurs; and we are sure that
!     the constant fields are exactly the same in all files treated.

          WRITE (UNIT=CLNOMF,FMT='(''Const.Clim.'',I2.2)') JMOIS
          IDATEF(2)=JMOIS

          CALL FAITOU (IREP,INUMER,LLNOMM,CLNOMF,CLSTTO,LLERFA,LLIMST,
     &     INIMES,INBARP,INBARI,CLNOMC)
          CALL FANDAR (IREP,INUMER,IDATEF)

          DO JFL=0,JPNFIF

            CALL FACOCH (IREP,INUME1,INUMER,CLPREF(JFL),INIVAU,
     &                   CLSUFF(JFL))

          ENDDO

        ENDIF

!     Climatological fields, varying according to month.

        DO JKL=1,JPNMOF
          IPRSUF=JPNFIF+JKL
          IFL=IPRSUF+JPNMOF*(JMOIS-1)

          CALL FAIENC (IREP,INUMER,CLPREF(IPRSUF),INIVAU,CLSUFF(IPRSUF),
     &     ZS(1,IFL),LLCOSP)

        ENDDO

        IF (JMOIS.NE.1) THEN
          CALL LFILAF (IREP,INUMER,.TRUE.)
          CALL FAIRME (IREP,INUMER,CLSTTF)
        ENDIF

      ENDDO

      CALL LFILAF (IREP,INUME1,.TRUE.)
      CALL FAIRME (IREP,INUME1,CLSTTF)

!*
!     6. DEALLOCATE TEMPORARY SPACE
!        --------------------------

      DEALLOCATE ( ZVA  )
      DEALLOCATE ( ZFLD )

      RETURN
      END SUBROUTINE INCLIA
