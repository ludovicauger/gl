      SUBROUTINE EINCLIA

!**** *EINCLIA*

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
!       The target grid is a regular grid(geographical or in plan-progection)
!     with rotation of the pole(if asked)
!       Input data are coming from the *USNAVY* tape and from two *N108*
!     intermediate storage tapes for all fields defined at a coarser
!     resolution (fixed or monthly dependent).

!**   INTERFACE.
!     ----------

!     CALL EINCLIA

!     METHOD.
!     -------

!       The *USNAVY* dataset is read on unit 1.
!       A subgrid of the final grid is introduced, and a value on
!     this subgrid is the value of the nearest point on the initial
!     grid.
!       The"fixed" N108 dataset is read on unit 2.
!       The "month-dependent" N108 dataset are read on unit n, n=11,22.
!       The values on the subgrid for this part of the information is
!     obtained by a 12-point interpolation operator applied on the N108
!     grid.
!       The valus  on the final grid are the averages of the values
!     in the boxes (a box is the part of the subgrid corresponding to a
!     point of the final grid).
!       The 11 "fixed" output fields
!     and the 5 "month-dependent" fields are written
!?????on unit n, n=41,52 (one output unit per month)

!     EXTERNALS.
!     ----------

!        USNUNP
!        LOCMAX
!        EINTER1
!        EINTER2
!        EINTER6
!        ETIBIHI
!        EREESPESM
!        ESPEREESM
!        ELISLAP
!        LAGATT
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
!        EGANISO

!     AUTHORS.
!     --------

!         J.F. GELEYN  M. DEQUE  J. CLOCHARD  Y. BOUTELOUP  1 FEB 91.

!     MODIFICATIONS.
!     --------------

!        modified by M. Deque 91-06-01 (adds relaxation deep values,
!          takes new SST data on fort.3, makes use of standard thermodynamics,
!          and longitude is in radian )
!        modified by E. Cordoneanu 92-02-01 (adds two fields for anisotropic
!          orography variance)
!        modified by M. Deque 92-02-15 (adds the roughness length of the bare
!          surface and reads on unit 'Neworog' a new orography (when LNORO=.T.)
!        modified by E. Cordoneanu 92-04-01 (the final grid is a regular grid ,
!          geographical or in plan-projection.
!        Modified by R. EL Khatib : 94-03-08 comdecks YOMCLA and PTRSPOR
!        Modified by P. Le Moigne : 95-09-05 reading of a new landsea mask
!                                            (when LNLSM and LNORO)
!        Modified by P. Le Moigne : 96-03-11 correction of bug in reading 
!                                            external orography.
!        Modified by R. EL Khatib : 97-07-17 Force NSOTRP=0 in file frame
!        Modified by D. Giard     : 97-11-10 Updating calls and dimensions
!                                            (wihout checking)

!------------------------------------------------------------------------------


      USE PARCLI   , ONLY : JPNAV    ,JPPOCP   ,JPAUT    ,JPINT    ,
     &            JPJNT    ,JPNFIN   ,JPNFIS   ,JPNMOS   ,JPNFIF   ,
     &            JPNMOF   ,JPNMOI   ,JPNFCS   ,PPTSHT   ,PPWSHT   ,
     &            JPLDAT
      USE PARCLIMF , ONLY : JPNCHS   ,JPNCHF
      USE YOMDIM   , ONLY : NDGL     ,NDGNH    ,NDGSA    ,NDGEN    ,
     &            NDLON    ,NDLSM    ,NDGUN    ,NDGUX    ,NDLUN    ,
     &            NDLUX    ,NFLEV    ,NMSMAX   ,NSMAX    ,NSEFRE
      USE YOMDIL   , ONLY : NPOTYP   ,SLAPO    ,GLAPO    ,SLOPO    ,
     &            GLOPO    ,FACDI
      USE YOMCLA   , ONLY : NPNPP    ,NFLIS    ,FACZ0    ,FENVN    ,
     &            LNORO    ,LNLSM    ,LNEWORO  ,LNEWORO2 ,LKEYF
      USE YOMLUN   , ONLY : NULOUT
      USE YOMGEM   , ONLY : NSTAGP   ,VALH     ,VBH      ,NSTTYP   ,
     &            RMUCEN   ,RLOCEN   ,RSTRET   ,NBDYSZ   ,VP00
      USE YOMCST   , ONLY : RPI      ,RA       ,RG       ,RV       ,
     &            RCPV     ,RETV     ,RCW      ,RCS      ,RLVTT    ,
     &            RLSTT    ,RTT      ,RALPW    ,RBETW    ,RGAMW    ,
     &            RALPS    ,RBETS    ,RGAMS    ,RALPD    ,RBETD    ,
     &            RGAMD
      USE YOMPHY1  , ONLY : ALCRIN   ,TMERGL
      USE YEMDIM   , ONLY : NBZONG   ,NBZONL
      USE YEMGEO   , ONLY : NROTEQ   ,NSOTRP   ,NGIV0    ,ERPK     ,
     &            ELONR    ,ELATR    ,ELON1    ,ELAT1    ,ELON2    ,
     &            ELAT2    ,ELON0    ,ELAT0    ,EDELX    ,EDELY    ,
     &            ELX      ,ELY      ,EXWN     ,EYWN     ,EBETA    ,
     &            LMAP     ,LBIPX    ,LBIPY
      USE PTRSPOR  , ONLY : XRNM     ,XSNM     ,XREV     ,XPDS


      REAL ZS((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1),JPNCHF),ZBO(NDGL+1)
     &,ZLONG(NDGL),ZCMP((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1),JPNCHS)
     &,ZSINLA(NDGNH+1),ZVALH(0:100),ZVBH(0:100)
      INTEGER INIP(NDGL+2),INOZPA(NDGNH+1)

      REAL ZVA(JPNAV*2,JPNAV,JPNFIN)
     &,ZPS(JPNAV*2),ZHH(JPNAV*2),ZHP(JPNAV*2),ZHM(JPNAV*2),ZTT(JPNAV*2)
     &,ZRR(JPNAV*2),ZUR(JPNAV*2),ZFLD(JPINT,JPJNT,JPNCHS)

      INTEGER IV(JPNAV*2),IDATEF(JPLDAT)
      CHARACTER CLNOMC*16, CLNOMF*14, CLSTTO*7, CLSTTF*6
      CHARACTER CLPREF (0:JPNMOF+JPNFIF)*8, CLSUFF (0:JPNMOF+JPNFIF)*20
      LOGICAL LLTOUT,LLIMST,LLCOSP,LLGARD,LLMAP,LLNOMM,LLERFA,LLPOLE

      REAL ZWRITE(NDLON*NDGL)
      REAL ZWRITE2(NDLON*NDGL)

#include "fcttrm.h"

!     Relative humidity function (from Td and T).
      FOHU(TDARG,TARG)=ES(TDARG)/ES(TARG)

!     Soil relative water content function (from surface relative
!     humidity).
      FOWR(HUARG)=ACOS(1.-2.*HUARG)/RPI

!     Empirical snow climatology function.
      FOSN(XARG,YARG)=MAX(0.,(ZNEI2*XARG)/(ZNEI3-XARG)
     &                         +ZNEI4*(1.-COS(RPI*YARG)))

!     ------------------------------------------------------------------
!*
!     1. SET INITIAL VALUES.
!        -------------------
      write(0,fmt='(''$$$$$1'')')


 101  FORMAT(10F8.1/10F8.1)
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
      SLAPO=SIN(ZLAPOD)
      GLAPO=COS(ZLAPOD)
      SLOPO=SIN(ZLOPOD)
      GLOPO=COS(ZLOPOD)
      FACDI=RSTRET
      NPOTYP=NSTTYP
      ZEPS=1.E-06
      ZSECUR=1.E-12

!     DO JY = 1,NDGL
!       DO JX = 0,NDLSM
!         XREV(JX,JY) = 0.
!         XPDS(JX,JY) = 0.
!       ENDDO
!     ENDDO
      DO J=1,NBDYSZ
        XREV(J) = 0.
        XPDS(J) = 0.
      ENDDO

      DO JL = 1,NDGL*NDLON
        ZWRITE(JL)= 0.
        ZWRITE2(JL)= 0.
      ENDDO

!     ------------------------------------------------------------------
!*
!     2. READING, UNPACKING AND PREPARING DATA.
!        --------------------------------------
      write(0,fmt='(''$$$$$2'')')


!     2.1 *USNAVY* tape.


      DO JJ=JPNAV,1,-1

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
      write(0,fmt='(''$$$$$3'')')

!     Search for local maxima.

      INAV=JPNAV
      IPOCP=JPPOCP
      CALL LOCMAX(INAV,INAV*2,IPOCP,ZVA(1,1,2),ZVA(1,1,5))

      write(0,fmt='(''$$$$$4'')')
!     Combined fields.

      DO JJ=1,JPNAV
        ZSURF=RPI*RA**2*(COS(RPI*(JJ-1)/REAL(JPNAV))
     &   -COS(RPI*JJ/REAL(JPNAV)))/REAL(JPNAV)
        DO JI=1,JPNAV*2
          ZVA(JI,JJ,5)=ZVA(JI,JJ,5)/ZSURF
          ZVA(JI,JJ,6)=ZVA(JI,JJ,4)*SQRT(ZVA(JI,JJ,6)/ZSURF)
        ENDDO
      ENDDO

!     2.2 "Fixed values" *N108* tape.


!     Data reading.

      DO JFL=1,JPNFIS
        DO JJ=JPAUT+2,3,-1
          READ (2) (ZFLD(JI,JJ,JFL),JI=3,2*JPAUT+2)
        ENDDO
      ENDDO

!     2.3 "Monthly dependent" *N108* tape


!     Data reading.

      DO JMOIS=1,JPNMOI
        IDEC=JPNFIS+JPNMOS*(JMOIS-1)
        DO JJ=JPAUT+2,3,-1
          DO JJF=IDEC+1,IDEC+JPNMOS
            READ (10+JMOIS) (ZFLD(JI,JJ,JJF),JI=3,2*JPAUT+2)
          ENDDO

!     New SST data

          READ (3) (ZFLD(JI,JJ,IDEC+5),JI=3,2*JPAUT+2)
          DO JI=3,2*JPAUT+2
            IF (ZFLD(JI,JJ,IDEC+5).GT.140.) THEN

!        Floating ice : ZFLD was in Kelvin, but we take air temperature

              ZFLD(JI,JJ,IDEC+5)=MIN(ZFLD(JI,JJ,IDEC+1)+RTT,
     &         TMERGL-ZEPS)
            ELSE

!        Sea : ZFLD was in Celsius and is transformed to Kelvin

              ZFLD(JI,JJ,IDEC+5)=MAX(ZFLD(JI,JJ,IDEC+5)+RTT,
     &         TMERGL+ZEPS)
            ENDIF
          ENDDO
        ENDDO
      ENDDO
      write(0,fmt='(''$$$$$5'')')

!     ------------------------------------------------------------------
!*
!     3. INTERPOLATION.
!        --------------


!     3.1 Interpolation 1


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

      IXFING=NDLUX-NDLUN+1
      IYFING=NDGUX-NDGUN+1
      ITFING=IXFING*IYFING
      ITNAV=2*INAV*INAV
      INFL=JPNCHS
      INFL1=2
      INFL2=INFL-JPNFCS
      INFIN1=6
      IINT=JPINT
      IJNT=JPJNT
      ICO=NPNPP*NPNPP


!        Interpolation of Navy data (nearest point)

      CALL EINTER1 (ZVA,INAV,2*INAV,ITNAV,INFIN1,ZS,IYFING,IXFING
     &,ITFING,EDELX,EDELY,NPNPP,ICO,NULOUT)
      write(0,fmt='(''$$$$$6'')')

!        Interpolation of N108 data without land/sea contrast (12 points)

      CALL EINTER2 (ZFLD,IJNT,IINT,INFL1,ZCMP,IYFING,IXFING,ITFING
     &,EDELX,EDELY,NPNPP,ICO,NULOUT)
      write(0,fmt='(''$$$$$7'')')

!        Interpolation of N108 data with land/sea contrast (12 points)

      CALL EINTER6 (ZFLD(1,1,JPNFCS+1),IJNT,IINT,INFL2,ZCMP(1,JPNFCS+1)
     &,IYFING,IXFING,ITFING,EDELX,EDELY,NPNPP,ICO,NULOUT
     &,ZFLD(1,1,1),ZS(1,1),ZSPCM)
      write(0,fmt='(''$$$$$8'')')

!     3.2 Preparing data for interpolation 2;ZVA is overwriten


!        Preparing data for topographic gradient correlation tensor(TGCT)-part
!        one
      CALL GTOPT(INAV,INAV*2,ZVA(1,1,2),ZVA(1,1,3),ZVA(1,1,5)
     &          ,ZVA(1,1,6))
      write(0,fmt='(''$$$$$9'')')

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
      write(0,fmt='(''$$$$$10'')')

!     3.3 Interpolation 2

!     *USNAVY* origin: ZVA to ZS

!     JFL=1 square mean orography
!         2 TGCT-part two-11
!         3 TGCT-part one-11
!         4 TGCT-part two-12
!         5 TGCT-part one-22
!         6 TGCT-part one-12

      INFIN2=6
      CALL EINTER1(ZVA,INAV,INAV*2,ITNAV,INFIN2,ZS(1,INFIN1+1),IYFING
     &      ,IXFING,ITFING,EDELX,EDELY,NPNPP,ICO,NULOUT)

      write(0,fmt='(''$$$$$11'')')
!     ------------------------------------------------------------------
!*
!     4. FINAL CALCULATIONS AND WRITING.
!        -------------------------------


!     4.1 Physical computations on the final grid.


!     4.1.1 Monthly non-dependent values.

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

      DO J=1,ITFING
        Z=ZS(J,3)
        ZS(J,3)=ZS(J,7)-ZS(J,2)**2
        ZS(J,7)=Z
        Z=ZS(J,9)+ZS(J,11)
        IF(Z.EQ.0.) THEN
          ZS(J,9)=ZS(J,4)*2.-ZS(J,8)
        ELSE
          Z=2.*ZS(J,3)/MAX(Z,ZSECUR)
          Z8=ZS(J,8)
          ZS(J,8)=ZS(J,8)+Z*ZS(J,9)
          ZS(J,9)=ZS(J,4)*2.+Z*ZS(J,11)-Z8
          ZS(J,10)=ZS(J,10)+Z*ZS(J,12)
        ENDIF
      ENDDO

!        Calculation of the degree of anisotrpy and principal axis of
!        topography
      write(0,fmt='(''$$$$$12'')')

      CALL EGANISO(ITFING,ZS(1,8),ZS(1,9),ZS(1,10),ZS(1,12),ZS(1,13))
      write(0,fmt='(''$$$$$13'')')

      DO J=1,ITFING
        ZS(J,6)=ZS(J,6)+SQRT(MAX(0.,ZS(J,5)))*ZS(J,3)
        ZS(J,6)=SQRT((ZFZ0OR*ZS(J,6))**2+ZZ0URB**2*ZS(J,7))
        ZS(J,3)=SQRT(MAX(0.,ZS(J,3)+ZS(J,4)))
        ZS(J,2)=ZS(J,2)+FENVN*ZS(J,3)*(1.-ZS(J,1))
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
      write(0,fmt='(''$$$$$14'')')

!     4.1.2 Fit of the orography

      IF (LNLSM.AND..NOT.LNORO) THEN
        WRITE (NULOUT,*)' IF YOU WANT TO IMPORT A NEW LANSEA MASK'
        WRITE (NULOUT,*)' ASK FOR A NEW OROGRAPHY !!!'
        CALL ABOR1
      ENDIF
      IF (LNORO) THEN


!     In this option another orography is used.
!     It is read on an ALADIN file and, after checking the *CADRE*, it undergoes
!     the biperiodicisation and spectral fit.

        INUMER = 7
        CALL FAITOU(IREP,INUMER,.TRUE.,'Neworog','OLD',.TRUE.,.TRUE.
     &   ,1,1,1,'Cadre.orog      ')
        IINF=1
        ZEPS   = 1E-6

        CALL ECHIEN('Cadre.orog      ',INUMER,ITYPTR,LLMAP,
     &   ITRONC,IDGL,IDLON,INIP,INOZPA,ZSINLA,
     &   ZBETA,IFLEV,ZREF,ZVALH,ZVBH,IINF,
     &   ZEPS,NULOUT)

        DO J=1,NDGNH+1
          INOZPA(J)=0
          ZSINLA(J)=0.
        ENDDO

        ZSINLA(1)  = REAL(NROTEQ)
        ZSINLA(2)  = ELONR
        ZSINLA(3)  = ELATR
        ZSINLA(4)  = ELON1
        ZSINLA(5)  = ELAT1
        ZSINLA(6)  = ELON2
        ZSINLA(7)  = ELAT2
        ZSINLA(8)  = ELON0
        ZSINLA(9)  = ELAT0
        ZSINLA(10) = ERPK
        ZSINLA(11) = REAL(NSOTRP)
        ZSINLA(12) = REAL(NGIV0)
        ZSINLA(13) = ELX
        ZSINLA(14) = ELY
        ZBETA      = EBETA

        INIP(1) = 10
        INIP(3) = NDLUN
        INIP(4) = NDLUX
        INIP(5) = NDGUN
        INIP(6) = NDGUX

        IINF=-1
        CALL ECHIEN('Cadre.orog      ',INUMER,NMSMAX,LMAP,
     &   NSMAX,NDGL,NDLON,INIP,INOZPA,ZSINLA,
     &   ZBETA,IFLEV,ZREF,ZVALH,ZVBH,IINF,
     &   ZEPS,NULOUT)

        INC = NDLON
        ISHFT = NDLUN-1
        IF(INIP(2).EQ.0) THEN
          INC = IXFING
          ISHFT=0
        ENDIF

        CALL FACILE(IREP,INUMER,'SURF',1,'GEOPOTENTIEL',ZWRITE,
     &   .FALSE.)

        INDEX1 = 0
        INDEX2 = 0
        DO JY = NDGUN, NDGUX
          DO JX = 1,IXFING
            ZS(JX + INDEX1,2) = ZWRITE(JX +ISHFT + INDEX2)/RG
          ENDDO
          INDEX1 = INDEX1 + IXFING
          INDEX2 = INDEX2 + INC
        ENDDO

        IF (LNLSM) THEN
          CALL FACILE(IREP,INUMER,'SURF',1,'IND.TERREMER',ZWRITE2,
     &     .FALSE.)

          INDEX1 = 0
          INDEX2 = 0
          DO JY = NDGUN, NDGUX
            DO JX = 1,IXFING
              ZS(JX + INDEX1,1) = ZWRITE2(JX +ISHFT + INDEX2)
            ENDDO
            INDEX1 = INDEX1 + IXFING
            INDEX2 = INDEX2 + INC
          ENDDO

        ENDIF
      ENDIF

!     Spectral fit to the orography. The ZS(.,2) field, still in meters,
!     will be overwriten by its spectrally fitted equivalent.
!     The spectral coefficients are in *XRNM*

      ZMAXI= -1E30
      ZMINI=  1E30

      INDEX=0
      DO JY=1,IYFING
        DO JX=1,IXFING
!jfe     XREV(JX+NDLUN-1,JY+NDGUN-1)=ZS(INDEX+JX,2)
          XREV(JX+NSTAGP(JY))=ZS(INDEX+JX,2)
          IF(ZMAXI.LT.ZS(INDEX+JX,2)) ZMAXI=ZS(INDEX+JX,2)
          IF(ZMINI.GT.ZS(INDEX+JX,2)) ZMINI=ZS(INDEX+JX,2)
        ENDDO
        INDEX=INDEX+IXFING
      ENDDO

      WRITE(NULOUT,*) 'ARRAY: OROGRAPHY *'
      WRITE(NULOUT,*) ' MAXIMUM VALUE: ',ZMAXI
      WRITE(NULOUT,*) ' MINIMUM VALUE: ',ZMINI

!*       Biperiodization.

      CALL ETIBIHI(NDLUN,NDLON,NDGUN,NDGL,1,NDLUX,NDGUX,0,NDLSM,
     &             NDGSA,NDGEN,XREV,LBIPX,LBIPY,NULOUT)

!***     Spectral fit.

      IF (LKEYF) THEN
        IF (.NOT.LNEWORO2.AND..NOT.LNEWORO) THEN
          CALL EREESPESM(1,1,XSNM,XREV)

          DO JS = 1,NSEFRE
            XRNM(JS) = XSNM(JS)
          ENDDO

          CALL ESPEREESM(1,1,XSNM,XREV)

          INDEX=0
          DO JY=1,IYFING
            DO JX=1,IXFING
              ZS(INDEX+JX,2) = XREV(JX+NSTAGP(JY))
!jfe           ZS(INDEX+JX,2) = XREV(JX+NDLUN-1,JY+NDGUN-1)
            ENDDO
            INDEX=INDEX+IXFING
          ENDDO
        ELSE
          CALL ERELSPE(ITFING,ZS(1,1),ZS(1,2),ZSPCM)
        ENDIF
      ELSE
        DO JS = 1,NSEFRE
          XRNM(JS) = 0.
        ENDDO
      ENDIF

!     4.1.3 Smoothing of roughness lengths.

!     The ZS(.,6) and ZS(.,11) fields, still in
!     meters, will be overwriten by their smoothed equivalent. Sea and
!     floating ice values will be preserved during the process.


      DO JLOOP = 1,NFLIS
        CALL ELISLAP(ZS(1,6),IYFING,IXFING,ITFING,
     &   ZS(1,1),ZSPCM)
        CALL ELISLAP(ZS(1,11),IYFING,IXFING,ITFING,
     &   ZS(1,1),ZSPCM)
      ENDDO

!     4.1.4 Monthly dependent values.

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
        DO J=1,ITFING
          IF (ZS(J,1).LE.ZSPCM) THEN

!     Continent.

            ZS(J,IDECF+1)=ZCMP(J,IDECS+1)+RTT+ZCMP(J,IDECS+2)*(ZS(J,2)
     &       -ZCMP(J,2))
            ZS(J,IDECF+3)=ZCMP(J,IDECS+3)+RTT+ZCMP(J,IDECS+4)*(ZS(J,2)
     &       -ZCMP(J,2))
            ZS(J,IDECF+3)=MIN(ZS(J,IDECF+3),ZS(J,IDECF+1))
            ZS(J,IDECF+3)=FOHU(ZS(J,IDECF+3),ZS(J,IDECF+1))
            ZS(J,IDECF+3)=FOWR(MAX(0.,MIN(1.,ZS(J,IDECF+3))))
            ZXSN=MAX(0.,MIN(1.,ZCMP(J,10)/MAX(ZEPS,1.-ZCMP(J,1))))
            ZYSN=MAX(0.,MIN(1.,ZNEI1*ZS(J,IDECF+3)*(RTT
     &       -ZS(J,IDECF+1))))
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

!     4.1.5 Time lag and attenuation of the annual cycle

      IF(JPNMOI.EQ.12) THEN
!     Deep soil values.
        ZTSHT=PPTSHT
        ZWSHT=PPWSHT
        INMOF=JPNMOF
        ILEN2=JPNMOF*(JPNMOI-1)+2
        CALL INCLAG(ZS(1,JPNFIF+1),ZTSHT,ITFING,ITFING,ILEN2,INMOF)
        CALL INCLAG(ZS(1,JPNFIF+4),ZWSHT,ITFING,ITFING,ILEN2,INMOF)

!     Relaxation values.

        ZTSHT=4.*PPTSHT
        ZWSHT=4.*PPWSHT
        CALL INCLAG(ZS(1,JPNFIF+2),ZTSHT,ITFING,ITFING,ILEN2,INMOF)
        CALL INCLAG(ZS(1,JPNFIF+5),ZWSHT,ITFING,ITFING,ILEN2,INMOF)

        DO JMOIS=1,JPNMOI
          IDEC=JPNFIF+JPNMOF*(JMOIS-1)
          DO J=1,ITFING
            IF(ZS(J,1).GT.ZSPCM) THEN
              ZS(J,IDEC+2)=ZS(J,IDEC+1)
              ZS(J,IDEC+3)=ZS(J,IDEC+1)
              ZS(J,IDEC+5)=ZS(J,IDEC+4)
              ZS(J,IDEC+6)=ZS(J,IDEC+4)
            ENDIF
          ENDDO
        ENDDO

      ENDIF

!     4.2 Translation into final units.




      DO J=1,ITFING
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
!     DO JY=1,NDGL
!       DO JX=1,NDLON
!         XREV(JX,JY)=RG*XREV(JX,JY)
!       ENDDO
!     ENDDO
      DO JJ=1,NBDYSZ
        XREV(JJ)=RG*XREV(JJ)
      ENDDO

!     4.3 Final writing on ARPEGE files as results.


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
      ITYPTR=-NMSMAX
      ITRONC=NSMAX
      LLGARD=.TRUE.

      DO J=1,NDGNH+1
        INOZPA(J)=0
        ZSINLA(J)=0.
      ENDDO

      DO J=1,NDGL+2
        INIP(J) = 0
      ENDDO

      ZSINLA(1)  = REAL(NROTEQ)
      ZSINLA(2)  = ELONR
      ZSINLA(3)  = ELATR
      ZSINLA(4)  = ELON1
      ZSINLA(5)  = ELAT1
      ZSINLA(6)  = ELON2
      ZSINLA(7)  = ELAT2
      ZSINLA(8)  = ELON0
      ZSINLA(9)  = ELAT0
      ZSINLA(10) = ERPK
      ZSINLA(11) = 0.
      ZSINLA(12) = REAL(NGIV0)
      ZSINLA(13) = ELX
      ZSINLA(14) = ELY
      ZSINLA(15) = EDELX
      ZSINLA(16) = EDELY
      ZSINLA(17) = EXWN
      ZSINLA(18) = EYWN

      INIP(1) = 10
      INIP(2) = 1
      IF(.NOT.LKEYF) INIP(2) = -1
      INIP(3) = NDLUN
      INIP(4) = NDLUX
      INIP(5) = NDGUN
      INIP(6) = NDGUX
      INIP(7) = NBZONL
      INIP(8) = NBZONG

      SLAPO = EBETA
      GLOPO = 0.
      SLOPO = 0.
      FACDI = 0.
      IF(.NOT.LMAP) FACDI = -1.

      CALL FACADE (CLNOMC,ITYPTR,SLAPO,GLOPO,SLOPO,FACDI,
     &             ITRONC,NDGL,NDLON,INIP(1),INOZPA(1),ZSINLA(1),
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


          INDEX=0
          DO JY = 1,NDGL
            DO JX = 1,NDLON
!jfe     ZWRITE(INDEX + JX) = XREV(JX,JY)
              ZWRITE(INDEX + JX) = XREV(JX+NSTAGP(JY))
            ENDDO
            INDEX = INDEX + NDLON
          ENDDO

          CALL FAIENC (IREP,INUME1,CLPREF(JFL),INIVAU,CLSUFF(JFL),
     &     ZWRITE,LLCOSP)

!     Spectral orography

          IPRSUF=0
          CALL FAIENC (IREP,INUME1,CLPREF(IPRSUF),INIVAU,CLSUFF(IPRSUF),
     &     XRNM,.TRUE.)

!     Reset previous GRIB options

          CALL FAGOTE (IREP,INUME1,INGRIB,INBPDG,INBCSP,ISTRON,IPUILA,
     &     IDMOPL)
        ELSE

!     Standard case.

          ZMAXI= -1E30
          ZMINI=  1E30

          INDEX=0
          DO JY = 1,IYFING
            DO JX = 1,IXFING
!jfe     XPDS(JX+NDLUN-1,JY+NDGUN-1) = ZS(INDEX + JX,JFL)
              XPDS(JX+NSTAGP(JY))=ZS(INDEX+JX,JFL)
              IF(ZMAXI.LT.ZS(INDEX+JX,JFL)) ZMAXI=ZS(INDEX+JX,JFL)
              IF(ZMINI.GT.ZS(INDEX+JX,JFL)) ZMINI=ZS(INDEX+JX,JFL)
            ENDDO
            INDEX = INDEX + IXFING
          ENDDO

          WRITE(NULOUT,*) 'ARRAY NUMBER: ',JFL
          WRITE(NULOUT,*) ' MAXIMUM VALUE: ',ZMAXI
          WRITE(NULOUT,*) ' MINIMUM VALUE: ',ZMINI

!*       Biperiodization.

          CALL ETIBIHI(NDLUN,NDLON,NDGUN,NDGL,1,NDLUX,NDGUX,0,NDLSM,
     &                 NDGSA,NDGEN,XPDS,LBIPX,LBIPY,NULOUT)

          INDEX=0
          DO JY = 1,NDGL
            DO JX = 1,NDLON
            ZWRITE(INDEX + JX) = XPDS(JX+NSTAGP(JY))
!jfe     ZWRITE(INDEX + JX) = XPDS(JX,JY)
            ENDDO
            INDEX = INDEX + NDLON
          ENDDO

          CALL FAIENC (IREP,INUME1,CLPREF(JFL),INIVAU,CLSUFF(JFL),
     &     ZWRITE,LLCOSP)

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

          ZMAXI= -1E30
          ZMINI=  1E30

          INDEX=0
          DO JY = 1,IYFING
            DO JX = 1,IXFING
              XPDS(JX+NSTAGP(JY))=ZS(INDEX+JX,IFL)
!jfe     XPDS(JX+NDLUN-1,JY+NDGUN-1) = ZS(INDEX + JX,IFL)
              IF(ZMAXI.LT.ZS(INDEX+JX,IFL)) ZMAXI=ZS(INDEX+JX,IFL)
              IF(ZMINI.GT.ZS(INDEX+JX,IFL)) ZMINI=ZS(INDEX+JX,IFL)
            ENDDO
            INDEX = INDEX + IXFING
          ENDDO

          WRITE(NULOUT,*) 'ARRAY NUMBER: ',IFL
          WRITE(NULOUT,*) ' MAXIMUM VALUE: ',ZMAXI
          WRITE(NULOUT,*) ' MINIMUM VALUE: ',ZMINI

!*       Biperiodization.

          CALL ETIBIHI(NDLUN,NDLON,NDGUN,NDGL,1,NDLUX,NDGUX,0,NDLSM,
     &                 NDGSA,NDGEN,XPDS,LBIPX,LBIPY,NULOUT)

          INDEX=0
          DO JY = 1,NDGL
            DO JX = 1,NDLON
              ZWRITE(INDEX + JX) = XPDS(JX+NSTAGP(JY))
!jfe     ZWRITE(INDEX + JX) = XPDS(JX,JY)
            ENDDO
            INDEX = INDEX + NDLON
          ENDDO

          CALL FAIENC (IREP,INUMER,CLPREF(IPRSUF),INIVAU,CLSUFF(IPRSUF),
     &     ZWRITE,LLCOSP)

        ENDDO

        IF (JMOIS.NE.1) THEN
          CALL LFILAF (IREP,INUMER,.TRUE.)
          CALL FAIRME (IREP,INUMER,CLSTTF)
        ENDIF

      ENDDO

      CALL LFILAF (IREP,INUME1,.TRUE.)
      CALL FAIRME (IREP,INUME1,CLSTTF)

      WRITE(NULOUT,*) 'KUK !'

      RETURN
      END SUBROUTINE EINCLIA
