      SUBROUTINE EINCLI3


      USE YEMGEO   , ONLY : EDELX    ,EDELY
      USE YOMCLI   , ONLY : LIEEE    ,NPINT    ,NDATX    ,NDATY    ,
     &            NTPMER   ,NTPGLA   ,SMASK    ,SALBB    ,SEMIB
      USE YOMCST   , ONLY : RPI      ,RG       ,RV       ,RCPV     ,
     &            RETV     ,RCW      ,RCS      ,RLVTT    ,RLSTT    ,
     &            RTT      ,RALPW    ,RBETW    ,RGAMW    ,RALPS    ,
     &            RBETS    ,RGAMS    ,RALPD    ,RBETD    ,RGAMD
      USE YOMDIM   , ONLY : NDGUN    ,NDGUX    ,NDLUN    ,NDLUX
     &                     ,NDGL    ,NDLON 
      USE YOMDPHY  , ONLY : NCSS
      USE YOMLUN   , ONLY : NULOUT
      USE YOMPHY   , ONLY : LSOLV
      USE YOMPHY1  , ONLY : SODELX   ,TMERGL
      USE YOMSTA   , ONLY : RDTDZ1

#ifdef DOC
!**** *EINCLI3*

!     PURPOSE.
!     --------

!     This routine calculates for each of the 12 months five fields :
!    -climatological surface temperature
!    -climatological deep soil temperature -the "depth" being a model parameter
!                   to be accounted for in the parameterization of the routine-
!    -climatological surface relative moisture content
!    -climatological deep soil relative moisture content -same remark as above-
!    -an empirically estimated equivalent water depth snow climatology
!     It also calculates the relaxation values for deep temperature and soil
!     moisture in the same way as the deep soil values.
!     Albedo and emissivity over sea are modified according to the extension
!     of sea-ice, and snow cover is modified according to land use type (ice
!     cap or not), provided that these fields are present in the initial file.
!     The target grid is a regular grid (geographical or in plane projection)
!     with possible rotation of the pole. 

!     Input data are coming from :
!    -an old NCAR climatology for surface temperature and moisture
!    -AMIP1 mean data for sea surface temperature and sea-ice extent
!     ALL input fields are organized from 0 to 360 deg in longitude
!                                    from N to S in latitude

!**   INTERFACE.
!     ----------

!     CALL EINCLI3

!     METHOD.
!     -------

!     The  source dataset is read on unit 2.
!     A subgrid of the final grid is introduced for interpolation
!     The values on the subgrid is obtained by a 12-point interpolation operator
!     applied on the source grid.
!     The values on the final grid are the averages of the values in the
!     boxes (a box is the part of the subgrid corresponding to a point of the
!     final grid).
!     Empirical formulae calculate the soil moisture and the snow amount from
!     temperature, moisture, and ice cap fraction.
!     The deep soil values are obtained by filtering the surface values with a
!     factor EXP(-(1+i)H/SQRT(T)) in Fourier space, where T is the period (in
!     days) of the wave and H the depth between the mid-surface layer and the
!     mid-nth layer scaled by the e-folding depth of the diurnal cycle (T=1 and
!     H=1 yield EXP(-(1+i)) )

!     The possible improvements to be developed are:
!     *The use of a database for monthly snow cover (or, best, snow amount)
!     *The use of a database for monthly deep soil moisture
!     *The use of a better database for soil temperature
!     *The surface temperature interpolation scheme with a 3-bin mask
!       (land / sea / sea-ice)

!     EXTERNALS.
!     ----------

!     CCHIEN
!     EGEO923
!     EINTER6
!     EINTER8
!     INCLAG
!     EBIEN
!     ELECI
!     FA-LFI package (FAITOU,LFILAF,FAIRME)

!     AUTHORS.
!     --------

!          L. Gerard 30/05/97 from INCLI3, EINCLIA

!     MODIFICATIONS.
!     --------------
!     D. Giard 97-11-07 : call to EGEO923
!                         call to EINTER6 and mask interpolation modified
!     D. Giard 97-12-09 : NCSS=1 for ISBA
!     P. LeMoigne 98-04-24 : calling sequence of FANION corrected.
!     D. Iorgulescu 98-10-07 : EBICLI replace EBIEN, the fields are passed to 
!                     the new EBICLI subroutine for biperiodicisation & writing

#endif
      IMPLICIT LOGICAL(L)
#ifdef DOC
! JPNFIX : number of fixed fields in dataset
! JPNVAR : number of monthly fields in dataset
! JPNFLD : number of fields in dataset
! JPBX/JPBY : number of extra longitudes/latitudes on each side of the data
!          grid required by interpolation (4 or 12 points -> 2/2)
#endif
      PARAMETER(JPNFIX=3,JPNVAR=3,JPNFLD=JPNFIX+12*JPNVAR,JPBX=2,JPBY=2)
      PARAMETER(JPNC=8,PPTSHT=0.0786,PPWSHT=0.1969,PPRELA=4.)

!------------------------------------------------------------------------
! INCLUDES
!------------------------------------------------------------------------
!------------------------------------------------------------------------
! LOCALS
!------------------------------------------------------------------------

! Input grid geometry:
      REAL ZFLD(NDATX+2*JPBX,NDATY+2*JPBY,JPNFLD)
! Final grid geometry:
     &    ,ZALB((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1))
     &    ,ZEMI((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1))
     &    ,ZGEO((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1))
     &    ,ZLSM((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1))
     &    ,ZITP((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1))
     &    ,ZCMP((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1),JPNFLD)
     &    ,ZS((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1),(NCSS+JPNC)*12)
     &    ,ZTSHT(NCSS+1)
! Writing
      REAL ZEXT(NDLON*NDGL,0:NCSS+JPNC) 
      INTEGER IDATEF(11),INIVL(0:NCSS+JPNC)
      CHARACTER CLPREF(0:NCSS+JPNC)*8,CLSUFF(0:NCSS+JPNC)*12
     &         ,CLNOMC*16,CLNOMF*16,CLSHELL*64,CLFORM*12
      LOGICAL LLBIP(0:NCSS+JPNC),LLWRI(0:NCSS+JPNC)

#include "fcttrm.h"
!------------------------------------------------------------------------
! Additional statement functions:
!------------------------------------------------------------------------

!     Relative humidity function (from Td and T).
      FOHU(PTDARG,PTARG)=ES(PTDARG)/ES(PTARG)

!     Soil relative water content function (from surface relative
!     humidity).
      FOWR(PHUARG)=ACOS(1.-2.*PHUARG)/RPI

!     Empirical snow climatology function.
      FOSN(PXARG,PYARG)=MAX(0.,(ZNEI2*PXARG)/(ZNEI3-PXARG)
     &                         +ZNEI4*(1.-COS(RPI*PYARG))/2.)

!------------------------------------------------------------------------

!     1. SET INITIAL VALUES.
!        -------------------


!     1.1 Number and position of fields

!  IPNF= Number of ARPEGE fields to be derived
!  ICS = Number of soil layers for temperature
!  IWR = Position of moisture fields
!  ISN = Position of snow fields

      LLNEW= NCSS.GT.1 .OR. LSOLV
      IPNF=JPNC+NCSS
      IF (LLNEW) THEN
!  ISBA or several layers in soil
!  Relaxation fields are usually useless -> copy of the first layer in soil
!  Standard version of ISBA : NCSS=1
!   1 -> ICS     : surface and deep soil temperature
!   ICS+1, ICS+2 : surface and deep soil moisture
!   ICS+3        : snow
!   ICS+4, ICS+5 : relaxation temperature and moisture (usually unused)
! ICS=NCSS+1 IWR=ICS+1 ISN=IWR+2
        ICS=NCSS+1
        IWR=ICS+1  
        ISN=ICS+3  
        DO J=1,ICS-1
          ZTSHT(J)=(SODELX(J-1)+SODELX(J))/(2.*SQRT(365.))
        ENDDO
      ELSE
!  Old surface scheme : NCSS=1
!   1 -> 3 : surface, deep, relaxation soil temperature
!   4 -> 7 : surface, deep, relaxation soil moisture, snow
!  ICS=2  IWR=4=ICS+2  ISN=7=IWR+3
        ICS=3
        IWR=4
        ISN=7
        ZTSHT(1)=PPTSHT
        ZTSHT(2)=PPRELA*PPTSHT
      ENDIF

!     1.2 Miscellaneous

!  Standard vertical gradient of temperature.
      ZGST=RDTDZ1/RG
!  1./ZNEI1 indicates the temperature deficit time soil relative wetness
!  to saturate the quantity of non-permanent snow.
      ZNEI1=0.04
!  Relative snow equivalent for a small partial permanent ice cover.
      ZNEI2=10.
!  ZNEI2/(ZNEI3-1.) gives the maximum snow equivalent for total permanent
!  ice cover.
      ZNEI3=1.0001
!  Maximum non-permanent snow value.
      ZNEI4=1000.
!  Permanent snow value on ice cap.
      ZNEI5=10000.

!     1.3 Interpolation

      ICO=NPINT*NPINT
!c initial grid:
      IDATY=NDATY+2*JPBY
      IDATX=NDATX+2*JPBX
!c final grid:
      IXFING=NDLUX-NDLUN+1
      IYFING=NDGUX-NDGUN+1
      ITFING=IXFING*IYFING

!     1.4 ARPEGE and data files

      INUM=3
      IMES=1
      IARP=20
      IREP=0
      IARI=0
      LLIMST=.TRUE.
      CLNOMC='Const.Clim.Surfa'

      ZEPS=1.E-10
      IINF=-1
      INIV=0
      LLCOSP=.FALSE.
      IGRB=0
      IBIT=0
      ITRN=0
      ILAP=0

      DO J=1,11
        IDATEF(J)=0
      ENDDO
      IDATEF(1)=1
      IDATEF(2)=1
      IDATEF(3)=15
      IDATEF(6)=1

      IF (LIEEE) THEN
        CLFORM='UNFORMATTED'
      ELSE
        CLFORM='FORMATTED'
      ENDIF

!     1.5 Geometry : initialize YEMCLI and YOMDIL

      CALL EGEO923

!     1.6 Final biperiodization and writing

      DO J=0,NCSS+JPNC
        LLBIP(J)=.TRUE.
        LLWRI(J)=.TRUE.
        INIVL(J)=0
      ENDDO
      LLBIP(0)=.FALSE.
      LLWRI(0)=.FALSE.

      DO JC=0,NCSS+JPNC
        DO J=1,NDGL*NDLON
          ZEXT(J,JC)=0.
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

!     2. READING  DATA.
!        --------------


!     2.1 Source data

!  Fixed fields:
!   Fraction of land , Orography*g , Fraction of the land covered by ice caps
!  Monthly fields:
!   Temperature and Td at mean orography level (K)

      OPEN(UNIT=10,FILE='N108_GL',FORM=CLFORM)
      IF (LIEEE) THEN
        DO JF=1,JPNFLD
          DO JJ=NDATY+JPBY,1+JPBY,-1
            READ(10) (ZFLD(J,JJ,JF),J=1+JPBX,NDATX+JPBX)
          ENDDO
        ENDDO
      ELSE
        DO JF=1,JPNFLD
          READ(10,*)
     &     ((ZFLD(J,JJ,JF),J=1+JPBX,NDATX+JPBX),JJ=NDATY+JPBY,1+JPBY,-1)
        ENDDO
      ENDIF
      CLOSE(10)

!  T and Td are reduced to sea level before interpolation
      DO JF=JPNFIX+1,JPNFLD
        DO JJ=JPBY+1,JPBY+NDATY
          DO J=JPBX+1,JPBX+NDATX
            ZFLD(J,JJ,JF)= ZFLD(J,JJ,JF) - ZGST*ZFLD(J,JJ,2)
          ENDDO
        ENDDO
      ENDDO

!     2.2 ARPEGE file

!  Open file and check CADRE compatibility

      CLNOMF='Const.Clim'
      CALL FAITOU(IREP,INUM,.TRUE.,CLNOMF,'OLD',.TRUE.,LLIMST,
     &            IMES,IARP,IARI,CLNOMC)
      CALL CCHIEN(CLNOMC,INUM,IINF)

!  Read land-sea mask and height

      INIV=0
      CALL ELECI(IREP,INUM,'SURF',INIV,'IND.TERREMER',ZLSM,NULOUT)
      CALL ELECI(IREP,INUM,'SURF',INIV,'GEOPOTENTIEL',ZGEO,NULOUT)

!  Reload land-sea mask on C+I+E domain for EBICLI

      CALL FACILE(IREP,INUM,'SURF',INIV,'IND.TERREMER',ZEXT(1,0),LLCOSP)

!  Read land-use type, albedo and emissivity if available

      LLTYP=.TRUE.
      CALL FANION(IREP,INUM,'SURF',INIV,'IND.VEG.DOMI',LLTYP,LLCOSP,
     &            IGRB,IBIT,ITRN,ILAP)
      IF (LLTYP) THEN
        CALL ELECI(IREP,INUM,'SURF',INIV,'IND.VEG.DOMI',ZITP,NULOUT)
        CALL ELECI(IREP,INUM,'SURF',INIV,'ALBEDO      ',ZALB,NULOUT)
        CALL ELECI(IREP,INUM,'SURF',INIV,'EMISSIVITE  ',ZEMI,NULOUT)
        WRITE(NULOUT,'('' INCLI3 :'',
     &        '' MODIFICATION OF SNOW COVER ACCORDING TO ICE CAP,'',
     &        '' OF ALBEDO AND EMISSIVITY ACCORDING TO SEA-ICE'')')
      ELSE
        WRITE(NULOUT,'('' INCLI3 : '',
     &        '' LAND USE TYPE, ALBEDO AND EMISSIVITY NOT AVAILABLE'')')
      ENDIF

!  Close file

      CALL FAIRME(IREP,INUM,'KEEP')

!     ------------------------------------------------------------------

!     3. INTERPOLATION.
!        --------------


!  ZCMP(J,1) interpolated land sea mask from the source grid
!    (may be different from the ARPEGE land/sea mask)
!  ZCMP(J,2) unused, and not computed (could be the interpolated orography,
!    but this is unnecessary)
!  ZCMP(J,3) interpolated ice cap fraction
!  ZCMP(J,4/6/8/...) interpolated monthly surface temperature
!  ZCMP(J,5/7/9/...) interpolated monthly surface Td

!  Interpolation of mask ( no mask on sea)
      CALL EINTER8(ZFLD(1,1,1),IDATY,IDATX,1,ZCMP(1,1),
     &             IYFING,IXFING,ITFING,EDELX,EDELY,NPINT,ICO,NULOUT)

!  Interpolation of glacier fraction (4 points - no mask on sea)
      CALL EINTER8(ZFLD(1,1,3),IDATY,IDATX,1,ZCMP(1,3),
     &             IYFING,IXFING,ITFING,EDELX,EDELY,NPINT,ICO,NULOUT)

!  Interpolation of T and Td (12/4 points - mask on sea)
      INFL=JPNFLD-JPNFIX
      CALL EINTER6(ZFLD(1,1,JPNFIX+1),IDATY,IDATX,INFL,ZCMP(1,JPNFIX+1),
     &             IYFING,IXFING,ITFING,EDELX,EDELY,NPINT,ICO,NULOUT,
     &             ZFLD(1,1,1),ZLSM(1),SMASK) 

!     ------------------------------------------------------------------

!     4. FINAL CALCULATIONS.
!        -------------------


!  Monthly dependent values.
!   IMF=(JMOIS-1)*IPNF address of month in ARGEGE fields
!   IMD=(JMOIS-1)*JPNVAR + JPNFIX address of month in data
!    +(1-ICS) -> Surface Temperature, followed by deep values
!    +1+ICS   -> Soil moisture
!    +2+ICS   -> Deep soil moisture
!    +3+ICS   -> Snow depth
!    +4+ICS   -> Relaxation temperature
!    +5+ICS   -> Relaxation soil moisture

!     4.1 Surface fields

      DO JM=1,12
        IMF=(JM-1)*IPNF
        IMD=JPNFIX+(JM-1)*JPNVAR
        DO J=1,ITFING
          IF (ZLSM(J).GE.SMASK) THEN
            ZTS=ZCMP(J,IMD+1)+ZGST*ZGEO(J)
            ZS(J,IMF+1)=ZTS
            ZTD=ZCMP(J,IMD+2)+ZGST*ZGEO(J)
            ZHU=FOHU(MIN(ZTD,ZTS),ZTS)
            ZWR=FOWR(MAX(0.,MIN(1.,ZHU)))
            ZXSN=MAX(0.,MIN(1.,ZCMP(J,3)/MAX(ZEPS,ZCMP(J,1))))
            ZYSN=MAX(0.,MIN(1.,ZNEI1*ZWR*(RTT-ZTS)))
            ZS(J,IMF+IWR)=ZWR
            ZS(J,IMF+ISN)=FOSN(ZXSN,ZYSN)
          ELSE
            ZS(J,IMF+1)=ZCMP(J,IMD+3)+ZGST*ZGEO(J)
            ZS(J,IMF+IWR)=1.
            ZS(J,IMF+ISN)=0.
          ENDIF
        ENDDO
      ENDDO

!     4.2 Time lag and attenuation of deep soil values.

      ILEN2=IPNF*11+2

!  Deep temperature ; relaxation temperature if old scheme
      DO JCS=1,ICS-1
        CALL INCLAG(ZS(1,JCS),ZTSHT(JCS),ITFING,ITFING,ILEN2,IPNF)
      ENDDO

!  Deep moisture ; relaxation moisture if old scheme
      ZWSHT=PPWSHT
      CALL INCLAG(ZS(1,IWR),ZWSHT,ITFING,ITFING,ILEN2,IPNF)
      IF (.NOT.LLNEW) THEN
        ZWSHT=PPRELA*PPWSHT
        CALL INCLAG(ZS(1,IWR+1),ZWSHT,ITFING,ITFING,ILEN2,IPNF)
      ENDIF

!  No lag over sea
      DO JM=1,12
        IMF=(JM-1)*IPNF
        DO JCS=2,ICS
          DO J=1,ITFING
            IF (ZLSM(J).LT.SMASK) ZS(J,IMF+JCS)=ZS(J,IMF+1)
          ENDDO
        ENDDO
        DO J=1,ITFING
          IF (ZLSM(J).LT.SMASK) ZS(J,IMF+IWR+1)=ZS(J,IMF+IWR)
        ENDDO
        IF (.NOT.LLNEW) THEN      
          DO J=1,ITFING
            IF (ZLSM(J).LT.SMASK) ZS(J,IMF+IWR+2)=ZS(J,IMF+IWR)
          ENDDO
        ENDIF
      ENDDO

!  Relaxation temperature and moisture (new schames)
      IF (LLNEW) THEN
        DO JM=1,12
          IMF=(JM-1)*IPNF
          DO J=1,ITFING
            ZS(J,IMF+ICS+4)=ZS(J,IMF+2    )
            ZS(J,IMF+ICS+5)=ZS(J,IMF+IWR+1)
          ENDDO
        ENDDO
      ENDIF

!     4.4 Corrections according to land use type

      IF (LLTYP) THEN
        DO JM=1,12
          IMF=(JM-1)*IPNF
          DO J=1,ITFING
!  On land : snow fraction on ice-cap
            IF (NINT(ZITP(J)).EQ.NTPGLA) THEN
              ZS(J,IMF+ISN)= ZNEI5
            ELSE
              ZS(J,IMF+ISN)= MIN(ZNEI4,ZS(J,IMF+ISN))
            ENDIF
!  On sea: albedo and emissivity for sea-ice
            IF ((NINT(ZITP(J)).EQ.NTPMER).AND.(ZS(J,IMF+1).LE.TMERGL))
     &       THEN
              ZS(J,IMF+IPNF-1)= SALBB
              ZS(J,IMF+IPNF  )= SEMIB
            ELSE
              ZS(J,IMF+IPNF-1)= ZALB(J)
              ZS(J,IMF+IPNF  )= ZEMI(J)
            ENDIF
          ENDDO
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

!     5. WRITING.
!        --------


!     5.1 Duplication of the ARPEGE files.

      DO JM=1,12
        WRITE(UNIT=CLSHELL,FMT='(''cp Const.Clim Const.Clim.'',I2.2)') 
     &   JM
#if defined(CRAY)
        CALL ISHELL (CLSHELL)
#else
        CALL SYSTEM (CLSHELL)
#endif
      ENDDO

!     5.2 Name of records

      CLPREF(0    )='SURF    '
      CLSUFF(0    )='IND.TERREMER'
      CLPREF(1    )='SURF    '
      CLPREF(2    )='PROF    '
      CLSUFF(1    )='TEMPERATURE '
      CLSUFF(2    )='TEMPERATURE '
      CLPREF(IWR  )='SURF    '
      CLPREF(IWR+1)='PROF    '
      CLSUFF(IWR  )='PROP.RMAX.EA'
      CLSUFF(IWR+1)='PROP.RMAX.EA'
      CLPREF(ISN  )='SURF    '
      CLSUFF(ISN  )='RESERV.NEIGE'
      IF (LLNEW) THEN
        CLPREF(ICS+4)='RELA    '
        CLPREF(ICS+5)='RELA    '
        CLSUFF(ICS+4)='TEMPERATURE '
        CLSUFF(ICS+5)='PROP.RMAX.EA'
        DO JCS=3,ICS
          WRITE(CLPREF(JCS),'(''LEV'',I1)') JCS
          CLSUFF(JCS  )='TEMPERATURE'
        ENDDO
      ELSE 
        CLPREF(3    )='RELA    '
        CLPREF(IWR+2)='RELA    '
        CLSUFF(3    )='TEMPERATURE '
        CLSUFF(IWR+2)='PROP.RMAX.EA'
      ENDIF
      CLPREF(IPNF-1)='SURF    '
      CLSUFF(IPNF-1)='ALBEDO      '
      CLPREF(IPNF  )='SURF    '
      CLSUFF(IPNF  )='EMISSIVITE  '

!     5.3 Final biperiodization and writing on CLIM files as results.

!  Effective number of fields
      IF (LLTYP) THEN
        IFLD=IPNF
      ELSE
        IFLD=IPNF-2
      ENDIF

      IFL=0
      DO JM=1,12

        WRITE(UNIT=CLNOMF,FMT='(''Const.Clim.'',I2.2)') JM
        IDATEF(2)=JM
        CALL FAITOU(IREP,INUM,.TRUE.,CLNOMF,'OLD',.TRUE.,LLIMST,
     &              IMES,IARP,IARI,CLNOMC)
        CALL FANDAR(IREP,INUM,IDATEF)

!*        DO JF=1,IFLD
!*          IFL=IFL+1
!*          CALL EBIEN(IREP,INUM,CLPREF(JF),INIV,CLSUFF(JF),ZS(1,IFL),
!*     &               NULOUT)
!*        ENDDO

        DO JC=1,IFLD
          IFL=IFL+1
          DO J=1,ITFING
            ZEXT(J,JC)=ZS(J,IFL)
          ENDDO
        ENDDO
        IFL=IFL+IPNF-IFLD 

        CALL EBICLI(IFLD+1,INIVL(0),CLPREF(0),CLSUFF(0),INUM,ZEXT(1,0),
     &              LLBIP(0),LLWRI(0))

        IF (JM.EQ.1) THEN
          CALL LFILAF(IREP,INUM,.TRUE.)
          LLIMST=.FALSE.
        ENDIF
        CALL FAIRME(IREP,INUM,'KEEP')

      ENDDO

      RETURN
      END SUBROUTINE EINCLI3
