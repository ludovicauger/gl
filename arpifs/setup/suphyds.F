      SUBROUTINE SUPHYDS

      USE PARDIM   , ONLY : JPCSS
      USE YOMLUN   , ONLY : NULOUT   ,NULNAM
      USE YOMCT0   , ONLY : N3DINI   ,NPRINTLEV,LARPEGEF ,LFPART2  ,
     &            LCANARI  ,LOUTPUT
      USE YOMDPHY  , ONLY : NVOC     ,NVSO     ,NVEG     ,NVSC     ,
     &            NVSG     ,NVRS     ,NVWV     ,NVXP     ,NVXP2    ,
     &            NCOC     ,NCSS     ,NCSV     ,NCSN     ,NCWV     ,
     &            NCXP     ,NVSF     ,NVCLIP   ,NVCLIV   ,NVRADF   ,
     &            NVEXTR   ,NVXTR2   ,NVDIAG   ,NCRADF   ,NCEXTR   ,
     &            NVCLIX   ,NVCAN
      USE YOMPHY   , ONLY : LMPHYS   ,LSNV     ,LSOLV    ,LFGEL
      USE YOEPHY   , ONLY : LEPHYS
      USE YOMGRB   , ONLY : NGRBZ    ,NGRBTCW  ,NGRBTCWV ,NGRBSTL1 ,
     &            NGRBSWL1 ,NGRBSD   ,NGRBLSP  ,NGRBCP   ,NGRBSF   ,
     &            NGRBBLD  ,NGRBSSHF ,NGRBSLHF ,NGRBCHAR ,NGRBMSL  ,
     &            NGRBSDOR ,NGRBISOR ,NGRBANOR ,NGRBSLOR ,NGRBTCC  ,
     &            NGRB10U  ,NGRB10V  ,NGRB2T   ,NGRB2D   ,NGRBSSRD ,
     &            NGRBSTL2 ,NGRBSWL2 ,NGRBLSM  ,NGRBSR   ,NGRBAL   ,
     &            NGRBSTRD ,NGRBSSR  ,NGRBSTR  ,NGRBTSR  ,NGRBTTR  ,
     &            NGRBEWSS ,NGRBNSSS ,NGRBE    ,NGRBSTL3 ,NGRBSWL3 ,
     &            NGRBCCC  ,NGRBLCC  ,NGRBMCC  ,NGRBHCC  ,NGRBLGWS ,
     &            NGRBMGWS ,NGRBGWD  ,NGRBSRC  ,NGRBVEG  ,NGRBMX2T ,
     &            NGRBMN2T ,NGRBRO   ,NGRBTCO3 ,NGRBIEWS ,NGRBINSS ,
     &            NGRBISHF ,NGRBIE   ,NGRBASQ  ,NGRBLSRH ,NGRBSKT  ,
     &            NGRBSTL4 ,NGRBSWL4 ,NGRBCSF  ,NGRBLSF  ,NGRBFAL  ,
     &            NGRBFSR  ,NGRBFLSR ,NGRBCLWC ,NGRBCC   ,NGRB10U  ,
     &            NGRB10V  ,NGRB2T
      USE YOMPHYDS , ONLY : JPVOC    ,JPVSO    ,JPVEG    ,JPVSC    ,
     &            JPVSG    ,JPVRS    ,JPVWV    ,JPVXP    ,JPVXP2   ,
     &            JPCOC    ,JPCSV    ,JPCSN    ,JPCWV    ,JPCXP    ,
     &            JPVSF    ,JPVCLIP  ,JPVDIAG  ,JPVCLIV  ,JPVRADF  ,
     &            JPVEXTR  ,JPVXTR2  ,JPVCLIX  ,JPCAN    ,
     &            CCANRI   ,COCEAN   ,CSOILB   ,
     &            CVEGET   ,CSNOWC   ,CSNOWG   ,CRESVR   ,CWAVES   ,
     &            CEXTRP   ,CXTRP2   ,CVARSF   ,CVCLIP   ,CVCLIV   ,
     &            CVDIAG   ,CVRADF   ,CVEXTRA  ,CVEXTR2  ,CVCLIX   ,
     &            NOCEANGB ,NSOILBGB ,NVEGETGB ,NSNOWCGB ,NSNOWGGB ,
     &            NRESVRGB ,NWAVESGB ,NEXTRPGB ,NXTRP2GB ,NVARSFGB ,
     &            NVCLIPGB ,NVCLIVGB ,NVDIAGGB ,NVRADFGB ,NVEXTRAGB,
     &            NVEXTR2GB,NVCLIXGB ,NCANRIGB ,
     &            FCANRIDF ,OCEANDF  ,SOILBDF  ,VEGETDF  ,
     &            SNOWCDF  ,SNOWGDF  ,RESVRDF  ,WAVESDF  ,EXTRPDF  ,
     &            XTRP2DF  ,VARSFDF  ,VCLIPDF  ,VCLIVDF  ,VDIAGDF  ,
     &            VRADFDF  ,VEXTRADF ,VEXTR2DF ,VCLIXDF  ,NFLDPTP  ,
     &            NFLDGB   ,NMAXGCOD
      USE PTRGP0   , ONLY : MOCEAN0  ,MSOILB0  ,MVEGET0  ,MSNOWC0  ,
     &            MSNOWG0  ,MRESVR0  ,MWAVES0  ,MEXTRP0  ,MXTRP20  ,
     &            MCANRI0
      USE PTRGPD   , ONLY : MVARSF   ,MVCLIP   ,MVCLIV   ,MVRADF   ,
     &            MVEXTRA  ,MVEXTR2  ,MVDIAG   ,MVCLIX
      USE YOMCT0B  , ONLY : LECMWF

#ifdef DOC

!**** *SUPHYDS*  - Routine to setup physics fields desciptors

!     Purpose.
!     --------
!           Setup the discriptors for initializing the physics
!        fields including default values for the different fields,
!        ARPEGE field names and grib codes.

!**   Interface.
!     ----------
!        *CALL* *SUPHYDS*

!        Explicit arguments : None
!        --------------------

!        Implicit arguments : Common YOMPHYDS
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.     None
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud  *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-08-01
!        R. EL Khatib : 93-04-02 Set-up defaults controled by LECMWF
!        R. EL Khatib : 94-03-04 auxilary climatological fields
!        M.Deque      : 94-10-12 4 layer soil temperature
!        M.Hamrud     : 94-06-27 GRIB code variables from YOMGRB
!        EB and DG    : 94-10-07 implementation of ISBA
!        H. Douville  : 95-01-13 Snow parameterization
!        J. Bidlot    : 97-06-12 wave field definition
!        E. Bazile    : 97-11-18 Soil freezing (LFGEL)
!        C. Madeira   : 97-07-23 ISBA Fields in FULL-POS
!        R. EL Khatib : 98-04-15 Move print out of NFLDPTP from SUGRIDASM/DM
!        R. EL Khatib : 98-08-31 Adiabatic pp.
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL (L)

#include "namphyds.h"

!     ------------------------------------------------------------------
!*       1.    SET DEFAULTS.
!              ------------

!        1.1 Set implicit default values

      DO JF=1,JPVOC
        DO JLEV=1,JPCOC
          COCEAN  (JLEV,JF) = '                '
          NOCEANGB(JLEV,JF) = -999
          OCEANDF (JLEV,JF) = 0.
        ENDDO
      ENDDO

      DO JF=1,JPVSO
        DO JLEV=1,JPCSS
          CSOILB  (JLEV,JF) = '                '
          NSOILBGB(JLEV,JF) = -999
          SOILBDF (JLEV,JF) = 0.
        ENDDO
      ENDDO

      DO JF=1,JPVEG
        DO JLEV=1,JPCSV
          CVEGET  (JLEV,JF) = '                '
          NVEGETGB(JLEV,JF) = -999
          VEGETDF (JLEV,JF) = 0.
        ENDDO
      ENDDO

      DO JF=1,JPVSC
        DO JLEV=1,JPCSN
          CSNOWC  (JLEV,JF) = '                '
          NSNOWCGB(JLEV,JF) = -999
          SNOWCDF (JLEV,JF) = 0.
        ENDDO
      ENDDO

      DO JF=1,JPVSG
        CSNOWG  (JF) = '                '
        NSNOWGGB(JF) = -999
        SNOWGDF (JF) = 0.
      ENDDO

      DO JF=1,JPVRS
        CRESVR  (JF) = '                '
        NRESVRGB(JF) = -999
        RESVRDF (JF) = 0.
      ENDDO

      DO JF=1,JPVWV
        DO JLEV=1,JPCWV
          CWAVES  (JLEV,JF) = '                '
          NWAVESGB(JLEV,JF) = -999
          WAVESDF (JLEV,JF) = 0.
        ENDDO
      ENDDO
      IF (LEPHYS) THEN
        WAVESDF (1,1) = 0.018
      ENDIF

      DO JF=1,JPVXP
        DO JLEV=1,JPCXP
          CEXTRP  (JLEV,JF) = '                '
          NEXTRPGB(JLEV,JF) = -999
          EXTRPDF (JLEV,JF) = 0.
        ENDDO
      ENDDO

      DO JF=1,JPVXP2
        CXTRP2  (JF) = '                '
        NXTRP2GB(JF) = -999
        XTRP2DF (JF) = 0.
      ENDDO

      DO JF=1,JPVSF
        CVARSF  (JF) = '                '
        NVARSFGB(JF) = -999
        VARSFDF (JF) = 0.
      ENDDO

      DO JF=1,JPVCLIP
        CVCLIP  (JF) = '                '
        NVCLIPGB(JF) = -999
        VCLIPDF (JF) = 0.
      ENDDO

      DO JF=1,JPVCLIV
        CVCLIV  (JF) = '                '
        NVCLIVGB(JF) = -999
        VCLIVDF (JF) = 0.
      ENDDO

      DO JF=1,JPVRADF
        CVRADF  (JF) = '                '
        NVRADFGB(JF) = -999
        VRADFDF (JF) = 0.
      ENDDO

      DO JF=1,JPVEXTR
        CVEXTRA  (JF) = '                '
        NVEXTRAGB(JF) = -999
        VEXTRADF (JF) = 0.
      ENDDO

      DO JF=1,JPVXTR2
        CVEXTR2  (JF) = '                '
        NVEXTR2GB(JF) = -999
        VEXTR2DF (JF) = 0.
      ENDDO

      DO JF=1,JPVDIAG
        CVDIAG  (JF) = '                '
        NVDIAGGB(JF) = -999
        VDIAGDF (JF) = 0.
      ENDDO

      DO JF=1,JPVCLIX
        CVCLIX  (JF) = '                '
        NVCLIXGB(JF) = -999
        VCLIXDF (JF) = 0.
      ENDDO

      DO JF=1,JPCAN
        CCANRI  (JF) = '                '
        NCANRIGB(JF) = -999
        FCANRIDF(JF) = 0.
      ENDDO

!        1.2 Modify default values according to LECMWF

      IF(.NOT.LECMWF.OR.LARPEGEF) THEN
        CRESVR(1) = 'SURFTEMPERATURE '
        NRESVRGB(1) = NGRBSTL1
        CRESVR(2) = 'SURFRESERV.EAU  '
        NRESVRGB(2) = NGRBSWL1
        IF(LMPHYS .AND. LSOLV.AND.(NVRS.GE.3)) THEN
          CRESVR(3) = 'SURFRESERV.INTERC'
          NRESVRGB(3) = NGRBSRC
          IF(LFGEL.AND.(NVRS.GE.4)) THEN
            CRESVR(4) = 'SURFRESERV.GLACE'
            NRESVRGB(4) = -999
          ENDIF
        ENDIF
        CSOILB(1,1) = 'PROFTEMPERATURE '
        NSOILBGB(1,1) = NGRBSTL2
        CSOILB(1,2) = 'PROFRESERV.EAU  '
        NSOILBGB(1,2) = NGRBSWL2
        IF(LMPHYS .AND. LSOLV.AND.LFGEL.AND.(NVSO.GE.3)) THEN
          CSOILB(1,3) = 'PROFRESERV.GLACE'
          NSOILBGB(1,3) = -999 
        ENDIF
        IF(LSOLV.AND.NCSS.GT.2)THEN
          CSOILB(2,1) = 'LEV3TEMPERATURE '
          NSOILBGB(2,1) = NGRBSTL3
          CSOILB(3,1) = 'LEV4TEMPERATURE '
          NSOILBGB(3,1) = NGRBSTL4
        ENDIF
      ELSE
        CRESVR(1) = 'SKINTEMPERATURE '
        NRESVRGB(1) = NGRBSKT
        IF( N3DINI.EQ.1) RESVRDF (1)=250.
        CRESVR(2) = 'SKINRESERV.EAU  '
        NRESVRGB(2) = NGRBSRC
        CSOILB(1,1) = 'LEV1TEMPERATURE '
        NSOILBGB(1,1) = NGRBSTL1
        IF( N3DINI.EQ.1) SOILBDF (1,1)=250.
        CSOILB(1,2) = 'LEV1RESERV.EAU  '
        NSOILBGB(1,2) = NGRBSWL1
        CSOILB(2,1) = 'LEV2TEMPERATURE '
        NSOILBGB(2,1) = NGRBSTL2
        IF( N3DINI.EQ.1) SOILBDF (2,1)=250.
        CSOILB(2,2) = 'LEV2RESERV.EAU  '
        NSOILBGB(2,2) = NGRBSWL2
        CSOILB(3,1) = 'LEV3TEMPERATURE '
        NSOILBGB(3,1) = NGRBSTL3
        IF( N3DINI.EQ.1) SOILBDF (3,1)=250.
        CSOILB(3,2) = 'LEV3RESERV.EAU  '
        NSOILBGB(3,2) = NGRBSWL3
        CSOILB(4,1) = 'LEV4TEMPERATURE '
        NSOILBGB(4,1) = NGRBSTL4
        IF( N3DINI.EQ.1) SOILBDF (4,1)=250.
        CSOILB(4,2) = 'LEV4RESERV.EAU  '
        NSOILBGB(4,2) = NGRBSWL4
      ENDIF
      CSNOWG(1) = 'SURFRESERV.NEIGE'
      NSNOWGGB(1) = NGRBSD
      IF(LSNV.AND.NVSG.GE.3)THEN
        CSNOWG(2) = 'SURFALBEDO NEIGE'
        NSNOWGGB(2) = -999
        CSNOWG(3) = 'SURFDENSIT.NEIGE'
        NSNOWGGB(3) = -999
      ENDIF

      IF (LFPART2) THEN
        IF (LEPHYS) THEN
          CRESVR(NVRS) = 'INTSURFTEMPERATURE'
          NRESVRGB(NVRS) = NGRBSTL1
        ELSEIF(LMPHYS) THEN
          CRESVR(NVRS) = 'INTSURFTEMPERATURE'
          NRESVRGB(NVRS) = NGRBSTL1           
        ENDIF
      ENDIF

      CVCLIP(1) = 'RELATEMPERATURE '
      CVCLIP(2) = 'RELARESERV.EAU  '

      CVARSF(1) = 'SURFZ0.FOIS.G   '
      NVARSFGB(1) = NGRBSR
      IF( LECMWF.AND.N3DINI.EQ.1 ) VARSFDF (1)=0.01
      CVARSF(2) = 'SURFALBEDO      '
      NVARSFGB(2) = NGRBAL
      IF( LECMWF.AND.N3DINI.EQ.1 ) VARSFDF (2)=0.5
      CVARSF(3) = 'SURFEMISSIVITE  '
      NVARSFGB(3) = 17
      IF( LECMWF.AND.N3DINI.EQ.1 ) VARSFDF (3)=0.995
      CVARSF(4) = 'SURFET.GEOPOTENT'
      NVARSFGB(4) = NGRBSDOR
      CVARSF(5) = 'SURFIND.TERREMER'
      NVARSFGB(5) = NGRBLSM
      CVARSF(6) = 'SURFPROP.VEGETAT'
      NVARSFGB(6) = NGRBVEG
      CVARSF(7) = 'SURFVAR.GEOP.ANI'
      NVARSFGB(7) = NGRBISOR
      CVARSF(8) = 'SURFVAR.GEOP.DIR'
      NVARSFGB(8) = NGRBANOR
      IF(LMPHYS .AND. LSNV) THEN
        CVARSF(9) = 'SURFZ0REL.FOIS.G'
        CVARSF(10) = 'SURFALBEDO.COMPL'
      ENDIF
      IF(LECMWF.AND. NVSF.GE.11) THEN
        CVARSF(9) = 'SURFMEAN SLOPE  '
        NVARSFGB(9) = NGRBSLOR
        CVARSF(10) = 'APP.SURF.Q      '
        NVARSFGB(10) = NGRBASQ
        CVARSF(11) = 'SURFLOGZ0H      '
        NVARSFGB(11) = NGRBLSRH
        IF( N3DINI.EQ.1 ) VARSFDF (11)=9.21
      ENDIF
      IF (LFPART2) THEN
        CVARSF(NVSF) = 'SURFGEOPOTENTIEL'
        NVARSFGB(NVSF) = NGRBZ
      ENDIF

      IF(LMPHYS .AND. LSOLV) THEN
        CVCLIV(1) = 'SURFIND.VEG.DOMI'
        CVCLIV(2) = 'SURFRESI.STO.MIN'
        CVCLIV(3) = 'SURFPROP.ARGILE '
        CVCLIV(4) = 'SURFPROP.SABLE  '
        CVCLIV(5) = 'SURFEPAIS.SOL   '
        CVCLIV(6) = 'SURFIND.FOLIAIRE'
        CVCLIV(7) = 'SURFRES.EVAPOTRA'
        IF (NVCLIV.GE.8) CVCLIV(8) = 'SURFGZ0.THERM   '
      ENDIF

      IF (LCANARI) THEN
        CXTRP2(1) = 'SURFPREC.EAU.CON'
        CXTRP2(2) = 'SURFPREC.EAU.GEC'
        CXTRP2(3) = 'SURFPREC.NEI.CON'
        CXTRP2(4) = 'SURFPREC.NEI.GEC'
        CCANRI(1) = 'SURFETP.GEOPOTEN'
        CCANRI(2) = 'SURFETA.GEOPOTEN'
        CCANRI(3) = 'SURFANALYSISMASK'
        CCANRI(4) = 'CLSTEMPERATURE  '
        NCANRIGB(4) = NGRB2T
        CCANRI(5) = 'CLSHUMI.RELATIVE'
        CCANRI(6) = 'CLSVENT.ZONAL   '
        NCANRIGB(6) = NGRB10U
        CCANRI(7) = 'CLSVENT.MERIDIEN'
        NCANRIGB(7) = NGRB10V
        CCANRI(8) = 'CLSINCR.HUMI2M  '
        
        IF (LSOLV) THEN
          CXTRP2(5) = 'ATMONEBUL.BASSE '
          CXTRP2(6) = 'SURFXFLU.MEVAP.E'
          CXTRP2(7) = 'SURFXEVAPOTRANSP'
          CCANRI(9) = 'PROFINC.RESERV.1'
          CCANRI(10)= 'PROFINC.RESERV.2'
          CCANRI(11)= 'PROFINC.RESERV.3'
          CCANRI(12)= 'SURFINC.TEMPERAT'
          CCANRI(13)= 'SURFINC.HUMIDITE'
        ENDIF
      ENDIF

      IF(LEPHYS) THEN
        NVDIAGGB(1) = NGRBLSP
        NVDIAGGB(2) = NGRBCP
        NVDIAGGB(3) = NGRBSF
        NVDIAGGB(4) = NGRBBLD
        NVDIAGGB(5) = NGRBSSHF
        NVDIAGGB(6) = NGRBSLHF
        NVDIAGGB(7) = NGRBMSL
        NVDIAGGB(8) = NGRBTCC
        NVDIAGGB(9) = NGRB10U
        NVDIAGGB(10) = NGRB10V
        NVDIAGGB(11) = NGRB2T
        NVDIAGGB(12) = NGRB2D
        NVDIAGGB(13) = NGRBSSR
        NVDIAGGB(14) = NGRBSTR
        NVDIAGGB(15) = NGRBTSR
        NVDIAGGB(16) = NGRBTTR
        NVDIAGGB(17) = NGRBEWSS
        NVDIAGGB(18) = NGRBNSSS
        NVDIAGGB(19) = NGRBE
        NVDIAGGB(20) = NGRBCCC
        NVDIAGGB(21) = NGRBLCC
        NVDIAGGB(22) = NGRBMCC
        NVDIAGGB(23) = NGRBHCC
        NVDIAGGB(24) = NGRBLGWS
        NVDIAGGB(25) = NGRBMGWS
        NVDIAGGB(26) = NGRBGWD
        NVDIAGGB(27) = NGRBMX2T
        NVDIAGGB(28) = NGRBMN2T
        NVDIAGGB(29) = NGRBRO
        NVDIAGGB(30) = NGRBFAL
        NVDIAGGB(31) = NGRBIEWS
        NVDIAGGB(32) = NGRBINSS
        NVDIAGGB(33) = NGRBISHF
        NVDIAGGB(34) = NGRBIE
        NVDIAGGB(35) = NGRBCSF
        NVDIAGGB(36) = NGRBLSF
        NVDIAGGB(37) = NGRBFSR
        NVDIAGGB(38) = NGRBFLSR
        NVDIAGGB(39) = NGRBTCW
        NVDIAGGB(40) = NGRBTCWV
        NVDIAGGB(41) = NGRBSSRD
        NVDIAGGB(42) = NGRBSTRD
        NVDIAGGB(43) = NGRBTCO3
      ENDIF

      IF(LECMWF .AND. NVRADF.GE.3) THEN
        NVRADFGB(1)=-999
        NVRADFGB(2)=-999
        NVRADFGB(3)=-999
      ENDIF
      IF(LECMWF .AND. NVRADF.GE.6) THEN
        NVRADFGB(4)=NGRBCC
        NVRADFGB(5)=NGRBCLWC
        NVRADFGB(6)=-999
      ENDIF

      CVCLIX(1) = 'SURFGEOPOTENTIEL'
      NVCLIXGB(1) = NGRBZ
      IF(LECMWF) THEN
        CVCLIX(2) = 'SKINTEMPERATURE '
        NVCLIXGB(2) = NGRBSKT
      ELSE
        CVCLIX(2) = 'SURFTEMPERATURE '
        NVCLIXGB(2) = NGRBSTL1
      ENDIF
      CVCLIX(3) = 'SURFPROP.RMAX.EAU'
      NVCLIXGB(3) = 999
      CVCLIX(4) = 'PROFPROP.RMAX.EAU'
      NVCLIXGB(4) = 999
      CVCLIX(5) ='SURFRESERV.NEIGE'
      NVCLIXGB(5) = NGRBSD
      CVCLIX(6) = 'PROFTEMPERATURE '
      NVCLIXGB(6) = NGRBSTL2
      IF(LECMWF) THEN
        CVCLIX(7) = 'PROFRESERV.EAU  '
        NVCLIXGB(7) = NGRBSWL2
      ELSE
        IF (NVCLIX.GE.7) THEN
          CVCLIX(7) = 'SURFPROP.SABLE'
        ENDIF
        IF (NVCLIX.GE.8) THEN
          CVCLIX(8) = 'SURFEPAIS.SOL   '
        ENDIF
      ENDIF

      IF(NVWV.GE.1.AND.NCWV.GE.1) THEN
        CWAVES(1,1) = 'CHARNOCK PRMETER'
        NWAVESGB(1,1) = NGRBCHAR
      ENDIF

!     ------------------------------------------------------------------
!*       2.    READ NAMELIST.
!              -------------

      CALL POSNAM(NULNAM,'NAMPHYDS')
      READ(NULNAM,NAMPHYDS)

!     ------------------------------------------------------------------
!*       3.    COMPUTE FIELD POINTER.
!              ---------------------

      IFIELD=0
      DO JC=1,NCOC
        DO JV=1,NVOC
          IFIELD=IFIELD+1
          NFLDPTP(IFIELD)=MOCEAN0-1+(JV-1)*NCOC+JC
          NFLDGB (IFIELD)=NOCEANGB(JC,JV)
        ENDDO
      ENDDO

      DO JC=1,NCSS
        DO JV=1,NVSO
          IFIELD=IFIELD+1
          NFLDPTP(IFIELD)=MSOILB0-1+(JV-1)*NCSS+JC
          NFLDGB (IFIELD)=NSOILBGB(JC,JV)
        ENDDO
      ENDDO

      DO JC=1,NCSV
        DO JV=1,NVEG
          IFIELD=IFIELD+1
          NFLDPTP(IFIELD)=MVEGET0-1+(JV-1)*NCSV+JC
          NFLDGB (IFIELD)=NVEGETGB(JC,JV)
        ENDDO
      ENDDO

      DO JC=1,NCSN
        DO JV=1,NVSC
          IFIELD=IFIELD+1
          NFLDPTP(IFIELD)=MSNOWC0-1+(JV-1)*NCSN+JC
          NFLDGB (IFIELD)=NSNOWCGB(JC,JV)
        ENDDO
      ENDDO

      DO JV=1,NVSG
        IFIELD=IFIELD+1
        NFLDPTP(IFIELD)=MSNOWG0-1+JV
        NFLDGB (IFIELD)=NSNOWGGB(JV)
      ENDDO

      DO JV=1,NVRS
        IFIELD=IFIELD+1
        NFLDPTP(IFIELD)=MRESVR0-1+JV
        NFLDGB (IFIELD)=NRESVRGB(JV)
      ENDDO

      DO JC=1,NCWV
        DO JV=1,NVWV
          IFIELD=IFIELD+1
          NFLDPTP(IFIELD)=MWAVES0-1+(JV-1)*NCWV+JC
          NFLDGB (IFIELD)=NWAVESGB(JC,JV)
        ENDDO
      ENDDO

      DO JC=1,NCXP
        DO JV=1,NVXP
          IFIELD=IFIELD+1
          NFLDPTP(IFIELD)=MEXTRP0-1+(JV-1)*NCXP+JC
          NFLDGB (IFIELD)=NEXTRPGB(JC,JV)
        ENDDO
      ENDDO

      DO JV=1,NVXP2
        IFIELD=IFIELD+1
        NFLDPTP(IFIELD)=MXTRP20-1+JV
        NFLDGB (IFIELD)=NXTRP2GB(JV)
      ENDDO

      DO JC=1,NVCAN
        IFIELD=IFIELD+1
        NFLDPTP(IFIELD)=MCANRI0-1+JC
        NFLDGB (IFIELD)=NCANRIGB(JC)
      ENDDO

      DO JV=1,NVSF
        IFIELD=IFIELD+1
        NFLDPTP(IFIELD)=MVARSF-1+JV
        NFLDGB (IFIELD)=NVARSFGB(JV)
      ENDDO

      DO JV=1,NVCLIP
        IFIELD=IFIELD+1
        NFLDPTP(IFIELD)=MVCLIP-1+JV
        NFLDGB (IFIELD)=NVCLIPGB(JV)
      ENDDO

      DO JV=1,NVCLIV
        IFIELD=IFIELD+1
        NFLDPTP(IFIELD)=MVCLIV-1+JV
        NFLDGB (IFIELD)=NVCLIVGB(JV)
      ENDDO

      DO JV=1,NVRADF
        IFIELD=IFIELD+1
        NFLDPTP(IFIELD)=MVRADF-1+(JV-1)*NCRADF+1
        NFLDGB (IFIELD)=NVRADFGB(JV)
      ENDDO

      DO JV=1,NVEXTR
        IFIELD=IFIELD+1
        NFLDPTP(IFIELD)=MVEXTRA-1+(JV-1)*NCEXTR+1
        NFLDGB (IFIELD)=NVEXTRAGB(JV)
      ENDDO

      DO JV=1,NVXTR2
        IFIELD=IFIELD+1
        NFLDPTP(IFIELD)=MVEXTR2-1+JV
        NFLDGB (IFIELD)=NVEXTR2GB(JV)
      ENDDO

      DO JV=1,NVDIAG
        IFIELD=IFIELD+1
        NFLDPTP(IFIELD)=MVDIAG-1+JV
        NFLDGB (IFIELD)=NVDIAGGB(JV)
      ENDDO

      DO JV=1,NVCLIX
        IFIELD=IFIELD+1
        NFLDPTP(IFIELD)=MVCLIX-1+JV
        NFLDGB (IFIELD)=NVCLIXGB(JV)
      ENDDO

      NMAXGCOD=IFIELD

!     ------------------------------------------------------------------
!*       4.    PRINTS.
!              ------

      IF (LOUTPUT.AND.NPRINTLEV.GE.1) THEN
        WRITE(NULOUT,'(/'' SUPHYDS PRINTS ''/)')

        WRITE(NULOUT,'('' OCEAN - '',2X,2I4)')NCOC,NVOC
        WRITE(NULOUT,'(2I4,2X,A,2X,I5)')
     &   ((J1,J2,COCEAN(J1,J2),NOCEANGB(J1,J2),J1=1,NCOC),J2=1,NVOC)
        WRITE(NULOUT,'('' SOILB - '',2X,2I4)')NCSS,NVSO
        WRITE(NULOUT,'(2I4,2X,A,2X,I5)')
     &   ((J1,J2,CSOILB(J1,J2),NSOILBGB(J1,J2),J1=1,NCSS),J2=1,NVSO)
        WRITE(NULOUT,'('' VEGET - '',2X,2I4)')NCSV,NVEG
        WRITE(NULOUT,'(2I4,2X,A,2X,I5)')
     &   ((J1,J2,CVEGET(J1,J2),NVEGETGB(J1,J2),J1=1,NCSV),J2=1,NVEG)
        WRITE(NULOUT,'('' SNOWC - '',2X,2I4)')NCSN,NVSC
        WRITE(NULOUT,'(2I4,2X,A,2X,I5)')
     &   ((J1,J2,CSNOWC(J1,J2),NSNOWCGB(J1,J2),J1=1,NCSN),J2=1,NVSC)
        WRITE(NULOUT,'('' SNOWG - '',2X,I4)')NVSG
        WRITE(NULOUT,'(1I4,2X,A,2X,I5)')
     &   (J1,CSNOWG(J1),NSNOWGGB(J1),J1=1,NVSG)
        WRITE(NULOUT,'('' RESVR - '',2X,I4)')NVRS
        WRITE(NULOUT,'(1I4,2X,A,2X,I5)')
     &   (J1,CRESVR(J1),NRESVRGB(J1),J1=1,NVRS)
        WRITE(NULOUT,'('' WAVES - '',2X,2I4)')NCWV,NVWV
        WRITE(NULOUT,'(2I4,2X,A,2X,I5)')
     &   ((J1,J2,CWAVES(J1,J2),NWAVESGB(J1,J2),J1=1,NCWV),J2=1,NVWV)
        WRITE(NULOUT,'('' EXTRP - '',2X,2I4)')NCXP,NVXP
        WRITE(NULOUT,'(2I4,2X,A,2X,I5)')
     &   ((J1,J2,CEXTRP(J1,J2),NEXTRPGB(J1,J2),J1=1,NCXP),J2=1,NVXP)
        WRITE(NULOUT,'('' XTRP2 - '',2X,I4)')NVXP2
        WRITE(NULOUT,'(1I4,2X,A,2X,I5)')
     &   (J1,CXTRP2(J1),NXTRP2GB(J1),J1=1,NVXP2)
        WRITE(NULOUT,'('' CANRI - '',2X,I4)')NVCAN
        WRITE(NULOUT,'(1I4,2X,A,2X,I5)')
     &   (J1,CCANRI(J1),NCANRIGB(J1),J1=1,NVCAN)
        WRITE(NULOUT,'('' VARSF - '',2X,I4)')NVSF
        WRITE(NULOUT,'(1I4,2X,A,2X,I5)')
     &   (J1,CVARSF(J1),NVARSFGB(J1),J1=1,NVSF)
        WRITE(NULOUT,'('' VCLIP - '',2X,I4)')NVCLIP
        WRITE(NULOUT,'(1I4,2X,A,2X,I5)')
     &   (J1,CVCLIP(J1),NVCLIPGB(J1),J1=1,NVCLIP)
        WRITE(NULOUT,'('' VCLIV - '',2X,I4)')NVCLIV
        WRITE(NULOUT,'(1I4,2X,A,2X,I5)')
     &   (J1,CVCLIV(J1),NVCLIVGB(J1),J1=1,NVCLIV)
        WRITE(NULOUT,'('' VRADF - '',2X,I4)')NVRADF
        WRITE(NULOUT,'(1I4,2X,A,2X,I5)')
     &   (J1,CVRADF(J1),NVRADFGB(J1),J1=1,NVRADF)
        WRITE(NULOUT,'('' VEXTRA - '',2X,I4)')NVEXTR
        WRITE(NULOUT,'(1I4,2X,A,2X,I5)')
     &   (J1,CVEXTRA(J1),NVEXTRAGB(J1),J1=1,NVEXTR)
        WRITE(NULOUT,'('' VEXTR2 - '',2X,I4)')NVXTR2
        WRITE(NULOUT,'(1I4,2X,A,2X,I5)')
     &   (J1,CVEXTR2(J1),NVEXTR2GB(J1),J1=1,NVXTR2)
        WRITE(NULOUT,'('' VDIAG - '',2X,I4)')NVDIAG
        WRITE(NULOUT,'(1I4,2X,A,2X,I5)')
     &   (J1,CVDIAG(J1),NVDIAGGB(J1),J1=1,NVDIAG)
        WRITE(NULOUT,'('' VCLIX - '',2X,I4)')NVCLIX
        WRITE(NULOUT,'(1I4,2X,A,2X,I5)')
     &   (J1,CVCLIX(J1),NVCLIXGB(J1),J1=1,NVCLIX)
        WRITE(NULOUT,*) ' SETUP OF GRIDPOINT FIELDS, NFLDPTP :'
        WRITE(NULOUT,*) (NFLDPTP(JF),JF=1,NMAXGCOD)
      ENDIF

!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE SUPHYDS
