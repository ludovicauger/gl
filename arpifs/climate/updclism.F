      SUBROUTINE UPDCLISM(KGP)

!**** *UPDCLISM*

!     PURPOSE.
!     --------

!     Updates the climatological data

!**   INTERFACE.
!     ----------

!     CALL UPDCLISM(KGP)
!                 KGP - NUMBER OF CLIMATOLOGICAL FIELDS (VARSF+VCLIP+VCLIV
!                                                        +VCLIA+VCLIG)

!     METHOD.
!     -------

!     Reads the monthly values of SST , deep temperature and water content.
!     For a given day, the value is interpolated linearly between the 15th
!     of the nearest months. Month n (n=01 for January to 12 for December) is
!     read on unit Const.Clim.n (NULCL1 and NULCLI2). The land index, albedo,
!     emissivity, and roughness are modified when transition between sea
!     and sea-ice occurs.

!     EXTERNALS.
!     ----------

!     UPDCAL
!     CHIEN
!     FAITOU
!     FADIES
!     FACILE
!     FAIRME
!     SC2RDG
!     SC2WRG

!     AUTHORS.
!     --------

!         M. DEQUE  JAN 91 .

!     MODIFICATIONS.
!     --------------

!        modified by M. Deque 91-07-01 (takes relaxation values
!                and makes sure relaxation temperature=TMERGL on sea-ice only)

!        Modified 91-10-01 by M. Deque (initialization of the *COMMON* *VARSF*)
!        Modified by Michel Deque 91-12-09 : update to cycle 8 libraries

!        Modified 92-02-18 by M. Deque (fields for ozone parameterization)
!        Modified 92-05-01 by H. Giordanni  W.Maurel  P. Le Moigne (soil and
!                vegetation)
!        Modified 92-02-15 by M. Deque (tests with *CHIEN* and reads other Clim
!                values)
!        Modified 92-10-15 by M. Deque (coupling with ocean)
!        Modified 92-12-31 by M. Deque (I/O Scheme)
!        Modified 94-02-08 by M. Deque (Gibbs correction of coupling SST)
!        Modified 94-09-05 by M. Deque (Aerosols and Z0 therm.)
!        Modified 94-09-16 by M. Deque (coupling with sea-ice)
!        Modified 94-10-16 by M. Deque (4-layer temperature)
!        Modified 94-12-23 by M. Deque (Z0 and reservoir on sea and sea-ice)
!        Modified 95-01-13 by H. Douville (snow parameterization)
!        Modified 95-04-26 by M. Deque (fluxes from sea-ice model)
!        Modified 95-11-27 by M. Deque (2 calls to aplpar)
!        Modified 96-06-01 by Th. Lagarde (IVEG=12.1 over sea-ice)
!        Modified 96-06-06 by P. Marquet (Semi-Lag. extension in 2.10 and 4.2)
!        Modified 96-09-06 by L. Terray  (OASIS version 2)
!        Modified 96-08-07 by J.Ph. Piedelievre (Message passing)             
!        Modified 97-04-10 by M. Deque (sea-ice cleanings)            
!        Modified 97-05-10 by M. Deque (frozen FMR)            


      USE YOMDIM   , ONLY : NDGL     ,NDGSUR   ,NDGSA    ,NDGSAG   ,
     &            NDGEN    ,NDLON    ,NDLSM    ,NFLEV    ,NPROMA   ,
     &            NSMAX
      USE YOMLUN   , ONLY : NULOUT   ,NULCL1   ,NULCL2   ,NULUSR2  ,
     &            NULCO
      USE YOMGEM   , ONLY : NLOEN    ,NMEN     ,VALH     ,VBH      ,
     &            NSTTYP   ,NHTYP    ,RMUCEN   ,RLOCEN   ,RSTRET   ,VP00
      USE YOMLEG   , ONLY : RMU
      USE YOMCST   , ONLY : RDAY     ,RG
      USE YOMPHY1  , ONLY : ALBGLA   ,ALBMER   ,ALCRIN   ,ALRCN1   ,
     &            EA       ,EMCRIN   ,EMMGLA   ,EMMMER   ,RD1      ,
     &            RD2GLA   ,RD2MER   ,RZ0GLA   ,RZ0MER   ,RZHGLA   ,
     &            RZHMER   ,TMERGL   ,WPMX     ,WSMX     ,NTVGLA   ,
     &            NTVMER
      USE YOMPHY   , ONLY : L2PHYS   ,LOZONE   ,LRAYFM   ,LRAYFM15 ,
     &            LSNV     ,LSOLV
      USE YOMDPHY  , ONLY : NGP      ,NCSS     ,NVSF     ,NVCLIP   ,
     &            NVCLIV   ,NVCLIA   ,NVCLIG   ,NVCLIS   ,NTOZ2D   ,
     &            NTOZ3D   ,NTSSG
      USE YOMCT0   , ONLY : NSTOP    ,NQUAD    ,LIOGPP   ,LRPOLE   ,
     &            LMESSP
      USE YOMCT3   , ONLY : NSTEP
      USE YOMMCC   , ONLY : LMCC02   ,LMCC03
      USE YOMRIP   , ONLY : NINDAT   ,NSTADD
      USE YOMGPPB  , ONLY : NLENGPPB ,GPPBUF   ,NSTAGPPB
      USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NCIST    ,NCIEND   ,
     &            NSLBR
      USE YOMIOS   , ONLY : NIOGPP   ,NBLIOGP  ,NIOBFGP  ,NPCKFGP  ,
     &            NEXPBGP
      USE YOMOZOSM , ONLY : TOZ2D    ,TOZ3DB
      USE YOMSSG   , ONLY : TSSGB
      USE YOMSTA   , ONLY : RDTDZ1
      USE YOERAD   , ONLY : NAER
      USE YOMRAD15 , ONLY : NAER15
      USE PTRGP0   , ONLY : MTSLNU0  ,MQLINU0  ,MFSNNU0  ,MTRENU0  ,
     &            MWRENU0
      USE PTRGPD   , ONLY : MVFZ0F   ,MVFZ0RLF ,MVFALBF  ,MVFALBSF ,
     &            MVFCONT  ,MVFEMISF ,MVFGETRL ,MVFITM   ,MVFSST   ,
     &            MVFVEG   ,MVFVRLAN ,MVFVRLDI ,MVVIVEG  ,MVVRSMIN ,
     &            MVVARG   ,MVVSAB   ,MVVD2    ,MVVLAI   ,MVVZ0H   ,
     &            MVPTPC   ,MVPWPC   ,MVAESEA  ,MVAELAN  ,MVAEURB  ,
     &            MVAEDES  ,MVGICFR  ,MVGSOUP  ,MVGIRUP  ,MVGCHSS  ,
     &            MVGEVAP  ,MVGTAUX  ,MVGTAUY

      IMPLICIT LOGICAL(L)
#include "fcttim.h"

      PARAMETER(JPCCL=20)
      REAL ZREAL(NDLON*(NDGL+2))
      REAL ZFIELD(0:NDLSM,KGP,NDGSA:NDGEN)
      REAL ZGP (NPROMA,NGP)
      INTEGER ILMOIS(12),IDATEF(11)
      CHARACTER CLNOMC*16, CLNOMM*16, CLNOMF*14, CLSTTO*7, CLSTTF*6
      CHARACTER CLNOMS*16, CLCH*16  , CLSUO3*20, CLSUFF*4
      CHARACTER CLVSF(JPCCL)*20,CLVCP(JPCCL)*20,CLVCV(JPCCL)*20
     &         ,CLVCA(JPCCL)*20,CLOST(JPCCL)*20,CLCST(JPCCL)*20
     &         ,CLVCG(JPCCL)*20
!*  Local variables needed for coupling + include file for albedo
      CHARACTER*8 CLPIPE, CLFIELD
      REAL ZTEMP(NDLON*NDGL)

      INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
      END INTERFACE

!*
!     1. SETTING CONSTANT VALUES.
!     ---------------------------


!*    1.1 Arpege files

      CLVSF(1)   =  'SURFZ0.FOIS.G   '
      CLVSF(2)   =  'SURFALBEDO      '
      CLVSF(3)   =  'SURFEMISSIVITE  '
      CLVSF(4)   =  'SURFET.GEOPOTENT'
      CLVSF(5)   =  'SURFIND.TERREMER'
      CLVSF(6)   =  'SURFPROP.VEGETAT'
      CLVSF(7)   =  'SURFVAR.GEOP.ANI'
      CLVSF(8)   =  'SURFVAR.GEOP.DIR'
      CLVSF(9)   =  'SURFZ0REL.FOIS.G'
      CLVSF(10)  =  'SURFALBEDO.COMPL'
      CLVSF(11)  =  'SURFPROP.TERRE'
      CLVSF(12)  =  '-RESERVED-'
      CLVCP(1)   =  'RELATEMPERATURE '
      CLVCP(2)   =  'RELAPROP.RMAX.EA'
      CLVCV(1)   =  'SURFIND.VEG.DOMI'
      CLVCV(2)   =  'SURFRESI.STO.MIN'
      CLVCV(3)   =  'SURFPROP.ARGILE '
      CLVCV(4)   =  'SURFPROP.SABLE  '
      CLVCV(5)   =  'SURFEPAIS.SOL   '
      CLVCV(6)   =  'SURFIND.FOLIAIRE'
      CLVCV(7)   =  'SURFGZ0.THERM'
      CLVCA(1)   =  'SURFAEROS.SEA'
      CLVCA(2)   =  'SURFAEROS.LAND'
      CLVCA(3)   =  'SURFAEROS.URBAN'
      CLVCA(4)   =  'SURFAEROS.DESERT'
      CLOST(1)   =  'SURFTEMPOCEAN   '
      CLOST(2)   =  'SURFINDOCEAN    '
      CLOST(3)   =  'ALBEDO.ICE.OCEAN'
      CLCST(1)   =  'SURFTEMPERATURE '
      CLVCG(1)   =  'SEICFRACTION'
      CLVCG(2)   =  'SEICRAY.SO.UP'
      CLVCG(3)   =  'SEICRAY.IR.UP'
      CLVCG(4)   =  'SEICCHAL.SENS'
      CLVCG(5)   =  'SEICEVAPORATION'
      CLVCG(6)   =  'SEICU.STRESS'
      CLVCG(7)   =  'SEICV.STRESS'
      LLNOMM=.TRUE.
      CLSTTO='OLD'
      CLSTTF='KEEP'
      LLERFA=.TRUE.
      LLIMST=.FALSE.
      INIMES=1
      INBARP=14
      CLNOMC='Cadre.Clim'
      CLNOMM='Cadre.Coup'
      INIVAU=0
      LLCOSP=.FALSE.
      LLFICQ=.FALSE.
      LLFICP=.FALSE.
      ICPLSTEP=0

!*    1.2 Positions in ZFIELD

      IZFZ0F=1
      IZFALBF=2
      IZFEMISF=3
      IZFGETRL=4
      IZFITM=5
      IZFVEG=6
      IZFVRLAN=7
      IZFVRLDI=8
      IZFZ0RLF=9
      IZFALBSF=10
      IZFCONT=11
      IZFSST=12
      IF(NVSF.LT.8)THEN
        WRITE(NULOUT,'('' ERROR NVSF TOO SMALL'')')
        CALL ABOR1('UPDCLISM: ABOR1 CALLED')
      ENDIF
      IF(NVSF.LT.10.AND.LSNV)THEN
        WRITE(NULOUT,'('' ERROR NVSF TOO SMALL FOR SNOW'')')
        CALL ABOR1('UPDCLISM: ABOR1 CALLED')
      ENDIF
      IF(NVSF.LT.12.AND.L2PHYS)THEN
        WRITE(NULOUT,'('' ERROR NVSF TOO SMALL FOR 2 PHYS'')')
        CALL ABOR1('UPDCLISM: ABOR1 CALLED')
      ENDIF
      IZPTPC1=1
      IZPWPC1=2
      IF(NVCLIP.LT.2)THEN
        WRITE(NULOUT,'('' ERROR NVCLIP TOO SMALL'')')
        CALL ABOR1('UPDCLISM: ABOR1 CALLED')
      ENDIF
      IZVIVEG=1
      IZVRSMIN=2
      IZVARG=3
      IZVSAB=4
      IZVD2=5
      IZVLAI1=6
      IZVLAI2=7
      IZVZ0H=8
      IF(NVCLIV.LT.6.AND.LSOLV)THEN
        WRITE(NULOUT,'('' ERROR NVCLIV TOO SMALL'')')
        CALL ABOR1('UPDCLISM: ABOR1 CALLED')
      ENDIF
      IZAESEA=1
      IZAELAN=2
      IZAEURB=3
      IZAEDES=4
      IZGICFR=1
      IZGSOUP=2
      IZGIRUP=3
      IZGCHSS=4
      IZGEVAP=5
      IZGTAUX=6
      IZGTAUY=7
      IZOT=1
      IZOI=2
      IZOA=3
      IZOSSG=4
      IZCT1=1
      IZCT2=2

!*    1.3 Calendar

      IJ0=NDD(NINDAT)
      IM0=NMM(NINDAT)
      IA0=NCCAA(NINDAT)
      IJOUR=1
      IMOIS=1
      IAN  =1
      CALL UPDCAL(IJ0,IM0,IA0,NSTADD,IJOUR,IMOIS,IAN,ILMOIS,NULOUT)
      IF(IJOUR.GT.15)THEN
        IMT1=IMOIS
        IMT2=1+MOD(IMOIS,12)
        IJT1=15
        IJT2=15+ILMOIS(IMT1)
        IJB1=15
        IJB2=ILMOIS(IMT1)
      ELSE
        IMT1=1+MOD(IMOIS+10,12)
        IMT2=IMOIS
        IJT1=15-ILMOIS(IMT1)
        IJT2=15
        IJB1=0
        IJB2=15
      ENDIF

!*    1.4 Physics

!        Definition of physical properties of bare sea-ice (GLA) and
!        open sea (MER). When the sea-ice is considered as sea (LMCC02=.F.),
!        the snow reservoir is no more used, and thus the physical
!        properties should include a "mean" snow cover; we introduce
!        thus the sea-ice properties (BAN).

!       Albedo
      ZALBAN=(ALBGLA+ALCRIN)*.5
!       Emissivity
      ZEMBAN=(EMMGLA+EMCRIN)*.5
!       Dynamical roughness length
      ZZ0BAN=(RZ0GLA+ALRCN1)*.5
!       Thermal roughness length
      ZZHBAN=ZZ0BAN
!       Soil depth
      ZD2BAN=RD2GLA
!       Reservoirs
      IF(LSOLV) THEN
        ZWXMER=1000.*RD2MER
        ZWXGLA=1000.*RD2GLA
        ZWXBAN=1000.*ZD2BAN
        ZWXSUR=1000.*RD1
      ELSE
        ZWXMER=WPMX
        ZWXGLA=WPMX
        ZWXBAN=WPMX
        ZWXSUR=WSMX
      ENDIF

!*    1.5 IO Scheme

      IF(LIOGPP) THEN
        IMAXRECS=NDGEN-NDGSA+1
        IREADS=0
        CALL MIOBUFR(NIOGPP,NIOBFGP,ZDUM
     &   ,ZDUM,NBLIOGP)
        CALL MIOSREC(NIOGPP,IREADS,0,IMAXRECS,0,0)
      ENDIF

!*
!     2. READING MONTHLY VALUES.
!     --------------------------


!*    2.1 Opening Arpege files : month 1

      WRITE(UNIT=CLNOMF,FMT='(''Const.Clim.'',I2.2)')IMT1
      CALL FAITOU (IREP,NULCL1,LLNOMM,CLNOMF,CLSTTO,LLERFA,LLIMST,
     &             INIMES,INBARP,INBARI,CLNOMC)
      ZEPS=1.E-10
      IINF=0
      CALL CHIEN  (CLNOMC,NSTTYP,RMUCEN,RLOCEN,RSTRET
     &            ,NSMAX,NDGL,NDLON,NLOEN,NMEN,RMU,NHTYP,NFLEV
     &            ,VP00,VALH,VBH,LRPOLE,NQUAD,IINF,NDGSA,NDGEN
     &            ,ZEPS,LLFICP,NULOUT)
      CALL FADIES(IREP,NULCL1,IDATEF)
      IF(IDATEF(2).NE.IMT1)THEN
        WRITE(NULOUT,'('' ERROR IDATEF '',11I6/'' IMT1 '',I4)')
     &   IDATEF,IMT1
        CALL ABOR1('UPDCLISM: ABOR1 CALLED')
      ENDIF

!*    2.2 Opening Arpege files : month 2

      WRITE(UNIT=CLNOMF,FMT='(''Const.Clim.'',I2.2)')IMT2
      CALL FAITOU (IREP,NULCL2,LLNOMM,CLNOMF,CLSTTO,LLERFA,LLIMST,
     &             INIMES,INBARP,INBARI,CLNOMC)
      CALL FADIES(IREP,NULCL2,IDATEF)
      IF(IDATEF(2).NE.IMT2)THEN
        WRITE(NULOUT,'('' ERROR IDATEF '',11I6/'' IMT2 '',I4)')
     &   IDATEF,IMT2
        CALL ABOR1('UPDCLISM: ABOR1 CALLED')
      ENDIF

!*    2.4 Indices for horizontal loops

      LLPOLE=LRPOLE.AND.NDGSA.LT.0
      IF (LLFICP) THEN
        IF (LLPOLE) THEN
          IDEB2=0
          IFIN=NDGL+1
        ELSE
          IDEB2=1
          IFIN=NDGL
        ENDIF
      ELSE
        IDEB2=1
        IFIN=NDGL
      ENDIF
      IF (LLFICP.AND..NOT.LLPOLE ) THEN
        IINDEX=NLOEN(1)
      ELSE
        IINDEX=0
      ENDIF
      IFIELD=0

!*    2.5 Reading VARSF

      DO JV=1,NVSF
        IFIELD=IFIELD+1
        INDEX=IINDEX
        IF(CLVSF(JV).EQ.'-RESERVED-')GO TO 251
        CALL FACILE(IREP,NULCL1,CLVSF(JV)(1:4),1,
     &   CLVSF(JV)(5:),ZREAL,.FALSE.)
        DO JGL=IDEB2,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL) = ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO
        WRITE(NULOUT,'(2X,A,'' READ FROM ARPEGE FILE'',
     &   '' FIELD:'',I3)') CLVSF(JV),IFIELD
  251   continue
      ENDDO

!         VCLIP (two months)
!*    2.6 Reading VCLIP (two months)

      IZPTPC1=IFIELD+1+(IZPTPC1-1)*2
      IZPTPC2=IZPTPC1+1
      IZPWPC1=IFIELD+1+(IZPWPC1-1)*2
      IZPWPC2=IZPWPC1+1
      DO JV=1,2
        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,NULCL1,CLVCP(JV)(1:4),1,
     &   CLVCP(JV)(5:),ZREAL,.FALSE.)
        DO JGL=IDEB2,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL) = ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO
        WRITE(NULOUT,'(2X,A,'' READ FROM ARPEGE FILE'',
     &   '' FIELD:'',I3)') CLVCP(JV),IFIELD
        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,NULCL2,CLVCP(JV)(1:4),1,
     &   CLVCP(JV)(5:),ZREAL,.FALSE.)
        DO JGL=IDEB2,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL) = ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO
        WRITE(NULOUT,'(2X,A,'' READ FROM ARPEGE FILE'',
     &   '' FIELD:'',I3)') CLVCP(JV),IFIELD
      ENDDO
      IF(LSOLV)THEN

!*    2.7 Reading VCLIV
!                  In fact VCLIV(7) is not set up here (but in CPG)
!                  VCLIV(6) needs two monthly fields

        IZVIVEG=IFIELD+IZVIVEG
        IZVRSMIN=IFIELD+IZVRSMIN
        IZVARG=IFIELD+IZVARG
        IZVSAB=IFIELD+IZVSAB
        IZVD2=IFIELD+IZVD2
        IZVLAI1=IFIELD+IZVLAI1
        IZVLAI2=IFIELD+IZVLAI2
        IZVZ0H=IFIELD+IZVZ0H
        DO JV=1,6
          IFIELD=IFIELD+1
          INDEX=IINDEX
          CALL FACILE(IREP,NULCL1,CLVCV(JV)(1:4),1,
     &     CLVCV(JV)(5:),ZREAL,.FALSE.)
          DO JGL=IDEB2,IFIN
            DO JLON=1,NLOEN(JGL)
              ZFIELD(JLON,IFIELD,JGL) = ZREAL(INDEX+JLON)
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
          WRITE(NULOUT,'(2X,A,'' READ FROM ARPEGE FILE'',
     &     '' FIELD:'',I3)') CLVCV(JV),IFIELD
        ENDDO
        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,NULCL2,CLVCV(6)(1:4),1,
     &   CLVCV(6)(5:),ZREAL,.FALSE.)
        DO JGL=IDEB2,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL) = ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO
        WRITE(NULOUT,'(2X,A,'' READ FROM ARPEGE FILE'',
     &   '' FIELD:'',I3)') CLVCV(6),IFIELD
        IF(NVCLIV.GE.8)THEN
          IFIELD=IFIELD+1
          INDEX=IINDEX
          CALL FACILE(IREP,NULCL1,CLVCV(7)(1:4),1,
     &     CLVCV(7)(5:),ZREAL,.FALSE.)
          DO JGL=IDEB2,IFIN
            DO JLON=1,NLOEN(JGL)
              ZFIELD(JLON,IFIELD,JGL) = ZREAL(INDEX+JLON)
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
          WRITE(NULOUT,'(2X,A,'' READ FROM ARPEGE FILE'',
     &     '' FIELD:'',I3)') CLVCV(7),IFIELD
        ENDIF
      ENDIF

!*    2.78 Reading VCLIA

      IZAESEA=IFIELD+IZAESEA
      IZAELAN=IFIELD+IZAELAN
      IZAEURB=IFIELD+IZAEURB
      IZAEDES=IFIELD+IZAEDES
      IF(LRAYFM.AND.NAER.NE.0.AND.NVCLIA.LT.4)THEN
        WRITE(NULOUT,'('' ERROR LRAYFM REQUIRES AEROSOLS '')')
        CALL ABOR1('UPDCLISM: ABOR1 CALLED')
      ENDIF   
      IF(LRAYFM15.AND.NAER15.NE.0.AND.NVCLIA.LT.4)THEN
        WRITE(NULOUT,'('' ERROR WITH FMR15 & AEROSOLS '')')
        CALL ABOR1('UPDCLISM: ABOR1 CALLED')
      ENDIF   
      DO JV=1,NVCLIA
        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,NULCL1,CLVCA(JV)(1:4),1,
     &   CLVCA(JV)(5:),ZREAL,.FALSE.)
        DO JGL=IDEB2,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL) = ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO
        WRITE(NULOUT,'(2X,A,'' READ FROM ARPEGE FILE'',
     &   '' FIELD:'',I3)') CLVCA(JV),IFIELD
      ENDDO
      IF(LMCC03)THEN

!*       2.8 Reading surface temperature and sea-ice mask from coupler

        ISTEP=MAX(0,NSTEP+1)
        IZOT=IFIELD+IZOT
        IZOI=IFIELD+IZOI
        IZOA=IFIELD+IZOA
        IZOSSG=IFIELD+IZOSSG
!*                         1) Sea-ice surface temperature
!*                         2) sea-ice index or ice fraction
!*                         3) sea-ice surface albedo
        DO JV=1,3
          IFLAG = 0
          IFIELD=IFIELD+1
          INDEX=IINDEX
!* Waiting for oasis messages and reading of coupling fields
          IF (JV .EQ. 1) THEN
            clpipe = 'sisutesu'
            clfield = 'SISUTESU'
          ELSEIF (jv .EQ. 2) THEN
            clpipe = 'siicecov'
            clfield = 'SIICECOV'
          ELSEIF (jv .EQ. 3) THEN
            clpipe = 'sialbedo'
            clfield = 'SIALBEDO'
          ENDIF
          IF (istep .LT. nstop) THEN
            CALL PRECV(CLPIPE, ICPLSTEP)
            WRITE(UNIT=NULOUT, FMT = *)
     &             ' SIGNAL has been received from OASIS '
            WRITE(UNIT=nulout, FMT = *)
     &             ' PIPE Identificator is = ', clpipe
            WRITE(UNIT=nulout, FMT = *)
     &             ' ARPEGE iteration is istep = ', istep
            WRITE(UNIT=nulout, FMT = *)
     &             ' OASIS iteration is icpl = ', icplstep
          ENDIF
          OPEN ( UNIT=NULUSR2,FILE='sstatmos',FORM='UNFORMATTED',
     &     STATUS='UNKNOWN')
          CALL LOCREAD(CLFIELD,ZTEMP,NDLON*NDGL,NULUSR2,IFLAG)
          IF (IFLAG .NE. 0) THEN
            WRITE (NULOUT, FMT = *) 'Problem in reading UNIT 96'
            WRITE (NULOUT, FMT = *) 
     &             'Field ', clfield, ' is not there'
            WRITE (NULOUT, FMT = *)
     &             'OASIS timestep is = ', icplstep
            CALL ABOR1('Stop in UPDCLISM')
          ENDIF 

!* Add pole values to arpege field

!* Get number of additional points on pole

          IF (LRPOLE) THEN 
            IPOLE = NLOEN(1)
          ELSE
            IPOLE = 0
          ENDIF

!* itogos is the number of points on the reduced gaussian grid 

          ITOGOS = 0
          DO  JLON = NDGSA, NDGEN
            ITOGOS = ITOGOS + NLOEN(JLON)
          ENDDO
          Z1N = 0.0
          Z1S = 0.0
          DO JLON = 1, IPOLE
            Z1N = Z1N + ZTEMP(JLON)
            Z1S = Z1S + ZTEMP(ITOGOS - IPOLE + JLON)
          ENDDO
          Z1N = Z1N / REAL(MAX(IPOLE,1))
          Z1S = Z1S / REAL(MAX(IPOLE,1))

!* Store coupling field arrays in local array zreal

!* Pole points

          DO JLON = 1, IPOLE
            ZREAL(JLON) = Z1N
            ZREAL(ITOGOS + IPOLE + JLON) = Z1S
          ENDDO

!* All other points

          DO JJ = 1, ITOGOS
            ZREAL(JJ + IPOLE) = ZTEMP(JJ)
          ENDDO
          DO JGL=IDEB2,IFIN
            DO JLON=1,NLOEN(JGL)
              ZFIELD(JLON,IFIELD,JGL) = ZREAL(INDEX+JLON)
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
          WRITE(NULOUT,'(2X,A,'' READ FROM ARPEGE FILE'',
     &     '' FIELD:'',I3)') CLOST(JV),IFIELD
        ENDDO
        DO JS=1,NTSSG
          WRITE(CLSUFF,'(''SU'',I2.2)')JS
          IFIELD=IFIELD+1
          INDEX=IINDEX
          CALL FACILE(IREP,NULCO,CLSUFF(1:4),1,
     &     CLOST(1)(5:),ZREAL,.FALSE.)
          DO JGL=IDEB2,IFIN
            DO JLON=1,NLOEN(JGL)
              ZFIELD(JLON,IFIELD,JGL) = ZREAL(INDEX+JLON)
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
          WRITE(NULOUT,'(2X,A4,A,'' READ FROM ARPEGE FILE'',
     &     '' FIELD:'',I3)') CLSUFF(1:4),CLOST(1)(5:),IFIELD
        ENDDO
!           CORRECTION OF SURFACE TEMPERATURE BY GIBBS OROGRAPHY
        INDEX=IINDEX
        CALL FACILE(IREP,NULCL1,'SURF',1,'GEOPOTENTIEL',ZREAL,.FALSE.)
        IFFF=IFIELD-NTSSG-1
        DO JGL=IDEB2,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFFF,JGL) =
     &       ZFIELD(JLON,IFFF,JGL) + RDTDZ1/RG *ZREAL(INDEX+JLON)
          ENDDO
          IF(L2PHYS) THEN
!  DUPLICATION OF CORRECTED COUPLER SST ON VFSST
            DO JLON=1,NLOEN(JGL)
              ZFIELD(JLON,IZFSST,JGL)=ZFIELD(JLON,IZOT,JGL)
            ENDDO
          ENDIF
          DO JS=1,NTSSG
            DO JLON=1,NLOEN(JGL)
              ZFIELD(JLON,IFFF+1+JS,JGL) =
     &         ZFIELD(JLON,IFFF+1+JS,JGL) + RDTDZ1/RG *ZREAL(INDEX+JLON)
            ENDDO
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

!*    2.81 Reading fluxes over sea-ice (VCLIG)


        IZGICFR=IFIELD+IZGICFR
        IZGSOUP=IFIELD+IZGSOUP
        IZGIRUP=IFIELD+IZGIRUP
        IZGCHSS=IFIELD+IZGCHSS
        IZGEVAP=IFIELD+IZGEVAP
        IZGTAUX=IFIELD+IZGTAUX
        IZGTAUY=IFIELD+IZGTAUY
        DO JV=1,NVCLIG
          IFIELD=IFIELD+1
          INDEX=IINDEX
          CALL FACILE(IREP,NULCO,CLVCG(JV)(1:4),1,
     &     CLVCG(JV)(5:),ZREAL,.FALSE.)
          DO JGL=IDEB2,IFIN
            DO JLON=1,NLOEN(JGL)
              ZFIELD(JLON,IFIELD,JGL) = ZREAL(INDEX+JLON)
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
          WRITE(NULOUT,'(2X,A,'' READ FROM ARPEGE FILE'',
     &     '' FIELD:'',I3)') CLVCG(JV),IFIELD
        ENDDO
      ELSE

!*       2.9 Reading surface temperature from climatology (2 months)

        IZCT1=IFIELD+IZCT1
        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,NULCL1,CLCST(1)(1:4),1,
     &   CLCST(1)(5:),ZREAL,.FALSE.)
        DO JGL=IDEB2,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL) = ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO
        WRITE(NULOUT,'(2X,A,'' READ FROM ARPEGE FILE'',
     &   '' FIELD:'',I3)') CLCST(1),IFIELD
        IZCT2=IZCT1+1
        IFIELD=IFIELD+1
        INDEX=IINDEX
        CALL FACILE(IREP,NULCL2,CLCST(1)(1:4),1,
     &   CLCST(1)(5:),ZREAL,.FALSE.)
        DO JGL=IDEB2,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,IFIELD,JGL) = ZREAL(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO
        WRITE(NULOUT,'(2X,A,'' READ FROM ARPEGE FILE'',
     &   '' FIELD:'',I3)') CLCST(1),IFIELD
        IF(L2PHYS) THEN
!  DUPLICATION OF CLIMATOLOGICAL SST ON VFSST
          DO JGL=IDEB2,IFIN
            DO JLON=1,NLOEN(JGL)
              ZFIELD(JLON,IZFSST,JGL)=(ZFIELD(JLON,IZCT1,JGL)+
     &         ZFIELD(JLON,IZCT2,JGL))/2.
            ENDDO
          ENDDO
        ENDIF
      ENDIF

!*    2.10 Field extension

!     Longitude extensions (Eulerian and Semi-Lagrangian) :
      DO JF=1,IFIELD
        DO JGL=IDEB2,IFIN
          ZFIELD(0,JF,JGL)=ZFIELD(NLOEN(JGL),JF,JGL)
          ZFIELD(NLOEN(JGL)+1,JF,JGL)=ZFIELD(1,JF,JGL)
          ZFIELD(NLOEN(JGL)+2,JF,JGL)=ZFIELD(2,JF,JGL)
        ENDDO
      ENDDO
!     Latitude extensions :
!     Eulerian case when LLPOLE=LRPOLE.AND.NDGSA.LT.0
!     average of "1" in "0"  and  average of "NDGL" in "NDGL+1"
      IF(IDEB2.EQ.1.AND.LLPOLE) THEN
        DO JF=1,IFIELD
          ZNP=0.0
          ZSP=0.0
          DO JLON=1,NLOEN(1)
            ZNP=ZNP+ZFIELD(JLON,JF,1)/NLOEN(1)
            ZSP=ZSP+ZFIELD(JLON,JF,NDGL)/NLOEN(1)
          ENDDO
          DO JLON=0,NLOEN(1)+2
            ZFIELD(JLON,JF,0)=ZNP
            ZFIELD(JLON,JF,NDGL+1)=ZSP
          ENDDO
        ENDDO
      ENDIF
!     Latitude extensions :
!     Additional case for Semi-Lagrangian when NDGSUR=2 (more if LCUD)
!     (See RMU array in  suleg.F  and   RATATH array in sugem1b.F)
!     If  LRPOLE : "0"  average  of "1"  ; "NDGL+1" average  of "NDGL"
!     If  LRPOLE : "-1" symetric of "1"  ; "NDGL+2" symetric of "NDGL"
!     If  .NOT.  : "0"  symetric of "1"  ; "NDGL+1" symetric of "NDGL"
!     If  .NOT.  : "-1" symetric of "2"  ; "NDGL+2" symetric of "NDGL-1"
      IF(NDGSAG.LE.0) THEN
        DO JF=1,IFIELD            ! THE LOOP OVER FIELD ***
          IF(LRPOLE) THEN           ! There are points at the poles
            ZNP=0.0 ; ZSP=0.0     
            DO JLON=1,NLOEN(1)            ! Compute average values
              ZNP=ZNP+ZFIELD(JLON,JF,1)/NLOEN(1)
              ZSP=ZSP+ZFIELD(JLON,JF,NDGL)/NLOEN(1)
            ENDDO
            DO JLON=0,NLOEN(1)+2          ! Set "0" and "NDGL+1"
              ZFIELD(JLON,JF,  0   )=ZNP
              ZFIELD(JLON,JF,NDGL+1)=ZSP
            ENDDO
            DO JGLSUR=2,NDGSUR            ! Loop over extra latitudes
              DO JLON=0,NLOEN(1-JGLSUR)+2   
                ZFIELD(JLON,JF,  1-JGLSUR )=ZFIELD(JLON,JF, JGLSUR-1 )
                ZFIELD(JLON,JF,NDGL+JGLSUR)=ZFIELD(JLON,JF,NDGL+2-
     &           JGLSUR)
              ENDDO
            ENDDO
          ELSE                      ! There are not points at the poles
            DO JGLSUR=1,NDGSUR            ! Loop over extra latitudes
              DO JLON=0,NLOEN(1-JGLSUR)+2   
                ZFIELD(JLON,JF,  1-JGLSUR )=ZFIELD(JLON,JF, JGLSUR )
                ZFIELD(JLON,JF,NDGL+JGLSUR)=ZFIELD(JLON,JF,NDGL+1-
     &           JGLSUR)
              ENDDO
            ENDDO
          ENDIF
        ENDDO                     ! END LOOP OVER FIELD ***
      ENDIF

!*
!     3. TIME INTERPOLATION.
!     ----------------------


      ZPOID1=REAL(IJT2-IJOUR)/REAL(IJT2-IJT1)
      ZPOID2=1.-ZPOID1
      ZPOIB1=REAL(IJB2-IJOUR)/REAL(IJB2-IJB1)
      ZPOIB2=1.-ZPOIB1

      DO JJPCT=NDGSA,NSLBR
!        THE NEXT BLOCK IS NOT INDENTED (LOOP 301)
        IF(NSLBCT(3,JJPCT).EQ.1) THEN

!*    3.1   Reads the buffers

          IPCT=JJPCT
          IGPTSK=1
          IGL1=NSLBCT(1,IPCT)
          IGL2=NSLBCT(2,IPCT)
          IF(LLPOLE) THEN
            IGLST=MAX(0,IGL1)
            IGLEN=MIN(NDGL+1,IGL2)
          ELSE
            IGLST=MAX(1,IGL1)
            IGLEN=MIN(NDGL,IGL2)
          ENDIF
          IST  = NCIST(IGLST)
          IEND = NCIEND(IGLEN)
          CALL SC2RDG(NPROMA,IPCT,NGP,NIOGPP,NDGSA,
     &     GPPBUF,NLENGPPB,NSTAGPPB(IPCT),1,LIOGPP,
     &     IST,IEND,NPCKFGP,NEXPBGP,ZGP)


!*    3.3   Fills the buffers with climatology :
!     Roughness length (*G)
!     Albedo
!     Emissivity
!     Orography st. dev. (*G)
!     Continentality (1 or 0)
!     Fraction of continent
!     Sea surface temperature (for mixed land/sea points)
!     Fraction of vegetation
!     Anisotropy of orography variance tensor
!     Main direction orography variance tensor
!     Dominant type of vegetation
!     Minimal stomatal resistance
!     Fraction of clay
!     Fraction of sand
!     Depth of soil column
!     Thermal roughness length (if any)
!     Aerosols (sea)
!     Aerosols (land)
!     Aerosols (urban)
!     Aerosols (desert)
!     Sea-ice fraction (only when coupling)
!     Sea-ice upward solar flux
!     Sea-ice upward I.R.  flux
!     Sea-ice sensible heat
!     Sea-ice evaporation
!     Sea-ice stress (U)
!     Sea-ice stress (V)

          LLSIFL=(NVCLIG.GE.7.AND.LMCC03)
          IROF=NSTABUF(IGLST)-1
          DO JGL =IGLST,IGLEN
            DO JLON=0,NLOEN(JGL)+2
              IROF=IROF+1
              ZGP(IROF,MVFZ0F   )=ZFIELD(JLON,IZFZ0F  ,JGL)
              ZGP(IROF,MVFALBF  )=ZFIELD(JLON,IZFALBF ,JGL)
              ZGP(IROF,MVFEMISF )=ZFIELD(JLON,IZFEMISF,JGL)
              ZGP(IROF,MVFGETRL )=ZFIELD(JLON,IZFGETRL,JGL)
              ZGP(IROF,MVFITM   )=ZFIELD(JLON,IZFITM  ,JGL)
              ZGP(IROF,MVFVEG   )=ZFIELD(JLON,IZFVEG  ,JGL)
              ZGP(IROF,MVFVRLAN )=ZFIELD(JLON,IZFVRLAN,JGL)
              ZGP(IROF,MVFVRLDI )=ZFIELD(JLON,IZFVRLDI,JGL)
              IF(LSNV)THEN
                ZGP(IROF,MVFZ0RLF  )=ZFIELD(JLON,IZFZ0RLF,JGL)
                ZGP(IROF,MVFALBSF  )=ZFIELD(JLON,IZFALBSF,JGL)
              ENDIF
              IF(L2PHYS)THEN
                ZGP(IROF,MVFCONT  )=ZFIELD(JLON,IZFCONT,JGL)
                ZGP(IROF,MVFSST   )=ZFIELD(JLON,IZFSST,JGL)
              ENDIF
              IF(LSOLV)THEN
                ZGP(IROF,MVVIVEG  )=NINT(ZFIELD(JLON,IZVIVEG ,JGL))*1.
                ZGP(IROF,MVVRSMIN )=ZFIELD(JLON,IZVRSMIN,JGL)
                ZGP(IROF,MVVARG   )=ZFIELD(JLON,IZVARG  ,JGL)
                ZGP(IROF,MVVSAB   )=ZFIELD(JLON,IZVSAB  ,JGL)
                ZGP(IROF,MVVD2    )=ZFIELD(JLON,IZVD2   ,JGL)
                IF(NVCLIV.GE.8)THEN
                  ZGP(IROF,MVVZ0H)=ZFIELD(JLON,IZVZ0H  ,JGL)
                ENDIF
              ENDIF
              IF(NVCLIA.GE.4)THEN
                ZGP(IROF,MVAESEA )=ZFIELD(JLON,IZAESEA ,JGL)
                ZGP(IROF,MVAELAN )=ZFIELD(JLON,IZAELAN ,JGL)
                ZGP(IROF,MVAEURB )=ZFIELD(JLON,IZAEURB ,JGL)
                ZGP(IROF,MVAEDES )=ZFIELD(JLON,IZAEDES ,JGL)
              ENDIF
              IF(LLSIFL)THEN
                ZGP(IROF,MVGICFR )=ZFIELD(JLON,IZGICFR ,JGL)
                ZGP(IROF,MVGSOUP )=ZFIELD(JLON,IZGSOUP ,JGL)
                ZGP(IROF,MVGIRUP )=ZFIELD(JLON,IZGIRUP ,JGL)
                ZGP(IROF,MVGCHSS )=ZFIELD(JLON,IZGCHSS ,JGL)
                ZGP(IROF,MVGEVAP )=ZFIELD(JLON,IZGEVAP ,JGL)
                ZGP(IROF,MVGTAUX )=ZFIELD(JLON,IZGTAUX ,JGL)
                ZGP(IROF,MVGTAUY )=ZFIELD(JLON,IZGTAUY ,JGL)
              ELSEIF(NVCLIG.GE.7)THEN
                ZGP(IROF,MVGICFR )=0.
                ZGP(IROF,MVGSOUP )=0.
                ZGP(IROF,MVGIRUP )=0.
                ZGP(IROF,MVGCHSS )=0.
                ZGP(IROF,MVGEVAP )=0.
                ZGP(IROF,MVGTAUX )=0.
                ZGP(IROF,MVGTAUY )=0.
              ENDIF
            ENDDO
          ENDDO

!*    3.4   Updates some fields :
!      Climatological deep soil temperature (land,sea,sea-ice)
!      Climatological deep soil reservoir (land,sea,sea-ice)
!      Leaf area index (land,sea,sea-ice)
!      Continentality (sea,sea-ice). The sea-ice is considered as land
!      Roughness length  (sea,sea-ice)
!      Albedo  (sea,sea-ice)
!      Emissivity  (sea,sea-ice)
!      Depth of soil column (sea,sea-ice)
!      Dominant type of vegetation (sea,sea-ice)
!      Surface temperature   (sea)
!      Deep soil temperature (sea)
!      Surface water reservoir (sea,sea-ice)
!      Deep soil water reservoir (sea,sea-ice)
!      Snow depth (sea)

          IROF=NSTABUF(IGLST)-1
          DO JGL =IGLST,IGLEN
            DO JLON=0,NLOEN(JGL)+2
              IROF=IROF+1
              IF(ZGP(IROF,MVFITM).EQ.1.)THEN
!      Land
                ZGP(IROF,MVPTPC)=ZFIELD(JLON,IZPTPC1,JGL)*ZPOID1
     &           +ZFIELD(JLON,IZPTPC2,JGL)*ZPOID2
                ZGP(IROF,MVPWPC)=(ZFIELD(JLON,IZPWPC1,JGL)*ZPOID1
     &           +ZFIELD(JLON,IZPWPC2,JGL)*ZPOID2)*WPMX
                IF (LSOLV) THEN
                  ZGP(IROF,MVVLAI)=ZFIELD(JLON,IZVLAI1,JGL)*ZPOID1
     &             +ZFIELD(JLON,IZVLAI2,JGL)*ZPOID2
                ENDIF
              ELSE
                IF(LMCC03)THEN
!      Sea or Sea Ice : coupled mode
                  IF(ZFIELD(JLON,IZOI,JGL).LT.0.5.OR.LLSIFL) THEN
!            Sea to Sea or Sea Ice to Sea or the fluxes are calculated
!                       only over Sea (leads)
                    ZGP(IROF,MVFITM)=0.
                    ZGP(IROF,MVFZ0F)=RZ0MER*RG
                    ZGP(IROF,MVFALBF)=ALBMER
                    ZGP(IROF,MVFEMISF)=EMMMER
                    ZGP(IROF,MTRENU0)=ZFIELD(JLON,IZOT,JGL)
                    DO JCSS=1,NCSS
                      ZGP(IROF,MTSLNU0-1+JCSS)=ZGP(IROF,MTRENU0)
                    ENDDO
                    ZGP(IROF,MWRENU0)=ZWXSUR
                    ZGP(IROF,MQLINU0-1+1)=ZWXMER
                    ZGP(IROF,MFSNNU0-1+1)=0.
                    ZGP(IROF,MVPTPC)=ZGP(IROF,MTRENU0)
                    ZGP(IROF,MVPWPC)=WPMX
                    IF (LSOLV) THEN
                      ZGP(IROF,MVVIVEG)=REAL(NTVMER)
                      ZGP(IROF,MVVD2)=RD2MER
                      ZGP(IROF,MVVLAI)=0.
                      IF(NVCLIV.GE.8)THEN
                        ZGP(IROF,MVVZ0H)=RZHMER*RG
                      ENDIF
                    ENDIF
                  ELSEIF(ZFIELD(JLON,IZOI,JGL).LT.1.5) THEN
!            Sea Ice to Sea Ice
                    ZGP(IROF,MVFITM)=1.
                    ZGP(IROF,MVFZ0F)=RZ0GLA*RG
                    ZGP(IROF,MVFALBF)=ALBGLA
                    ZGP(IROF,MVFEMISF)=EMMGLA
                    ZGP(IROF,MVPTPC)=TMERGL
                    ZGP(IROF,MVPWPC)=WPMX
                    IF (LSOLV) THEN
                      ZGP(IROF,MVVIVEG)=REAL(NTVGLA)+.1
                      ZGP(IROF,MVVD2)=RD2GLA
                      ZGP(IROF,MVVLAI)=0.
                      IF(NVCLIV.GE.8)THEN
                        ZGP(IROF,MVVZ0H)=RZHGLA*RG
                      ENDIF
                    ENDIF
                  ELSE
!            Sea to Sea Ice
                    ZGP(IROF,MVFITM)=1.
                    ZGP(IROF,MVFZ0F)=RZ0GLA*RG
                    ZGP(IROF,MVFALBF)=ALBGLA
                    ZGP(IROF,MVFEMISF)=EMMGLA
                    ZGP(IROF,MVPTPC)=TMERGL
                    ZGP(IROF,MVPWPC)=WPMX
                    IF (LSOLV) THEN
                      ZGP(IROF,MVVIVEG)=REAL(NTVGLA)+.1
                      ZGP(IROF,MVVD2)=RD2GLA
                      ZGP(IROF,MVVLAI)=0.
                      IF(NVCLIV.GE.8)THEN
                        ZGP(IROF,MVVZ0H)=RZHGLA*RG
                      ENDIF
                    ENDIF
                    ZGP(IROF,MTRENU0)=TMERGL
                    DO JCSS=1,NCSS
                      ZGP(IROF,MTSLNU0-1+JCSS)=TMERGL
                    ENDDO
                  ENDIF
                ELSE
!      Sea or Sea Ice : uncoupled mode
                  IF(ZFIELD(JLON,IZCT1,JGL).LE.TMERGL
     &             .AND.ZFIELD(JLON,IZCT2,JGL).LE.TMERGL) THEN
!      Sea Ice to Sea Ice
                    ZGP(IROF,MVFITM)=1.
                    ZGP(IROF,MVFZ0F)=RZ0GLA*RG
                    ZGP(IROF,MVFALBF)=ALBGLA
                    ZGP(IROF,MVFEMISF)=EMMGLA
                    ZGP(IROF,MWRENU0)=ZWXSUR
                    ZGP(IROF,MQLINU0-1+1)=ZWXGLA
                    ZGP(IROF,MVPTPC)=TMERGL
                    ZGP(IROF,MVPWPC)=WPMX
                    IF (NCSS.GE.3)THEN
                      ZGP(IROF,MTSLNU0-1+NCSS)=TMERGL
                    ENDIF
                    IF (LSOLV) THEN
                      ZGP(IROF,MVVIVEG)=REAL(NTVGLA)+.1
                      ZGP(IROF,MVVD2)=RD2GLA
                      ZGP(IROF,MVVLAI)=0.
                      IF(NVCLIV.GE.8)THEN
                        ZGP(IROF,MVVZ0H)=RZHGLA*RG
                      ENDIF
                    ENDIF
                  ENDIF
                  IF(ZFIELD(JLON,IZCT1,JGL).LE.TMERGL
     &             .AND.ZFIELD(JLON,IZCT2,JGL).GT.TMERGL) THEN
!      Sea Ice to Sea
                    IF(IJOUR.GT.15)THEN
!            Sea Ice
                      ZGP(IROF,MVFITM)=1.
                      ZGP(IROF,MVFZ0F)=RZ0GLA*RG
                      ZGP(IROF,MVFALBF)=ALBGLA
                      ZGP(IROF,MVFEMISF)=EMMGLA
                      ZGP(IROF,MWRENU0)=ZWXSUR
                      ZGP(IROF,MQLINU0-1+1)=ZWXGLA
                      ZGP(IROF,MVPTPC)=TMERGL
                      ZGP(IROF,MVPWPC)=WPMX
                      IF (LSOLV) THEN
                        ZGP(IROF,MVVIVEG)=REAL(NTVGLA)+.1
                        ZGP(IROF,MVVD2)=RD2GLA
                        ZGP(IROF,MVVLAI)=0.
                        IF(NVCLIV.GE.8)THEN
                          ZGP(IROF,MVVZ0H)=RZHGLA*RG
                        ENDIF
                      ENDIF
                    ELSE
!            Sea
                      ZGP(IROF,MVFITM)=0.
                      ZGP(IROF,MVFZ0F)=RZ0MER*RG
                      ZGP(IROF,MVFALBF)=ALBMER
                      ZGP(IROF,MVFEMISF)=EMMMER
                      ZGP(IROF,MTRENU0)=TMERGL*ZPOIB1
     &                 +ZFIELD(JLON,IZCT2,JGL)*ZPOIB2
                      DO JCSS=1,NCSS
                        ZGP(IROF,MTSLNU0-1+JCSS)=ZGP(IROF,MTRENU0)
                      ENDDO
                      ZGP(IROF,MWRENU0)=ZWXSUR
                      ZGP(IROF,MQLINU0-1+1)=ZWXMER
                      ZGP(IROF,MFSNNU0-1+1)=0.
                      ZGP(IROF,MVPTPC)=ZGP(IROF,MTRENU0)
                      ZGP(IROF,MVPWPC)=WPMX
                      IF (LSOLV) THEN
                        ZGP(IROF,MVVIVEG)=REAL(NTVMER)
                        ZGP(IROF,MVVD2)=RD2MER
                        ZGP(IROF,MVVLAI)=0.
                        IF(NVCLIV.GE.8)THEN
                          ZGP(IROF,MVVZ0H)=RZHMER*RG
                        ENDIF
                      ENDIF
                    ENDIF
                  ENDIF
                  IF(ZFIELD(JLON,IZCT1,JGL).GT.TMERGL
     &             .AND.ZFIELD(JLON,IZCT2,JGL).LE.TMERGL) THEN
!      Sea to Sea Ice
                    IF(IJOUR.GT.15)THEN
!            Sea
                      ZGP(IROF,MVFITM)=0.
                      ZGP(IROF,MVFZ0F)=RZ0MER*RG
                      ZGP(IROF,MVFALBF)=ALBMER
                      ZGP(IROF,MVFEMISF)=EMMMER
                      ZGP(IROF,MTRENU0)=ZFIELD(JLON,IZCT1,JGL)*ZPOIB1
     &                 +TMERGL*ZPOIB2
                      DO JCSS=1,NCSS
                        ZGP(IROF,MTSLNU0-1+JCSS)=ZGP(IROF,MTRENU0)
                      ENDDO
                      ZGP(IROF,MWRENU0)=ZWXSUR
                      ZGP(IROF,MQLINU0-1+1)=ZWXMER
                      ZGP(IROF,MFSNNU0-1+1)=0.
                      ZGP(IROF,MVPTPC)=ZGP(IROF,MTRENU0)
                      ZGP(IROF,MVPWPC)=WPMX
                      IF (LSOLV) THEN
                        ZGP(IROF,MVVIVEG)=REAL(NTVMER)
                        ZGP(IROF,MVVD2)=RD2MER
                        ZGP(IROF,MVVLAI)=0.
                        IF(NVCLIV.GE.8)THEN
                          ZGP(IROF,MVVZ0H)=RZHMER*RG
                        ENDIF
                      ENDIF
                    ELSE
!            Sea Ice
                      ZGP(IROF,MVFITM)=1.
                      ZGP(IROF,MVFZ0F)=RZ0GLA*RG
                      ZGP(IROF,MVFALBF)=ALBGLA
                      ZGP(IROF,MVFEMISF)=EMMGLA
                      ZGP(IROF,MWRENU0)=ZWXSUR
                      ZGP(IROF,MQLINU0-1+1)=ZWXGLA
                      ZGP(IROF,MVPTPC)=TMERGL
                      ZGP(IROF,MVPWPC)=WPMX
                      IF (NCSS.GE.3)THEN
                        ZGP(IROF,MTSLNU0-1+NCSS)=TMERGL
                      ENDIF
                      IF (LSOLV) THEN
                        ZGP(IROF,MVVIVEG)=REAL(NTVGLA)+.1
                        ZGP(IROF,MVVD2)=RD2GLA
                        ZGP(IROF,MVVLAI)=0.
                        IF(NVCLIV.GE.8)THEN
                          ZGP(IROF,MVVZ0H)=RZHGLA*RG
                        ENDIF
                      ENDIF
                    ENDIF
                  ENDIF
                  IF(ZFIELD(JLON,IZCT1,JGL).GT.TMERGL
     &             .AND.ZFIELD(JLON,IZCT2,JGL).GT.TMERGL) THEN
!     Sea to Sea
                    ZGP(IROF,MVFITM)=0.
                    ZGP(IROF,MVFZ0F)=RZ0MER*RG
                    ZGP(IROF,MVFALBF)=ALBMER
                    ZGP(IROF,MVFEMISF)=EMMMER
                    ZGP(IROF,MTRENU0)=ZFIELD(JLON,IZCT1,JGL)*ZPOID1
     &               +ZFIELD(JLON,IZCT2,JGL)*ZPOID2
                    DO JCSS=1,NCSS
                      ZGP(IROF,MTSLNU0-1+JCSS)=ZGP(IROF,MTRENU0)
                    ENDDO
                    ZGP(IROF,MWRENU0)=ZWXSUR
                    ZGP(IROF,MQLINU0-1+1)=ZWXMER
                    ZGP(IROF,MFSNNU0-1+1)=0.
                    ZGP(IROF,MVPTPC)=ZGP(IROF,MTRENU0)
                    ZGP(IROF,MVPWPC)=WPMX
                    IF (LSOLV) THEN
                      ZGP(IROF,MVVIVEG)=REAL(NTVMER)
                      ZGP(IROF,MVVD2)=RD2MER
                      ZGP(IROF,MVVLAI)=0.
                      IF(NVCLIV.GE.8)THEN
                        ZGP(IROF,MVVZ0H)=RZHMER*RG
                      ENDIF
                    ENDIF
                  ENDIF
                ENDIF
                IF(.NOT.LMCC02.AND.ZGP(IROF,MVFITM).EQ.1)THEN
!            Correction for sea-ice parameters when sea-ice
!            temperature and reservoirs are not modified by Arpege
!            but the atmosphere "sees" the ice below (LLSIFL=.F.)
                  ZGP(IROF,MVFITM)=0.
                  ZGP(IROF,MVFZ0F)=ZZ0BAN*RG
                  ZGP(IROF,MVFALBF)=ZALBAN
                  ZGP(IROF,MVFEMISF)=ZEMBAN
                  ZGP(IROF,MWRENU0)=ZWXSUR
                  ZGP(IROF,MQLINU0-1+1)=ZWXBAN
                  ZGP(IROF,MFSNNU0-1+1)=0.
                  ZGP(IROF,MVPTPC)=TMERGL
                  ZGP(IROF,MVPWPC)=WPMX
                  IF (LSOLV) THEN
                    ZGP(IROF,MVVIVEG)=REAL(NTVGLA)+.1
                    ZGP(IROF,MVVD2)=ZD2BAN
                    ZGP(IROF,MVVLAI)=0.
                    IF(NVCLIV.GE.8)THEN
                      ZGP(IROF,MVVZ0H)=ZZHBAN
                    ENDIF
                  ENDIF
                  IF(LMCC03)THEN
!               Coupled mode
                    ZGP(IROF,MTRENU0)=ZFIELD(JLON,IZOT,JGL)
                    ZGP(IROF,MVFALBF)=ZFIELD(JLON,IZOA,JGL)
                  ELSE
!               Uncoupled mode
                    ZGP(IROF,MTRENU0)=ZFIELD(JLON,IZCT1,JGL)*ZPOID1
     &               +ZFIELD(JLON,IZCT2,JGL)*ZPOID2
                  ENDIF
                  DO JCSS=1,NCSS
                    ZGP(IROF,MTSLNU0-1+JCSS)=ZGP(IROF,MTRENU0)
                  ENDDO
                ENDIF
              ENDIF
            ENDDO
          ENDDO

!*    3.5   Writes the buffers

          CALL SC2WRG(NPROMA,IPCT,NGP,NIOGPP,NDGSA,
     &     GPPBUF,NLENGPPB,NSTAGPPB(IPCT),1,LIOGPP,
     &     IST,IEND,NPCKFGP,NEXPBGP,ZGP)
        ENDIF
!        END OF UNINDENTED BLOCK (LOOP 301)
      ENDDO

!*    3.6   Subgrid surface temperature

      IF(LMCC03)THEN
        DO JS=1,NTSSG
          DO JJ=NDGSA,NDGEN
            DO JI=0,NLOEN(JJ)+2
              TSSGB(JI,JS,JJ)=ZFIELD(JI,IZOSSG+JS-1,JJ)
            ENDDO
          ENDDO
        ENDDO
      ELSE
        DO JS=1,NTSSG
          DO JJ=NDGSA,NDGEN
            DO JI=0,NLOEN(JJ)+2
              TSSGB(JI,JS,JJ)=ZFIELD(JI,IZCT1,JJ)
            ENDDO
          ENDDO
        ENDDO
      ENDIF

!*
!     4. FIELDS FOR OZONE PARAMETERIZATION (IF ANY).
!     ------------------------------------------------------------------


      IF(LOZONE)THEN
!        THE NEXT BLOCK IS NOT INDENTED (LOOP 401)
        DO JFLEV=1,NFLEV
          IFIELD=0
          DO JVCLIS=1,7
            WRITE(UNIT=CLSUO3,FMT='(''OZONE.A'',I1)')JVCLIS

!*    4.1  Reads monthly values

            INDEX=IINDEX
            IFIELD=IFIELD+1
            CALL FACILE(IREP,NULCL1,'S',JFLEV,CLSUO3,ZREAL,.FALSE.)
            DO JGL=IDEB2,IFIN
              DO JLON=1,NLOEN(JGL)
                ZFIELD(JLON,IFIELD,JGL) = ZREAL(INDEX+JLON)
              ENDDO
              INDEX=INDEX+NLOEN(JGL)
            ENDDO
            IFIELD=IFIELD+1
            INDEX=IINDEX
            CALL FACILE(IREP,NULCL2,'S',JFLEV,CLSUO3,ZREAL,.FALSE.)
            DO JGL=IDEB2,IFIN
              DO JLON=1,NLOEN(JGL)
                ZFIELD(JLON,IFIELD,JGL) = ZREAL(INDEX+JLON)
              ENDDO
              INDEX=INDEX+NLOEN(JGL)
            ENDDO
            IF(JVCLIS.EQ.NVCLIS.AND.JFLEV.EQ.NFLEV)THEN
              WRITE(NULOUT,'('' OZONE.A1 TO OZONE.A'',I1,'' LEVEL 1 
     &         TO '',I3,
     &         '' READ FROM ARPEGE FILE''/
     &         ''    FOR 2 CONSECUTIVE MONTHS'')') NVCLIS,NFLEV
            ENDIF
          ENDDO
          IF(NVCLIS.EQ.4)THEN
            DO JGL=IDEB2,IFIN
              DO JLON=1,NLOEN(JGL)
                ZFIELD(JLON,1,JGL)=ZFIELD(JLON,3,JGL)
     &           -ZFIELD(JLON,5,JGL)*ZFIELD(JLON,1,JGL)
     &           -ZFIELD(JLON,7,JGL)*ZFIELD(JLON,9,JGL)
     &           -ZFIELD(JLON,11,JGL)*ZFIELD(JLON,13,JGL)
                ZFIELD(JLON,3,JGL)=ZFIELD(JLON,5,JGL)
                ZFIELD(JLON,5,JGL)=ZFIELD(JLON,9,JGL)
                ZFIELD(JLON,7,JGL)=ZFIELD(JLON,13,JGL)
                ZFIELD(JLON,2,JGL)=ZFIELD(JLON,4,JGL)
     &           -ZFIELD(JLON,6,JGL)*ZFIELD(JLON,2,JGL)
     &           -ZFIELD(JLON,8,JGL)*ZFIELD(JLON,10,JGL)
     &           -ZFIELD(JLON,12,JGL)*ZFIELD(JLON,14,JGL)
                ZFIELD(JLON,4,JGL)=ZFIELD(JLON,6,JGL)
                ZFIELD(JLON,6,JGL)=ZFIELD(JLON,10,JGL)
                ZFIELD(JLON,8,JGL)=ZFIELD(JLON,14,JGL)
              ENDDO
            ENDDO
          ENDIF

!*    4.2 Field extension

!     Longitude extensions (Eulerian and Semi-Lagrangian) :
          DO JF=1,IFIELD
            DO JGL=IDEB2,IFIN
              ZFIELD(0,JF,JGL)=ZFIELD(NLOEN(JGL),JF,JGL)
              ZFIELD(NLOEN(JGL)+1,JF,JGL)=ZFIELD(1,JF,JGL)
              ZFIELD(NLOEN(JGL)+2,JF,JGL)=ZFIELD(2,JF,JGL)
            ENDDO
          ENDDO
!     Latitude extensions :
!     Eulerian case when LLPOLE=LRPOLE.AND.NDGSA.LT.0
!     average of "1" in "0"  and  average of "NDGL" in "NDGL+1"
          IF(IDEB2.EQ.1.AND.LLPOLE) THEN
            DO JF=1,IFIELD
              ZNP=0.0
              ZSP=0.0
              DO JLON=1,NLOEN(1)
                ZNP=ZNP+ZFIELD(JLON,JF,1)/NLOEN(1)
                ZSP=ZSP+ZFIELD(JLON,JF,NDGL)/NLOEN(1)
              ENDDO
              DO JLON=0,NLOEN(1)+2
                ZFIELD(JLON,JF,0)=ZNP
                ZFIELD(JLON,JF,NDGL+1)=ZSP
              ENDDO
            ENDDO
          ENDIF
!     Latitude extensions :
!     Additional case for Semi-Lagrangian when NDGSUR=2 (more if LCUD)
!     (See RMU array in  suleg.F  and   RATATH array in sugem1b.F)
!     If  LRPOLE : "0"  average  of "1"  ; "NDGL+1" average  of "NDGL"
!     If  LRPOLE : "-1" symetric of "1"  ; "NDGL+2" symetric of "NDGL"
!     If  .NOT.  : "0"  symetric of "1"  ; "NDGL+1" symetric of "NDGL"
!     If  .NOT.  : "-1" symetric of "2"  ; "NDGL+2" symetric of "NDGL-1"
          IF(NDGSAG.LE.0) THEN
            DO JF=1,IFIELD            ! THE LOOP OVER FIELD ***
              IF(LRPOLE) THEN           ! There are points at the poles
                ZNP=0.0 ; ZSP=0.0     
                DO JLON=1,NLOEN(1)            ! Compute average values
                  ZNP=ZNP+ZFIELD(JLON,JF,1)/NLOEN(1)
                  ZSP=ZSP+ZFIELD(JLON,JF,NDGL)/NLOEN(1)
                ENDDO
                DO JLON=0,NLOEN(1)+2          ! Set "0" and "NDGL+1"
                  ZFIELD(JLON,JF,  0   )=ZNP
                  ZFIELD(JLON,JF,NDGL+1)=ZSP
                ENDDO
                DO JGLSUR=2,NDGSUR            ! Loop over extra latitudes
                  DO JLON=0,NLOEN(1-JGLSUR)+2   
                    ZFIELD(JLON,JF,  1-JGLSUR )=ZFIELD(JLON,JF, JGLSUR-
     &               1 )
                    ZFIELD(JLON,JF,NDGL+JGLSUR)=ZFIELD(JLON,JF,NDGL+2-
     &               JGLSUR)
                  ENDDO
                ENDDO
              ELSE                      ! There are not points at the poles
                DO JGLSUR=1,NDGSUR            ! Loop over extra latitudes
                  DO JLON=0,NLOEN(1-JGLSUR)+2   
                    ZFIELD(JLON,JF,  1-JGLSUR )=ZFIELD(JLON,JF, JGLSUR )
                    ZFIELD(JLON,JF,NDGL+JGLSUR)=ZFIELD(JLON,JF,NDGL+1-
     &               JGLSUR)
                  ENDDO
                ENDDO
              ENDIF
            ENDDO                     ! END LOOP OVER FIELD ***
          ENDIF

!*    4.3 Fills the common

          DO JVCLIS=1,NVCLIS
            ICH=(JVCLIS-1)*NFLEV+JFLEV
            IF(NTOZ3D.EQ.1)THEN
!           FULL 3D COMMON
              DO JJ=NDGSA,NDGEN
                DO JI=0,NLOEN(JJ)+2
                  TOZ3DB(JI,ICH,JJ)=ZFIELD(JI,2*JVCLIS-1,JJ)*ZPOID1
     &             +ZFIELD(JI,2*JVCLIS,JJ)*ZPOID2
                ENDDO
              ENDDO
            ENDIF
            IF(NTOZ2D.EQ.1)THEN
!           LATITUDExLEVEL COMMON
              IF(NSTTYP.NE.1) THEN
                WRITE(NULOUT,FMT='('' OZONE INCONSISTENCY : NTOZ2D = '',
     &           I4
     &           ,'' NSTTYP = '',I4)')NTOZ2D,NSTTYP
                CALL ABOR1('UPDCLISM: ABOR1 CALLED')
              ENDIF
              DO JJ=NDGSA,NDGEN
                TOZ2D(ICH,JJ)=ZFIELD(1,2*JVCLIS-1,JJ)*ZPOID1
     &           +ZFIELD(1,2*JVCLIS,JJ)*ZPOID2
              ENDDO
            ENDIF
          ENDDO
        ENDDO
      ENDIF
!        END OF UNINDENTED BLOCK (LOOP 401)

!*
!     5. FILE CLOSING.
!     ----------------


      CALL FAIRME (IREG,NULCL1,CLSTTF)
      CALL FAIRME (IREG,NULCL2,CLSTTF)
      IF(LMCC03)THEN
        CALL FAIRME (IREG,NULCO,CLSTTF)
      ENDIF
      RETURN
      END SUBROUTINE UPDCLISM
