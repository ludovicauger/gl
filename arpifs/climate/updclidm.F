      SUBROUTINE UPDCLIDM(KGP)

!**** *UPDCLIDM*

!     PURPOSE.
!     --------

!     Updates the climatological data (Message passing version)

!**   INTERFACE.
!     ----------

!     CALL UPDCLIDM(KGP)

!     KGP - NUMBER OF CLIMATOLOGICAL FIELDS (VARSF+VCLIP+VCLIV+VCLIS
!                                                       +VCLIA+VCLIG)

!     METHOD.
!     -------

!     Reads the monthly values of SST , deep temperature and water content.
!     For a given day, the value is interpolated linearly between the 15th
!     of the nearest months. Month n (n=01 for January to 12 for December) is
!     read on unit Const.Clim.n . The land index, albedo, emissivity, and
!      roughness are modified when transition between sea and sea-ice occurs.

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
!        Modified 96-07-29 by JPh. Piedelievre (Message passing)
!        Modified 97-04-10 by M. Deque (sea-ice cleanings)            
!        Modified 97-05-10 by M. Deque (frozen FMR)            
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!         - removal of LRPOLE in YOMCT0 and 'CALL CHIEN'.
!         - removal of LLPOLE and code under LRPOLE, LLPOLE.
!         - check that ZREALG does not contain any polar value and that
!           non polar values are stored in elements 1 to NGPTOTG.


      USE YOMDIM   , ONLY : NDGL     ,NDGLG    ,NDGSA    ,NDGSAG   ,
     &            NDGSAL   ,NDGEN    ,NDGENG   ,NDGENL   ,NDLON    ,
     &            NFLEVG   ,NPROMA   ,NSMAX
      USE YOMLUN   , ONLY : NULOUT
      USE YOMGEM   , ONLY : NLOENG   ,NMENG    ,VALH     ,VBH      ,
     &            NSTTYP   ,NHTYP    ,NGPTOT   ,NGPTOTG  ,NBDYSZ   ,
     &            RMUCEN   ,RLOCEN   ,RSTRET   ,VP00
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
      USE YOMCT0   , ONLY : NQUAD    ,NPROC    ,LIOGPP
      USE YOMCT3   , ONLY : NSTEP
      USE YOMMCC   , ONLY : LMCC02   ,LMCC03
      USE YOMRIP   , ONLY : NINDAT   ,NSTADD
      USE YOMGPPB  , ONLY : NLENGPPB ,GPPBUF   ,NSTAGPPB
      USE YOMSC2   , ONLY : NSLBCT   ,NSLBR
      USE YOMIOS   , ONLY : NIOGPP   ,NBLIOGP  ,NIOBFGP  ,NPCKFGP  ,
     &            NEXPBGP
      USE YOMOZODM , ONLY : TOZ2DDM  ,TOZ3DBDM
      USE YOMSTA   , ONLY : RDTDZ1
      USE YOERAD   , ONLY : NAER
      USE YOMRAD15 , ONLY : NAER15
      USE YOMMP    , ONLY : MYPROC   ,MYSETA   ,MYSETB   ,NONL     ,
     &            NFRSTLAT ,NLSTLAT  ,NPTRFLOFF
      USE YOMOP    , ONLY : MAXFIELD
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
!     * Dimension of ZREALG is currently let to NDLON*(NDGLG+2) for consistency
!       with DISGRID_C, but the actually useful dimension is NGPTOTG.
      REAL ZREALG(NDLON*(NDGLG+2))
      REAL ZREAL(NGPTOT)
      REAL ZFIELD(NGPTOT,KGP)
      REAL ZFIELDBUF(NGPTOTG)
      REAL ZGP (NPROMA,NGP)
      INTEGER ILMOIS(12),IDATEF(11)
      CHARACTER CLNOMC*16, CLNOMM*16, CLNOMF*20, CLSTTO*7, CLSTTF*6
      CHARACTER CLNOMS*16, CLCH*16  , CLSUO3*20, CLSUFF*4
      CHARACTER CLVSF(JPCCL)*20,CLVCP(JPCCL)*20,CLVCV(JPCCL)*20
     &         ,CLVCA(JPCCL)*20,CLOST(JPCCL)*20,CLCST(JPCCL)*20
     &         ,CLVCG(JPCCL)*20
!  Local variables needed for coupling + include file for albedo
      CHARACTER*8 CLPIPE, CLFIELD
      REAL ZTEMP(NDLON*NDGL)
      
      INTEGER ILEV(MAXFIELD)
      CHARACTER*16 CLPARA(MAXFIELD)
      CHARACTER*8  CLTYP(MAXFIELD)
      CHARACTER*30 CLSPLT
      CHARACTER*4  CFLEV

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
      INULCL1=0
      INULCL2=0
      INULCL3=0
      IOPROC3=0
      LLOP=.FALSE.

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
      IF (NVSF.LT.8) THEN
        WRITE(NULOUT,'('' ERROR NVSF TOO SMALL'')')
        CALL ABOR1 ('UPDCLIDM: ABOR1 CALLED')
      ENDIF
      IF (NVSF.LT.10.AND.LSNV) THEN
        WRITE(NULOUT,'('' ERROR NVSF TOO SMALL FOR SNOW'')')
        CALL ABOR1 ('UPDCLIDM: ABOR1 CALLED')
      ENDIF
      IF (NVSF.LT.12.AND.L2PHYS) THEN
        WRITE(NULOUT,'('' ERROR NVSF TOO SMALL FOR 2 PHYS'')')
        CALL ABOR1 ('UPDCLIDM: ABOR1 CALLED')
      ENDIF
      IZPTPC1=1
      IZPWPC1=2
      IF (NVCLIP.LT.2) THEN
        WRITE(NULOUT,'('' ERROR NVCLIP TOO SMALL'')')
        CALL ABOR1 ('UPDCLIDM: ABOR1 CALLED')
      ENDIF
      IZVIVEG=1
      IZVRSMIN=2
      IZVARG=3
      IZVSAB=4
      IZVD2=5
      IZVLAI1=6
      IZVLAI2=7
      IZVZ0H=8
      IF (NVCLIV.LT.6.AND.LSOLV) THEN
        WRITE(NULOUT,'('' ERROR NVCLIV TOO SMALL'')')
        CALL ABOR1 ('UPDCLIDM: ABOR1 CALLED')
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
      CALL UPDCAL (IJ0,IM0,IA0,NSTADD,IJOUR,IMOIS,IAN,ILMOIS,NULOUT)
      IF (IJOUR.GT.15) THEN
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

      IF (LIOGPP) THEN
        IMAXRECS=NDGEN-NDGSA+1
        IREADS=0
        CALL MIOBUFR (NIOGPP,NIOBFGP,ZDUM,ZDUM,NBLIOGP)
        CALL MIOSREC (NIOGPP,IREADS,0,IMAXRECS,0,0)
      ENDIF

!*    2. READING MONTHLY VALUES.
!     --------------------------

      INUMLAT=NLSTLAT(MYSETA)-NFRSTLAT(MYSETA)+1

!*    2.1 Opening Arpege files : month 1/PROC 1

      IOPROC1=1
      IF (MYPROC.EQ.IOPROC1) THEN
        WRITE(UNIT=CLNOMF,FMT='(''Const.Clim.'',I2.2)') IMT1
        DO JNULCL=1,99
          INQUIRE(UNIT=JNULCL,OPENED=LLOP)
          IF (.NOT.LLOP) EXIT
        ENDDO
        INULCL1=JNULCL
        CALL FAITOU (IREP,INULCL1,LLNOMM,CLNOMF,CLSTTO,
     &   LLERFA,LLIMST,INIMES,INBARP,INBARI,CLNOMC)
        ZEPS=1.E-10
        IINF=0
        CALL CHIEN (CLNOMC,NSTTYP,RMUCEN,RLOCEN,RSTRET
     &   ,NSMAX,NDGLG,NDLON,NLOENG,NMENG,RMU,NHTYP,NFLEVG
     &   ,VP00,VALH,VBH,NQUAD,IINF,NDGSAG,NDGENG
     &   ,ZEPS,LLFICP,NULOUT)
        CALL FADIES (IREP,INULCL1,IDATEF)
        IF (IDATEF(2).NE.IMT1) THEN
          WRITE(NULOUT,'('' ERROR IDATEF '',11I6/'' IMT1 '',I4)')
     &     IDATEF,IMT1
          CALL ABOR1 ('UPDCLIDM: ABOR1 CALLED')
        ENDIF
      ENDIF

!*    2.2 Opening Arpege files : month 2/PROC 2

      IOPROC2=MIN(2,NPROC)
      IF (MYPROC.EQ.IOPROC2) THEN
        WRITE(UNIT=CLNOMF,FMT='(''Const.Clim.'',I2.2)') IMT2
        DO JNULCL=1,99
          INQUIRE(UNIT=JNULCL,OPENED=LLOP)
          IF (.NOT.LLOP) EXIT
        ENDDO
        INULCL2=JNULCL
        CALL FAITOU (IREP,INULCL2,LLNOMM,CLNOMF,CLSTTO,
     &   LLERFA,LLIMST,INIMES,INBARP,INBARI,CLNOMC)
        CALL FADIES (IREP,INULCL2,IDATEF)
        IF (IDATEF(2).NE.IMT2) THEN
          WRITE(NULOUT,'('' ERROR IDATEF '',11I6/'' IMT2 '',I4)')
     &     IDATEF,IMT2
          CALL ABOR1 ('UPDCLIDM: ABOR1 CALLED')
        ENDIF
        IF (LMCC03) THEN

!*    2.3 Opening Arpege files : coupler/PROC 3

          IOPROC3=MIN(3,NPROC)
          IF (MYPROC.EQ.IOPROC3) THEN
            ISTEP=MAX(0,NSTEP+1)
            WRITE(CLNOMS,'(''ICMSST+'',I4.4)')ISTEP
            DO JNULCL=1,99
              INQUIRE(UNIT=JNULCL,OPENED=LLOP)
              IF (.NOT.LLOP) EXIT
            ENDDO
            INULCL3=JNULCL
            CALL FAITOU (IREP,INULCL3,LLNOMM,CLNOMS,CLSTTO,LLERFA,
     &       LLIMST,INIMES,INBARP,INBARI,CLNOMM)
            CALL CHIEN  (CLNOMM,NSTTYP,RMUCEN,RLOCEN,RSTRET,
     &       NSMAX,NDGLG,NDLON,NLOENG,NMENG,RMU,NHTYP,
     &       NFLEVG,VP00,VALH,VBH,NQUAD,IINF,
     &       NDGSAG,NDGENG,ZEPS,LLFICQ,NULOUT)
            IF ((LLFICQ.AND..NOT.LLFICP).OR.
     &       (.NOT.LLFICQ.AND.LLFICP)) THEN
              WRITE(NULOUT,FMT='(A)')
     &         ' SST AND CLIM FILES HAVE NOT THE SAME FRAME '
              CALL ABOR1 ('UPDCLIDM: ABOR1 CALLED')
            ENDIF
          ENDIF
        ENDIF
      ENDIF

!*    2.4 Indices for horizontal loops

      IDEB2=1
      IFIN=NDGLG
      IF (LLFICP) THEN
        IINDEX=NLOENG(1)
      ELSE
        IINDEX=0
      ENDIF

      IFIELD=0
      INUM=0

!*    2.5 Reading VARSF

      INULCL=INULCL1
      IOPROC=IOPROC1
      DO JV=1,NVSF
        IFIELD=IFIELD+1
        INUM=INUM+1
        INDEX=IINDEX
        IF (CLVSF(JV).NE.'-RESERVED-') THEN 
          IF (MYPROC.EQ.IOPROC) THEN
            CALL FACILE (IREP,INULCL,CLVSF(JV)(1:4),1,
     &       CLVSF(JV)(5:),ZREALG,.FALSE.)
            IROF=1
            DO JGL=IDEB2,IFIN
              DO JLON=1,NLOENG(JGL)
                ZFIELDBUF(IROF)=ZREALG(INDEX+JLON)
                IROF=IROF+1
              ENDDO
              INDEX=INDEX+NLOENG(JGL)
            ENDDO
            WRITE(NULOUT,'(2X,A,'' READ FROM ARPEGE FILE'',
     &       '' FIELD:'',I3)') CLVSF(JV),IFIELD
            CALL DISGRID_C (IOPROC,INUM,0,NGPTOTG,ZFIELDBUF)
            DO JROF=1,NGPTOT
              ZFIELD(JROF,IFIELD)=ZFIELDBUF(JROF)
            ENDDO
          ELSE
            WRITE(NULOUT,'(2X,A,'' recv ... '',
     &       '' INTO VARSF '',I2.2,'' FIELD: '',I3.3)')
     &       CLVSF(JV),JV,IFIELD
            CALL DISGRID_C (IOPROC,INUM,1,NGPTOT,ZREAL)
            DO JROF=1,NGPTOT
              ZFIELD(JROF,IFIELD)=ZREAL(JROF)
            ENDDO
          ENDIF
        ENDIF
      ENDDO    

!*    2.6 Reading VCLIP 

      IZPTPC1=IFIELD+1+(IZPTPC1-1)*2
      IZPTPC2=IZPTPC1+1
      IZPWPC1=IFIELD+1+(IZPWPC1-1)*2
      IZPWPC2=IZPWPC1+1
      DO JV=1,2 !(NVCLIP=2)      
        DO JM=1,2 !(two months)
          INUM=INUM+1
          IFIELD=IFIELD+1
          IF (JM.EQ.1) THEN
            INULCL=INULCL1
            IOPROC=IOPROC1
          ELSE
            INULCL=INULCL2
            IOPROC=IOPROC2
          ENDIF
          INDEX=IINDEX
          IF (MYPROC.EQ.IOPROC) THEN
            CALL FACILE (IREP,INULCL,CLVCP(JV)(1:4),1,
     &                  CLVCP(JV)(5:),ZREALG,.FALSE.)
            IROF=1
            DO JGL=IDEB2,IFIN
              DO JLON=1,NLOENG(JGL)
                ZFIELDBUF(IROF)=ZREALG(INDEX+JLON)
                IROF=IROF+1
              ENDDO
              INDEX=INDEX+NLOENG(JGL)
            ENDDO
            WRITE(NULOUT,'(2X,A,'' READ FROM ARPEGE FILE'',
     &       '' FIELD:'',I3)') CLVCP(JV),IFIELD
            CALL DISGRID_C (IOPROC,INUM,0,NGPTOTG,ZFIELDBUF)
            DO JROF=1,NGPTOT
              ZFIELD(JROF,IFIELD)=ZFIELDBUF(JROF)
            ENDDO
          ELSE
            WRITE(NULOUT,'(2X,A,'' recv ... '',
     &       '' INTO VCLIP '',I2.2,'' FIELD: '',I3.3)')
     &       CLVCP(JV),JV,IFIELD
            CALL DISGRID_C (IOPROC,INUM,1,NGPTOT,ZREAL)
            DO JROF=1,NGPTOT
              ZFIELD(JROF,IFIELD)=ZREAL(JROF)
            ENDDO
          ENDIF
        ENDDO   ! JM=1,2
      ENDDO   ! JV=1,2

      IF (LSOLV) THEN

!*    2.7 Reading VCLIV
!*    In fact VCLIV(7) is not set up here (but in CPG)
!*            VCLIV(6) needs two monthly fields

        IZVIVEG=IFIELD+IZVIVEG
        IZVRSMIN=IFIELD+IZVRSMIN
        IZVARG=IFIELD+IZVARG
        IZVSAB=IFIELD+IZVSAB
        IZVD2=IFIELD+IZVD2
        IZVLAI1=IFIELD+IZVLAI1
        IZVLAI2=IFIELD+IZVLAI2
        IZVZ0H=IFIELD+IZVZ0H

        INULCL=INULCL1
        IOPROC=IOPROC1
        DO JV=1,6
          INUM=INUM+1
          IFIELD=IFIELD+1
          INDEX=IINDEX
          IF (MYPROC.EQ.IOPROC) THEN
            CALL FACILE (IREP,INULCL,CLVCV(JV)(1:4),1,
     &       CLVCV(JV)(5:),ZREALG,.FALSE.)
            IROF=1
            DO JGL=IDEB2,IFIN
              DO JLON=1,NLOENG(JGL)
                ZFIELDBUF(IROF)=ZREALG(INDEX+JLON)
                IROF=IROF+1
              ENDDO
              INDEX=INDEX+NLOENG(JGL)
            ENDDO
            WRITE(NULOUT,'(2X,'' READ FROM ARPEGE FILE '',A,
     &       '' INTO VCLIV '',I2.2,'' FIELD: '',I3.3)') 
     &       CLVCV(JV),JV,IFIELD
            CALL DISGRID_C (IOPROC,INUM,0,NGPTOTG,ZFIELDBUF)
            DO JROF=1,NGPTOT
              ZFIELD(JROF,IFIELD)=ZFIELDBUF(JROF)
            ENDDO
          ELSE
            WRITE(NULOUT,'(2X,A,'' recv ... '',
     &       '' INTO VCLIV '',I2.2,'' FIELD: '',I3.3)')
     &       CLVCV(JV),JV,IFIELD
            CALL DISGRID_C (IOPROC,INUM,1,NGPTOT,ZREAL)
            DO JROF=1,NGPTOT
              ZFIELD(JROF,IFIELD)=ZREAL(JROF)
            ENDDO
          ENDIF
        ENDDO   !JV=1,6

        INULCL=INULCL2
        IOPROC=IOPROC2
        IFIELD=IFIELD+1
        INUM=INUM+1
        INDEX=IINDEX
        IF (MYPROC.EQ.IOPROC) THEN
          CALL FACILE (IREP,INULCL,CLVCV(6)(1:4),1,
     &     CLVCV(6)(5:),ZREALG,.FALSE.)
          IROF=1
          DO  JGL=IDEB2,IFIN
            DO  JLON=1,NLOENG(JGL)
              ZFIELDBUF(IROF)=ZREALG(INDEX+JLON)
              IROF=IROF+1
            ENDDO
            INDEX=INDEX+NLOENG(JGL)
          ENDDO
          WRITE(NULOUT,'(2X,'' READ FROM ARPEGE FILE '',A,
     &     '' INTO VCLIV JV=7 , FIELD: '',I3.3)') 
     &     CLVCV(6),IFIELD
          CALL DISGRID_C (IOPROC,INUM,0,NGPTOTG,ZFIELDBUF)
          DO JROF=1,NGPTOT
            ZFIELD(JROF,IFIELD)=ZFIELDBUF(JROF)
          ENDDO
        ELSE
          WRITE(NULOUT,'(2X,A,'' recv ... '',
     &     '' INTO VCLIV JV=7 , FIELD: '',I3.3)') 
     &     CLVCV(6),IFIELD
          CALL DISGRID_C (IOPROC,INUM,1,NGPTOT,ZREAL)
          DO JROF=1,NGPTOT
            ZFIELD(JROF,IFIELD)=ZREAL(JROF)
          ENDDO
        ENDIF

        INULCL=INULCL1
        IOPROC=IOPROC1
        DO JV=8,NVCLIV
          IFIELD=IFIELD+1
          INUM=INUM+1
          INDEX=IINDEX
          IF (MYPROC.EQ.IOPROC) THEN
            WRITE(NULOUT,'('' CONTENU DU FICHIER ARPEGE '',A)') CLNOMF
            CALL FACILE (IREP,INULCL,CLVCV(7)(1:4),1,
     &       CLVCV(7)(5:),ZREALG,.FALSE.)
            IROF=1
            DO  JGL=IDEB2,IFIN
              DO  JLON=1,NLOENG(JGL)
                ZFIELDBUF(IROF)=ZREALG(INDEX+JLON)
                IROF=IROF+1
              ENDDO
              INDEX=INDEX+NLOENG(JGL)
            ENDDO
            WRITE(NULOUT,'(2X,'' READ FROM ARPEGE FILE '',A,
     &       '' INTO VCLIV '',I2.2,'' FIELD: '',I3.3)') 
     &       CLVCV(7),JV,IFIELD
            CALL DISGRID_C (IOPROC,INUM,0,NGPTOTG,ZFIELDBUF)
            DO JROF=1,NGPTOT
              ZFIELD(JROF,IFIELD)=ZFIELDBUF(JROF)
            ENDDO
          ELSE
            WRITE(NULOUT,'(2X,A,'' recv ... '',
     &       '' INTO VCLIV '',I2.2,'' FIELD: '',I3.3)') 
     &       CLVCV(7),JV,IFIELD
            CALL DISGRID_C (IOPROC,INUM,1,NGPTOT,ZREAL)
            DO JROF=1,NGPTOT
              ZFIELD(JROF,IFIELD)=ZREAL(JROF)
            ENDDO
          ENDIF
        ENDDO !JV=8,ETC...
      ENDIF    !IF (LSOLV)

!*    2.78 Reading VCLIA

      IZAESEA=IFIELD+IZAESEA
      IZAELAN=IFIELD+IZAELAN
      IZAEURB=IFIELD+IZAEURB
      IZAEDES=IFIELD+IZAEDES
      IF (LRAYFM.AND.NAER.NE.0.AND.NVCLIA.LT.4) THEN
        WRITE(NULOUT,'('' ERROR LRAYFM REQUIRES AEROSOLS '')')
        CALL ABOR1 ('UPDCLIDM: ABOR1 CALLED')
      ENDIF   
      IF(LRAYFM15.AND.NAER15.NE.0.AND.NVCLIA.LT.4)THEN
        WRITE(NULOUT,'('' ERROR WITH FMR15 & AEROSOLS '')')
        CALL ABOR1('UPDCLIDM: ABOR1 CALLED')
      ENDIF   
      INULCL=INULCL1
      IOPROC=IOPROC1
      DO JV=1,NVCLIA
        IFIELD=IFIELD+1
        INUM=INUM+1
        INDEX=IINDEX
        IF (MYPROC.EQ.IOPROC) THEN
          CALL FACILE(IREP,INULCL,CLVCA(JV)(1:4),1,
     &                CLVCA(JV)(5:),ZREALG,.FALSE.)
          IROF=1
          DO JGL=IDEB2,IFIN
            DO JLON=1,NLOENG(JGL)
              ZFIELDBUF(IROF)=ZREALG(INDEX+JLON)
              IROF=IROF+1
            ENDDO
            INDEX=INDEX+NLOENG(JGL)
          ENDDO
          WRITE(NULOUT,'(2X,A,'' READ FROM ARPEGE FILE'',
     &    '' FIELD:'',I3)') CLVCA(JV),IFIELD
          CALL DISGRID_C (IOPROC,INUM,0,NGPTOTG,ZFIELDBUF)
          DO JROF=1,NGPTOT
            ZFIELD(JROF,IFIELD)=ZFIELDBUF(JROF)
          ENDDO
        ELSE
          WRITE(NULOUT,'(2X,A,'' recv ... '',
     &   '' INTO VCLIA '',I2.2,'' FIELD: '',I3.3)')
     &    CLVCA(JV),JV,IFIELD
          CALL DISGRID_C (IOPROC,INUM,1,NGPTOT,ZREAL)
          DO JROF=1,NGPTOT
            ZFIELD(JROF,IFIELD)=ZREAL(JROF)
          ENDDO
        ENDIF
      ENDDO   !JV=1,NVCLIA

      IF (LMCC03) THEN

!*       2.8 Reading surface temperature and sea-ice mask from coupler

        ISTEP=MAX(0,NSTEP+1)
        IZOT=IFIELD+IZOT
        IZOI=IFIELD+IZOI
        IZOA=IFIELD+IZOA
        IZOSSG=IFIELD+IZOSSG

        INULCL=INULCL3
        IOPROC=IOPROC3
        DO JV=1,2
          IFIELD=IFIELD+1
          INUM=INUM+1
          INDEX=IINDEX
          IF (MYPROC.EQ.IOPROC) THEN
            CALL FACILE (IREP,INULCL,CLOST(JV)(1:4),1,
     &       CLOST(JV)(5:),ZREALG,.FALSE.)
            IROF=1
            DO JGL=IDEB2,IFIN
              DO JLON=1,NLOENG(JGL)
                ZFIELDBUF(IROF)=ZREALG(INDEX+JLON)
                IROF=IROF+1
              ENDDO
              INDEX=INDEX+NLOENG(JGL)
            ENDDO
            WRITE(NULOUT,'(2X,A,'' READ FROM ARPEGE FILE'',
     &       '' FIELD:'',I3)') CLOST(JV),IFIELD
            CALL DISGRID_C (IOPROC,INUM,0,NGPTOTG,ZFIELDBUF)
            DO JROF=1,NGPTOT
              ZFIELD(JROF,IFIELD)=ZFIELDBUF(JROF)
            ENDDO
          ELSE
            WRITE(NULOUT,'(2X,A,'' recv ... '',
     &       '' INTO OSST '',I2.2,'' FIELD: '',I3.3)') CLOST(JV),JV,
     &       IFIELD
            CALL DISGRID_C (IOPROC,INUM,1,NGPTOT,ZREAL)
            DO JROF=1,NGPTOT
              ZFIELD(JROF,IFIELD)=ZREAL(JROF)
            ENDDO
          ENDIF
        ENDDO   !JV=1,2
        DO JS=1,NTSSG
          WRITE(CLSUFF,'(''SU'',I2.2)')JS
          IFIELD=IFIELD+1
          INUM=INUM+1
          INDEX=IINDEX
          IF (MYPROC.EQ.IOPROC) THEN
            CALL FACILE (IREP,INULCL,CLSUFF(1:4),1,
     &       CLOST(1)(5:),ZREALG,.FALSE.)
            IROF=1
            DO JGL=IDEB2,IFIN
              DO JLON=1,NLOENG(JGL)
                ZFIELDBUF(IROF)=ZREALG(INDEX+JLON)
                IROF=IROF+1
              ENDDO
              INDEX=INDEX+NLOENG(JGL)
            ENDDO
            WRITE(NULOUT,'(2X,A4,A,'' READ FROM ARPEGE FILE'',
     &       '' FIELD:'',I3)') CLSUFF(1:4),CLOST(1)(5:),IFIELD
            CALL DISGRID_C (IOPROC,INUM,0,NGPTOTG,ZFIELDBUF)
            DO JROF=1,NGPTOT
              ZFIELD(JROF,IFIELD)=ZFIELDBUF(JROF)
            ENDDO
          ELSE
            WRITE(NULOUT,'(2X,A,'' recv ... '',
     &       '' INTO SUFF '','' FIELD: '',I3.3)') CLSUFF,IFIELD
            CALL DISGRID_C (IOPROC,INUM,1,NGPTOT,ZREAL)
            DO JROF=1,NGPTOT
              ZFIELD(JROF,IFIELD)=ZREAL(JROF)
            ENDDO
          ENDIF
        ENDDO !NTSSG

!*       CORRECTION OF SURFACE TEMPERATURE BY GIBBS OROGRAPHY

        INULCL=INULCL1
        IOPROC=IOPROC1
        INDEX=IINDEX
        INUM=INUM+1
        IF (MYPROC.EQ.IOPROC) THEN
          CALL FACILE (IREP,INULCL,'SURF',1,'GEOPOTENTIEL',
     &     ZREALG,.FALSE.)
          IROF=1
          DO JGL=IDEB2,IFIN
            DO JLON=1,NLOENG(JGL)
              ZFIELDBUF(IROF)=ZREALG(INDEX+JLON)
              IROF=IROF+1
            ENDDO
            INDEX=INDEX+NLOENG(JGL)
          ENDDO
          WRITE(NULOUT,'(2X,'' SURF GEOPOTENTIEL READ FROM '',
     &     ''ARPEGE FILE '')')
          CALL DISGRID_C (IOPROC,INUM,0,NGPTOTG,ZFIELDBUF)
          DO JROF=1,NGPTOT
            ZREAL(JROF)=ZFIELDBUF(JROF)
          ENDDO
        ELSE
          WRITE(NULOUT,'(2X,'' recv ... SURF GEOPOTENTIEL '')')
          CALL DISGRID_C (IOPROC,INUM,1,NGPTOT,ZREAL)
        ENDIF
        IFFF=IFIELD-NTSSG-1
        DO JROF=1,NGPTOT
          ZFIELD(JROF,IFFF)=ZFIELD(JROF,IFFF)+RDTDZ1/RG*ZREAL(JROF)
        ENDDO
        IF (L2PHYS) THEN

!*  DUPLICATION OF CORRECTED COUPLER SST ON VFSST

          DO JROF=1,NGPTOT
            ZFIELD(JROF,IZFSST)=ZFIELD(JROF,IZOT)
          ENDDO
        ENDIF

!*    2.81 Reading fluxes over sea-ice (VCLIG)

        IZGICFR=IFIELD+IZGICFR
        IZGSOUP=IFIELD+IZGSOUP
        IZGIRUP=IFIELD+IZGIRUP
        IZGCHSS=IFIELD+IZGCHSS
        IZGEVAP=IFIELD+IZGEVAP
        IZGTAUX=IFIELD+IZGTAUX
        IZGTAUY=IFIELD+IZGTAUY
        INULCL=INULCL3
        IOPROC=IOPROC3
        DO JV=1,NVCLIG
          IFIELD=IFIELD+1
          INUM=INUM+1
          INDEX=IINDEX
          IF (MYPROC.EQ.IOPROC) THEN
            CALL FACILE (IREP,INULCL,CLVCG(JV)(1:4),1,
     &       CLVCG(JV)(5:),ZREALG,.FALSE.)
            IROF=1
            DO JGL=IDEB2,IFIN
              DO JLON=1,NLOENG(JGL)
                ZFIELDBUF(IROF)=ZREALG(INDEX+JLON)
                IROF=IROF+1
              ENDDO
              INDEX=INDEX+NLOENG(JGL)
            ENDDO
            WRITE(NULOUT,'(2X,A,'' READ FROM ARPEGE FILE'',
     &       '' FIELD:'',I3)') CLVCG(JV),IFIELD
            CALL DISGRID_C (IOPROC,INUM,0,NGPTOTG,ZFIELDBUF)
            DO JROF=1,NGPTOT
              ZFIELD(JROF,IFIELD)=ZFIELDBUF(JROF)
            ENDDO
          ELSE
            WRITE(NULOUT,'(2X,A,'' recv ... '',
     &       '' INTO VCG '',I2.2,'' FIELD: '',I3.3)')
     &       CLVCG(JV),JV,IFIELD
            CALL DISGRID_C (IOPROC,INUM,1,NGPTOT,ZREAL)
            DO JROF=1,NGPTOT
              ZFIELD(JROF,IFIELD)=ZREAL(JROF)
            ENDDO
          ENDIF
        ENDDO

      ELSE   ! LMCC03

!*       2.9 Reading surface temperature from climatology (2 months)

        DO JV=1,1
          DO JM=1,2
            INUM=INUM+1
            IF (JM.EQ.1) THEN
              INULCL=INULCL1
              IOPROC=IOPROC1
              IZCT1=IFIELD+IZCT1
            ELSE
              INULCL=INULCL2
              IOPROC=IOPROC2
              IZCT2=IZCT1+1
            ENDIF
            IFIELD=IFIELD+1
            INDEX=IINDEX
            IF (MYPROC.EQ.IOPROC) THEN
              CALL FACILE (IREP,INULCL,CLCST(JV)(1:4),1,
     &                     CLCST(JV)(5:),ZREALG,.FALSE.)
              IROF=1
              DO JGL=IDEB2,IFIN
                DO JLON=1,NLOENG(JGL)
                  ZFIELDBUF(IROF)=ZREALG(INDEX+JLON)
                  IROF=IROF+1
                ENDDO
                INDEX=INDEX+NLOENG(JGL)
              ENDDO
              WRITE(NULOUT,'(2X,A,'' READ FROM ARPEGE FILE'',
     &        '' FIELD:'',I3)') CLCST(JV),IFIELD
              CALL DISGRID_C (IOPROC,INUM,0,NGPTOTG,ZFIELDBUF)
              DO JROF=1,NGPTOT
                ZFIELD(JROF,IFIELD)=ZFIELDBUF(JROF)
              ENDDO
            ELSE
              WRITE(NULOUT,'(2X,A,'' recv ... '',
     &        '' INTO SST '',I2.2,'' FIELD: '',I3.3)')
     &        CLCST(JV),JV,IFIELD
              CALL DISGRID_C (IOPROC,INUM,1,NGPTOT,ZREAL)
              DO JROF=1,NGPTOT
                ZFIELD(JROF,IFIELD)=ZREAL(JROF)
              ENDDO
            ENDIF
          ENDDO   ! JM=1,2

          IF (L2PHYS) THEN

!*  DUPLICATION OF CLIMATOLOGICAL SST ON VFSST

            DO JROF=1,NGPTOT
              ZFIELD(JROF,IZFSST)=.5*(ZFIELD(JROF,IZCT1)+
     &                                ZFIELD(JROF,IZCT2))
            ENDDO
          ENDIF
        ENDDO   ! JV=1,1

      ENDIF   ! LMCC03

!*    3. TIME INTERPOLATION.

      ZPOID1=REAL(IJT2-IJOUR)/REAL(IJT2-IJT1)
      ZPOID2=1.-ZPOID1
      ZPOIB1=REAL(IJB2-IJOUR)/REAL(IJB2-IJB1)
      ZPOIB2=1.-ZPOIB1

      DO JJPCT=NDGSAL,NSLBR

        IF (NSLBCT(3,JJPCT).EQ.1) THEN

!*    3.1   Reads the buffers

          IPCT=JJPCT

          DO JKGLO=1,NGPTOT,NPROMA
            IST=1
            IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
            CALL SC2RDG(NPROMA,IPCT,NGP,NIOGPP,NDGSAL
     &       ,GPPBUF,NLENGPPB,NSTAGPPB(IPCT),JKGLO,LIOGPP
     &       ,IST,IEND,NPCKFGP,NEXPBGP,ZGP)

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
            DO JROF=IST,IEND
              IROF=JROF+JKGLO-1
              ZGP(JROF,MVFZ0F   )=ZFIELD(IROF,IZFZ0F  )
              ZGP(JROF,MVFALBF  )=ZFIELD(IROF,IZFALBF )
              ZGP(JROF,MVFEMISF )=ZFIELD(IROF,IZFEMISF)
              ZGP(JROF,MVFGETRL )=ZFIELD(IROF,IZFGETRL)
              ZGP(JROF,MVFITM   )=ZFIELD(IROF,IZFITM  )
              ZGP(JROF,MVFVEG   )=ZFIELD(IROF,IZFVEG  )
              ZGP(JROF,MVFVRLAN )=ZFIELD(IROF,IZFVRLAN)
              ZGP(JROF,MVFVRLDI )=ZFIELD(IROF,IZFVRLDI)
              IF (LSNV) THEN
                ZGP(JROF,MVFZ0RLF  )=ZFIELD(IROF,IZFZ0RLF)
                ZGP(JROF,MVFALBSF  )=ZFIELD(IROF,IZFALBSF)
              ENDIF
              IF (L2PHYS) THEN
                ZGP(JROF,MVFCONT  )=ZFIELD(IROF,IZFCONT)
                ZGP(JROF,MVFSST   )=ZFIELD(IROF,IZFSST)
              ENDIF
              IF (LSOLV) THEN
                ZGP(JROF,MVVIVEG  )=NINT(ZFIELD(IROF,IZVIVEG ))
                ZGP(JROF,MVVRSMIN )=ZFIELD(IROF,IZVRSMIN)
                ZGP(JROF,MVVARG   )=ZFIELD(IROF,IZVARG  )
                ZGP(JROF,MVVSAB   )=ZFIELD(IROF,IZVSAB  )
                ZGP(JROF,MVVD2    )=ZFIELD(IROF,IZVD2   )
                IF (NVCLIV.GE.8) THEN
                  ZGP(JROF,MVVZ0H)=ZFIELD(IROF,IZVZ0H  )
                ENDIF
              ENDIF
              IF (NVCLIA.GE.4) THEN
                ZGP(JROF,MVAESEA )=ZFIELD(IROF,IZAESEA )
                ZGP(JROF,MVAELAN )=ZFIELD(IROF,IZAELAN )
                ZGP(JROF,MVAEURB )=ZFIELD(IROF,IZAEURB )
                ZGP(JROF,MVAEDES )=ZFIELD(IROF,IZAEDES )
              ENDIF
              IF (LLSIFL) THEN
                ZGP(JROF,MVGICFR )=ZFIELD(IROF,IZGICFR )
                ZGP(JROF,MVGSOUP )=ZFIELD(IROF,IZGSOUP )
                ZGP(JROF,MVGIRUP )=ZFIELD(IROF,IZGIRUP )
                ZGP(JROF,MVGCHSS )=ZFIELD(IROF,IZGCHSS )
                ZGP(JROF,MVGEVAP )=ZFIELD(IROF,IZGEVAP )
                ZGP(JROF,MVGTAUX )=ZFIELD(IROF,IZGTAUX )
                ZGP(JROF,MVGTAUY )=ZFIELD(IROF,IZGTAUY )
              ELSEIF (NVCLIG.GE.7) THEN
                ZGP(JROF,MVGICFR )=0.
                ZGP(JROF,MVGSOUP )=0.
                ZGP(JROF,MVGIRUP )=0.
                ZGP(JROF,MVGCHSS )=0.
                ZGP(JROF,MVGEVAP )=0.
                ZGP(JROF,MVGTAUX )=0.
                ZGP(JROF,MVGTAUY )=0.
              ENDIF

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

              IF (ZGP(JROF,MVFITM).EQ.1.) THEN

!      Land

                ZGP(JROF,MVPTPC)=ZFIELD(IROF,IZPTPC1)*ZPOID1
     &           +ZFIELD(IROF,IZPTPC2)*ZPOID2
                ZGP(JROF,MVPWPC)=(ZFIELD(IROF,IZPWPC1)*ZPOID1
     &           +ZFIELD(IROF,IZPWPC2)*ZPOID2)*WPMX
                IF (LSOLV) THEN
                  ZGP(JROF,MVVLAI)=ZFIELD(IROF,IZVLAI1)*ZPOID1
     &             +ZFIELD(IROF,IZVLAI2)*ZPOID2
                ENDIF
              ELSE
                IF (LMCC03) THEN

!      Sea or Sea Ice : coupled mode

                  IF (ZFIELD(IROF,IZOI).LT.0.5.OR.LLSIFL) THEN

!            Sea to Sea or Sea Ice to Sea or the fluxes are calculated
!            only over Sea (leads)

                    ZGP(JROF,MVFITM)=0.
                    ZGP(JROF,MVFZ0F)=RZ0MER*RG
                    ZGP(JROF,MVFALBF)=ALBMER
                    ZGP(JROF,MVFEMISF)=EMMMER
                    ZGP(JROF,MTRENU0)=ZFIELD(IROF,IZOT)
                    DO JCSS=1,NCSS
                      ZGP(JROF,MTSLNU0-1+JCSS)=ZGP(JROF,MTRENU0)
                    ENDDO
                    ZGP(JROF,MWRENU0)=ZWXSUR
                    ZGP(JROF,MQLINU0-1+1)=ZWXMER
                    ZGP(JROF,MFSNNU0-1+1)=0.
                    ZGP(JROF,MVPTPC)=ZGP(JROF,MTRENU0)
                    ZGP(JROF,MVPWPC)=WPMX
                    IF (LSOLV) THEN
                      ZGP(JROF,MVVIVEG)=REAL(NTVMER)
                      ZGP(JROF,MVVD2)=RD2MER
                      ZGP(JROF,MVVLAI)=0.
                      IF (NVCLIV.GE.8) THEN
                        ZGP(JROF,MVVZ0H)=RZHMER*RG
                      ENDIF
                    ENDIF
                  ELSEIF (ZFIELD(IROF,IZOI).LT.1.5) THEN
!            Sea Ice to Sea Ice
                    ZGP(JROF,MVFITM)=1.
                    ZGP(JROF,MVFZ0F)=RZ0GLA*RG
                    ZGP(JROF,MVFALBF)=ALBGLA
                    ZGP(JROF,MVFEMISF)=EMMGLA
                    ZGP(JROF,MVPTPC)=TMERGL
                    ZGP(JROF,MVPWPC)=WPMX
                    IF (LSOLV) THEN
                      ZGP(JROF,MVVIVEG)=REAL(NTVGLA)+.1
                      ZGP(JROF,MVVD2)=RD2GLA
                      ZGP(JROF,MVVLAI)=0.
                      IF (NVCLIV.GE.8) THEN
                        ZGP(JROF,MVVZ0H)=RZHGLA*RG
                      ENDIF
                    ENDIF
                  ELSE
!            Sea to Sea Ice
                    ZGP(JROF,MVFITM)=1.
                    ZGP(JROF,MVFZ0F)=RZ0GLA*RG
                    ZGP(JROF,MVFALBF)=ALBGLA
                    ZGP(JROF,MVFEMISF)=EMMGLA
                    ZGP(JROF,MVPTPC)=TMERGL
                    ZGP(JROF,MVPWPC)=WPMX
                    IF (LSOLV) THEN
                      ZGP(JROF,MVVIVEG)=REAL(NTVGLA)+.1
                      ZGP(JROF,MVVD2)=RD2GLA
                      ZGP(JROF,MVVLAI)=0.
                      IF (NVCLIV.GE.8) THEN
                        ZGP(JROF,MVVZ0H)=RZHGLA*RG
                      ENDIF
                    ENDIF
                    ZGP(JROF,MTRENU0)=TMERGL
                    DO JCSS=1,NCSS
                      ZGP(JROF,MTSLNU0-1+JCSS)=TMERGL
                    ENDDO
                  ENDIF
                ELSE   ! .NOT.LMCC03
!      Sea or Sea Ice : uncoupled mode
                  IF (ZFIELD(IROF,IZCT1).LE.TMERGL
     &             .AND.ZFIELD(IROF,IZCT2).LE.TMERGL) THEN
!      Sea Ice to Sea Ice
                    ZGP(JROF,MVFITM)=1.
                    ZGP(JROF,MVFZ0F)=RZ0GLA*RG
                    ZGP(JROF,MVFALBF)=ALBGLA
                    ZGP(JROF,MVFEMISF)=EMMGLA
                    ZGP(JROF,MWRENU0)=ZWXSUR
                    ZGP(JROF,MQLINU0-1+1)=ZWXGLA
                    ZGP(JROF,MVPTPC)=TMERGL
                    ZGP(JROF,MVPWPC)=WPMX
                    IF (NCSS.GE.3) THEN
                      ZGP(JROF,MTSLNU0-1+NCSS)=TMERGL
                    ENDIF
                    IF (LSOLV) THEN
                      ZGP(JROF,MVVIVEG)=REAL(NTVGLA)+.1
                      ZGP(JROF,MVVD2)=RD2GLA
                      ZGP(JROF,MVVLAI)=0.
                      IF (NVCLIV.GE.8) THEN
                        ZGP(JROF,MVVZ0H)=RZHGLA*RG
                      ENDIF
                    ENDIF
                  ENDIF
                  IF (ZFIELD(IROF,IZCT1).LE.TMERGL
     &             .AND.ZFIELD(IROF,IZCT2).GT.TMERGL) THEN
!            Sea Ice to Sea
                    IF (IJOUR.GT.15) THEN
!            Sea Ice
                      ZGP(JROF,MVFITM)=1.
                      ZGP(JROF,MVFZ0F)=RZ0GLA*RG
                      ZGP(JROF,MVFALBF)=ALBGLA
                      ZGP(JROF,MVFEMISF)=EMMGLA
                      ZGP(JROF,MWRENU0)=ZWXSUR
                      ZGP(JROF,MQLINU0-1+1)=ZWXGLA
                      ZGP(JROF,MVPTPC)=TMERGL
                      ZGP(JROF,MVPWPC)=WPMX
                      IF (LSOLV) THEN
                        ZGP(JROF,MVVIVEG)=REAL(NTVGLA)+.1
                        ZGP(JROF,MVVD2)=RD2GLA
                        ZGP(JROF,MVVLAI)=0.
                        IF (NVCLIV.GE.8) THEN
                          ZGP(JROF,MVVZ0H)=RZHGLA*RG
                        ENDIF
                      ENDIF
                    ELSE
!            Sea
                      ZGP(JROF,MVFITM)=0.
                      ZGP(JROF,MVFZ0F)=RZ0MER*RG
                      ZGP(JROF,MVFALBF)=ALBMER
                      ZGP(JROF,MVFEMISF)=EMMMER
                      ZGP(JROF,MTRENU0)=TMERGL*ZPOIB1
     &                 +ZFIELD(IROF,IZCT2)*ZPOIB2
                      DO JCSS=1,NCSS
                        ZGP(JROF,MTSLNU0-1+JCSS)=ZGP(JROF,MTRENU0)
                      ENDDO
                      ZGP(JROF,MWRENU0)=ZWXSUR
                      ZGP(JROF,MQLINU0-1+1)=ZWXMER
                      ZGP(JROF,MFSNNU0-1+1)=0.
                      ZGP(JROF,MVPTPC)=ZGP(JROF,MTRENU0)
                      ZGP(JROF,MVPWPC)=WPMX
                      IF (LSOLV) THEN
                        ZGP(JROF,MVVIVEG)=REAL(NTVMER)
                        ZGP(JROF,MVVD2)=RD2MER
                        ZGP(JROF,MVVLAI)=0.
                        IF (NVCLIV.GE.8) THEN
                          ZGP(JROF,MVVZ0H)=RZHMER*RG
                        ENDIF
                      ENDIF
                    ENDIF
                  ENDIF
                  IF (ZFIELD(IROF,IZCT1).GT.TMERGL
     &             .AND.ZFIELD(IROF,IZCT2).LE.TMERGL) THEN
!      Sea to Sea Ice
                    IF (IJOUR.GT.15) THEN
!            Sea
                      ZGP(JROF,MVFITM)=0.
                      ZGP(JROF,MVFZ0F)=RZ0MER*RG
                      ZGP(JROF,MVFALBF)=ALBMER
                      ZGP(JROF,MVFEMISF)=EMMMER
                      ZGP(JROF,MTRENU0)=ZFIELD(IROF,IZCT1)*ZPOIB1
     &                 +TMERGL*ZPOIB2
                      DO JCSS=1,NCSS
                        ZGP(JROF,MTSLNU0-1+JCSS)=ZGP(JROF,MTRENU0)
                      ENDDO
                      ZGP(JROF,MWRENU0)=ZWXSUR
                      ZGP(JROF,MQLINU0-1+1)=ZWXMER
                      ZGP(JROF,MFSNNU0-1+1)=0.
                      ZGP(JROF,MVPTPC)=ZGP(JROF,MTRENU0)
                      ZGP(JROF,MVPWPC)=WPMX
                      IF (LSOLV) THEN
                        ZGP(JROF,MVVIVEG)=REAL(NTVMER)
                        ZGP(JROF,MVVD2)=RD2MER
                        ZGP(JROF,MVVLAI)=0.
                        IF (NVCLIV.GE.8) THEN
                          ZGP(JROF,MVVZ0H)=RZHMER*RG
                        ENDIF
                      ENDIF
                    ELSE
!            Sea Ice
                      ZGP(JROF,MVFITM)=1.
                      ZGP(JROF,MVFZ0F)=RZ0GLA*RG
                      ZGP(JROF,MVFALBF)=ALBGLA
                      ZGP(JROF,MVFEMISF)=EMMGLA
                      ZGP(JROF,MWRENU0)=ZWXSUR
                      ZGP(JROF,MQLINU0-1+1)=ZWXGLA
                      ZGP(JROF,MVPTPC)=TMERGL
                      ZGP(JROF,MVPWPC)=WPMX
                      IF (NCSS.GE.3) THEN
                        ZGP(JROF,MTSLNU0-1+NCSS)=TMERGL
                      ENDIF
                      IF (LSOLV) THEN
                        ZGP(JROF,MVVIVEG)=REAL(NTVGLA)+.1
                        ZGP(JROF,MVVD2)=RD2GLA
                        ZGP(JROF,MVVLAI)=0.
                        IF (NVCLIV.GE.8) THEN
                          ZGP(JROF,MVVZ0H)=RZHGLA*RG
                        ENDIF
                      ENDIF
                    ENDIF
                  ENDIF
                  IF (ZFIELD(IROF,IZCT1).GT.TMERGL
     &             .AND.ZFIELD(IROF,IZCT2).GT.TMERGL) THEN
!     Sea to Sea
                    ZGP(JROF,MVFITM)=0.
                    ZGP(JROF,MVFZ0F)=RZ0MER*RG
                    ZGP(JROF,MVFALBF)=ALBMER
                    ZGP(JROF,MVFEMISF)=EMMMER
                    ZGP(JROF,MTRENU0)=ZFIELD(IROF,IZCT1)*ZPOID1
     &               +ZFIELD(IROF,IZCT2)*ZPOID2
                    DO JCSS=1,NCSS
                      ZGP(JROF,MTSLNU0-1+JCSS)=ZGP(JROF,MTRENU0)
                    ENDDO
                    ZGP(JROF,MWRENU0)=ZWXSUR
                    ZGP(JROF,MQLINU0-1+1)=ZWXMER
                    ZGP(JROF,MFSNNU0-1+1)=0.
                    ZGP(JROF,MVPTPC)=ZGP(JROF,MTRENU0)
                    ZGP(JROF,MVPWPC)=WPMX
                    IF (LSOLV) THEN
                      ZGP(JROF,MVVIVEG)=REAL(NTVMER)
                      ZGP(JROF,MVVD2)=RD2MER
                      ZGP(JROF,MVVLAI)=0.
                      IF (NVCLIV.GE.8) THEN
                        ZGP(JROF,MVVZ0H)=RZHMER*RG
                      ENDIF
                    ENDIF
                  ENDIF
                ENDIF
                IF (.NOT.LMCC02.AND.ZGP(JROF,MVFITM).EQ.1) THEN
!            Correction for sea-ice parameters when sea-ice
!            temperature and reservoirs are not modified by Arpege
!            but the atmosphere "sees" the ice below (LLSIFL=.F.)
                  ZGP(JROF,MVFITM)=0.
                  ZGP(JROF,MVFZ0F)=ZZ0BAN*RG
                  ZGP(JROF,MVFALBF)=ZALBAN
                  ZGP(JROF,MVFEMISF)=ZEMBAN
                  ZGP(JROF,MWRENU0)=ZWXSUR
                  ZGP(JROF,MQLINU0-1+1)=ZWXBAN
                  ZGP(JROF,MFSNNU0-1+1)=0.
                  ZGP(JROF,MVPTPC)=TMERGL
                  ZGP(JROF,MVPWPC)=WPMX
                  IF (LSOLV) THEN
                    ZGP(JROF,MVVIVEG)=REAL(NTVGLA)+.1
                    ZGP(JROF,MVVD2)=ZD2BAN
                    ZGP(JROF,MVVLAI)=0.
                    IF (NVCLIV.GE.8) THEN
                      ZGP(JROF,MVVZ0H)=ZZHBAN
                    ENDIF
                  ENDIF
                  IF (LMCC03) THEN
!               Coupled mode
                    ZGP(JROF,MTRENU0)=ZFIELD(IROF,IZOT)
                  ELSE
!               Uncoupled mode
                    ZGP(JROF,MTRENU0)=ZFIELD(IROF,IZCT1)*ZPOID1
     &               +ZFIELD(IROF,IZCT2)*ZPOID2
                  ENDIF
                  DO JCSS=1,NCSS
                    ZGP(JROF,MTSLNU0-1+JCSS)=ZGP(JROF,MTRENU0)
                  ENDDO
                ENDIF
              ENDIF       ! ZGP(JROF,MVFITM).EQ.1.
            ENDDO       ! END OF JROF=IST,IEND


!*    3.5   Writes the buffers

            CALL SC2WRG(NPROMA,IPCT,NGP,NIOGPP,NDGSAL
     &       ,GPPBUF,NLENGPPB,NSTAGPPB(IPCT),JKGLO,LIOGPP
     &       ,IST,IEND,NPCKFGP,NEXPBGP,ZGP)

          ENDDO  ! END OF JKGLO=1,NGPTOT,NPROMA

        ENDIF

      ENDDO

      IF (LOZONE) THEN

!*    4. FIELDS FOR OZONE PARAMETERIZATION (IF ANY).

        IF (NVCLIS*NTOZ3D.GT.0) THEN
          IF (.NOT.ALLOCATED(TOZ3DBDM)) THEN
            ALLOCATE(TOZ3DBDM(0:NBDYSZ,NFLEVG*NVCLIS*NTOZ3D))
            WRITE(NULOUT,9990) 'TOZ3DBDM ',
     &       SIZE(TOZ3DBDM),SHAPE(TOZ3DBDM)
          ENDIF
        ENDIF
        IF (NVCLIS*NTOZ2D.GT.0) THEN
          IF (.NOT.ALLOCATED(TOZ2DDM)) THEN
            ALLOCATE(TOZ2DDM(NDGSAL:NDGENL,NFLEVG*NVCLIS*NTOZ2D))
            WRITE(NULOUT,9990) 'TOZ2DDM  ',
     &       SIZE(TOZ2DDM),SHAPE(TOZ2DDM)
          ENDIF
        ENDIF
        DO JFLEV=1,NFLEVG
          IFIELD=0
          DO JV=1,7
            WRITE(UNIT=CLSUO3,FMT='(''OZONE.A'',I1)')JV
            DO JM=1,2
              INUM=INUM+1
              INDEX=IINDEX
              IFIELD=IFIELD+1
              IF (JM.EQ.1)  THEN

!*         2.1 Opening Arpege files : month 1

                INULCL=INULCL1
                IOPROC=IOPROC1
                IMT=IMT1
              ELSE

!*         2.2 Opening Arpege files : month 2

                INULCL=INULCL2
                IOPROC=IOPROC2
                IMT=IMT2
              ENDIF
              IF (MYPROC.EQ.IOPROC) THEN
                CALL FACILE(IREP,INULCL,'S',JFLEV,CLSUO3,ZREALG,.FALSE.)
                IROF=1
                DO JGL=IDEB2,IFIN
                  DO JLON=1,NLOENG(JGL)
                    ZFIELDBUF(IROF)=ZREALG(INDEX+JLON)
                    IROF=IROF+1
                  ENDDO
                  INDEX=INDEX+NLOENG(JGL)
                ENDDO
                WRITE(NULOUT,'('' OZONE.A'',I1,'' LEVEL '',I3,
     &           '' READ FROM ARPEGE FILE''/
     &           '' FOR 2 CONSECUTIVE MONTHS'')') JV,JFLEV
                CALL DISGRID_C (IOPROC,INUM,0,NGPTOTG,ZFIELDBUF)
                DO JROF=1,NGPTOT
                  ZFIELD(JROF,IFIELD)=ZFIELDBUF(JROF)
                ENDDO
              ELSE
                WRITE(NULOUT,'(2X,A,'' recv ... '',
     &           '' INTO '',1X,I3.3,1X,I2.2)') CLSUO3,JFLEV,JM
                CALL DISGRID_C (IOPROC,INUM,1,NGPTOT,ZREAL)
                DO JROF=1,NGPTOT
                  ZFIELD(JROF,IFIELD)=ZREAL(JROF)
                ENDDO
              ENDIF
            ENDDO   ! JM=1,2
          ENDDO   ! JV=1,7

          IF (NVCLIS.EQ.4) THEN
            DO JROF=1,NGPTOT
              ZFIELD(JROF,1)=ZFIELD(JROF,3)
     &        -ZFIELD(JROF,5)*ZFIELD(JROF,1)
     &        -ZFIELD(JROF,7)*ZFIELD(JROF,9)
     &        -ZFIELD(JROF,11)*ZFIELD(JROF,13)
              ZFIELD(JROF,3)=ZFIELD(JROF,5)
              ZFIELD(JROF,5)=ZFIELD(JROF,9)
              ZFIELD(JROF,7)=ZFIELD(JROF,13)
              ZFIELD(JROF,2)=ZFIELD(JROF,4)
     &        -ZFIELD(JROF,6)*ZFIELD(JROF,2)
     &        -ZFIELD(JROF,8)*ZFIELD(JROF,10)
     &        -ZFIELD(JROF,12)*ZFIELD(JROF,14)
              ZFIELD(JROF,4)=ZFIELD(JROF,6)
              ZFIELD(JROF,6)=ZFIELD(JROF,10)
              ZFIELD(JROF,8)=ZFIELD(JROF,14)
            ENDDO
          ENDIF

!*    4.3 Fills the common

          DO JV=1,NVCLIS
            ICH=(JV-1)*NFLEVG+JFLEV
            IF (NTOZ3D.EQ.1) THEN
!             FULL 3D COMMON
              DO JROF=1,NGPTOT
                TOZ3DBDM(JROF,ICH)=ZFIELD(JROF,2*JV-1)*ZPOID1
     &           +ZFIELD(JROF,2*JV)*ZPOID2
              ENDDO
            ENDIF
            IF (NTOZ2D.EQ.1) THEN
!             LATITUDExLEVEL COMMON
              IF (NSTTYP.NE.1) THEN
                WRITE(NULOUT,
     &           FMT='('' OZONE INCONSISTENCY : NTOZ2D='',I4
     &           ,'' NSTTYP='',I4)')NTOZ2D,NSTTYP
                CALL ABOR1('UPDCLIDM: ABOR1 CALLED')
              ENDIF
              IROF=1
              DO JGL=1,INUMLAT
                TOZ2DDM(JGL,ICH)=ZFIELD(IROF,2*JV-1)*ZPOID1
     &           +ZFIELD(IROF,2*JV)*ZPOID2
                IROF=IROF+NONL(NPTRFLOFF+JGL,MYSETB)
              ENDDO
            ENDIF
          ENDDO
        ENDDO   ! JLEV=1,NFLEVG
      ENDIF   ! LOZONE=.T.

9990  FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

      IF(MYPROC.EQ.IOPROC1) THEN
        INQUIRE(UNIT=INULCL1,OPENED=LLOP)
        IF (LLOP) CALL FAIRME (IREG,INULCL1,CLSTTF)
      ENDIF
      IF(MYPROC.EQ.IOPROC2) THEN
        INQUIRE(UNIT=INULCL2,OPENED=LLOP)
        IF (LLOP) CALL FAIRME (IREG,INULCL2,CLSTTF)
      ENDIF
      IF(LMCC03.AND.MYPROC.EQ.IOPROC3) THEN
        INQUIRE(UNIT=INULCL3,OPENED=LLOP)
        IF (LLOP) CALL FAIRME (IREG,INULCL3,CLSTTF)
      ENDIF

      RETURN
      END SUBROUTINE UPDCLIDM
