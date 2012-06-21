      SUBROUTINE WRMLFP(CDCONF)

!**** *WRMLFP*  - writes out the model level and sfc fields in GRIB

!     Purpose.
!     --------
!     Write out the model level and sfc fields in GRIB

!**   Interface.
!     ----------
!        *CALL* *WRMLFP(CDCONF)

!        Explicit arguments :     CDCONF - configuration of call
!        --------------------


!        Implicit arguments :      The state variables of the model
!        --------------------

!     Method.
!     -------
!        See documentation
!        - spectral part would only work if input-resol = output resol
!          for vertical and horizontal resolution
!        - surface fields pp. without any fluxes ...

!     Externals.   MODMSEC - modify GRIB headers, output resolution
!     ----------


!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Nils Wedi *ECMWF*

!     Modifications.
!     --------------
!       Original : 97-02-20 adapted from WRMLPPG,WRHFPG
!     R. El Khatib (98-10-05) : calling sequence to extfpf
!     ------------------------------------------------------------------

      USE YOMMSC   , ONLY : NINTLEN
      USE YOMMP    , ONLY : NPRCIDS  ,LSPLITOUT,MYPROC   ,MYSETA   ,
     &            MYSETB   ,NSTROUT  ,NFLDOUT  ,NPROCM   ,NUMLL    ,
     &            NPTRLL   ,NVMODIST ,NBSETSP
      USE YOMMPG   , ONLY : NPOSSP   ,NDIM0G
      USE YOMTAG   , ONLY : MTAGDISTSP
      USE YOMMPI   , ONLY : MREALT
      USE YOMLUN   , ONLY : NULOUT   ,NULERR
      USE YOMCT0   , ONLY : CTYPE    ,LFPART2  ,NCONF    ,NSTOP    ,
     &            NPROC    ,NPROCA   ,LFDBOP   ,LIOGAUX  ,LOBSC1   ,
     &            LMESSP
      USE YOMCT3   , ONLY : NSTEP
      USE YOMDIM   , ONLY : NPROMA   ,NSPEC2   ,NUMP     ,LGPL     ,
     &            LGPI     ,LGPA     ,LGPO3    ,LSPQ     ,NFPAUXB  ,
     &            NFPSPA   ,NFPSPD   ,NFPPHYB  ,NFPDYNB
      USE YOMDYN   , ONLY : NLOSP    ,TSTEP
      USE YOMPHY   , ONLY : LMPHYS
      USE YOEPHY   , ONLY : LEPHYS
      USE YOMOP    , ONLY : CFNSH    ,CFNGG    ,CFNPL    ,CFNRF    ,
     &            CFNAN    ,CFNGR    ,CFNIN    ,CFNDEP   ,CFNBGV   ,
     &            CFNCGL   ,LINC     ,NFDBREF  ,NLPATH
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
      USE YOMGEM   , ONLY : NLOEN    ,NGPTOT
      USE YOMVAR   , ONLY : NSIM4D   ,MCGLVEC  ,MBGVEC   ,LTRREF   ,
     &            LMADIA   ,LTWANA   ,LTWGRA   ,LTWINC   ,LTWBGV   ,
     &            LTWCGL
      USE YOMIOS   , ONLY : NIOGAUX  ,NPCKFGX  ,NEXPBGX
      USE YOMGRB   , ONLY : MSEC0    ,MSEC1    ,MSEC2SPM ,MSEC3    ,
     &            MSEC4    ,SSEC3    ,MSEC2GG  ,SSEC2    ,NLOCGRB  ,
     &            NTOTENS  ,NENSFNB  ,NJDIAG   ,NJITER   ,NGRBAT   ,
     &            NGRBBV   ,NGRBZ    ,NGRBT    ,NGRBU    ,NGRBV    ,
     &            NGRBQ    ,NGRBSP   ,NGRBW    ,NGRBTCW  ,NGRBTCWV ,
     &            NGRBVO   ,NGRBSWL1 ,NGRBSD   ,NGRBLSP  ,NGRBCP   ,
     &            NGRBSF   ,NGRBMSL  ,NGRBLNSP ,NGRBD    ,NGRBR    ,
     &            NGRBSDOR ,NGRBISOR ,NGRBANOR ,NGRBSLOR ,NGRBTCC  ,
     &            NGRB10U  ,NGRB10V  ,NGRB2T   ,NGRB2D   ,NGRBSWL2 ,
     &            NGRBLSM  ,NGRBSR   ,NGRBAL   ,NGRBE    ,NGRBSWL3 ,
     &            NGRBCCC  ,NGRBLCC  ,NGRBMCC  ,NGRBHCC  ,NGRBSRC  ,
     &            NGRBVEG  ,NGRBO3   ,NGRBRO   ,NGRBTCO3 ,NGRB207  ,
     &            NGRB208  ,NGRB209  ,NGRB210  ,NGRB211  ,NGRB212  ,
     &            NGRB213  ,NGRB214  ,NGRB215  ,NGRB216  ,NGRB217  ,
     &            NGRB218  ,NGRB219  ,NGRB220  ,NGRB221  ,NGRB222  ,
     &            NGRB223  ,NGRB224  ,NGRB225  ,NGRB226  ,NGRB227  ,
     &            NGRBIEWS ,NGRBINSS ,NGRBISHF ,NGRBIE   ,NGRBLSRH ,
     &            NGRBSWL4 ,NGRBCSF  ,NGRBLSF  ,NGRBFAL  ,NGRBFSR  ,
     &            NGRBFLSR ,NGRBCLWC ,NGRBCIWC ,NGRBCC   ,
     &            NGRB149  ,NGRB150  ,NGRB153  ,NGRB154  ,NGRB159  ,
     &            NGRB189  ,NGRB194  ,NGRB241  ,NGRB242  ,NGRB249
      USE YOMCST   , ONLY : RDAY     ,RG
      USE YOMNMIA  , ONLY : NVMODT   ,NTIDL    ,NTIDMAX  ,LNMIRQ   ,
     &            LEXTIDE
      USE YOMNMIB  , ONLY : TIDE
      USE YOMAUXB  , ONLY : NLENAUXB ,GAUXBUF  ,NSTAAUXB
      USE YOMAFN   , ONLY : MNAM3DS  ,MNAM2DS  ,MNAMPDS
      USE YOMFPC   , ONLY : CFPFMT   ,MFP3DF   ,MFP2DF   ,MFPPHY   ,
     &            NFP3DF   ,NFP2DF   ,NFPPHY   ,NFPCFU   ,NFPXFU   ,
     &            LFPSPEC  ,LFIT2D   ,LFITS    ,LFPNORM
      USE YOMFPD   , ONLY : NLAT     ,NLON     ,NFPD1
      USE YOMFPG   , ONLY : NFPMAX   ,NFPLEV   ,NFPRGPL
      USE YOMFPIOS , ONLY : NIOFPD   ,NBLIOFPD ,NIOBFFPD ,NPCKFFPD ,
     &            NEXPBFPD ,NIOFPP   ,NBLIOFPP ,NIOBFFPP ,NPCKFFPP ,
     &            NEXPBFPP ,NFPXFLD  ,LIOFPD   ,LIOFPP
      USE YOMDFPB  , ONLY : NLENDFPBL,GDFPBUF  ,NSTADFPB
      USE YOMPFPB  , ONLY : NLENPFPBL,GPFPBUF  ,NSTAPFPB
      USE YOMFP4   , ONLY : NPHYFPB  ,NCFUFPB  ,NXFUFPB
      USE YOMFP4L  , ONLY : NFLDFPL  ,NFLDAFPL ,NFLDDFPL ,NFLDFPXL ,
     &            NDYNFPL  ,NAUXFPL  ,NAUX3FPL ,NGT0FPL  ,NGT03FPL ,
     &            NSPAFPL  ,NSPDFPL
      USE PTRFP4   , ONLY : NFLDFPP
      USE YOMFPSP  , ONLY : SPAFP    ,SPDFP
      USE YOMFPSC2 , ONLY : NFPROMAL

      IMPLICIT LOGICAL(L)
      PARAMETER(JPMAXFL=10)

! full-pos namelists


      CHARACTER*1 CDCONF
      CHARACTER CLFNSH*210,CLFNRF*30,CLFANA*30,CLHER*30,CLR1*5,CLR2*4
      CHARACTER CLR3*5,CLR4*5
      CHARACTER CLFBGV*30
      CHARACTER CLFCGL*30
      CHARACTER CLFNGG*30, CLFPFN2*30,CLFNUA*30
      CHARACTER CLASS*16,CLFLNAM*30
      CHARACTER CLFGRA*30
      CHARACTER CLFINC*30
      CHARACTER CLFDEP*20
      CHARACTER CLINC*4
      CHARACTER CLBL0*8,CLDATA*1,CLSTEP*6,CLPAR*3,CLEVEL*4
      CHARACTER CLDATE*8,CLTIME*2,CLENSFNB*3
      CHARACTER CLSENSJ*1,CLSENSI*2
      CHARACTER*1 CLMODE,CLP
      CHARACTER*7 CLSHXTRA
      CHARACTER*4 CLGGXTRA
      CHARACTER*7 CLGGUXTRA
      REAL ZFPDAT((NFPMAX(1)+1)*(NFPMAX(1)+2))
      REAL ZFPDAT1((NFPMAX(1)+1)*(NFPMAX(1)+2))
      REAL ZREAL(NLON(1)*(NLAT(1)+2))
      REAL ZBUF (NLON(1)*(NLAT(1)+2))
      REAL ZSNAL(NSPAFPL,NUMP), ZSNDL(NSPDFPL,NUMP)
      REAL ZSA(NSPAFPL), ZSD(NSPDFPL)
      REAL ZSMDL(NSPDFPL,NUMP), ZSMDG(NSPDFPL,0:NFPMAX(1))
      REAL ZSMAL(NSPAFPL,NUMP), ZSMAG(NSPAFPL,0:NFPMAX(1))
      REAL ZMET(0:NFPMAX(1))
      INTEGER IGRIB(2*(NFPMAX(1)+1)*(NFPMAX(1)+2))
      INTEGER IGRIG(NLON(1)*(NLAT(1)+2))
      INTEGER ILMO(12)
      INTEGER IBLO1(18),IDDR(30)

      REAL ZPTRFLD((NFPMAX(1)+1)*(NFPMAX(1)+2))
      INTEGER,ALLOCATABLE  :: IFLDPTU(:),IGRIBU(:),ILEVELU(:),ISENDU(:)
      INTEGER,ALLOCATABLE  :: ISKIPU(:)
      INTEGER,ALLOCATABLE  :: IFLDGB(:),IFLDPT(:)
      INTEGER,ALLOCATABLE  :: IGRIBIOSH(:,:)
      INTEGER,ALLOCATABLE  :: IGRIBIOGG(:,:)

#include "fcttim.h"

      INTERFACE
#include "extgpf.h"
      END INTERFACE            

!     ------------------------------------------------------------------


!*       1.    PREPARATIONS.
!              --------------

      IF( LFPSPEC.OR.LFPART2 ) LSPLITOUT=.FALSE.

      IF( LSPLITOUT )THEN
        ISTROUT = NSTROUT
        ISTROUT = MIN(NSTROUT,NPROC)
        IF( ISTROUT.EQ.0 )THEN
          ISTROUT = NPROC
        ENDIF
      ELSE
        ISTROUT=1
      ENDIF
      CLMODE = 'w'

      ISEC  = NSTEP*TSTEP
      IHOUR = ISEC/3600
      IMIN  = (ISEC-IHOUR*3600)/60
      IDAY  = IHOUR/24

      ILVMX=0
      IF (CDCONF.EQ.'E') THEN
        CLP='P'
        ILVMX=100000
      ELSEIF (CDCONF.EQ.'U') THEN
        CLP='H'
        ILVMX=100000
      ELSEIF (CDCONF.EQ.'Y') THEN
        CLP='V'
        ILVMX=1000
      ELSEIF (CDCONF.EQ.'M') THEN
        CLP='T'
        ILVMX=1000
      ELSEIF (CDCONF.EQ.'Z') THEN
        CLP='S'
        ILVMX=1000
      ENDIF

      ISPECG=(NFPMAX(1)+1)*(NFPMAX(1)+2)/2
      ISPEC2G = ISPECG*2
      ISPEC2  = NSPEC2

      ILENF =ISPECG*2
      ILENG = NLON(1)*NLAT(1)       

!     *  COMPUTE FIELD POINTERS

      LLDYN=CDCONF.EQ.'E'.OR.CDCONF.EQ.'U'.OR.CDCONF.EQ.'Y'.OR.
     &      CDCONF.EQ.'M'.OR.CDCONF.EQ.'Z'
      LLPHY=CDCONF.EQ.'I'
   
      IMAXFLD=0
      IF( CFPFMT.EQ.'GAUSS' ) THEN 
        IMAXFLD=NDYNFPL
      ENDIF
      IF( CFPFMT.EQ.'MODEL' ) THEN 
        IMAXFLD=NAUXFPL
      ENDIF

      ISPA2L=NGT0FPL-NGT03FPL

      IF( CFPFMT.EQ.'GAUSS' ) THEN
        IMAXDYFLD = NFPDYNB
      ELSE
        IMAXDYFLD = NFPAUXB
      ENDIF

      IF (LLDYN.AND.(NFP3DF+NFP2DF).GT.0) THEN
        ALLOCATE(IFLDPTU(IMAXDYFLD))
        ALLOCATE(IGRIBU(IMAXDYFLD))
        ALLOCATE(ILEVELU(IMAXDYFLD))
        ALLOCATE(ISENDU(IMAXDYFLD))
        ALLOCATE(ISKIPU(IMAXDYFLD))
        IF( LFITS ) THEN
          ALLOCATE(IGRIBIOSH(7,NSPAFPL+NSPDFPL+1))
        ENDIF
      ENDIF

      IF (LLPHY.AND.(NFPPHY+NFPCFU+NFPXFU).GT.0) THEN
        ALLOCATE(IFLDGB(NFPPHYB))
        ALLOCATE(IFLDPT(NFPPHYB))
        ALLOCATE(IGRIBIOGG(3,NFPPHYB))
      ENDIF

!*       1.1   PREPARE FDB

      IF(LFDBOP) THEN
        IF(NTOTENS.GT.0) THEN
          ISTAT = ISETVALFDB(NFDBREF,'stream','enfo')
          WRITE(CLENSFNB,'(I3.3)') NENSFNB
          ISTAT = ISETVALFDB(NFDBREF,'ensemble',CLENSFNB)
        ENDIF   
        IF(NLOCGRB.EQ.7) THEN
          ISTAT = ISETVALFDB(NFDBREF,'stream','sens')
          WRITE(CLSENSJ,'(I1.1)') NJDIAG
          WRITE(CLSENSI,'(I2.2)') NJITER
          ISTAT = ISETVALFDB(NFDBREF,'diagnostic',CLSENSJ)
          ISTAT = ISETVALFDB(NFDBREF,'iteration',CLSENSI)
        ENDIF   
        IF(CTYPE.EQ.'fg') THEN
          IDD    = NDD(NINDAT)
          IMM    = NMM(NINDAT)
          IYYYY  = NCCAA(NINDAT)
          IHOUR1 = MOD(IHOUR+NCTH(NSSSSS),24)
          IF(IHOUR+NCTH(NSSSSS).GE.24) THEN
            CALL UPDCAL(IDD,IMM,IYYYY,1,ID1,IM1,IYYYY1,ILMO,NULOUT)
          ELSE
            ID1    = IDD
            IM1    = IMM
            IYYYY1 = IYYYY
          ENDIF
          IYYMMD = ID1+100*IM1+10000*IYYYY1
          WRITE(CLDATE,'(I8.8)') IYYMMD
          ISTAT = ISETVALFDB(NFDBREF,'date',CLDATE)
          WRITE(CLTIME,'(I2.2)') IHOUR1
          ISTAT = ISETVALFDB(NFDBREF,'time',CLTIME)
        ENDIF   
        WRITE(CLSTEP,'(I6.6)') IHOUR
        ISTAT = ISETVALFDB(NFDBREF,'step',CLSTEP)
      ENDIF

!      -----------------------------------------------------------

!*       2.    WRITE SPECTRAL DATA ON MODEL LEVELS.
!              ------------------------------------

      IF(LFDBOP.AND.LFITS.AND.LLDYN.AND.(NSPAFPL+NSPDFPL).GT.0) THEN
        ISTAT = ISETVALFDB(NFDBREF,'repr','sh')
        ISTAT = ISETVALFDB(NFDBREF,'levt','m')
      ENDIF


!*       1.3   CHECK WHICH PARAMETRS REQUESTED.

      LLMSLP = .FALSE.
      LLVOR  = .FALSE.
      LLDIV  = .FALSE.
      LLTEMP = .FALSE.
      LLGEOP = .FALSE.
      LLUWND = .FALSE.
      LLVWND = .FALSE.
      LLWWND = .FALSE.
      LLSHUM = .FALSE.
      LLRHUM = .FALSE.
      LLIWC  = .FALSE.
      LLCLWC = .FALSE.
      LLCC   = .FALSE.
      LLO3   = .FALSE.
      LLSP   = .FALSE.
      LLEXT207 = .FALSE.
      LLEXT208 = .FALSE.
      LLEXT209 = .FALSE.
      LLEXT210 = .FALSE.
      LLEXT211 = .FALSE.
      LLEXT212 = .FALSE.
      LLEXT213 = .FALSE.
      LLEXT214 = .FALSE.
      LLEXT215 = .FALSE.
      LLEXT216 = .FALSE.
      LLEXT217 = .FALSE.
      LLEXT218 = .FALSE.
      LLEXT219 = .FALSE.  
      LLEXT220 = .FALSE.
      LLEXT221 = .FALSE.
      LLEXT222 = .FALSE.
      LLEXT223 = .FALSE.
      LLEXT224 = .FALSE.
      LLEXT225 = .FALSE.
      LLEXT226 = .FALSE.
      LLEXT227 = .FALSE.

      IF((NSPAFPL+NSPDFPL).GT.0.AND.LFITS.AND.LLDYN.AND.
     &    CFPFMT.EQ.'MODEL') THEN

        DO JSCAN=1,2
          IF( JSCAN.EQ.1 ) THEN
            IMAXLOOP=NSPAFPL
          ELSE
            IMAXLOOP=NSPDFPL
          ENDIF        
          DO JFLD=1,IMAXLOOP
            IF( JSCAN.EQ.1 ) THEN
              IFLD=NFLDAFPL(JFLD)
              LLUPPER=(LLDYN.AND.(JFLD.LE.NSPAFPL-ISPA2L))
            ELSE
              IFLD=NFLDDFPL(JFLD)
              LLUPPER=.TRUE.
            ENDIF         
            LLSURF=LLDYN.AND..NOT.LLUPPER 

            IF(MNAM3DS(IFLD).EQ.NGRBT.AND..NOT.LLTEMP.AND.LLUPPER ) THEN
              LLTEMP = .TRUE.
              IT=JFLD
              ITTYPE=JSCAN
            ENDIF
            IF(MNAM3DS(IFLD).EQ.NGRBW.AND..NOT.LLWWND.AND.LLUPPER ) THEN
              LLWWND = .TRUE.
              IVV=JFLD
              IVVTYPE=JSCAN
            ENDIF
            IF(MNAM3DS(IFLD).EQ.NGRBQ.AND.
     &       .NOT.LLSHUM.AND.LSPQ.AND.LLUPPER ) THEN
              LLSHUM = .TRUE.
              IQ=JFLD
              IQTYPE=JSCAN
            ENDIF
            IF(MNAM3DS(IFLD).EQ.NGRBU.AND..NOT.LLUWND.AND.LLUPPER ) THEN
              LLUWND = .TRUE.
              IU=JFLD
              IUTYPE=JSCAN
            ENDIF
            IF(MNAM3DS(IFLD).EQ.NGRBV.AND..NOT.LLVWND.AND.LLUPPER ) THEN
              LLVWND = .TRUE.
              IV=JFLD
              IVTYPE=JSCAN
            ENDIF
            IF(MNAM3DS(IFLD).EQ.NGRBVO.AND..NOT.LLVOR.AND.LLUPPER ) THEN
              LLVOR  = .TRUE.
              IVOR=JFLD
              IVORTYPE=JSCAN
            ENDIF
            IF(MNAM3DS(IFLD).EQ.NGRBD.AND..NOT.LLDIV.AND.LLUPPER ) THEN
              LLDIV  = .TRUE.
              IDIV=JFLD
              IDIVTYPE=JSCAN
            ENDIF
            IF(MNAM3DS(IFLD).EQ.NGRBR.AND..NOT.LLRHUM.AND.LLUPPER ) THEN
              LLRHUM = .TRUE.
              IRHUM=JFLD
              IRHUMTYPE=JSCAN
            ENDIF
            IF(MNAM3DS(IFLD).EQ.NGRBO3.AND.
     &       .NOT.LLO3.AND..NOT.LGPO3.AND.LLUPPER ) THEN
              LLO3  = .TRUE.
              IO3=JFLD
              IO3TYPE=JSCAN
            ENDIF
            IF(MNAM3DS(IFLD).EQ.NGRBCIWC.AND.
     &       .NOT.LLIWC.AND..NOT.LGPI.AND.LLUPPER ) THEN
              LLIWC  = .TRUE.
              IIWC=JFLD
              IIWCTYPE=JSCAN
            ENDIF
            IF(MNAM3DS(IFLD).EQ.NGRBCLWC.AND.
     &       .NOT.LLCLWC.AND..NOT.LGPL.AND.LLUPPER ) THEN
              LLCLWC  = .TRUE.
              ILWC=JFLD
              ILWCTYPE=JSCAN
            ENDIF
            IF(MNAM3DS(IFLD).EQ.NGRBCC.AND.
     &       .NOT.LLCC.AND..NOT.LGPA.AND.LLUPPER ) THEN
              LLCC  = .TRUE.
              ICC=JFLD
              ICCTYPE=JSCAN
            ENDIF
! extra fields in the range of 207 to 227
            IF(MNAM3DS(IFLD).EQ.NGRB207.AND.
     &         LLUPPER.AND..NOT.LLEXT207 ) THEN
              LLEXT207 = .TRUE.
              IEXT207=JFLD
              IEXTYPE207=JSCAN
            ENDIF
            IF(MNAM3DS(IFLD).EQ.NGRB208.AND.
     &         LLUPPER.AND..NOT.LLEXT208 ) THEN
              LLEXT208 = .TRUE.
              IEXT208=JFLD
              IEXTYPE208=JSCAN
            ENDIF
            IF(MNAM3DS(IFLD).EQ.NGRB209.AND.
     &         LLUPPER.AND..NOT.LLEXT209 ) THEN
              LLEXT209 = .TRUE.
              IEXT209=JFLD
              IEXTYPE209=JSCAN
            ENDIF
            IF(MNAM3DS(IFLD).EQ.NGRB210.AND.
     &         LLUPPER.AND..NOT.LLEXT210 ) THEN
              LLEXT210 = .TRUE.
              IEXT210=JFLD
              IEXTYPE210=JSCAN
            ENDIF
            IF(MNAM3DS(IFLD).EQ.NGRB211.AND.
     &         LLUPPER.AND..NOT.LLEXT211 ) THEN
              LLEXT211 = .TRUE.
              IEXT211=JFLD
              IEXTYPE211=JSCAN
            ENDIF
            IF(MNAM3DS(IFLD).EQ.NGRB212.AND.
     &         LLUPPER.AND..NOT.LLEXT212 ) THEN
              LLEXT212 = .TRUE.
              IEXT212=JFLD
              IEXTYPE212=JSCAN
            ENDIF
            IF(MNAM3DS(IFLD).EQ.NGRB213.AND.
     &         LLUPPER.AND..NOT.LLEXT213 ) THEN
              LLEXT213 = .TRUE.
              IEXT213=JFLD
              IEXTYPE213=JSCAN
            ENDIF
            IF(MNAM3DS(IFLD).EQ.NGRB214.AND.
     &         LLUPPER.AND..NOT.LLEXT214 ) THEN
              LLEXT214 = .TRUE.
              IEXT214=JFLD
              IEXTYPE214=JSCAN
            ENDIF
            IF(MNAM3DS(IFLD).EQ.NGRB215.AND.
     &         LLUPPER.AND..NOT.LLEXT215 ) THEN
              LLEXT215 = .TRUE.
              IEXT215=JFLD
              IEXTYPE215=JSCAN
            ENDIF
            IF(MNAM3DS(IFLD).EQ.NGRB216.AND.
     &         LLUPPER.AND..NOT.LLEXT216 ) THEN
              LLEXT216 = .TRUE.
              IEXT216=JFLD
              IEXTYPE216=JSCAN
            ENDIF
            IF(MNAM3DS(IFLD).EQ.NGRB217.AND.
     &         LLUPPER.AND..NOT.LLEXT217 ) THEN
              LLEXT217 = .TRUE.
              IEXT217=JFLD
              IEXTYPE217=JSCAN
            ENDIF
            IF(MNAM3DS(IFLD).EQ.NGRB218.AND.
     &         LLUPPER.AND..NOT.LLEXT218 ) THEN
              LLEXT218 = .TRUE.
              IEXT218=JFLD
              IEXTYPE218=JSCAN
            ENDIF
            IF(MNAM3DS(IFLD).EQ.NGRB219.AND.
     &         LLUPPER.AND..NOT.LLEXT219 ) THEN
              LLEXT219 = .TRUE.
              IEXT219=JFLD
              IEXTYPE219=JSCAN
            ENDIF
            IF(MNAM3DS(IFLD).EQ.NGRB220.AND.
     &         LLUPPER.AND..NOT.LLEXT220 ) THEN
              LLEXT220 = .TRUE.
              IEXT220=JFLD
              IEXTYPE220=JSCAN
            ENDIF
            IF(MNAM3DS(IFLD).EQ.NGRB221.AND.
     &         LLUPPER.AND..NOT.LLEXT221 ) THEN
              LLEXT221 = .TRUE.
              IEXT221=JFLD
              IEXTYPE221=JSCAN
            ENDIF
            IF(MNAM3DS(IFLD).EQ.NGRB222.AND.
     &         LLUPPER.AND..NOT.LLEXT222 ) THEN
              LLEXT222 = .TRUE.
              IEXT222=JFLD
              IEXTYPE222=JSCAN
            ENDIF
            IF(MNAM3DS(IFLD).EQ.NGRB223.AND.
     &         LLUPPER.AND..NOT.LLEXT223 ) THEN
              LLEXT223 = .TRUE.
              IEXT223=JFLD
              IEXTYPE223=JSCAN
            ENDIF
            IF(MNAM3DS(IFLD).EQ.NGRB224.AND.
     &         LLUPPER.AND..NOT.LLEXT224 ) THEN
              LLEXT224 = .TRUE.
              IEXT224=JFLD
              IEXTYPE224=JSCAN
            ENDIF
            IF(MNAM3DS(IFLD).EQ.NGRB225.AND.
     &         LLUPPER.AND..NOT.LLEXT225 ) THEN
              LLEXT225 = .TRUE.
              IEXT225=JFLD
              IEXTYPE225=JSCAN
            ENDIF
            IF(MNAM3DS(IFLD).EQ.NGRB226.AND.
     &         LLUPPER.AND..NOT.LLEXT226 ) THEN
              LLEXT226 = .TRUE.
              IEXT226=JFLD
              IEXTYPE226=JSCAN
            ENDIF
            IF(MNAM3DS(IFLD).EQ.NGRB227.AND.
     &         LLUPPER.AND..NOT.LLEXT227 ) THEN
              LLEXT227 = .TRUE.
              IEXT227=JFLD
              IEXTYPE227=JSCAN
            ENDIF

            IF(MNAM2DS(IFLD).EQ.NGRBZ.AND.
     &       .NOT.LLGEOP.AND.LLSURF.AND.LFIT2D ) THEN
              LLGEOP = .TRUE.
              IZ=JFLD
              IZTYPE=JSCAN
            ENDIF
            IF((MNAM2DS(IFLD).EQ.NGRBLNSP.OR.
     &         (MNAM2DS(IFLD).EQ.NGRBSP)).AND.
     &         .NOT.LLSP.AND.LLSURF.AND.LFIT2D ) THEN
              LLSP  = .TRUE.
              ISP=JFLD
              ISPTYPE=JSCAN
            ENDIF
            IF(MNAM2DS(IFLD).EQ.NGRBMSL.AND.
     &       .NOT.LLMSLP.AND.LLSURF.AND.LFIT2D ) THEN
              LLMSLP = .TRUE.
              IMSL=JFLD
              IMSLTYPE=JSCAN
            ENDIF            
          ENDDO 
        ENDDO
      ENDIF

!*       2.1   EXTRACT AND COPY SPECTRAL FIELDS
!              --------------------------------

      IF (LFPNORM.AND.(NSPAFPL+NSPDFPL).GT.0.AND.LFITS.AND.
     &    CFPFMT.EQ.'MODEL'.AND.LLDYN) THEN
        WRITE(NULOUT,FMT='(''FULL-POS SPNORMS'')')
        DO JN=0,NFPMAX(1)
          ZMET(JN)=1.
        ENDDO
        IF (NSPAFPL.GT.0) THEN
          CALL SPNORMBL(SPAFP,ZSNAL,ZSMAL,NSPAFPL,ZMET,NSPAFPL,NFPSPA)
          IF( LMESSP) THEN
            CALL COMMSPNORM1(NSPAFPL,NSPAFPL,ZSMAL,ZSMAG)
          ELSE
            ZSMAG(:,0:NFPMAX(1))=ZSMAL(:,1:NUMP)
          ENDIF
          IF (MYPROC.EQ.1) THEN
            CALL SPNORMAVE(ZSMAG,NSPAFPL,NSPAFPL,.FALSE.,ZSA,ZAVE)
          ENDIF
        ENDIF
        IF (NSPDFPL.GT.0) THEN
          CALL SPNORMBL(SPDFP,ZSNDL,ZSMDL,NSPDFPL,ZMET,NSPDFPL,NFPSPD)
          IF( LMESSP) THEN
            CALL COMMSPNORM1(NSPDFPL,NSPDFPL,ZSMDL,ZSMDG)
          ELSE
            ZSMDG(:,0:NFPMAX(1))=ZSMDL(:,1:NUMP)
          ENDIF
          IF (MYPROC.EQ.1) THEN
            CALL SPNORMAVE(ZSMDG,NSPDFPL,NSPDFPL,.FALSE.,ZSD,ZDVE)
          ENDIF
        ENDIF
      ENDIF

      ISHMAX = 0
      IF ((NSPAFPL+NSPDFPL).GT.0.AND.LFITS.AND.
     &    CFPFMT.EQ.'MODEL'.AND.LLDYN) THEN


!*       2.1 Build list of spectral fields to be output

! Initialise igribiosh data structure
!   1 - grib code
!   2 - level (used in file name)
!   3 - bset to send this field
!   4 - local level for sending bset
!   5 - processor directed to perform grib output


!     GEOPOTENTIAL.

        IF (LLGEOP) THEN
          IPOS  = ISRCHEQ(NFP2DF,MFP2DF,1,NGRBZ)
          IF( IPOS.LE.NFP2DF ) THEN
            ISHMAX = ISHMAX+1
            IGRIBIOSH(1,ISHMAX) = NGRBZ
            IGRIBIOSH(2,ISHMAX) = 1
            IGRIBIOSH(3,ISHMAX) = NBSETSP
            IGRIBIOSH(4,ISHMAX) = 1
            IGRIBIOSH(6,ISHMAX) = IZTYPE
            IGRIBIOSH(7,ISHMAX) = IZ
          ENDIF
        ENDIF

!     TEMPERATURE.

        IF (LLTEMP) THEN
          IPOS  = ISRCHEQ(NFP3DF,MFP3DF,1,NGRBT)
          IF( IPOS.LE.NFP3DF ) THEN
            DO JLEV=1,NFPLEV
              ISHMAX = ISHMAX+1
              IGRIBIOSH(1,ISHMAX) = NGRBT
              IGRIBIOSH(2,ISHMAX) = JLEV
              IGRIBIOSH(3,ISHMAX) = 1
              IGRIBIOSH(4,ISHMAX) = JLEV-NPTRLL(1)+1
              IGRIBIOSH(6,ISHMAX) = ITTYPE
              IGRIBIOSH(7,ISHMAX) = IT
            ENDDO
          ENDIF
        ENDIF

!     VERTICAL VELOCITY.

        IF (LLWWND) THEN
          IPOS  = ISRCHEQ(NFP3DF,MFP3DF,1,NGRBW)
          IF( IPOS.LE.NFP3DF ) THEN
            DO JLEV=1,NFPLEV
              ISHMAX = ISHMAX+1
              IGRIBIOSH(1,ISHMAX) = NGRBW
              IGRIBIOSH(2,ISHMAX) = JLEV
              IGRIBIOSH(3,ISHMAX) = 1
              IGRIBIOSH(4,ISHMAX) = JLEV-NPTRLL(1)+1
              IGRIBIOSH(6,ISHMAX) = IVVTYPE
              IGRIBIOSH(7,ISHMAX) = IVV
            ENDDO
          ENDIF
        ENDIF

!     SPECIFIC HUMIDITY.

        IF (LLSHUM) THEN
          IPOS  = ISRCHEQ(NFP3DF,MFP3DF,1,NGRBQ)
          IF( IPOS.LE.NFP3DF ) THEN
            DO JLEV=1,NFPLEV
              ISHMAX = ISHMAX+1
              IGRIBIOSH(1,ISHMAX) = NGRBQ
              IGRIBIOSH(2,ISHMAX) = JLEV
              IGRIBIOSH(3,ISHMAX) = 1
              IGRIBIOSH(4,ISHMAX) = JLEV-NPTRLL(1)+1
              IGRIBIOSH(6,ISHMAX) = IQTYPE
              IGRIBIOSH(7,ISHMAX) = IQ
            ENDDO
          ENDIF
        ENDIF

!     U WIND COMPONENT.

        IF (LLUWND) THEN
          IPOS  = ISRCHEQ(NFP3DF,MFP3DF,1,NGRBU)
          IF( IPOS.LE.NFP3DF ) THEN
            DO JLEV=1,NFPLEV
              ISHMAX = ISHMAX+1
              IGRIBIOSH(1,ISHMAX) = NGRBU
              IGRIBIOSH(2,ISHMAX) = JLEV
              IGRIBIOSH(3,ISHMAX) = 1
              IGRIBIOSH(4,ISHMAX) = JLEV-NPTRLL(1)+1
              IGRIBIOSH(6,ISHMAX) = IUTYPE
              IGRIBIOSH(7,ISHMAX) = IU
            ENDDO
          ENDIF
        ENDIF

!     V WIND COMPONENT.

        IF (LLVWND) THEN
          IPOS  = ISRCHEQ(NFP3DF,MFP3DF,1,NGRBV)
          IF( IPOS.LE.NFP3DF ) THEN          
            DO JLEV=1,NFPLEV
              ISHMAX = ISHMAX+1
              IGRIBIOSH(1,ISHMAX) = NGRBV
              IGRIBIOSH(2,ISHMAX) = JLEV
              IGRIBIOSH(3,ISHMAX) = 1
              IGRIBIOSH(4,ISHMAX) = JLEV-NPTRLL(1)+1
              IGRIBIOSH(6,ISHMAX) = IVTYPE
              IGRIBIOSH(7,ISHMAX) = IV
            ENDDO
          ENDIF
        ENDIF

!     VORTICITY.

        IF (LLVOR) THEN
          IPOS  = ISRCHEQ(NFP3DF,MFP3DF,1,NGRBVO)
          IF( IPOS.LE.NFP3DF ) THEN
            DO JLEV=1,NFPLEV
              ISHMAX = ISHMAX+1
              IGRIBIOSH(1,ISHMAX) = NGRBVO
              IGRIBIOSH(2,ISHMAX) = JLEV
              IGRIBIOSH(3,ISHMAX) = 1
              IGRIBIOSH(4,ISHMAX) = JLEV-NPTRLL(1)+1
              IGRIBIOSH(6,ISHMAX) = IVORTYPE
              IGRIBIOSH(7,ISHMAX) = IVOR
            ENDDO
          ENDIF
        ENDIF

!     DIVERGENCE.

        IF (LLDIV) THEN
          IPOS  = ISRCHEQ(NFP3DF,MFP3DF,1,NGRBD)
          IF( IPOS.LE.NFP3DF ) THEN
            DO JLEV=1,NFPLEV
              ISHMAX = ISHMAX+1
              IGRIBIOSH(1,ISHMAX) = NGRBD
              IGRIBIOSH(2,ISHMAX) = JLEV
              IGRIBIOSH(3,ISHMAX) = 1
              IGRIBIOSH(4,ISHMAX) = JLEV-NPTRLL(1)+1
              IGRIBIOSH(6,ISHMAX) = IDIVTYPE
              IGRIBIOSH(7,ISHMAX) = IDIV
            ENDDO
          ENDIF
        ENDIF

!     RELATIVE HUMIDITY.

        IF (LLRHUM) THEN
          IPOS  = ISRCHEQ(NFP3DF,MFP3DF,1,NGRBR)
          IF( IPOS.LE.NFP3DF ) THEN
            DO JLEV=1,NFPLEV
              ISHMAX = ISHMAX+1
              IGRIBIOSH(1,ISHMAX) = NGRBR
              IGRIBIOSH(2,ISHMAX) = JLEV
              IGRIBIOSH(3,ISHMAX) = 1
              IGRIBIOSH(4,ISHMAX) = JLEV-NPTRLL(1)+1
              IGRIBIOSH(6,ISHMAX) = IRHUMTYPE
              IGRIBIOSH(7,ISHMAX) = IRHUM
            ENDDO
          ENDIF
        ENDIF

!     EXTRA 3D FIELDS

        IF (LLEXT207) THEN
          IPOS  = ISRCHEQ(NFP3DF,MFP3DF,1,NGRB207)
          IF( IPOS.LE.NFP3DF ) THEN
            DO JLEV=1,NFPLEV
              ISHMAX = ISHMAX+1
              IGRIBIOSH(1,ISHMAX) = NGRB207
              IGRIBIOSH(2,ISHMAX) = JLEV
              IGRIBIOSH(3,ISHMAX) = 1
              IGRIBIOSH(4,ISHMAX) = JLEV-NPTRLL(1)+1
              IGRIBIOSH(6,ISHMAX) = IEXTYPE207
              IGRIBIOSH(7,ISHMAX) = IEXT207
            ENDDO
          ENDIF
        ENDIF
        IF (LLEXT208) THEN
          IPOS  = ISRCHEQ(NFP3DF,MFP3DF,1,NGRB208)
          IF( IPOS.LE.NFP3DF ) THEN
            DO JLEV=1,NFPLEV
              ISHMAX = ISHMAX+1
              IGRIBIOSH(1,ISHMAX) = NGRB208
              IGRIBIOSH(2,ISHMAX) = JLEV
              IGRIBIOSH(3,ISHMAX) = 1
              IGRIBIOSH(4,ISHMAX) = JLEV-NPTRLL(1)+1
              IGRIBIOSH(6,ISHMAX) = IEXTYPE208
              IGRIBIOSH(7,ISHMAX) = IEXT208
            ENDDO
          ENDIF
        ENDIF
        IF (LLEXT209) THEN
          IPOS  = ISRCHEQ(NFP3DF,MFP3DF,1,NGRB209)
          IF( IPOS.LE.NFP3DF ) THEN
            DO JLEV=1,NFPLEV
              ISHMAX = ISHMAX+1
              IGRIBIOSH(1,ISHMAX) = NGRB209
              IGRIBIOSH(2,ISHMAX) = JLEV
              IGRIBIOSH(3,ISHMAX) = 1
              IGRIBIOSH(4,ISHMAX) = JLEV-NPTRLL(1)+1
              IGRIBIOSH(6,ISHMAX) = IEXTYPE209
              IGRIBIOSH(7,ISHMAX) = IEXT209
            ENDDO
          ENDIF
        ENDIF
        IF (LLEXT210) THEN
          IPOS  = ISRCHEQ(NFP3DF,MFP3DF,1,NGRB210)
          IF( IPOS.LE.NFP3DF ) THEN
            DO JLEV=1,NFPLEV
              ISHMAX = ISHMAX+1
              IGRIBIOSH(1,ISHMAX) = NGRB210
              IGRIBIOSH(2,ISHMAX) = JLEV
              IGRIBIOSH(3,ISHMAX) = 1
              IGRIBIOSH(4,ISHMAX) = JLEV-NPTRLL(1)+1
              IGRIBIOSH(6,ISHMAX) = IEXTYPE210
              IGRIBIOSH(7,ISHMAX) = IEXT210
            ENDDO
          ENDIF
        ENDIF
        IF (LLEXT211) THEN
          IPOS  = ISRCHEQ(NFP3DF,MFP3DF,1,NGRB211)
          IF( IPOS.LE.NFP3DF ) THEN
            DO JLEV=1,NFPLEV
              ISHMAX = ISHMAX+1
              IGRIBIOSH(1,ISHMAX) = NGRB211
              IGRIBIOSH(2,ISHMAX) = JLEV
              IGRIBIOSH(3,ISHMAX) = 1
              IGRIBIOSH(4,ISHMAX) = JLEV-NPTRLL(1)+1
              IGRIBIOSH(6,ISHMAX) = IEXTYPE211
              IGRIBIOSH(7,ISHMAX) = IEXT211
            ENDDO
          ENDIF
        ENDIF
        IF (LLEXT212) THEN
          IPOS  = ISRCHEQ(NFP3DF,MFP3DF,1,NGRB212)
          IF( IPOS.LE.NFP3DF ) THEN
            DO JLEV=1,NFPLEV
              ISHMAX = ISHMAX+1
              IGRIBIOSH(1,ISHMAX) = NGRB212
              IGRIBIOSH(2,ISHMAX) = JLEV
              IGRIBIOSH(3,ISHMAX) = 1
              IGRIBIOSH(4,ISHMAX) = JLEV-NPTRLL(1)+1
              IGRIBIOSH(6,ISHMAX) = IEXTYPE212
              IGRIBIOSH(7,ISHMAX) = IEXT212
            ENDDO
          ENDIF
        ENDIF
        IF (LLEXT213) THEN
          IPOS  = ISRCHEQ(NFP3DF,MFP3DF,1,NGRB213)
          IF( IPOS.LE.NFP3DF ) THEN
            DO JLEV=1,NFPLEV
              ISHMAX = ISHMAX+1
              IGRIBIOSH(1,ISHMAX) = NGRB213
              IGRIBIOSH(2,ISHMAX) = JLEV
              IGRIBIOSH(3,ISHMAX) = 1
              IGRIBIOSH(4,ISHMAX) = JLEV-NPTRLL(1)+1
              IGRIBIOSH(6,ISHMAX) = IEXTYPE213
              IGRIBIOSH(7,ISHMAX) = IEXT213
            ENDDO
          ENDIF
        ENDIF
        IF (LLEXT214) THEN
          IPOS  = ISRCHEQ(NFP3DF,MFP3DF,1,NGRB214)
          IF( IPOS.LE.NFP3DF ) THEN
            DO JLEV=1,NFPLEV
              ISHMAX = ISHMAX+1
              IGRIBIOSH(1,ISHMAX) = NGRB214
              IGRIBIOSH(2,ISHMAX) = JLEV
              IGRIBIOSH(3,ISHMAX) = 1
              IGRIBIOSH(4,ISHMAX) = JLEV-NPTRLL(1)+1
              IGRIBIOSH(6,ISHMAX) = IEXTYPE214
              IGRIBIOSH(7,ISHMAX) = IEXT214
            ENDDO
          ENDIF
        ENDIF
        IF (LLEXT215) THEN
          IPOS  = ISRCHEQ(NFP3DF,MFP3DF,1,NGRB215)
          IF( IPOS.LE.NFP3DF ) THEN
            DO JLEV=1,NFPLEV
              ISHMAX = ISHMAX+1
              IGRIBIOSH(1,ISHMAX) = NGRB215
              IGRIBIOSH(2,ISHMAX) = JLEV
              IGRIBIOSH(3,ISHMAX) = 1
              IGRIBIOSH(4,ISHMAX) = JLEV-NPTRLL(1)+1
              IGRIBIOSH(6,ISHMAX) = IEXTYPE215
              IGRIBIOSH(7,ISHMAX) = IEXT215
            ENDDO
          ENDIF
        ENDIF
        IF (LLEXT216) THEN
          IPOS  = ISRCHEQ(NFP3DF,MFP3DF,1,NGRB216)
          IF( IPOS.LE.NFP3DF ) THEN
            DO JLEV=1,NFPLEV
              ISHMAX = ISHMAX+1
              IGRIBIOSH(1,ISHMAX) = NGRB216
              IGRIBIOSH(2,ISHMAX) = JLEV
              IGRIBIOSH(3,ISHMAX) = 1
              IGRIBIOSH(4,ISHMAX) = JLEV-NPTRLL(1)+1
              IGRIBIOSH(6,ISHMAX) = IEXTYPE216
              IGRIBIOSH(7,ISHMAX) = IEXT216
            ENDDO
          ENDIF
        ENDIF
        IF (LLEXT217) THEN
          IPOS  = ISRCHEQ(NFP3DF,MFP3DF,1,NGRB217)
          IF( IPOS.LE.NFP3DF ) THEN
            DO JLEV=1,NFPLEV
              ISHMAX = ISHMAX+1
              IGRIBIOSH(1,ISHMAX) = NGRB217
              IGRIBIOSH(2,ISHMAX) = JLEV
              IGRIBIOSH(3,ISHMAX) = 1
              IGRIBIOSH(4,ISHMAX) = JLEV-NPTRLL(1)+1
              IGRIBIOSH(6,ISHMAX) = IEXTYPE217
              IGRIBIOSH(7,ISHMAX) = IEXT217
            ENDDO
          ENDIF
        ENDIF
        IF (LLEXT218) THEN
          IPOS  = ISRCHEQ(NFP3DF,MFP3DF,1,NGRB218)
          IF( IPOS.LE.NFP3DF ) THEN
            DO JLEV=1,NFPLEV
              ISHMAX = ISHMAX+1
              IGRIBIOSH(1,ISHMAX) = NGRB218
              IGRIBIOSH(2,ISHMAX) = JLEV
              IGRIBIOSH(3,ISHMAX) = 1
              IGRIBIOSH(4,ISHMAX) = JLEV-NPTRLL(1)+1
              IGRIBIOSH(6,ISHMAX) = IEXTYPE218
              IGRIBIOSH(7,ISHMAX) = IEXT218
            ENDDO
          ENDIF
        ENDIF
        IF (LLEXT219) THEN
          IPOS  = ISRCHEQ(NFP3DF,MFP3DF,1,NGRB219)
          IF( IPOS.LE.NFP3DF ) THEN
            DO JLEV=1,NFPLEV
              ISHMAX = ISHMAX+1
              IGRIBIOSH(1,ISHMAX) = NGRB219
              IGRIBIOSH(2,ISHMAX) = JLEV
              IGRIBIOSH(3,ISHMAX) = 1
              IGRIBIOSH(4,ISHMAX) = JLEV-NPTRLL(1)+1
              IGRIBIOSH(6,ISHMAX) = IEXTYPE219
              IGRIBIOSH(7,ISHMAX) = IEXT219
            ENDDO
          ENDIF
        ENDIF
        IF (LLEXT220) THEN
          IPOS  = ISRCHEQ(NFP3DF,MFP3DF,1,NGRB220)
          IF( IPOS.LE.NFP3DF ) THEN
            DO JLEV=1,NFPLEV
              ISHMAX = ISHMAX+1
              IGRIBIOSH(1,ISHMAX) = NGRB220
              IGRIBIOSH(2,ISHMAX) = JLEV
              IGRIBIOSH(3,ISHMAX) = 1
              IGRIBIOSH(4,ISHMAX) = JLEV-NPTRLL(1)+1
              IGRIBIOSH(6,ISHMAX) = IEXTYPE220
              IGRIBIOSH(7,ISHMAX) = IEXT220
            ENDDO
          ENDIF
        ENDIF
        IF (LLEXT221) THEN
          IPOS  = ISRCHEQ(NFP3DF,MFP3DF,1,NGRB221)
          IF( IPOS.LE.NFP3DF ) THEN
            DO JLEV=1,NFPLEV
              ISHMAX = ISHMAX+1
              IGRIBIOSH(1,ISHMAX) = NGRB221
              IGRIBIOSH(2,ISHMAX) = JLEV
              IGRIBIOSH(3,ISHMAX) = 1
              IGRIBIOSH(4,ISHMAX) = JLEV-NPTRLL(1)+1
              IGRIBIOSH(6,ISHMAX) = IEXTYPE221
              IGRIBIOSH(7,ISHMAX) = IEXT221
            ENDDO
          ENDIF
        ENDIF
        IF (LLEXT222) THEN
          IPOS  = ISRCHEQ(NFP3DF,MFP3DF,1,NGRB222)
          IF( IPOS.LE.NFP3DF ) THEN
            DO JLEV=1,NFPLEV
              ISHMAX = ISHMAX+1
              IGRIBIOSH(1,ISHMAX) = NGRB222
              IGRIBIOSH(2,ISHMAX) = JLEV
              IGRIBIOSH(3,ISHMAX) = 1
              IGRIBIOSH(4,ISHMAX) = JLEV-NPTRLL(1)+1
              IGRIBIOSH(6,ISHMAX) = IEXTYPE222
              IGRIBIOSH(7,ISHMAX) = IEXT222
            ENDDO
          ENDIF
        ENDIF
        IF (LLEXT223) THEN
          IPOS  = ISRCHEQ(NFP3DF,MFP3DF,1,NGRB223)
          IF( IPOS.LE.NFP3DF ) THEN
            DO JLEV=1,NFPLEV
              ISHMAX = ISHMAX+1
              IGRIBIOSH(1,ISHMAX) = NGRB223
              IGRIBIOSH(2,ISHMAX) = JLEV
              IGRIBIOSH(3,ISHMAX) = 1
              IGRIBIOSH(4,ISHMAX) = JLEV-NPTRLL(1)+1
              IGRIBIOSH(6,ISHMAX) = IEXTYPE223
              IGRIBIOSH(7,ISHMAX) = IEXT223
            ENDDO
          ENDIF
        ENDIF
        IF (LLEXT224) THEN
          IPOS  = ISRCHEQ(NFP3DF,MFP3DF,1,NGRB224)
          IF( IPOS.LE.NFP3DF ) THEN
            DO JLEV=1,NFPLEV
              ISHMAX = ISHMAX+1
              IGRIBIOSH(1,ISHMAX) = NGRB224
              IGRIBIOSH(2,ISHMAX) = JLEV
              IGRIBIOSH(3,ISHMAX) = 1
              IGRIBIOSH(4,ISHMAX) = JLEV-NPTRLL(1)+1
              IGRIBIOSH(6,ISHMAX) = IEXTYPE224
              IGRIBIOSH(7,ISHMAX) = IEXT224
            ENDDO
          ENDIF
        ENDIF
        IF (LLEXT225) THEN
          IPOS  = ISRCHEQ(NFP3DF,MFP3DF,1,NGRB225)
          IF( IPOS.LE.NFP3DF ) THEN
            DO JLEV=1,NFPLEV
              ISHMAX = ISHMAX+1
              IGRIBIOSH(1,ISHMAX) = NGRB225
              IGRIBIOSH(2,ISHMAX) = JLEV
              IGRIBIOSH(3,ISHMAX) = 1
              IGRIBIOSH(4,ISHMAX) = JLEV-NPTRLL(1)+1
              IGRIBIOSH(6,ISHMAX) = IEXTYPE225
              IGRIBIOSH(7,ISHMAX) = IEXT225
            ENDDO
          ENDIF
        ENDIF
        IF (LLEXT226) THEN
          IPOS  = ISRCHEQ(NFP3DF,MFP3DF,1,NGRB226)
          IF( IPOS.LE.NFP3DF ) THEN
            DO JLEV=1,NFPLEV
              ISHMAX = ISHMAX+1
              IGRIBIOSH(1,ISHMAX) = NGRB226
              IGRIBIOSH(2,ISHMAX) = JLEV
              IGRIBIOSH(3,ISHMAX) = 1
              IGRIBIOSH(4,ISHMAX) = JLEV-NPTRLL(1)+1
              IGRIBIOSH(6,ISHMAX) = IEXTYPE226
              IGRIBIOSH(7,ISHMAX) = IEXT226
            ENDDO
          ENDIF
        ENDIF
        IF (LLEXT227) THEN
          IPOS  = ISRCHEQ(NFP3DF,MFP3DF,1,NGRB227)
          IF( IPOS.LE.NFP3DF ) THEN
            DO JLEV=1,NFPLEV
              ISHMAX = ISHMAX+1
              IGRIBIOSH(1,ISHMAX) = NGRB227
              IGRIBIOSH(2,ISHMAX) = JLEV
              IGRIBIOSH(3,ISHMAX) = 1
              IGRIBIOSH(4,ISHMAX) = JLEV-NPTRLL(1)+1
              IGRIBIOSH(6,ISHMAX) = IEXTYPE227
              IGRIBIOSH(7,ISHMAX) = IEXT227
            ENDDO
          ENDIF
        ENDIF

!     SEA PRESSURE.

        IF (LLSP) THEN
          IF( NLOSP.EQ.1 ) THEN
            IGRIBCD = NGRBSP
          ELSE
            IGRIBCD = NGRBLNSP
          ENDIF
! temp fix as only 134 known to internal full_pos
          IPOS = ISRCHEQ(NFP2DF,MFP2DF,1,134)
          IF( IPOS.LE.NFP2DF ) THEN
            ISHMAX = ISHMAX+1
            IGRIBIOSH(1,ISHMAX) = IGRIBCD
            IGRIBIOSH(2,ISHMAX) = 1
            IGRIBIOSH(3,ISHMAX) = NBSETSP
            IGRIBIOSH(4,ISHMAX) = 1
            IGRIBIOSH(6,ISHMAX) = ISPTYPE
            IGRIBIOSH(7,ISHMAX) = ISP
          ENDIF
        ENDIF
        IF (LLMSLP) THEN
          IPOS  = ISRCHEQ(NFP2DF,MFP2DF,1,NGRBMSL)
          IF( IPOS.LE.NFP2DF ) THEN
            ISHMAX = ISHMAX+1
            IGRIBIOSH(1,ISHMAX) = NGRBMSL
            IGRIBIOSH(2,ISHMAX) = 1
            IGRIBIOSH(3,ISHMAX) = NBSETSP
            IGRIBIOSH(4,ISHMAX) = 1
            IGRIBIOSH(6,ISHMAX) = ISPTYPE
            IGRIBIOSH(7,ISHMAX) = ISP
          ENDIF
        ENDIF
      ENDIF

!*       2.2  Now determine which nodes will be responsible for
!             performing output using a simple modulo function


      DO J=1,ISHMAX
        IGRIBIOSH(5,J) = MOD(J-1,ISTROUT)+1
      ENDDO
      
      IF(.NOT.LFDBOP .AND. ISHMAX.GT.0 ) THEN      

!      Open output file

        IF (LTRREF) THEN
          CLR1 = CFNRF(1:5)
          CLR2 = CFNRF(6:9)
          IF (NSTEP.LT.0) THEN
            WRITE(CLFNRF,'(A5,A4,I7.6)') CLR1,CLR2,NSTEP
          ELSE
            IF (LINC) THEN
              IINC = NINT(REAL(NSTEP)*TSTEP/3600.)
            ELSE
              IINC = NSTEP
            ENDIF
            WRITE(CLFNRF,'(A5,A4,''+'',I6.6)') CLR1,CLR2,IINC
          ENDIF
          CLFNSH=CLFNRF
            
        ELSEIF(LTWANA) THEN

          CLFANA = CFNAN
          IF (NSTEP.LT.0) THEN
            CLFANA(10:10) = '-'
            IINC = ABS(NSTEP)
          ELSEIF (NCONF/100.EQ.1) THEN
            IMTS = NINT(REAL(NSTEP)*TSTEP/60.)
            IINC = (IMTS/60)*100+MOD(IMTS,60)
          ELSE
            IINC = NSTEP
          ENDIF
          WRITE(CLFANA(7:9),'(I3.3)') NSIM4D
          WRITE(CLFANA(11:),'(I6.6)') IINC
          CLFNSH=CLFANA
          
        ELSEIF(LTWINC) THEN

          CLFINC = CFNIN
          IMTS = NINT(REAL(NSTEP)*TSTEP/60.)
          IINC = (IMTS/60)*100+MOD(IMTS,60)
          WRITE(CLFINC(7:9),'(I3.3)') NSIM4D
          WRITE(CLFINC(11:),'(I6.6)') IINC
          CLFNSH=CLFINC
          
        ELSEIF(LTWGRA) THEN

          CLFGRA = CFNGR
          IF (NSTEP.LT.0) THEN
            CLFGRA(10:10) = '-'
            IINC = ABS(NSTEP)
          ELSEIF (NCONF/100.EQ.1) THEN
            IMTS = NINT(REAL(NSTEP)*TSTEP/60.)
            IINC = (IMTS/60)*100+MOD(IMTS,60)
          ELSEIF (IABS(NCONF)/100.EQ.8) THEN
            CLFGRA(10:10) = '-'
            IINC = NSTOP-NSTEP
          ELSE
            IINC = NSTEP
          ENDIF
          WRITE(CLFGRA(7:9),'(I3.3)') NSIM4D
          WRITE(CLFGRA(11:),'(I6.6)') IINC
          CLFNSH=CLFGRA
          
        ELSEIF(LMADIA) THEN

          CLFDEP = CFNDEP
          IF (NSTEP.LT.0) THEN
            CLFDEP(10:10) = '-'
            IINC = ABS(NSTEP)
          ELSEIF (NCONF/100.EQ.1) THEN
            IMTS = NINT(REAL(NSTEP)*TSTEP/60.)
            IINC = (IMTS/60)*100+MOD(IMTS,60)
          ELSE
            IINC = NSTEP
          ENDIF
          WRITE(CLFDEP(7:9),'(I3.3)') NSIM4D
          WRITE(CLFDEP(11:),'(I6.6)') IINC
          CLFNSH=CLFDEP
          
        ELSEIF(LTWBGV) THEN

          CLFBGV = CFNBGV
          WRITE(CLFBGV(7:),'(I3.3)') MBGVEC
          CLFNSH=CLFBGV
          
        ELSEIF(LTWCGL) THEN
          
          CLFCGL = CFNCGL
          WRITE(CLFCGL(7:),'(I3.3)') MCGLVEC
          CLFNSH=CLFCGL
          
        ELSE
          
          CLFNSH=' '
          CLFNSH(1:NLPATH+4) = CFNSH(1:NLPATH+4)
          IF (NSTEP.LT.0) THEN
            WRITE(CLFNSH(NLPATH+5:),'(I5.4)') NSTEP
          ELSE
            IF (LINC) THEN
              IINC = NINT(REAL(NSTEP)*TSTEP/3600.)
            ELSE
              IINC = NSTEP
            ENDIF
            WRITE(CLFNSH(NLPATH+5:),'("+",I6.6)') IINC
          ENDIF
        ENDIF
        
        IF( .NOT.LSPLITOUT .AND. MYPROC.EQ.1 )THEN
          CALL PBOPEN(IUSH,CLFNSH,CLMODE,IERR)
          IF( IERR.NE.0 )THEN
            WRITE(NULERR,'(A,1X,A,I4)')
     &       ' WRMLFP: SH ERROR ON PBOPEN.1 ',CLFNSH,IERR
            CALL ABOR1(' WRMLFP: SH ERROR ON PBOPEN.1 CALL')
          ENDIF
        ENDIF

      ENDIF


! For each of the spectral fields contained in my processor, send them
! to the respective output processor

      ILEVLC = NUMLL(MYSETB)
      
      IF( LSPLITOUT )THEN
        IF( NFLDOUT.EQ.0 )THEN
          IFLDOUT = ISHMAX
        ELSE
          IFLDOUT = MIN(NFLDOUT,ISHMAX)
        ENDIF
        IF( NPROC.EQ.1 )THEN
          IFLDOUT = 1
        ENDIF
      ELSE
        IFLDOUT = 1
      ENDIF
      IFLDOUT=MAX(IFLDOUT,1)

      DO JFLOOP=1,ISHMAX,IFLDOUT
        
        DO JF=JFLOOP,MIN(ISHMAX,JFLOOP+IFLDOUT-1)
          IPARAM = IGRIBIOSH(1,JF)
          ILEVEL = IGRIBIOSH(2,JF)
          IBSET  = IGRIBIOSH(3,JF)
          ILOCLV = IGRIBIOSH(4,JF)
          ITYPE  = IGRIBIOSH(6,JF)
          IPTFLD = IGRIBIOSH(7,JF)
          
          IF( ITYPE.EQ.1 ) THEN
            ZPTRFLD(1:ISPEC2)=SPAFP(IPTFLD+ILOCLV-1,1:ISPEC2)
            IF (LFPNORM) THEN 
              ZMEAN=ZSA(IPTFLD+ILOCLV-1)
            ENDIF
            LLUPPER=LLDYN.AND.((IPTFLD+ILOCLV-1).LE.NSPAFPL-ISPA2L)
          ELSEIF( ITYPE.EQ.2 ) THEN
            ZPTRFLD(1:ISPEC2)=SPDFP(IPTFLD+ILOCLV-1,1:ISPEC2)
            IF (LFPNORM) THEN 
              ZMEAN=ZSD(IPTFLD+ILOCLV-1)
            ENDIF
            LLUPPER=.TRUE.
          ELSE
            CALL ABOR1(' UNKNOWN FIELD TYPE')
          ENDIF
          
          LLSURF=LLDYN.AND..NOT.LLUPPER
          
          IF (LFPNORM) THEN
            IF (LLUPPER) THEN
              WRITE(NULOUT,FMT='(1X, A1,I5.5,I3.3,'' : '',E21.15)')
     &         CLP,ILEVEL,IPARAM,ZMEAN
            ELSEIF(LLSURF) THEN
              WRITE(NULOUT,FMT='(1X, I3.3,'' : '',E21.15)')
     &         IPARAM,ZMEAN
            ENDIF
          ENDIF

!     Fill send buffer

          IF( IBSET.EQ.MYSETB )THEN
            DO J=1,ISPEC2
              ZFPDAT1(J)=ZPTRFLD(J)
            ENDDO

!     Send data 

            IF( ISPEC2.GT.0 .AND. NPROC.GT.1 ) THEN
              ISND = IGRIBIOSH(5,JF)
              ITAG = MTAGDISTSP+(IPARAM*NFPLEV+ILEVEL)*NPROC+MYPROC
              IF( NPROC.GT.1 )THEN
                CALL MPE_SEND(ZFPDAT1,ISPEC2,MREALT,NPRCIDS(ISND),
     &           ITAG,0,0,0,IERR)
                IF( IERR.LT.0 )THEN
                  CALL ABOR1(' WRMLFP : SH ERROR IN MPE_SEND')
                ENDIF
              ENDIF
            ENDIF
          ENDIF
        ENDDO

! For those spectral fields my processor is assigned to output,
! gather the field from the required processors, and then output.

        DO JF=JFLOOP,MIN(ISHMAX,JFLOOP+IFLDOUT-1)
          IF( IGRIBIOSH(5,JF).EQ.MYPROC )THEN
            IPARAM = IGRIBIOSH(1,JF)
            ILEVEL = IGRIBIOSH(2,JF)
            IBSET  = IGRIBIOSH(3,JF)
            IPARAMO=IPARAM
            ILEVELO=ILEVEL

! In case of 2-D model, LNSP contains Z and is output'ed as
! Z, model level 2
            IF(NFPLEV.EQ.1.AND.IPARAM.EQ.NGRBLNSP) THEN
              IPARAM=NGRBZ
              ILEVEL=2
            ENDIF           
            IF(.NOT.LFDBOP) THEN      

!      Open output file

              IF( LSPLITOUT )THEN
                IFNLEN=INDEX(CLFNSH,' ')-1
                WRITE(CLSHXTRA,'(A,I3.3,A,I2.2)')
     &           '.',IPARAM,'.',ILEVEL
                CLFLNAM=CLFNSH(1:IFNLEN)//CLSHXTRA
                CALL PBOPEN(IUSH,CLFLNAM,CLMODE,IERR)
                IF( IERR.NE.0 )THEN
                  WRITE(NULERR,'(A,1X,A,I4)')
     &             ' WRMLFP: SH ERROR ON PBOPEN.2 ',CLFLNAM,IERR
                  CALL ABOR1(' WRMLFP: SH ERROR ON PBOPEN.2 CALL')
                ENDIF
              ENDIF
            ENDIF

!      Receive spectral field

            DO JA=1,NPROCA
              ILEN = NPOSSP(JA+1)-NPOSSP(JA)
              IF( ILEN.GT.0 .AND. NPROC.GT.1 ) THEN
                IRCV = (IBSET-1) * NPROCA + JA
                ITAG = MTAGDISTSP+(IPARAMO*NFPLEV+ILEVELO)*NPROC+IRCV
                CALL MPE_RECV(ZFPDAT1(NPOSSP(JA)),ILEN,MREALT,
     &           NPRCIDS(IRCV),ITAG,0,0,
     &           0,ILENR,ISENDER,ITAGR,IERR)
                IF( IERR.LT.0 )THEN
                  CALL ABOR1(' WRMLFP : SH ERROR IN MPE_RECV')
                ENDIF
              ENDIF
            ENDDO

!     Reorder spectral field into required grib format

            DO J=1,ISPEC2G
              ZFPDAT(J) = 0.
            ENDDO
            II = 0
            DO JM=0,NFPMAX(1)
              IPROCA = NPROCM(JM)
              DO JN=JM,NFPMAX(1)
                ISP = NDIM0G(JM)+(JN-JM)*2
                II = II+1
                ZFPDAT(II) = ZFPDAT1(ISP)
                ISP = ISP+1
                II = II+1
                IF(JM.NE.0) THEN
                  ZFPDAT(II) = ZFPDAT1(ISP)
                ELSE
                  ZFPDAT(II) = 0.0
                ENDIF
              ENDDO
            ENDDO

!      Write out field

            CALL MODMSEC(IPARAM,ILEVEL,'SH','ML',ZFPDAT)
            CALL GRIBEX(MSEC0,MSEC1,MSEC2SPM,SSEC2,MSEC3,SSEC3,MSEC4,
     &       ZFPDAT,ILENF,IGRIB,ILENF,IWORD,'C',IERR)
            IF (IERR.GT.0) THEN
              WRITE(NULERR,'(A,I3)')
     &         ' RETURN CODE FOR GRIBEX ',IERR
              CALL ABOR1(' PB IN WRMLFP (GRIBEX) ') 
            ENDIF
            IF(LFDBOP) THEN
              WRITE(CLPAR,'(I3.3)') MSEC1(6)
              ISTAT = ISETVALFDB(NFDBREF,'parameter',CLPAR)
              WRITE(CLEVEL,'(I4.4)') MSEC1(8)
              ISTAT = ISETVALFDB(NFDBREF,'level',CLEVEL)
              ISTAT = IWRITEFDB(NFDBREF,IGRIB,IWORD)
              IF(ISTAT.NE.0) THEN
                WRITE(NULERR,'(A,I4)') ' IWRITEFDB RETURNS ',ISTAT
                CALL ABOR1('WRMLFP: WRITEFDB')
              ENDIF   
            ELSE
              CALL PBWRITE(IUSH,IGRIB,IWORD*NINTLEN,IERR)
              IF( IERR.LT.0 )THEN
                WRITE(NULERR,'(A,I4)') ' PBWRITE RETURNS ',IERR
                CALL ABOR1(' WRMLFP: SH ERROR ON PBWRITE CALL')
              ENDIF
              IF( LSPLITOUT )THEN
                CALL PBCLOSE(IUSH,IERR)
                IF( IERR.NE.0 )THEN
                  CALL ABOR1(' WRMLFP: SH ERROR ON PBCLOSE.1 CALL')
                ENDIF
              ENDIF
            ENDIF
          ENDIF
        ENDDO

! Before going around again and sending more fields lets wait till
! all the processor are ready, in particular those that had to do
! output

        IF( NPROC.GT.1 )THEN
          CALL MPE_BARRIER(IERR)
          IF( IERR.NE.0 )THEN
            CALL ABOR1(' WRMLFP: SH ERROR IN MPE_BARRIER')
          ENDIF
        ENDIF
        
      ENDDO
      
      IF( .NOT.LFDBOP ) THEN
        IF( .NOT.LSPLITOUT .AND. MYPROC.EQ.1 .AND. ISHMAX.GT.0 )THEN
          CALL PBCLOSE(IUSH,IERR)
          IF( IERR.NE.0 )THEN
            CALL ABOR1(' WRMLFP: SH ERROR ON PBCLOSE.2 CALL')
          ENDIF
        ENDIF
      ENDIF

!      -----------------------------------------------------------

!*       2.7   CODE AND WRITE OUT TIDAL FILE (IN PSEUDO-GRIB)

      IGRIBCD = NGRBAT
      IF(ISRCHEQ(NFP2DF,MFP2DF,1,IGRIBCD).LE.NFP2DF) THEN

!*       2.7.1   MESSAGE PASSING VERSION : GATHER TIDAL WAVE CONTRIBUTIONS ON
!                ONE PE. THIS PE WILL WRITE OUT THE COMPLETE TIDAL FILE

        IF (LNMIRQ.AND.LEXTIDE.AND.LMESSP.AND.NPROC.GT.1) THEN
          CALL COMTIDE(TIDE,-1)
        ENDIF
        LLWRITETIDAL=.NOT.LMESSP.OR.
     &   (LMESSP.AND.NPROCM(1).EQ.MYSETA.AND.NVMODIST(1,MYSETB).EQ.1)
        IF(LNMIRQ.AND.LEXTIDE.AND.LLWRITETIDAL) THEN

          CLBL0 = 'TIDE'

          IBLO1(1) = 98
          IBLO1(2) = 255
          IBLO1(3) = 255
          IBLO1(4) = 0
          IBLO1(5) = IGRIBCD
          IBLO1(6) = 255
          IBLO1(7) = 255
          IBLO1(8) = 255
          IYEARTD  = MOD(NCCAA(NINDAT),100)
          IMONTHTD = NMM(NINDAT)
          IDAYTD   = NDD(NINDAT)
          IHOURTD  = NCTH(NSSSSS+600)
          IBLO1(9) = IYEARTD
          IBLO1(10)= IMONTHTD
          IBLO1(11)= IDAYTD
          IBLO1(12)= IHOURTD
          IBLO1(13)= 0
          IBLO1(14)= 1
          IBLO1(15)= 0
          IBLO1(16)= 0
          IBLO1(17)= 0
          IBLO1(18)= 0

          DO J=1,30
            IDDR(J)=0
          ENDDO
          IDDR(1)  = 30
          IDDR(2)  = 30
!     "IFS" tidal file indicator:
          IDDR(3)  = 1994
          IDDR(9)  = IHOURTD*10000
          IDDR(10) = NAMD(NINDAT)
          IDDR(11) = IDDR(9)
          IDDR(12) = IDDR(10)
          IDDR(15) = 1
          IDDR(16) = 1         
          IDDR(17) = 30
          IDDR(19) = NVMODT
          IDDR(20) = 2*(NTIDL+1)
          IDDR(21) = NTIDMAX
          IDDR(18) = 4*IDDR(19)*IDDR(20)*IDDR(21)

          ILENCH = 0
          ILENLO = 0
          ILENIN = 30
          ILENRE = NVMODT*8*(NTIDL+1)*(4*NTIDMAX-1)

          IBYTE  = 3
          IBIT   = NINTLEN*8
          IROUND = 1
          IDIM   = 2*ISPEC2G
          IRSERV = 120
          CALL CODEPS(CLBL0,CLDATA,ILENCH,TIDE(1,1,2),ILENRE,IDDR,
     &     ILENIN,IBYTE,LLDAT,ILENLO,IBLO1,IGRIB,IDIM,
     &     IRSERV,IBIT,IWORD,IROUND,IERR)
          IF(LFDBOP) THEN
            WRITE(CLPAR,'(I3.3)') IBLO1(5)
            ISTAT = ISETVALFDB(NFDBREF,'parameter',CLPAR)
            WRITE(CLEVEL,'(I4.4)') 1
            ISTAT = ISETVALFDB(NFDBREF,'level',CLEVEL)
            ISTAT = IWRITEFDB(NFDBREF,IGRIB,IWORD)
            IF(ISTAT.NE.0) THEN
              WRITE(NULERR,'(A,I4)') ' IWRITEFDB RETURNS ',ISTAT
              CALL ABOR1('WRMLFP 2.7')
            ENDIF   
          ENDIF
        ELSE
          WRITE(NULOUT,'(A)')
     &     ' P.P. OF TIDAL FIELD REQUESTED BUT NOT AVAILABLE !!!'
        ENDIF   
      ENDIF

!      -----------------------------------------------------------
!*           write spectral gribheader in output-resolution 
!            in preparation of LFPART2

      IF( LFPSPEC.AND..NOT.LFPART2 ) THEN
        IF( MYPROC.EQ.1 ) THEN
          ILEN=INDEX(CFNPL,' ')-1
          CLFPFN2='SH'//CFNPL(3:ILEN)
          CALL PBOPEN(IULFP2,CLFPFN2,'w',IRET)
          IF (IRET.LT.0) THEN
            WRITE(NULERR,'(''ERROR OPENING FILE'',A16)')
     &           CLFPFN2,IRET  
            CALL ABOR1('WRMLFP')
          ENDIF
     
          DO JI=1,ILENF
            ZFPDAT(JI) = 1.0
          ENDDO
          CALL MODMSEC(NGRBT,1,'SH','ML',ZFPDAT)
          CALL GRIBEX(MSEC0,MSEC1,MSEC2SPM,SSEC2,MSEC3,SSEC3,MSEC4,
     &                ZFPDAT,ILENF,IGRIB,ILENF,IWORD,'C',IERR)
          IF (IERR.GT.0) THEN
            WRITE(NULERR,'(A,I3)')
     &       ' RETURN CODE FOR GRIBEX ',IERR
            CALL ABOR1(' PB IN WRMLFP (GRIBEX) ') 
          ENDIF

          CALL PBWRITE(IULFP2,IGRIB,IWORD*NINTLEN,IERR)
          IF (IERR.LT.0) THEN
            WRITE(NULERR,'(A,I3)')
     &       ' RETURN CODE FOR PBWRITE',IERR
            CALL ABOR1('WRMLFP: PBWRITE ')
          ENDIF

          CALL PBCLOSE(IULFP2,IERR)
          IF( IERR.NE.0 )THEN
            CALL ABOR1(' WRMLFP: SH ERROR ON PBCLOSE')
          ENDIF

          WRITE(NULOUT,*) ' SH GRIBHEADER WRITTEN '      
        ENDIF
      ENDIF

!      -----------------------------------------------------------
!*           write gridpoint gribheader in output-resolution 
!            in preparation of LFPART2

      IF( LFPSPEC.AND..NOT.LFPART2 ) THEN
        IF( MYPROC.EQ.1 ) THEN
          ILEN=INDEX(CFNPL,' ')-1
          CLFPFN2='GG'//CFNPL(3:ILEN)
          CALL PBOPEN(IULFP2,CLFPFN2,'w',IRET)
          IF (IRET.LT.0) THEN
            WRITE(NULERR,'(''ERROR OPENING FILE'',A16)')
     &           CLFPFN2,IRET  
            CALL ABOR1('WRMLFP')
          ENDIF
     
          DO JI=1,ILENG
            ZBUF(JI) = 1.0
          ENDDO

          CALL MODMSEC(NGRBT,1,'GG','ML',ZBUF)
          CALL GRIBEX(MSEC0,MSEC1,MSEC2GG,SSEC2,MSEC3,SSEC3,MSEC4,
     &                ZBUF,ILENG,IGRIG,ILENG,IWORD,'C',IERR)
          
          IF (IERR.GT.0) THEN
            WRITE(NULERR,'(A,I3)')
     &       ' RETURN CODE FOR GRIBEX ',IERR
            CALL ABOR1(' PB IN WRMLFP (GRIBEX) ') 
          ENDIF

          CALL PBWRITE(IULFP2,IGRIG,IWORD*NINTLEN,IERR)
          IF (IERR.LT.0) THEN
            WRITE(NULERR,'(A,I3)')
     &       ' RETURN CODE FOR PBWRITE',IERR
            CALL ABOR1('WRMLFP: PBWRITE ')
          ENDIF

          CALL PBCLOSE(IULFP2,IERR)
          IF( IERR.NE.0 )THEN
            CALL ABOR1(' WRMLFP: GG ERROR ON PBCLOSE')
          ENDIF
          
          WRITE(NULOUT,*) ' GG GRIBHEADER WRITTEN '      
        ENDIF
      ENDIF

!      -----------------------------------------------------------

!*       4.0   WRITE OUT SURFACE GRID POINT FIELDS
!              -----------------------------------


      IF ( LLPHY.AND..NOT.(LTWBGV.OR.LTWCGL).AND.
     &    (LMPHYS.OR.LEPHYS).OR.LOBSC1.OR.
     &      NCONF.EQ.151.OR.NCONF.EQ.131.OR.NCONF.EQ.101 ) THEN

        IF(LFDBOP) THEN
          ISTAT = ISETVALFDB(NFDBREF,'repr','gg')
          ISTAT = ISETVALFDB(NFDBREF,'levt','s')
        ENDIF


!*       4.1   COPY FROM NPROMA FORMAT TO FIELD FORMAT


        IPT     = 0
        IGGMAX=0
        IMAXFLD=NPHYFPB+NCFUFPB+NXFUFPB
! assumed IMAXFLD=NPHYFPB as fluxes also in NPHYFPB for ECMWF
        DO JFLD=1,IMAXFLD

          IFLD=NFLDFPP(JFLD)
          
          LLPAR=NPHYFPB.GT.0.AND.JFLD.GT.0.AND.JFLD.LE.NPHYFPB
          LLCFU=NCFUFPB.GT.0.AND.
     &     JFLD.GT.NPHYFPB.AND.JFLD.LE.NPHYFPB+NCFUFPB
          LLXFU=NXFUFPB.GT.0.AND.
     &     JFLD.GT.NPHYFPB+NCFUFPB.AND.
     &     JFLD.LE.NPHYFPB+NCFUFPB+NXFUFPB

          IF( LLPAR ) THEN
            ICODE = MNAMPDS(IFLD)
            IPOS  = ISRCHEQ(NFPPHY,MFPPHY,1,ICODE)
            IF( IPOS.LE.NFPPHY ) THEN
              IGGMAX = IGGMAX+1
              IGRIBIOGG(1,IGGMAX) = ICODE
              IGRIBIOGG(3,IGGMAX) = 0
! skip writing out as this is done in lagged mode ...
              IF((ICODE.EQ.NGRBTCC ).OR.(ICODE.EQ.NGRB10U ).OR.
     &         (ICODE.EQ.NGRB10V ).OR.(ICODE.EQ.NGRB2T  ).OR.
     &         (ICODE.EQ.NGRB2D  ).OR.(ICODE.EQ.NGRBCCC ).OR.
     &         (ICODE.EQ.NGRBLCC ).OR.(ICODE.EQ.NGRBMCC ).OR.
     &         (ICODE.EQ.NGRBHCC ).OR.
     &         (ICODE.EQ.NGRBIEWS).OR.(ICODE.EQ.NGRBINSS).OR.
     &         (ICODE.EQ.NGRBISHF).OR.(ICODE.EQ.NGRBIE  ).OR.
     &         (ICODE.EQ.NGRBBV  ).OR.(ICODE.EQ.NGRBFAL ).OR.
     &         (ICODE.EQ.NGRBMSL ).OR.(ICODE.EQ.NGRBFSR ).OR.
     &         (ICODE.EQ.NGRBFLSR).OR.(ICODE.EQ.NGRBTCW ).OR.
     &         (ICODE.EQ.NGRBTCWV).OR.(ICODE.EQ.NGRBTCO3).OR.
     &         (ICODE.EQ.NGRB149).OR.(ICODE.EQ.NGRB150).OR.
     &         (ICODE.EQ.NGRB153).OR.(ICODE.EQ.NGRB154).OR.
     &         (ICODE.EQ.NGRB159).OR.(ICODE.EQ.NGRB194).OR.
     &         (ICODE.EQ.NGRB241).OR.(ICODE.EQ.NGRB242).OR.
     &         (ICODE.EQ.NGRB249).OR.(ICODE.EQ.NGRB189).OR.
     &         (ICODE.LE.119)) THEN
                IGRIBIOGG(3,IGGMAX) = 1
              ENDIF

              IF( LFPSPEC.AND..NOT.LFPART2 ) THEN
! skip writing out of climate fields
                IF((ICODE.EQ.NGRBSDOR).OR.(ICODE.EQ.NGRBISOR).OR.
     &             (ICODE.EQ.NGRBANOR).OR.(ICODE.EQ.NGRBSLOR).OR.
     &             (ICODE.EQ.NGRBLSM).OR.(ICODE.EQ.NGRBSR).OR.
     &             (ICODE.EQ.NGRBAL).OR.(ICODE.EQ.NGRBVEG).OR.
     &             (ICODE.EQ.NGRBLSRH)) THEN
                  IGRIBIOGG(3,IGGMAX) = 1
                ENDIF
              ENDIF
  
              IFLDPT(IGGMAX) = JFLD
              IFLDGB(IGGMAX) = ICODE   
            ELSE
              WRITE(NULOUT,'(A,I3.3)')
     &         ' FIELD IN BUFFER BUT PP NOT REQUESTED ...',ICODE           
            ENDIF
          ENDIF
          
        ENDDO

! Now determine which nodes will be responsible for performing output
! using a simple modulo function

        DO J=1,IGGMAX
          IGRIBIOGG(2,J) = MOD(J-1,ISTROUT)+1
        ENDDO

        IJUMP = MIN(NFPRGPL,NFPROMAL)

        IF(.NOT.LFDBOP .AND. IGGMAX.GT.0 ) THEN
          CLFNGG = ' '
          CLR1 = CFNGG(1:5)
          CLR2 = CFNGG(6:9)
          CLR3 = 'ICMFP'
          IF (LINC) THEN
            IINC = NINT(REAL(NSTEP)*TSTEP/3600.)
          ELSE
            IINC = NSTEP
          ENDIF
          IF (NSTEP.LT.0) THEN
            IF( LFPSPEC.AND..NOT.LFPART2 ) THEN
              WRITE(CLFNGG,'(A5,A4,I5.4)') CLR3,CLR2,NSTEP
            ELSE
              WRITE(CLFNGG,'(A5,A4,I5.4)') CLR1,CLR2,NSTEP
            ENDIF
          ELSE
            IF( LFPSPEC.AND..NOT.LFPART2 ) THEN
              WRITE(CLFNGG,'(A5,A4,''+'',I6.6)') CLR3,CLR2,IINC
            ELSE
              WRITE(CLFNGG,'(A5,A4,''+'',I6.6)') CLR1,CLR2,IINC
            ENDIF
          ENDIF
          IF( .NOT.LSPLITOUT .AND. MYPROC.EQ.1 )THEN
            IF( LFPSPEC.AND..NOT.LFPART2 ) THEN
              CALL PBOPEN(IUNITGG,CLFNGG,CLMODE,IERR)
              IF( IERR.NE.0 )THEN
                WRITE(NULERR,'(2A,I6)')
     &           ' WRMLFP: GG ERROR ON PBOPEN.1 CALL ',CLFNGG,IERR
                CALL ABOR1(' WRMLFP: GG ERROR ON PBOPEN.1 CALL')
              ENDIF
            ELSE
              CALL PBOPEN(IUGG,CLFNGG,CLMODE,IERR)
              IF( IERR.NE.0 )THEN
                WRITE(NULERR,'(2A,I6)')
     &           ' WRMLFP: GG ERROR ON PBOPEN.1 CALL ',CLFNGG,IERR
                CALL ABOR1(' WRMLFP: GG ERROR ON PBOPEN.1 CALL')
              ENDIF
            ENDIF
          ENDIF
        ENDIF

        IF( LSPLITOUT )THEN
          IF( NFLDOUT.EQ.0 )THEN
            IFLDOUT = IGGMAX
          ELSE
            IFLDOUT = MIN(NFLDOUT,IGGMAX)
          ENDIF
          IF( NPROC.EQ.1 )THEN
            IFLDOUT = 1
          ENDIF
        ELSE
          IFLDOUT = 1
        ENDIF
        IFLDOUT=MAX(IFLDOUT,1)

        IFIELDST = IPT
        IFLDSCH  = NFPXFLD
        ICHUNKS  = (IFIELDST-1)/IFLDSCH+1

        DO JFLOOP=1,IGGMAX,IFLDOUT

! Send my part of each of the grid point fields to the respective
! output processor

          DO JF=JFLOOP,MIN(IGGMAX,JFLOOP+IFLDOUT-1)
            IGRIBCD = IGRIBIOGG(1,JF)
            IF( IGRIBIOGG(3,JF).NE.1 ) THEN
              IF(LMESSP) THEN
                II=0
                DO IST=1,NFPRGPL,IJUMP
                  IEND  = MIN(IST+IJUMP-1,NFPRGPL)
                  ISKIP = IEND-IST+1
                  DO J=IST,IEND
                    ZREAL(J) = 
     &               GPFPBUF(II*IJUMP+(IFLDPT(JF)-1)*ISKIP+J-IST+1)
                  ENDDO  
                  II = II+NFPPHYB
                ENDDO
              ELSE
                IBF = JF
                IEF = JF
                INF = 1
                IST = 0
                
                CALL EXTFPF(INF,INF,NFPPHYB,NIOFPP,NIOBFFPP,NBLIOFPP,
     &           LIOFPP,GPFPBUF,NLENPFPBL,NSTAPFPB,IFLDPT,IBF,NPCKFFPP,
     &           NEXPBFPP,ZREAL,NFPD1,1,.TRUE.)
              ENDIF       

!*       4.2   SCALINGS FOR ECMWF MARS ARCHIVING

              ZD1 = 0.07
              ZD2 = 0.21
              ZD3 = 0.72
              ZD4 = 1.89
              IF = JF
              IF    (IFLDGB(IF).EQ.NGRBSWL1 ) THEN
                ZSCALE = 1.0E-3
              ELSEIF(IFLDGB(IF).EQ.NGRBSD  ) THEN
                ZSCALE = 1.0E-3
              ELSEIF(IFLDGB(IF).EQ.NGRBLSP ) THEN
                ZSCALE = 1.0E-3
              ELSEIF(IFLDGB(IF).EQ.NGRBCP  ) THEN
                ZSCALE = 1.0E-3
              ELSEIF(IFLDGB(IF).EQ.NGRBSF  ) THEN
                ZSCALE = 1.0E-3
              ELSEIF(IFLDGB(IF).EQ.NGRBSWL2) THEN
                ZSCALE = 1.0E-3*ZD1/ZD2
              ELSEIF(IFLDGB(IF).EQ.NGRBSR  ) THEN
                ZSCALE = 1./RG
              ELSEIF(IFLDGB(IF).EQ.NGRBE   ) THEN
                ZSCALE = 1.0E-3
              ELSEIF(IFLDGB(IF).EQ.NGRBSWL3) THEN
                ZSCALE = 1.0E-3*ZD1/ZD3
              ELSEIF(IFLDGB(IF).EQ.NGRBSRC ) THEN
                ZSCALE = 1.0E-3
              ELSEIF(IFLDGB(IF).EQ.NGRBRO  ) THEN
                ZSCALE = 1.0E-3
              ELSEIF(IFLDGB(IF).EQ.NGRBSWL4) THEN
                ZSCALE = 1.0E-3*ZD1/ZD4
              ELSEIF(IFLDGB(IF).EQ.NGRBCSF ) THEN
                ZSCALE = 1.0E-3
              ELSEIF(IFLDGB(IF).EQ.NGRBLSF ) THEN
                ZSCALE = 1.0E-3
              ELSEIF(IFLDGB(IF).EQ.NGRBFSR ) THEN
                ZSCALE = 1./RG
              ELSEIF(IFLDGB(IF).EQ.NGRBSDOR) THEN
                ZSCALE = 1./RG
              ELSE
                ZSCALE = 1.0
              ENDIF
              IF(ZSCALE.NE.1.0) THEN
                DO J=1,NFPRGPL
                  ZREAL(J) = ZREAL(J)*ZSCALE
                ENDDO  
              ENDIF
              
              CALL OSNDGPFFP(ZREAL,IGRIBCD,0,IGRIBIOGG(2,JF))
            ENDIF
          ENDDO

! For those grid point fields my processor is assigned to output,
! gather the field from all the processors, and then output.

          DO JF=JFLOOP,MIN(IGGMAX,JFLOOP+IFLDOUT-1)

            IF( IGRIBIOGG(2,JF).EQ.MYPROC )THEN

              IGRIBCD = IGRIBIOGG(1,JF)
              IF( IGRIBIOGG(3,JF).NE.1 ) THEN

                IF(.NOT.LFDBOP) THEN
                  IF( LSPLITOUT )THEN
                    IFNLEN=INDEX(CLFNGG,' ')-1
                    WRITE(CLGGXTRA,'(A,I3.3)') '.',IGRIBCD
                    CLFLNAM=CLFNGG(1:IFNLEN)//CLGGXTRA
                    CALL PBOPEN(IUGG,CLFLNAM,CLMODE,IERR)
                    IF( IERR.NE.0 )THEN
                      WRITE(NULERR,'(2A,I6)')
     &                 ' WRMLFP: GG ERROR ON PBOPEN.2 CALL ',CLFNGG,IERR
                      CALL ABOR1(' WRMLFP: GG ERROR ON PBOPEN.2 CALL')
                    ENDIF
                  ENDIF
                ENDIF

                CALL ORCVGPFFP(ZBUF,ZREAL,IGRIBCD,0)

!*       4.3   WRITE SURFACE FIELDS

                CALL MODMSEC(IGRIBCD,0,'GG','SFC',ZFPDAT)
                CALL GRIBEX(MSEC0,MSEC1,MSEC2GG,SSEC2,MSEC3,SSEC3,MSEC4,
     &           ZBUF,ILENG,IGRIG,ILENG,IWORD,'C',IERR)

                IF (IERR.GT.0) THEN
                  WRITE(NULERR,'(A,I3)')
     &             ' RETURN CODE FOR GRIBEX ',IERR
                  CALL ABOR1(' PB IN WRMLFP (GRIBEX) ') 
                ENDIF
                
                IF(LFDBOP) THEN
                  WRITE(CLPAR,'(I3.3)') MSEC1(6)
                  ISTAT = ISETVALFDB(NFDBREF,'parameter',CLPAR)
                  WRITE(CLEVEL,'(I4.4)') 0
                  ISTAT = ISETVALFDB(NFDBREF,'level',CLEVEL)
                  ISTAT = IWRITEFDB(NFDBREF,IGRIG,IWORD)
                  IF(ISTAT.NE.0) THEN
                    WRITE(NULERR,'(A,I4)') ' IWRITEFDB RETURNS ',ISTAT
                    CALL ABOR1('WRMLFP 4.3')
                  ENDIF   
                ELSE
                  IF( LFPSPEC.AND..NOT.LFPART2 ) THEN
! skip writing of orography here
                    IF( IGRIBCD.NE.NGRBZ ) THEN
                      CALL PBWRITE(IUNITGG,IGRIG,IWORD*NINTLEN,IERR)
                    ENDIF
                  ELSE
                    CALL PBWRITE(IUGG,IGRIG,IWORD*NINTLEN,IERR)
                  ENDIF
                  IF( IERR.LT.0 )THEN
                    CALL ABOR1(' WRMLFP: GG ERROR ON PBWRITE CALL')
                  ENDIF
                  IF( LSPLITOUT )THEN
                    CALL PBCLOSE(IUGG,IERR)
                    IF( IERR.NE.0 )THEN
                      CALL ABOR1(' WRMLFP: GG ERROR ON PBCLOSE.1 CALL')
                    ENDIF
                  ENDIF
                ENDIF
              ENDIF
            ENDIF
          ENDDO

! Before going around again and sending more fields lets wait till
! all the processor are ready, in particular those that had to do
! output

          IF( NPROC.GT.1 )THEN
            CALL MPE_BARRIER(IERR)
            IF( IERR.NE.0 )THEN
              CALL ABOR1(' WRMLFP: GG ERROR IN MPE_BARRIER')
            ENDIF
          ENDIF

        ENDDO

        IF( .NOT. LFDBOP ) THEN
          IF( .NOT.LSPLITOUT .AND. MYPROC.EQ.1 .AND. IGGMAX.GT.0 )THEN
            IF( LFPSPEC.AND..NOT.LFPART2 ) THEN
              CALL PBCLOSE(IUNITGG,IERR)
              IF( IERR.NE.0 )THEN
                CALL ABOR1(' WRMLFP: GG ERROR ON PBCLOSE.2 CALL')
              ENDIF
            ELSE
              CALL PBCLOSE(IUGG,IERR)
              IF( IERR.NE.0 )THEN
                CALL ABOR1(' WRMLFP: GG ERROR ON PBCLOSE.2 CALL')
              ENDIF
            ENDIF
          ENDIF
        ENDIF

      ENDIF  


!      -----------------------------------------------------------

!*       5.0   WRITE OUT UPPER AIR GRID POINT FIELDS
!              --------------------------------------
      IF( LSPLITOUT.OR.LFPART2 )THEN
        CLMODE = 'w'
      ELSE
        CLMODE = 'a'
      ENDIF

      IF (LLDYN.AND.(NFP3DF+NFP2DF).GT.0) THEN

        IF(LFDBOP) THEN
          ISTAT = ISETVALFDB(NFDBREF,'repr','gg')
          ISTAT = ISETVALFDB(NFDBREF,'levt','m')
        ENDIF


!*       5.1   COPY FROM NPROMA FORMAT TO FIELD FORMAT

        ILEV=0
        IF( CFPFMT.EQ.'GAUSS' ) THEN 
          ISPA2=NGT0FPL-NGT03FPL
          ISPA3=NSPAFPL-ISPA2
          IAUX2=NAUXFPL-NAUX3FPL
          IAUX3=NAUX3FPL
        ENDIF

        DO JFLD=1,IMAXFLD
          IF( CFPFMT.EQ.'GAUSS' ) THEN 
            LLUPPER=LLDYN.AND.
     &       ( (JFLD.LE.ISPA3+NSPDFPL).OR.
     &       (JFLD.GT.ISPA3+NSPDFPL+ISPA2.AND.
     &       JFLD.LE.ISPA3+NSPDFPL+ISPA2+IAUX3) )
            IFLD=NFLDFPL(JFLD)
          ELSE
            LLUPPER=(LLDYN.AND.JFLD.LE.NAUX3FPL)
            IFLD=NFLDFPXL(JFLD)
          ENDIF
          LLSURF=LLDYN.AND..NOT.LLUPPER

          IF( LLUPPER ) THEN
            ICODE = MNAM3DS(IFLD)
            IFLDPTU(JFLD) = JFLD
            IGRIBU (JFLD) = ICODE
            ISKIPU (JFLD) = 0
            IPOS  = ISRCHEQ(NFP3DF,MFP3DF,1,ICODE)
            IF(IPOS.GT.NFP3DF.AND..NOT.(LFPSPEC.AND..NOT.LFPART2)) THEN
              WRITE(NULOUT,'(A,I3.3)')
     &         ' FIELD IN BUFFER BUT PP NOT REQUESTED ...',ICODE
              ISKIPU(JFLD) = 1
              ILEV = 1
            ELSE
              IF( NFPLEV.GT.ILEV ) THEN
                ILEV=ILEV+1
              ELSE
                ILEV=1
              ENDIF
            ENDIF  
            ILEVELU(JFLD) = ILEV
          ELSE
            ICODE = MNAM2DS(IFLD)
            IF( ((ICODE.EQ.NGRBLNSP).OR.(ICODE.EQ.NGRBSP).OR.
     &          (ICODE.EQ.NGRBZ).OR.(ICODE.EQ.NGRBMSL).AND.LFIT2D).AND.
     &          .NOT.(LFPSPEC.AND..NOT.LFPART2) ) THEN
              WRITE(NULOUT,'(A,I3.3)')
     &         ' FIELD CONSIDERED SPECTRAL ONLY ... SKIPPED PAR=',ICODE
              ISKIPU(JFLD) = 1
            ELSE
              ISKIPU(JFLD) = 0
            ENDIF
            IFLDPTU(JFLD) = JFLD
            IGRIBU (JFLD) = ICODE
            ILEVELU(JFLD) = 0
          ENDIF
        ENDDO      

        IFIELDST = IMAXFLD
        IFLDSCH  = NFPXFLD
        ICHUNKS  = (IFIELDST-1)/IFLDSCH+1

        IF( CFPFMT.EQ.'GAUSS' ) THEN 
          IJUMP = MIN(NFPRGPL,NFPROMAL)
          IMAXPTS=NFPRGPL
        ELSE
          IJUMP = MIN(NGPTOT,NPROMA)
          IMAXPTS=NGPTOT
        ENDIF

! Now determine which nodes will be responsible for performing output
! using a simple modulo function
        DO J=1,IFIELDST
          ISENDU(J)=MOD(J-1,ISTROUT)+1
        ENDDO
         
        IF(.NOT.LFDBOP .AND. IFIELDST.GT.0 ) THEN
          CLFNGG = ' '
          CLR1 = CFNGG(1:5)
          CLR2 = CFNGG(6:9)
          CLR3 = 'ICMFP'
          CLR4 = 'ICMUA'
          IF (LINC) THEN
            IINC = NINT(REAL(NSTEP)*TSTEP/3600.)
          ELSE
            IINC = NSTEP
          ENDIF
          IF (NSTEP.LT.0) THEN
            IF( LFPSPEC.AND..NOT.LFPART2 ) THEN
              WRITE(CLFNGG,'(A5,A4,I5.4)') CLR3,CLR2,NSTEP
            ELSE
              WRITE(CLFNGG,'(A5,A4,I5.4)') CLR1,CLR2,NSTEP
            ENDIF
            IF( LFPART2 ) THEN
              WRITE(CLFNUA,'(A5,A4,I5.4)') CLR4,CLR2,NSTEP
            ENDIF            
          ELSE
            IF( LFPSPEC.AND..NOT.LFPART2 ) THEN
              WRITE(CLFNGG,'(A5,A4,''+'',I6.6)') CLR3,CLR2,IINC
            ELSE
              IF( .NOT.LFPART2 ) THEN
                WRITE(CLFNGG,'(A5,A4,''+'',I6.6)') CLR1,CLR2,IINC
              ELSE
                WRITE(CLFNUA,'(A5,A4,''+'',I6.6)') CLR4,CLR2,IINC
              ENDIF            
            ENDIF
          ENDIF
          IF( .NOT.LSPLITOUT .AND. MYPROC.EQ.1 )THEN
            IF( LFPSPEC.AND..NOT.LFPART2 ) THEN
              CALL PBOPEN(IUNITGG,CLFNGG,CLMODE,IERR)
              IF( IERR.NE.0 )THEN
                WRITE(NULERR,'(2A,I6)')
     &           ' WRMLFP: GG ERROR ON PBOPEN.1 CALL ',CLFNGG,IERR
                CALL ABOR1(' WRMLFP: GGU ERROR ON PBOPEN.1 CALL')
              ENDIF
            ELSE
              IF( .NOT.LFPART2 ) THEN
                CALL PBOPEN(IUGG,CLFNGG,CLMODE,IERR)
                IF( IERR.NE.0 )THEN
                  WRITE(NULERR,'(2A,I6)')
     &             ' WRMLFP: GG ERROR ON PBOPEN.1 CALL ',CLFNGG,IERR
                  CALL ABOR1(' WRMLFP: GGU ERROR ON PBOPEN.1 CALL')
                ENDIF
              ELSE
                CALL PBOPEN(IUAGG,CLFNUA,CLMODE,IERR)
                IF( IERR.NE.0 )THEN
                  WRITE(NULERR,'(2A,I6)')
     &             ' WRMLFP: UA ERROR ON PBOPEN CALL ',CLFNUA,IERR
                  CALL ABOR1(' WRMLFP: UA ERROR ON PBOPEN CALL')
                ENDIF 
              ENDIF
            ENDIF
          ENDIF
        ENDIF

        IF( LSPLITOUT )THEN
          IF( NFLDOUT.EQ.0 )THEN
            IFLDOUT=IFIELDST
          ELSE
            IFLDOUT=MIN(NFLDOUT,IFIELDST)
          ENDIF
          IF( NPROC.EQ.1 )THEN
            IFLDOUT=1
          ENDIF
        ELSE
          IFLDOUT = 1
        ENDIF          
        IFLDOUT=MAX(IFLDOUT,1)

!     Loop over all fields
        DO JFLOOP=1,IFIELDST,IFLDOUT

! Send my part of each of the grid point fields to the respective
! output processor

          DO JF=JFLOOP,MIN(IFIELDST,JFLOOP+IFLDOUT-1)
            IGRIBCD = IGRIBU(JF)
            ILEVEL  = ILEVELU(JF)
            IF( ISKIPU(JF).NE.1 ) THEN
              IF(LMESSP) THEN
                II=0
                DO IST=1,IMAXPTS,IJUMP
                  IEND=MIN(IST+IJUMP-1,IMAXPTS)
                  ISKIP=IEND-IST+1
                  DO J=IST,IEND
                    IF( CFPFMT.EQ.'GAUSS' ) THEN
                      ZREAL(J) = 
     &                 GDFPBUF(II*IJUMP+(IFLDPTU(JF)-1)*ISKIP+J-IST+1)
                    ELSE
                      ZREAL(J) = 
     &                 GAUXBUF(II*IJUMP+(IFLDPTU(JF)-1)*ISKIP+J-IST+1)
                    ENDIF
                  ENDDO  
                  II=II+IMAXDYFLD
                ENDDO
              ELSE
                IBF = JF
                IEF = JF
                INF = 1
                IST = 0

                IF( CFPFMT.EQ.'GAUSS' ) THEN
                  CALL EXTFPF(INF,INF,NFPDYNB,NIOFPD,NIOBFFPD,NBLIOFPD,
     &             LIOFPD,GDFPBUF,NLENDFPBL,NSTADFPB,IFLDPTU,IBF,
     &             NPCKFFPD,NEXPBFPD,ZREAL,NFPD1,1,.TRUE.)
                ELSE
                  CALL EXTGPF(INF,NFPAUXB,NIOGAUX,1,1,LIOGAUX,
     &             GAUXBUF,NLENAUXB,NSTAAUXB,IFLDPTU,IBF,NPCKFGX,
     &             NEXPBGX,ZREAL)
                ENDIF
              ENDIF       

              IF( CFPFMT.EQ.'GAUSS' ) THEN 
                CALL OSNDGPFFP(ZREAL,IGRIBCD,ILEVEL,ISENDU(JF))
              ELSE
                CALL OSNDGPF(ZREAL,IGRIBCD,ILEVEL,ISENDU(JF))
              ENDIF
            ENDIF
          ENDDO

! For those grid point fields my processor is assigned to output,
! gather the field from all the processors, and then output.

          DO JF=JFLOOP,MIN(IFIELDST,JFLOOP+IFLDOUT-1)

            IF( ISENDU(JF).EQ.MYPROC )THEN

              IGRIBCD = IGRIBU (JF)
              ILEVEL  = ILEVELU(JF)
              IF( ISKIPU(JF).NE.1 ) THEN
                IF(.NOT.LFDBOP) THEN
                  IF( LSPLITOUT )THEN
                    IFNLEN=INDEX(CLFNGG,' ')-1
                    WRITE(CLGGUXTRA,'(A,I3.3,A,I2.2)')
     &               '.',IGRIBCD,'.',ILEVEL
                    CLFLNAM=CLFNGG(1:IFNLEN)//CLGGUXTRA
                    CALL PBOPEN(IUGG,CLFLNAM,CLMODE,IERR)
                    IF( IERR.NE.0 )THEN
                      WRITE(NULERR,'(2A,I6)')
     &               ' WRMLFP: GG ERROR ON PBOPEN.2 CALL ',CLFlNAM,IERR
                      CALL ABOR1(' WRMLFP: GGU ERROR ON PBOPEN.2 CALL')
                    ENDIF
                  ENDIF
                ENDIF

                IF( CFPFMT.EQ.'GAUSS' ) THEN 
                  CALL ORCVGPFFP(ZBUF,ZREAL,IGRIBCD,ILEVEL)
                ELSE
                  CALL ORCVGPF(ZBUF,ZREAL,IGRIBCD,ILEVEL)
                ENDIF

!*       5.3   WRITE FIELDS

                CALL MODMSEC(IGRIBCD,ILEVEL,'GG','ML',ZFPDAT)
                CALL GRIBEX(MSEC0,MSEC1,MSEC2GG,SSEC2,MSEC3,SSEC3,MSEC4,
     &           ZBUF,ILENG,IGRIG,ILENG,IWORD,'C',IERR)

                IF (IERR.GT.0) THEN
                  WRITE(NULERR,'(A,I3)')
     &             ' RETURN CODE FOR GRIBEX ',IERR
                  CALL ABOR1(' PB IN WRMLFP (GRIBEX 2) ') 
                ENDIF
                IF(LFDBOP) THEN
                  WRITE(CLPAR,'(I3.3)') MSEC1(6)
                  ISTAT = ISETVALFDB(NFDBREF,'parameter',CLPAR)
                  WRITE(CLEVEL,'(I4.4)') ILEVEL
                  ISTAT = ISETVALFDB(NFDBREF,'level',CLEVEL)
                  ISTAT = IWRITEFDB(NFDBREF,IGRIG,IWORD)
                  IF(ISTAT.NE.0) THEN
                    WRITE(NULERR,'(A,I4)') ' IWRITEFDB RETURNS ',ISTAT
                    CALL ABOR1('WRMLFP 5.3')
                  ENDIF   
                ELSE
                  IF( LFPSPEC.AND..NOT.LFPART2 ) THEN
                    CALL PBWRITE(IUNITGG,IGRIG,IWORD*NINTLEN,IERR)
                  ELSE
                    IF( .NOT.LFPART2 ) THEN
                      CALL PBWRITE(IUGG,IGRIG,IWORD*NINTLEN,IERR)
                    ELSE
                      CALL PBWRITE(IUAGG,IGRIG,IWORD*NINTLEN,IERR)
                    ENDIF
                  ENDIF
                  IF( IERR.LT.0 )THEN
                    CALL ABOR1(' WRMLFP: GGU ERROR ON PBWRITE CALL')
                  ENDIF
                  IF( LSPLITOUT )THEN
                    CALL PBCLOSE(IUGG,IERR)
                    IF( IERR.NE.0 )THEN
                      CALL ABOR1(' WRMLFP: GGU ERROR ON PBCLOSE.1 CALL')
                    ENDIF
                  ENDIF
                ENDIF
              ENDIF
            ENDIF

          ENDDO

! Before going around again and sending more fields lets wait till
! all the processor are ready, in particular those that had to do
! output

          IF( NPROC.GT.1 )THEN
            CALL MPE_BARRIER(IERR)
            IF( IERR.NE.0 )THEN
              CALL ABOR1(' WRMLFP: GGU ERROR IN MPE_BARRIER')
            ENDIF
          ENDIF
! End of Lopp over all fields
        ENDDO


        IF( .NOT. LFDBOP ) THEN
          IF( .NOT.LSPLITOUT .AND. MYPROC.EQ.1 .AND. IFIELDST.GT.0 )THEN
            IF( LFPSPEC.AND..NOT.LFPART2 ) THEN
              CALL PBCLOSE(IUNITGG,IERR)
              IF( IERR.NE.0 )THEN
                CALL ABOR1(' WRMLFP: GGU ERROR ON PBCLOSE.2 CALL')
              ENDIF
            ELSE
              CALL PBCLOSE(IUGG,IERR)
              IF( IERR.NE.0 )THEN
                CALL ABOR1(' WRMLFP: GGU ERROR ON PBCLOSE.2 CALL')
              ENDIF            
            ENDIF
          ENDIF
        ENDIF

      ENDIF

!     ---------------------------------------------------------------

      IF (LLDYN.AND.(NFP3DF+NFP2DF).GT.0) THEN
        DEALLOCATE(IFLDPTU)
        DEALLOCATE(IGRIBU)
        DEALLOCATE(ILEVELU)
        DEALLOCATE(ISENDU)
        DEALLOCATE(ISKIPU)
        IF( LFITS ) THEN
          DEALLOCATE(IGRIBIOSH)
        ENDIF
      ENDIF

      IF (LLPHY.AND.(NFPPHY+NFPCFU+NFPXFU).GT.0) THEN
        DEALLOCATE(IFLDGB)
        DEALLOCATE(IFLDPT)
        DEALLOCATE(IGRIBIOGG)
      ENDIF      

      RETURN
      END SUBROUTINE WRMLFP

