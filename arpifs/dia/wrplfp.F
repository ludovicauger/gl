      SUBROUTINE WRPLFP(CDCONF)

!**** *WRPLFP*  - WRITES OUT THE PRESSURE LEVEL POST-PROCESSED FIELDS
!                  IN GRIB

!     PURPOSE.
!     --------
!        CODE IN GRIB FORMAT AND WRITE OUT, EITHER TO THE FDB OR TO A
!     FILE, THE PRESSURE LEVEL POST-PROCESSED FIELDS.

!**   INTERFACE.
!     ----------
!        *CALL* *WRPLFP(CDCONF)

!        EXPLICIT ARGUMENTS :     CDCONF - CONFIGURATION OF CALL
!        --------------------


!        IMPLICIT ARGUMENTS :      THE SPECTRAL ARRAY.
!        --------------------      the post-processed array(s)

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        NILS WEDI  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 97-02-20 (From WRPLPPG)
!       R. El Khatib 98-10-05 calling sequence to extfpf
!     ------------------------------------------------------------------

      USE YOMMSC   , ONLY : NINTLEN
      USE YOMMP    , ONLY : NPRCIDS  ,LSPLITOUT,MYPROC   ,MYSETV   ,
     &            NSTROUT  ,NFLDOUT  ,NPROCM   ,NUMLL    ,NPTRLL   ,
     &            NBSETSP
      USE YOMMPG   , ONLY : NPOSSP   ,NDIM0G
      USE YOMTAG   , ONLY : MTAGDISTSP
      USE YOMMPI   , ONLY : MREALT
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : CTYPE    ,NCONF    ,NPROC    ,NPRTRW   ,
     &            LFDBOP   ,LIOGAUX  ,LMESSP
      USE YOMCT3   , ONLY : NSTEP
      USE YOMDIM   , ONLY : NPROMA   ,NSMAX    ,NSPEC2   ,NUMP     ,
     &            LGPO3    ,LGPL     ,LGPI     ,LGPA     ,LSPQ     ,
     &            NFPAUXB  ,NFPSPA   ,NFPSPD   ,NFPDYNB
      USE YOMDYN   , ONLY : NLOSP    ,TSTEP
      USE YOMGRB   , ONLY : MSEC0    ,MSEC1    ,MSEC2SPP ,MSEC3    ,
     &            MSEC4    ,SSEC3    ,MSEC2GG  ,SSEC2    ,NTOTENS  ,
     &            NENSFNB  ,NGRBZ    ,NGRBT    ,NGRBU    ,NGRBV    ,
     &            NGRBQ    ,NGRBSP   ,NGRBW    ,NGRBVO   ,NGRBMSL  ,
     &            NGRBLNSP ,NGRBD    ,NGRBR    ,NGRBO3   ,NGRB207  ,
     &            NGRB208  ,NGRB209  ,NGRB210  ,NGRB211  ,NGRB212  ,
     &            NGRB213  ,NGRB214  ,NGRB215  ,NGRB216  ,NGRB217  ,
     &            NGRB218  ,NGRB219  ,NGRB220  ,NGRB221  ,NGRB222  ,
     &            NGRB223  ,NGRB224  ,NGRB225  ,NGRB226  ,NGRB227  ,
     &            NGRBCLWC ,NGRBCIWC ,NGRBCC
      USE YOMOP    , ONLY : CFNSH    ,CFNGG    ,CFNPL    ,LINC     ,
     &            NFDBREF  ,NLPATH
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
      USE YOMGEM   , ONLY : NLOEN    ,NGPTOT
      USE YOMIOS   , ONLY : NIOGAUX  ,NPCKFGX  ,NEXPBGX
      USE YOMAUXB  , ONLY : NLENAUXB ,GAUXBUF  ,NSTAAUXB
      USE YOMAFN   , ONLY : MNAM3DS  ,MNAM2DS
      USE YOMFPC   , ONLY : CFPFMT   ,MFP3DF   ,MFP2DF   ,RFP3P    ,
     &            NFP3DF   ,NFP2DF   ,LFIT2D   ,LFITP    ,LFPNORM
      USE YOMFPD   , ONLY : NLAT     ,NLON     ,NFPD1
      USE YOMFPG   , ONLY : NFPMAX   ,NFPLEV   ,NFPRGPL
      USE YOMFPIOS , ONLY : NIOFPD   ,NBLIOFPD ,NIOBFFPD ,NPCKFFPD ,
     &            NEXPBFPD ,NFPXFLD  ,LIOFPD
      USE YOMDFPB  , ONLY : NLENDFPBL,GDFPBUF  ,NSTADFPB
      USE YOMFP4L  , ONLY : NFLDFPL  ,NFLDAFPL ,NFLDDFPL ,NFLDFPXL ,
     &            NDYNFPL  ,NAUXFPL  ,NAUX3FPL ,NGT0FPL  ,NGT03FPL ,
     &            NSPAFPL  ,NSPDFPL
      USE YOM4FPOS , ONLY : NOFPP
      USE YOMFPSP  , ONLY : SPAFP    ,SPDFP
      USE YOMFPSC2 , ONLY : NFPROMAL

      IMPLICIT LOGICAL(L)
      PARAMETER(JPMAXFL=10)

! full-pos namelists


      CHARACTER*1 CDCONF
      CHARACTER CLFNSH*210,CLFLNAM*30
      CHARACTER CLFNGG*30,CLR1*5,CLR2*4
      CHARACTER CLDATE*8,CLTIME*2,CLENSFNB*3,CLSTEP*6,CLPAR*3,CLEVEL*4
      CHARACTER*1 CLMODE, CLP
      CHARACTER*9 CLXTRA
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
      INTEGER IGRIG(NLAT(1)*NLON(1))
      INTEGER ILMO(12)
      INTEGER IFNLEN

      REAL ZPTRFLD((NFPMAX(1)+1)*(NFPMAX(1)+2))
      INTEGER,ALLOCATABLE  :: IFLDPTU(:),IGRIBU(:),ILEVELU(:),ISENDU(:)
      INTEGER,ALLOCATABLE  :: ISKIPU(:)
      INTEGER,ALLOCATABLE  :: IGRIBIOSH(:,:)

#include "fcttim.h"

      INTERFACE
#include "extgpf.h"
      END INTERFACE            

!     ------------------------------------------------------------------

!*       1.    PREPARATIONS.
!              --------------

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
        IF( LFITP ) THEN
          ALLOCATE(IGRIBIOSH(7,NSPAFPL+NSPDFPL+1))
        ENDIF
      ENDIF

!*       1.1 PREPARE FDB      

      IF(LFDBOP) THEN
        IF(NTOTENS.GT.0) THEN
          ISTAT = ISETVALFDB(NFDBREF,'stream','enfo')
          WRITE(CLENSFNB,'(I3.3)') NENSFNB
          ISTAT = ISETVALFDB(NFDBREF,'ensemble',CLENSFNB)
        ENDIF   

        IF(CTYPE.EQ.'fg') THEN
          IDD = NDD(NINDAT)
          IMM = NMM(NINDAT)
          IYYYY = NCCAA(NINDAT)
          IHOUR1 = MOD(IHOUR+NCTH(NSSSSS),24)
          IF(IHOUR+NCTH(NSSSSS).GE.24) THEN
            CALL UPDCAL(IDD,IMM,IYYYY,1,ID1,IM1,IYYYY1,ILMO,NULOUT)
          ELSE
            ID1 = IDD
            IM1 = IMM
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
      LLO3   = .FALSE.
      LLIWC  = .FALSE.
      LLCLWC = .FALSE.
      LLCC   = .FALSE.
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

      IF((NSPAFPL+NSPDFPL).GT.0.AND.LFITP.AND.LLDYN.AND.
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

            IF(MNAM3DS(IFLD).EQ.NGRBT.AND..NOT.LLTEMP.AND.LLUPPER ) 
     &       THEN 
              LLTEMP = .TRUE.
              IT=JFLD
              ITTYPE=JSCAN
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
            IF(MNAM3DS(IFLD).EQ.NGRBW.AND..NOT.LLWWND.AND.LLUPPER ) THEN
              LLWWND = .TRUE.
              IVV=JFLD
              IVVTYPE=JSCAN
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
            IF(MNAM3DS(IFLD).EQ.NGRBZ.AND..NOT.LLGEOP.AND.LLUPPER ) THEN
              LLGEOP = .TRUE.
              IZ=JFLD
              IZTYPE=JSCAN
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

            IF(((MNAM2DS(IFLD).EQ.NGRBLNSP).OR.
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

!      -----------------------------------------------------------

!*       2.    WRITE SPECTRAL DATA ON PRESSURE LEVELS.
!              ---------------------------------------

      IF(LFDBOP.AND.LFITP.AND.(NSPAFPL+NSPDFPL).GT.0.AND.
     &    CFPFMT.EQ.'MODEL') THEN
        ISTAT = ISETVALFDB(NFDBREF,'repr','sh')
        ISTAT = ISETVALFDB(NFDBREF,'levt','p')
      ENDIF

!*       2.1   EXTRACT AND COPY SPECTRAL FIELDS
!              --------------------------------

      IF (LFPNORM.AND.(NSPAFPL+NSPDFPL).GT.0.AND.LFITP.AND.
     &    CFPFMT.EQ.'MODEL') THEN
        WRITE(NULOUT,FMT='(''FULL-POS SPNORMS'')')
        DO JN=0,NSMAX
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

      IF ((NSPAFPL+NSPDFPL).GT.0.AND.LFITP.AND.
     &    CFPFMT.EQ.'MODEL') THEN


! Build list of spectral fields to be output

! Initialise igribiosh data structure
!   1 - grib code
!   2 - level (used in file name)
!   3 - bset to send this field
!   4 - local level for sending bset
!   5 - processor directed to perform grib output

        ISHMAX = 0

!     GEOPOTENTIAL.

        IF (LLGEOP) THEN
          IPOS  = ISRCHEQ(NFP3DF,MFP3DF,1,NGRBZ)
          IF( IPOS.LE.NFP3DF ) THEN
            DO JLEV=1,NOFPP(IPOS)
              ISHMAX = ISHMAX+1
              IGRIBIOSH(1,ISHMAX) = NGRBZ
              IGRIBIOSH(2,ISHMAX) = JLEV
              IGRIBIOSH(3,ISHMAX) = 1
              IGRIBIOSH(4,ISHMAX) = JLEV-NPTRLL(1)+1
              IGRIBIOSH(6,ISHMAX) = IZTYPE
              IGRIBIOSH(7,ISHMAX) = IZ
            ENDDO
          ENDIF
        ENDIF

!     TEMPERATURE.

        IF (LLTEMP) THEN
          IPOS  = ISRCHEQ(NFP3DF,MFP3DF,1,NGRBT)
          IF( IPOS.LE.NFP3DF ) THEN
            DO JLEV=1,NOFPP(IPOS)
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

!     SPECIFIC HUMIDITY.

        IF (LLSHUM) THEN
          IPOS  = ISRCHEQ(NFP3DF,MFP3DF,1,NGRBQ)
          IF( IPOS.LE.NFP3DF ) THEN
            DO JLEV=1,NOFPP(IPOS)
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
            DO JLEV=1,NOFPP(IPOS)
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
            DO JLEV=1,NOFPP(IPOS)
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

!     VERTICAL VELOCITY.

        IF (LLWWND) THEN
          IPOS  = ISRCHEQ(NFP3DF,MFP3DF,1,NGRBW)
          IF( IPOS.LE.NFP3DF ) THEN
            DO JLEV=1,NOFPP(IPOS)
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

!     VORTICITY.

        IF (LLVOR) THEN
          IPOS  = ISRCHEQ(NFP3DF,MFP3DF,1,NGRBVO)
          IF( IPOS.LE.NFP3DF ) THEN
            DO JLEV=1,NOFPP(IPOS)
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
            DO JLEV=1,NOFPP(IPOS)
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
            DO JLEV=1,NOFPP(IPOS)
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
            DO JLEV=1,NOFPP(IPOS)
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
            DO JLEV=1,NOFPP(IPOS)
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
            DO JLEV=1,NOFPP(IPOS)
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
            DO JLEV=1,NOFPP(IPOS)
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
            DO JLEV=1,NOFPP(IPOS)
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
            DO JLEV=1,NOFPP(IPOS)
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
            DO JLEV=1,NOFPP(IPOS)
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
            DO JLEV=1,NOFPP(IPOS)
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
            DO JLEV=1,NOFPP(IPOS)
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
            DO JLEV=1,NOFPP(IPOS)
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
            DO JLEV=1,NOFPP(IPOS)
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
            DO JLEV=1,NOFPP(IPOS)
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
            DO JLEV=1,NOFPP(IPOS)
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
            DO JLEV=1,NOFPP(IPOS)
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
            DO JLEV=1,NOFPP(IPOS)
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
            DO JLEV=1,NOFPP(IPOS)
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
            DO JLEV=1,NOFPP(IPOS)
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
            DO JLEV=1,NOFPP(IPOS)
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
            DO JLEV=1,NOFPP(IPOS)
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
            DO JLEV=1,NOFPP(IPOS)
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
            DO JLEV=1,NOFPP(IPOS)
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
        IF (LLSP) THEN
          IF( NLOSP.EQ.1 ) THEN
            IGRIBCD = NGRBSP
          ELSE
            IGRIBCD = NGRBLNSP
          ENDIF
          IPOS = ISRCHEQ(NFP2DF,MFP2DF,1,IGRIBCD)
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
      ENDIF

! Now determine which nodes will be responsible for performing output
! using a simple modulo function

      DO J=1,ISHMAX
        IGRIBIOSH(5,J) = MOD(J-1,ISTROUT)+1
      ENDDO

      IF(.NOT.LFDBOP .AND. ISHMAX.GT.0 )THEN
        CLFNSH = CFNPL
        IF (NSTEP.LT.0) THEN
          CLFNSH(10:10) = '-'
          IINC = ABS(NSTEP)
        ELSEIF (NCONF/100.EQ.1) THEN
          IMTS = NINT(REAL(NSTEP)*TSTEP/60.)
          IINC = (IMTS/60)*100+MOD(IMTS,60)
        ELSEIF (LINC) THEN
          IINC = NINT(REAL(NSTEP)*TSTEP/3600.)
        ELSE
          IINC = NSTEP
        ENDIF
!       WRITE(CLFNSH(7:9),'(I3.3)') NSIM4D
!       WRITE(CLFNSH(11:14),'(I4.4)') IINC
        CLFNSH(1:NLPATH+4) = CFNSH(1:NLPATH+4)
        CLFNSH(4:5) = 'PL'
        WRITE(CLFNSH(NLPATH+5:),'(''+'',I6.6)') IINC
        IF( .NOT.LSPLITOUT .AND. MYPROC.EQ.1 )THEN
          CALL PBOPEN(IUSH,CLFNSH,CLMODE,IERR)
          IF( IERR.NE.0 )THEN
            CALL ABOR1(' WRPLPP: SH ERROR ON PBOPEN.1 CALL')
          ENDIF
        ENDIF
      ENDIF


! For each of the spectral fields contained in my processor, send them
! to the respective output processor

      ILEVLC = NUMLL(MYSETV)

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
            LLUPPER=(LLDYN.AND.((IPTFLD+ILOCLV-1).LE.NSPAFPL-ISPA2L))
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
     &         CLP,NINT(RFP3P(ILEVEL))/100,IPARAM,ZMEAN
            ELSEIF(LLSURF) THEN
              WRITE(NULOUT,FMT='(1X, I3.3,'' : '',E21.15)')
     &         IPARAM,ZMEAN
            ENDIF
          ENDIF

!    Fill send buffer

          IF( IBSET.EQ.MYSETV )THEN
            DO J=1,ISPEC2
              ZFPDAT1(J)=ZPTRFLD(J)
            ENDDO

!     Send data 

            IF( ISPEC2.GT.0 .AND. NPROC.GT.1 )THEN
              ISND = IGRIBIOSH(5,JF)
              ITAG = MTAGDISTSP+(IPARAM*NFPLEV+ILEVEL)*NPROC+MYPROC
              CALL MPE_SEND(ZFPDAT1,ISPEC2,MREALT,NPRCIDS(ISND),
     &                      ITAG,0,0,0,IERR)
              IF( IERR.LT.0 )THEN
                CALL ABOR1(' WRPLFP : SH ERROR IN MPE_SEND')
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

!     Open file

            IF(.NOT.LFDBOP) THEN
              IF( LSPLITOUT )THEN
                IFNLEN=INDEX(CLFNSH,' ')-1
                WRITE(CLXTRA,'(A,I3.3,A,I4.4)')
     &            '.',IPARAM,'.',NINT(RFP3P(ILEVEL))/100
                CLFLNAM=CLFNSH(1:IFNLEN)//CLXTRA
                CALL PBOPEN(IUSH,CLFLNAM,CLMODE,IERR)
                IF( IERR.NE.0 )THEN
                  CALL ABOR1(' WRPLPP: SH ERROR ON PBOPEN.2 CALL')
                ENDIF
              ENDIF
            ENDIF

!      receive spectral field

            DO JA=1,NPRTRW
              ILEN = NPOSSP(JA+1)-NPOSSP(JA)
              IF( ILEN.GT.0 .AND. NPROC.GT.1 )THEN
                CALL SET2PE(IRCV,0,0,JA,IBSET)
                ITAG = MTAGDISTSP+(IPARAM*NFPLEV+ILEVEL)*NPROC+IRCV
                CALL MPE_RECV(ZFPDAT1(NPOSSP(JA)),ILEN,MREALT,
     &                        NPRCIDS(IRCV),ITAG,0,0,
     &                        0,ILENR,ISENDER,ITAGR,IERR)
                IF( IERR.LT.0 )THEN
                  CALL ABOR1(' WRPLPP : SH ERROR IN MPE_RECV')
                ENDIF
              ENDIF
            ENDDO
!     reorder spectral field into required grib format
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
                IF(JM.GT.0) THEN
                  ZFPDAT(II) = ZFPDAT1(ISP)
                ELSE
                  ZFPDAT(II) = 0.
                ENDIF
              ENDDO
            ENDDO
!     output
            ILEV=NINT(RFP3P(ILEVEL))
            CALL MODMSEC(IPARAM,ILEV,'SH','PL',ZFPDAT)
            CALL GRIBEX(MSEC0,MSEC1,MSEC2SPP,SSEC2,MSEC3,SSEC3,MSEC4,
     &                  ZFPDAT,ILENF,IGRIB,ILENF,IWORD,'C',IERR)
            IF(LFDBOP) THEN
              WRITE(CLPAR,'(I3.3)') MSEC1(6)
              ISTAT = ISETVALFDB(NFDBREF,'parameter',CLPAR)
              IF(MSEC1(7).EQ.210) THEN
                WRITE(CLEVEL,'(A2,I2.2)') '0.',MSEC1(8)
              ELSE
                WRITE(CLEVEL,'(I4.4)') MSEC1(8)
              ENDIF
              ISTAT = ISETVALFDB(NFDBREF,'level',CLEVEL)
              ISTAT = IWRITEFDB(NFDBREF,IGRIB,IWORD)
              IF(ISTAT.NE.0) THEN
                WRITE(NULOUT,'(A,I4)') ' IWRITEFDB RETURNS ',ISTAT
                CALL ABOR1('WRPLFP :CALLS IWRITEFDB')
              ENDIF   
            ELSE
              CALL PBWRITE(IUSH,IGRIB,IWORD*NINTLEN,IERR)
              IF( IERR.LT.0 )THEN
                CALL ABOR1(' WRPLFP: SH ERROR ON PBWRITE CALL')
              ENDIF
              IF( LSPLITOUT )THEN
                CALL PBCLOSE(IUSH,IERR)
                IF( IERR.NE.0 )THEN
                  CALL ABOR1(' WRPLFP: SH ERROR ON PBCLOSE.1 CALL')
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
            CALL ABOR1(' WRPLFP: SH ERROR IN MPE_BARRIER')
          ENDIF
        ENDIF

      ENDDO

      IF( .NOT.LFDBOP ) THEN
        IF( .NOT.LSPLITOUT .AND. MYPROC.EQ.1 .AND. ISHMAX.GT.0 )THEN
          CALL PBCLOSE(IUSH,IERR)
          IF( IERR.NE.0 )THEN
            CALL ABOR1(' WRPLFP: SH ERROR ON PBCLOSE.2 CALL')
          ENDIF
        ENDIF
      ENDIF

!      -----------------------------------------------------------

!*       3.0   WRITE OUT UPPER AIR GRID POINT FIELDS
!              --------------------------------------

      IF( LSPLITOUT )THEN
        CLMODE = 'w'
      ELSE
        CLMODE = 'a'
      ENDIF

      IF (LLDYN.AND.(NFP3DF+NFP2DF).GT.0) THEN

        IF(LFDBOP) THEN
          ISTAT = ISETVALFDB(NFDBREF,'repr','gg')
          ISTAT = ISETVALFDB(NFDBREF,'levt','p')
        ENDIF


!*       3.1   COPY FROM NPROMA FORMAT TO FIELD FORMAT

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
            ISKIPU(JFLD) = 0
            IPOS  = ISRCHEQ(NFP3DF,MFP3DF,1,ICODE)
            IF( IPOS.GT.NFP3DF ) THEN
              WRITE(NULOUT,'(A,I3.3)')
     &         ' FIELD IN BUFFER BUT PP NOT REQUESTED...',ICODE
              ISKIPU(JFLD) = 1
            ENDIF
            IF( NOFPP(IPOS).GT.ILEV ) THEN
              ILEV=ILEV+1
            ELSE
              ILEV=1
            ENDIF  
            ILEVELU(JFLD) = ILEV
          ELSE
            ICODE = MNAM2DS(IFLD)
            IF( (ICODE.EQ.NGRBLNSP).OR.(ICODE.EQ.NGRBSP).OR.
     &          (ICODE.EQ.NGRBZ).OR.(ICODE.EQ.NGRBMSL) ) THEN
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
          IJUMP    = MIN(NFPRGPL,NFPROMAL)
          IMAXPTS  = NFPRGPL
        ELSE
          IJUMP    = MIN(NGPTOT,NPROMA)
          IMAXPTS  = NGPTOT
        ENDIF

! Now determine which nodes will be responsible for performing output
! using a simple modulo function
        DO J=1,IFIELDST
          ISENDU(J) = MOD(J-1,ISTROUT)+1
        ENDDO

        IF(.NOT.LFDBOP .AND. IFIELDST.GT.0 ) THEN
          CLFNGG = ' '
          CLR1 = CFNGG(1:5)
          CLR2 = CFNGG(6:9)
          IF (LINC) THEN
            IINC = NINT(REAL(NSTEP)*TSTEP/3600.)
          ELSE
            IINC = NSTEP
          ENDIF
          IF (NSTEP.LT.0) THEN
            WRITE(CLFNGG,'(A5,A4,I5.4)')
     &        CLR1,CLR2,NSTEP
          ELSE
            WRITE(CLFNGG,'(A5,A4,''+'',I6.6)')
     &        CLR1,CLR2,IINC
          ENDIF
          IF( .NOT.LSPLITOUT .AND. MYPROC.EQ.1 )THEN
            CALL PBOPEN(IUGG,CLFNGG,CLMODE,IERR)
            IF( IERR.NE.0 )THEN
              CALL ABOR1(' WRPLFP: GG ERROR ON PBOPEN.1 CALL')
            ENDIF
          ENDIF
        ENDIF

        IF( LSPLITOUT )THEN
          IF( NFLDOUT.EQ.0 )THEN
            IFLDOUT = IFIELDST
          ELSE
            IFLDOUT = MIN(NFLDOUT,IFIELDST)
          ENDIF
          IF( NPROC.EQ.1 )THEN
            IFLDOUT = 1
          ENDIF
        ELSE
          IFLDOUT = 1
        ENDIF
        IFLDOUT=MAX(IFLDOUT,1)
! Loop over all fields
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
                  IEND  = MIN(IST+IJUMP-1,IMAXPTS)
                  ISKIP = IEND-IST+1
                  DO J=IST,IEND
                    IF( CFPFMT.EQ.'GAUSS' ) THEN
                      ZREAL(J) = 
     &                 GDFPBUF(II*IJUMP+(IFLDPTU(JF)-1)*ISKIP+J-IST+1)
                    ELSE
                      ZREAL(J) = 
     &                 GAUXBUF(II*IJUMP+(IFLDPTU(JF)-1)*ISKIP+J-IST+1)
                    ENDIF
                  ENDDO  
                  II = II+IMAXDYFLD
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
                    WRITE(CLXTRA,'(A,I3.3,A,I4.4)')
     &               '.',IGRIBCD,'.',NINT(RFP3P(ILEVEL))/100
                    CLFLNAM=CLFNGG(1:IFNLEN)//CLXTRA
                    CALL PBOPEN(IUGG,CLFLNAM,CLMODE,IERR)
                    IF( IERR.NE.0 )THEN
                      CALL ABOR1(' WRPLFP: GG ERROR ON PBOPEN.2 CALL')
                    ENDIF
                  ENDIF
                ENDIF

                IF( CFPFMT.EQ.'GAUSS' ) THEN
                  CALL ORCVGPFFP(ZBUF,ZREAL,IGRIBCD,ILEVEL)
                ELSE
                  CALL ORCVGPF(ZBUF,ZREAL,IGRIBCD,ILEVEL)
                ENDIF

!*       5.3   WRITE FIELDS

                ILEV=NINT(RFP3P(ILEVEL))
                CALL MODMSEC(IGRIBCD,ILEV,'GG','PL',ZFPDAT)
                CALL GRIBEX(MSEC0,MSEC1,MSEC2GG,SSEC2,MSEC3,SSEC3,MSEC4,
     &           ZBUF,ILENG,IGRIG,ILENG,IWORD,'C',IERR)

                IF (IERR.GT.0) THEN
                  WRITE(NULOUT,'(A,I3)')
     &             ' RETURN CODE FOR GRIBEX ',IERR
                  CALL ABOR1(' PB IN WRPLFP (GRIBEX) ') 
                ENDIF
                IF(LFDBOP) THEN
                  WRITE(CLPAR,'(I3.3)') MSEC1(6)
                  ISTAT = ISETVALFDB(NFDBREF,'parameter',CLPAR)
                  IF(MSEC1(7).EQ.210) THEN
                    WRITE(CLEVEL,'(A2,I2.2)')  '0.',MSEC1(8)
                  ELSE
                    WRITE(CLEVEL,'(I4.4)')  MSEC1(8)
                  ENDIF
                  ISTAT = ISETVALFDB(NFDBREF,'level',CLEVEL)
                  ISTAT = IWRITEFDB(NFDBREF,IGRIG,IWORD)
                  IF(ISTAT.NE.0) THEN
                    WRITE(NULOUT,'(A,I4)') ' IWRITEFDB RETURNS ',ISTAT
                    CALL ABOR1('WRPLFP 5.3')
                  ENDIF   
                ELSE
                  CALL PBWRITE(IUGG,IGRIG,IWORD*NINTLEN,IERR)
                  IF( IERR.LT.0 )THEN
                    CALL ABOR1(' WRPLFP: GGU ERROR ON PBWRITE CALL')
                  ENDIF
                  IF( LSPLITOUT )THEN
                    CALL PBCLOSE(IUGG,IERR)
                    IF( IERR.NE.0 )THEN
                      CALL ABOR1(' WRPLFP: GGU ERROR ON PBCLOSE.1 CALL')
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
              CALL ABOR1(' WRPLFP: GGU ERROR IN MPE_BARRIER')
            ENDIF
          ENDIF
! End Loop over all fields
        ENDDO

        IF( .NOT. LFDBOP ) THEN
          IF( .NOT.LSPLITOUT .AND. MYPROC.EQ.1 .AND. IFIELDST.GT.0 )THEN
            CALL PBCLOSE(IUGG,IERR)
            IF( IERR.NE.0 )THEN
              CALL ABOR1(' WRPLFP: GGU ERROR ON PBCLOSE.2 CALL')
            ENDIF
          ENDIF
        ENDIF

      ENDIF

!     ------------------------------------------------------------------

      IF (LLDYN.AND.(NFP3DF+NFP2DF).GT.0) THEN
        DEALLOCATE(IFLDPTU)
        DEALLOCATE(IGRIBU)
        DEALLOCATE(ILEVELU)
        DEALLOCATE(ISENDU)
        DEALLOCATE(ISKIPU)
        IF( LFITP ) THEN
          DEALLOCATE(IGRIBIOSH)
        ENDIF
      ENDIF

      RETURN
      END SUBROUTINE WRPLFP
