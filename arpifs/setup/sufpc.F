      SUBROUTINE SUFPC


      USE YOMLUN   , ONLY : NULOUT   ,NULNAM   ,NULERR   ,NINISH
      USE PARFPOS  , ONLY : JPOSDOM  ,JPOSLEN  ,JPOS3DF  ,JPOS2DF  ,
     &            JPOSPHY  ,JPOSCFU  ,JPOSXFU  ,JPOS3P   ,JPOS3H   ,
     &            JPOS3TH  ,JPOS3PV  ,JPOS3S
      USE YOMFPC   , ONLY : CFPDIR   ,CFPFMT   ,CFPIDEN  ,CFPDOM   ,
     &            CFP3DF   ,CFP2DF   ,CFPPHY   ,CFPCFU   ,CFPXFU   ,
     &            C1FP3DF  ,C1FP2DF  ,C1FPPHY  ,C1FPCFU  ,C1FPXFU  ,
     &            C1FPDOM  ,MFP3DF   ,MFP2DF   ,MFPPHY   ,MFPCFU   ,
     &            MFPXFU   ,RFP3P    ,RFP3H    ,RFP3TH   ,RFP3PV   ,
     &            NRFP3S   ,NFPDOM   ,NFP3DF   ,NFP2DF   ,NFPPHY   ,
     &            NFPCFU   ,NFPXFU   ,NFP3P    ,NFP3H    ,NFP3TH   ,
     &            NFP3PV   ,NFP3S    ,NFPGRIB  ,NFPCLI   ,
     &            NDOMFP   ,NFPSPLIT ,MFP3DYN  ,MFP2DYN  ,NFPTRSPLIT,
     &            WSXO     ,WDXO     ,WCXO     ,FPBL     ,
     &            RFPCORR  ,RFPMXZ   ,LFPBACK  ,LFPSPEC  ,LFIT2D   ,
     &            LFITP    ,LFITH    ,LFITT    ,LFITV    ,LFITS    ,
     &            LFPUVDZ  ,LFPUVKP  ,LFPQ     ,LSNOWI   ,LSNOWO   ,
     &            LFPNHPD  ,LFPNHVD  ,LFPNHVW  ,RFPCSAB  ,RFPCD2   ,
     &            LFPMOIS  ,LFPHUM   ,LFPWAT   ,LFPICE   ,LFPCFR   ,
     &            LFPGPQ   ,LFPGPL   ,LFPGPI   ,LFPGPA   ,NFPINCR  ,
     &            LFPNORM  ,LTRACEFP ,LFPCNT   ,LASQ     ,LFPSPLIT
      USE YOMAFN   , ONLY : CNAM3DS  ,CNAM2DS  ,CNAMPDS  ,CNAMCDS  ,
     &            CNAMXDS  ,C1NAM3   ,C1NAM2   ,CNFIS    ,CNGFIS   ,
     &            CNST     ,CNRDST   ,CNSSW    ,CNSTL1   ,CNSWL1   ,
     &            CNCLSS   ,CNCCSF   ,CNCTO3   ,CNCIRU   ,CNCETP   ,
     &            CNCTP    ,CNX10U   ,CNX10V   ,CNX2T    ,CNX2SH   ,
     &            CNX2RH   ,CNXX2T   ,CNXN2T   ,CNXLSS   ,CNXCSF   ,
     &            CNPD     ,CNVD     ,CNVW     ,CNIVEG   ,CNRSMIN  ,
     &            CNARG    ,CNSAB    ,CND2     ,CNLAI    ,CNZ0H    , 
     &            CNW      ,CNS      ,CNCLF    ,
     &            MNAM3DS  ,MNAM2DS  ,MNAMPDS
      USE YOMPHY   , ONLY : LMPHYS   ,LNEIGE   ,LHMTO    ,LOZONE   ,
     &            LSOLV
      USE YOEPHY   , ONLY : LEPHYS
      USE YOMCST   , ONLY : RG
      USE YOMGRB   , ONLY : NGRBZ    ,NGRBT    ,NGRBU    ,NGRBV    ,
     &            NGRBQ    ,NGRBSP   ,NGRBW    ,NGRBVO   ,NGRBSTL1 ,
     &            NGRBMSL  ,NGRBLNSP ,NGRBD    ,NGRBR    ,NGRB207  ,
     &            NGRB208  ,NGRB209  ,NGRB210  ,NGRB211  ,NGRB212  ,
     &            NGRB213  ,NGRB214  ,NGRB215  ,NGRB216  ,NGRB217  ,
     &            NGRB218  ,NGRB219  ,NGRB220  ,NGRB221  ,NGRB222  ,
     &            NGRB223  ,NGRB224  ,NGRB225  ,NGRB226  ,NGRB227  ,
     &            NGRBCLWC ,NGRBCIWC ,NGRBCC
      USE YOMCT0   , ONLY : CNPPATH  ,CFDIRLST ,LFPART2  ,LELAM    ,
     &            LFPOS    ,LARPEGEF ,CNMEXP   ,LNHDYN
      USE YOMCT0B  , ONLY : LECMWF

#ifdef DOC

!**** *SUFPC*  - INITIALIZE FULL POST PROCESSING (scientif. and techn. options)

!     PURPOSE.
!     --------
!        SETS DEFAULT VALUES, THEN READS NAMELIST NAMFPC AND CHECKS IT.

!**   INTERFACE.
!     ----------
!       *CALL* *SUFPC*

!        EXPLICIT ARGUMENTS
!        --------------------
!        NONE

!        IMPLICIT ARGUMENTS
!        --------------------
!        PARDIM
!        PARFPOS
!        YOMFPC
!        NAMFPC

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
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!       Nils Wedi : 95-12-10  LECMWF options added
!      G. Radnoti : 95-01-19  no gaussian output grid for aladin
!     R. ElKhatib : 95-11-08  initialisation of NFPXFLD moved to SUFPIOS
!      G. Radnoti : 96-12-06  separate switches for gridp. and spect. compactage
!     P. Le Moigne: 97-01-02  move NDOMFP from yomfpd to yomfpc
!      G. Radnoti : 96-12-06  separate switches for gridp. and spect. compactage
!    P. Le Moigne : 97-01-02  move NDOMFP from yomfpd to yomfpc
!    R. El Khatib : 97-06-02  3 NH fields
!    C. Madeira   : 97-07-29  ISBA CHECK
!        K. YESSAD (APRIL 1997): add variable NKORR2.
!        K. YESSAD and J. NICOLAU (97-09-04): cleaning for cy18, modifications
!          due to the removal of the 'EQUIVALENCE' instructions in YOMFPC,
!          removal of the useless variables M1FP3DF,M1FP2DF,M1FPPHY,M1FPCFU,
!          M1FPXFU. 
!    R. El Khatib : 98-02-26  LFPMOIS
!    R. El Khatib : 98-04-06  Tunable spectral packing
!    R. El Khatib : 98-04-06  Test (LMPHYS or LEPHYS with NFPPHY)
!    R. El Khatib : 98-09-17 Remove NKORR2
!    R. El Khatib : 98-12-11 Cleanup pp of liquid water
!    R. El Khatib : 98-12-17 NFPINCR for pp. aladin to arpege
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)
#include "namfpc.h"

      CHARACTER*39 CLNOTE, CLSHELL*500, CLFNISH*50, CLLEC*16

!     ------------------------------------------------------------------

!*       1. SET DEFAULT VALUES
!           ------------------

      CFPDIR='PF'
      CFPIDEN='FULLPOS'
      LFPNORM=.TRUE.
      LTRACEFP=.FALSE.
      NFPGRIB=2
      LFPMOIS=.FALSE.
      NDOMFP=0
      IF (LFPART2) THEN
        CFPFMT='MODEL'
        LFPSPEC=.TRUE.
      ELSE
        IF (LELAM) THEN
          CFPFMT='LELAM'
        ELSE
          CFPFMT='GAUSS'
        ENDIF
        LFPSPEC=.FALSE.
      ENDIF

      CFPDOM(1)='000'
      DO JJ=2, JPOSDOM
        CFPDOM(JJ)=' '
      ENDDO
      DO JJ=1, JPOSDOM
        C1FPDOM(JPOSLEN*(JJ-1)+1:JPOSLEN*JJ) = CFPDOM(JJ)(1:JPOSLEN)
      ENDDO

      CFP3DF(:)=' '
      DO JJ=1, JPOS3DF
        C1FP3DF(12*(JJ-1)+1:12*JJ) = CFP3DF(JJ)(1:12)
      ENDDO

      CFP2DF(:)=' '
      DO JJ=1, JPOS2DF
        C1FP2DF(16*(JJ-1)+1:16*JJ) = CFP2DF(JJ)(1:16)
      ENDDO

      CFPPHY(:)=' '
      DO JJ=1, JPOSPHY
        C1FPPHY(16*(JJ-1)+1:16*JJ) = CFPPHY(JJ)(1:16)
      ENDDO

      CFPCFU(:)=' '
      DO JJ=1, JPOSCFU
        C1FPCFU(16*(JJ-1)+1:16*JJ) = CFPCFU(JJ)(1:16)
      ENDDO

      CFPXFU(:)=' '
      DO JJ=1, JPOSXFU
        C1FPXFU(16*(JJ-1)+1:16*JJ) = CFPXFU(JJ)(1:16)
      ENDDO

      DO J=1,JPOS3P
        RFP3P(J)=-9.
      ENDDO
      DO J=1,JPOS3H
        RFP3H(J)=-9.
      ENDDO
      DO J=1,JPOS3TH
        RFP3TH(J)=-9.
      ENDDO
      DO J=1,JPOS3PV
        RFP3PV(J)=9999*1.E6
      ENDDO
      DO J=1,JPOS3S
        NRFP3S(J)=-9
      ENDDO

      LFPUVDZ=.TRUE.
      LFPUVKP=.TRUE.
      NFPCLI=0
      LFPQ=.FALSE.
      LASQ=.FALSE.
      WSXO=-999.
      WDXO=-999.
      WCXO=-999.
      LSNOWI=LNEIGE
      LSNOWO=LNEIGE
      FPBL=17500.
      RFPCORR=300.*RG
      RFPCSAB=0.01
      RFPCD2=0.001
      RFPMXZ=3000.*RG
      LFPBACK=.FALSE.

      LFPSPLIT=.FALSE.

      LFIT2D=.TRUE.
      LFITS=.TRUE.
      LFITP=.TRUE.
      LFITT=.FALSE.
      LFITV=.FALSE.

      IF (LECMWF) THEN
        LFPGPQ=.TRUE.
      ELSE
        LFPGPQ=.FALSE.
      ENDIF
      LFPGPL=.TRUE.
      LFPGPI=.TRUE.
      LFPGPA=.TRUE.

      IF (LECMWF) THEN
        NFP3DF=0
        NFP2DF=0
        NFPPHY=0
        NFPXFU=0
        NFPCFU=0
        MFP3DYN=7
        MFP2DYN=2
        NFPSPLIT=MFP3DYN
      ELSE
        NFPSPLIT=1
      ENDIF


!*       2. READ NAMELIST
!           -------------

      CALL POSNAM(NULNAM,'NAMFPC')
      READ(NULNAM,NAMFPC)

!     ------------------------------------------------------------------

!*       3. COMPUTE INTERNAL VARIABLES
!           --------------------------

      DO JJ=1, JPOSDOM
        C1FPDOM(JPOSLEN*(JJ-1)+1:JPOSLEN*JJ) = CFPDOM(JJ)(1:JPOSLEN)
      ENDDO
      DO JJ=1, JPOS3DF
        C1FP3DF(12*(JJ-1)+1:12*JJ) = CFP3DF(JJ)(1:12)
      ENDDO
      DO JJ=1, JPOS2DF
        C1FP2DF(16*(JJ-1)+1:16*JJ) = CFP2DF(JJ)(1:16)
      ENDDO
      DO JJ=1, JPOSPHY
        C1FPPHY(16*(JJ-1)+1:16*JJ) = CFPPHY(JJ)(1:16)
      ENDDO
      DO JJ=1, JPOSCFU
        C1FPCFU(16*(JJ-1)+1:16*JJ) = CFPCFU(JJ)(1:16)
      ENDDO
      DO JJ=1, JPOSXFU
        C1FPXFU(16*(JJ-1)+1:16*JJ) = CFPXFU(JJ)(1:16)
      ENDDO

      LFITH=.FALSE.
      IF (LFPART2) THEN
        CFPFMT='MODEL'
        LFPSPEC=.TRUE.
        LFIT2D=.TRUE.
        LFITS=.TRUE.
        LFITP=.TRUE.
        LFITT=.TRUE.
        LFITV=.TRUE.
        NFPCLI=0
        LFPSPLIT=.FALSE.
      ENDIF

      IF (CFPFMT.EQ.'LALON') THEN
        NDOMFP=0
      ELSEIF (CFPFMT.EQ.'GAUSS') THEN
        NDOMFP=0
      ELSEIF (CFPFMT.EQ.'LELAM') THEN
        IF (LFPSPEC) THEN
          NDOMFP=-1
        ELSE
          NDOMFP=MAX(-1,MIN(0,NDOMFP))
        ENDIF
      ELSEIF (CFPFMT.EQ.'MODEL') THEN
        IF (LELAM) THEN
          NDOMFP=1
        ELSE
          NDOMFP=0
        ENDIF
      ENDIF

      IF ((CFPFMT.EQ.'GAUSS'.OR.CFPFMT.EQ.'LELAM').AND.LFPSPEC) THEN
        IF (.NOT.LFPART2) THEN
          NRFP3S(1)=1
          DO J=2, JPOS3S
            NRFP3S(J)=-9
          ENDDO
        ENDIF
      ENDIF
       
      DO J=1, JPOSDOM
        IF (CFPDOM(J).EQ.' ') EXIT
      ENDDO
      NFPDOM=J-1

      IF (.NOT.LECMWF) THEN

        DO J=1, JPOS3DF
          IF (CFP3DF(J).EQ.' ') EXIT
        ENDDO
        NFP3DF=J-1

        MFP3DYN=NFP3DF-1

        IF ((CFPFMT.EQ.'GAUSS'.OR.CFPFMT.EQ.'LELAM').AND.LFPSPEC) THEN
!         Prepare for vertical interpolation in part 2 of CPREP4
          IPD=INDEX(C1FP3DF,CNPD)
          IVD=INDEX(C1FP3DF,CNVD)
          IVW=INDEX(C1FP3DF,CNVW)
          LLNH=IPD.GT.0.OR.IVD.GT.0.OR.IVW.GT.0
          IF (IPD.EQ.0.AND.LLNH) THEN
            NFP3DF=NFP3DF+1
            CFP3DF(NFP3DF)=CNPD
            C1FP3DF(12*(NFP3DF-1)+1:12*NFP3DF) = CFP3DF(NFP3DF)(1:12)
          ENDIF
          IF (IVD.EQ.0.AND.LLNH) THEN
            NFP3DF=NFP3DF+1
            CFP3DF(NFP3DF)=CNVD
            C1FP3DF(12*(NFP3DF-1)+1:12*NFP3DF) = CFP3DF(NFP3DF)(1:12)
          ENDIF
        ENDIF

        DO J=1, JPOS2DF
          IF (CFP2DF(J).EQ.' ') EXIT
        ENDDO
        NFP2DF=J-1

        MFP2DYN=NFP2DF

        DO J=1, JPOSPHY
          IF (CFPPHY(J).EQ.' ') EXIT
        ENDDO
        NFPPHY=J-1

        IF ((CFPFMT.EQ.'GAUSS'.OR.CFPFMT.EQ.'LELAM').AND.LFPSPEC) THEN
!         Prepare for vertical interpolation in part 2 of CPREP4
!         Output surface geopotential : 
          NFPPHY=NFPPHY+1
          CFPPHY(NFPPHY)=CNGFIS
          C1FPPHY(16*(NFPPHY-1)+1:16*NFPPHY) = CFPPHY(NFPPHY)(1:16)
          IF (LMPHYS.OR.LEPHYS) THEN
!           Output surface temperature :
            IF (INDEX(C1FPPHY,CNST).EQ.0) THEN          
              NFPPHY=NFPPHY+1
              CFPPHY(NFPPHY)=CNST
              C1FPPHY(16*(NFPPHY-1)+1:16*NFPPHY) = CFPPHY(NFPPHY)(1:16)
            ENDIF
!           Interpolated surface temperature :
            NFPPHY=NFPPHY+1
            CFPPHY(NFPPHY)=CNRDST
            C1FPPHY(16*(NFPPHY-1)+1:16*NFPPHY) = CFPPHY(NFPPHY)(1:16)
          ENDIF
        ENDIF

        DO J=1, JPOSCFU
          IF (CFPCFU(J).EQ.' ') EXIT
        ENDDO
        NFPCFU=J-1

        DO J=1, JPOSXFU
          IF (CFPXFU(J).EQ.' ') EXIT
        ENDDO
        NFPXFU=J-1

      ELSE 
! ECMWF part
        DO J=1, NFP3DF
          IND=ISRCHEQ(JPOS3DF,MNAM3DS,1,MFP3DF(J))
          IF (IND.LE.JPOS3DF) THEN
            CFP3DF(J)=CNAM3DS(IND)
            C1FP3DF(12*(J-1)+1:12*J) = CFP3DF(J)(1:12)
          ELSE
            WRITE(NULOUT,*) 'WARNING: GRIBCODE UNKNOWN ',MFP3DF(J)
          ENDIF
        ENDDO

        DO J=1, NFP2DF
          IND=ISRCHEQ(JPOS2DF,MNAM2DS,1,MFP2DF(J))
          IF (IND.LE.JPOS2DF) THEN
            CFP2DF(J)=CNAM2DS(IND)
            C1FP2DF(16*(J-1)+1:16*J) = CFP2DF(J)(1:16)
          ELSE
            WRITE(NULOUT,*) 'WARNING: GRIBCODE UNKNOWN ',MFP2DF(J)
          ENDIF
        ENDDO

        DO J=1, NFPPHY
          IND=ISRCHEQ(JPOSPHY,MNAMPDS,1,MFPPHY(J))
          IF (IND.LE.JPOSPHY) THEN
!  skip surface temp. CNST and soil wetness CNSSW and 
!  replace with lev1 values CNSTL1 and CNSWL1
            CFPPHY(J)=CNAMPDS(IND)
            IF ( CNAMPDS(IND).EQ.CNST ) THEN
              CFPPHY(J)=CNSTL1
            ENDIF
            IF ( CNAMPDS(IND).EQ.CNSSW ) THEN
              CFPPHY(J)=CNSWL1
            ENDIF
            C1FPPHY(16*(J-1)+1:16*J) = CFPPHY(J)(1:16)
          ELSE
            WRITE(NULOUT,*) 'WARNING: GRIBCODE UNKNOWN ',MFPPHY(J)
          ENDIF
        ENDDO

        IF ((CFPFMT.EQ.'GAUSS'.OR.CFPFMT.EQ.'LELAM').AND.LFPSPEC) THEN
!     Prepare for vertical interpolation in part 2 of CPREP4
! check that geopotential and surface temperature are post-processed
          IF(ISRCHEQ(NFP2DF,MFP2DF,1,NGRBZ).GT.NFP2DF) THEN 
            NFP2DF=NFP2DF+1
            MFP2DF(NFP2DF)=NGRBZ
            CFP2DF(NFP2DF)=CNFIS
            C1FP2DF(16*(NFP2DF-1)+1:16*NFP2DF) = CFP2DF(NFP2DF)(1:16)
          ENDIF
!           surface temperature :
          IF((ISRCHEQ(NFPPHY,MFPPHY,1,NGRBSTL1).GT.NFPPHY).AND.
     &     (LMPHYS.OR.LEPHYS) ) THEN 
            NFPPHY=NFPPHY+1
            MFPPHY(NFPPHY)=NGRBSTL1
            CFPPHY(NFPPHY)=CNSTL1
            C1FPPHY(16*(NFPPHY-1)+1:16*NFPPHY) = CFPPHY(NFPPHY)(1:16)
          ENDIF
!           geopotential:
          NFPPHY=NFPPHY+1
          CFPPHY(NFPPHY)=CNGFIS
          MFPPHY(NFPPHY)=NGRBZ
          C1FPPHY(16*(NFPPHY-1)+1:16*NFPPHY) = CFPPHY(NFPPHY)(1:16)
        ENDIF           

      ENDIF

      LFPNHPD=INDEX(C1FP3DF,CNPD).GT.0
      LFPNHVD=INDEX(C1FP3DF,CNVD).GT.0
      LFPNHVW=INDEX(C1FP3DF,CNVW).GT.0
      LFPHUM =.TRUE.
      LFPWAT =INDEX(C1FP3DF,CNW).GT.0
      LFPICE =INDEX(C1FP3DF,CNS).GT.0
      LFPCFR =INDEX(C1FP3DF,CNCLF).GT.0

      DO J=1, JPOS3P
        IF (RFP3P(J).LT.0.) EXIT
      ENDDO
      NFP3P=(J-1)*MIN(1,NFP3DF)

      DO J=1, JPOS3H
        IF (RFP3H(J).LT.0.) EXIT
      ENDDO
      NFP3H=(J-1)*MIN(1,NFP3DF)

      DO J=1, JPOS3TH
        IF (RFP3TH(J).LT.0.) EXIT
      ENDDO
      NFP3TH=(J-1)*MIN(1,NFP3DF)

      DO J=1, JPOS3PV
        IF (RFP3PV(J).GE.100000.) EXIT
      ENDDO
      NFP3PV=(J-1)*MIN(1,NFP3DF)

      DO J=1, JPOS3S
        IF (NRFP3S(J).LT.0) EXIT
      ENDDO
      NFP3S=(J-1)*MIN(1,NFP3DF)

      IF(CNPPATH.NE.' ') THEN
        IF(CFDIRLST.EQ.' ') THEN
          CFDIRLST='dirlst'
        ENDIF
        INQUIRE(FILE=CFDIRLST,EXIST=LLEXIST)
        IF(.NOT.LLEXIST) THEN
          IBL=INDEX(CNPPATH,' ') -1
          IF(IBL.EQ.0) IBL=120
          CLSHELL='/bin/ls '//CNPPATH(1:IBL)//'/* > '//CFDIRLST
          IC=ISHELL(CLSHELL)
        ENDIF
        LFPCNT=.TRUE.
      ELSEIF(CFDIRLST.NE.' ') THEN
        INQUIRE(FILE=CFDIRLST,EXIST=LLEXIST)
        IF(.NOT.LLEXIST) THEN
          WRITE(UNIT=NULOUT,
     &     FMT='(''THE FILE '',A,
     &     '' DOES NOT EXIST AND CNPPATH HAS NOT BEEN SUPPLIED'')')
     &     CFDIRLST
          CALL ABOR1(' ERROR CONTROL SUFPC ')
        ENDIF
        LFPCNT=.TRUE.
      ELSE
        LFPCNT=.FALSE.
      ENDIF

      NFPTRSPLIT=1

      NFPINCR=0

!     ------------------------------------------------------------------

!*       4. CHECK NAMELIST VALUES
!           ---------------------

!*       4.1 Fatal errors

      IF (LECMWF) THEN

        IERR=0
        DO J=1, NFP3DF
          IPAR=MFP3DF(J)
                   
          IF((IPAR.NE.NGRBT).AND.(IPAR.NE.NGRBQ).AND.
     &     (IPAR.NE.NGRBVO) .AND.(IPAR.NE.NGRBD).AND.
     &     (IPAR.NE.NGRBU)  .AND.(IPAR.NE.NGRBV).AND.
     &     (IPAR.NE.NGRBCLWC).AND.(IPAR.NE.NGRBCIWC).AND.
     &     (IPAR.NE.NGRBCC) .AND.(IPAR.NE.NGRBZ).AND.
     &     (IPAR.NE.NGRBR)  .AND.(IPAR.NE.NGRBW).AND.
     &     (IPAR.NE.NGRB207).AND.
     &     (IPAR.NE.NGRB208).AND.(IPAR.NE.NGRB209).AND.
     &     (IPAR.NE.NGRB210).AND.(IPAR.NE.NGRB211).AND.
     &     (IPAR.NE.NGRB212).AND.(IPAR.NE.NGRB213).AND.
     &     (IPAR.NE.NGRB214).AND.(IPAR.NE.NGRB215).AND.
     &     (IPAR.NE.NGRB216).AND.(IPAR.NE.NGRB217).AND.
     &     (IPAR.NE.NGRB218).AND.(IPAR.NE.NGRB219).AND.
     &     (IPAR.NE.NGRB220).AND.(IPAR.NE.NGRB221).AND.
     &     (IPAR.NE.NGRB222).AND.(IPAR.NE.NGRB223).AND.
     &     (IPAR.NE.NGRB224).AND.(IPAR.NE.NGRB225).AND.
     &     (IPAR.NE.NGRB226).AND.(IPAR.NE.NGRB227)) THEN
           
            WRITE(NULOUT,'('' UNKNOWN FIELD CODE '',I3.3)') 
     &       MFP3DF(J)
            IERR=IERR+1
          ENDIF
        ENDDO
        DO J=1, NFP2DF
          IPAR=MFP2DF(J)
                   
          IF(
     &     (IPAR.NE.NGRBZ).AND.(IPAR.NE.NGRBSP).AND.
     &     (IPAR.NE.NGRBLNSP).AND.(IPAR.NE.NGRBMSL).AND.
     &     (IPAR.NE.126).AND.(IPAR.NE.125).AND.
     &     (IPAR.NE.124).AND.(IPAR.NE.123).AND.
     &     (IPAR.NE.122).AND.(IPAR.NE.121).AND.
     &     (IPAR.NE.120) ) THEN
            WRITE(NULOUT,'('' UNKNOWN FIELD CODE '',I3.3)') 
     &       MFP2DF(J)
            IERR=IERR+1
          ENDIF
        ENDDO

!         DO J=1, NFPPHY
!            IPAR=MFPPHY(J)                   
!            IF( (IPAR.NE.NGRBLSRH).AND.(IPAR.NE.NGRBSTL1).AND.
!     S           (IPAR.NE.NGRBSWL1).AND.(IPAR.NE.NGRBSTL2).AND.
!     S           (IPAR.NE.NGRBSWL2).AND.(IPAR.NE.NGRBSTL3).AND.
!     S           (IPAR.NE.NGRBSWL3).AND.(IPAR.NE.NGRBSTL4).AND.
!     S           (IPAR.NE.NGRBSWL4).AND.(IPAR.NE.NGRBTSN).AND.
!     S           (IPAR.NE.NGRBSD).AND.(IPAR.NE.NGRBLSM).AND.
!     S           (IPAR.NE.NGRBSR).AND.(IPAR.NE.NGRBAL).AND.
!     S           (IPAR.NE.NGRBVEG).AND.(IPAR.NE.NGRBSDOR).AND.
!     S           (IPAR.NE.NGRBISOR).AND.(IPAR.NE.NGRBANOR).AND.
!     S           (IPAR.NE.NGRBSKT).AND.(IPAR.NE.NGRBSRC).AND.
!     S           (IPAR.NE.NGRBSLOR).AND.(IPAR.NE.NGRBZ).AND.
!     S           (IPAR.NE.NGRBASQ) ) THEN
!               WRITE(NULOUT,'('' UNKNOWN FIELD CODE '',I3.3)') 
!     S              MFPPHY(J)
!               IERR=IERR+1
!            ENDIF
!         ENDDO
    
      ELSE

        IERR=0
        CLNOTE=' '
        DO J=1, NFP3DF
          I=INDEX(C1NAM3,CFP3DF(J))
          IF (I.EQ.0) THEN
            WRITE(NULOUT,'('' UNKNOWN FIELD '',A12)') CFP3DF(J)
            IERR=IERR+1
          ENDIF
        ENDDO
        DO J=1, NFP2DF
          I=INDEX(C1NAM2,CFP2DF(J))
          IF (I.EQ.0) THEN
            WRITE(NULOUT,'('' UNKNOWN FIELD '',A16)') CFP2DF(J)
            IERR=IERR+1
          ENDIF
        ENDDO

      ENDIF

      IF (.NOT.LMPHYS.AND..NOT.LEPHYS.AND.
     &    NFPPHY+NFPCFU+NFPXFU.GT.0) THEN
        IF (NFPCFU.GT.0.OR.NFPXFU.GT.0.OR.
     &      NFPPHY.GT.1.OR.CFPPHY(1).NE.CNGFIS) THEN
          IERR=IERR+1
          WRITE(NULOUT,*) 
     &     'PHYS.FIELDS/FLUXES ARE NOT AVAILABLE IN THE ADIABATIC MODEL'
        ENDIF
      ENDIF

      IF (CFPFMT.EQ.'GAUSS'
     & .OR.CFPFMT.EQ.'LELAM'.OR.CFPFMT.EQ.'MODEL') THEN
        IF (NFPDOM.GT.1) THEN
          WRITE(NULOUT,*) ' GAUSS OR LELAM OR MODEL >>> NFPDOM=1 '
          NFPDOM=1
        ENDIF
      ELSEIF (CFPFMT.NE.'LALON') THEN
        IERR=IERR+1
        WRITE(NULOUT,*) 'UNRECOGNIZED VARIABLE CFPFMT'
      ENDIF

      IF (NFPCLI.LT.0.OR.NFPCLI.GT.3) THEN
        IERR=IERR+1
        WRITE(NULOUT,*) 'ILLEGAL VALUE NFPCLI'
      ENDIF
      IF (NFPGRIB.LT.0.OR.NFPGRIB.GT.2) THEN
        IERR=IERR+1
        WRITE(NULOUT,*) 'ILLEGAL VALUE NFPGRIB'
      ENDIF
      IF (CFPFMT.EQ.'MODEL'.AND.NFPCLI.NE.0) THEN
        IERR=IERR+1
        WRITE(NULOUT,*) 'CFPFMT=MODEL NOT COMPATIBLE WITH NFPCLI'
      ENDIF
      IF (LELAM.AND.CFPFMT.EQ.'GAUSS') THEN
        IERR=IERR+1
        WRITE(NULOUT,*) 'ALADIN CANT RUN WITH GAUSSIAN OUTPUT GRID'
      ENDIF

!
!      Case of ISBA fields    
!
      IF (NFPCLI.EQ.3) THEN
        IF (LMPHYS.AND..NOT.LSOLV) THEN
          IERR=IERR+1
          WRITE(NULOUT,FMT='('' POST-PROCESSING OF ISBA FIELDS '',
     &                    ''IS NOT ALLOWED WITHOUT ISBA FILE'')') 
        ENDIF
      ELSEIF (NFPCLI.EQ.2) THEN
        IF (LMPHYS.AND.LSOLV) THEN 
          IERR=IERR+1
          WRITE(NULOUT,FMT='('' NFPCLI=2 IS UNSAFE WITH ISBA FILE'',
     &          '' RATHER SET NFPCLI=3'')')
        ENDIF
      ENDIF
!
      IF (LFPOS.AND..NOT.LFPART2.AND.LARPEGEF) THEN
        CLLEC='CADRE LECTURE   '
        INBARI=0
        CLFNISH='ICMSH'//CNMEXP(1:4)//'INIT'
        IUNTIN=NINISH
        CALL FAITOU(IREP,IUNTIN,.TRUE.,CLFNISH,'OLD',.TRUE.,
     &                .TRUE.,1,1,INBARI,CLLEC)
        CALL LFIMST(IREP,IUNTIN,.FALSE.)
        ICNIVEG=0
        CALL LFINFO(IREP,IUNTIN,CNIVEG, ICNIVEG, IPOSEX)
        ICNRSMIN=0
        CALL LFINFO(IREP,IUNTIN,CNRSMIN,ICNRSMIN,IPOSEX)
        ICNARG=0
        CALL LFINFO(IREP,IUNTIN,CNARG,  ICNARG,  IPOSEX)
        ICNSAB=0
        CALL LFINFO(IREP,IUNTIN,CNSAB,  ICNSAB,  IPOSEX)
        ICND2=0
        CALL LFINFO(IREP,IUNTIN,CND2,   ICND2,   IPOSEX)
        ICNLAI=0
        CALL LFINFO(IREP,IUNTIN,CNLAI,  ICNLAI,  IPOSEX)
!        CALL LFINFO(IREP,IUNTIN,CNZ0H,  ICNZ0H,  IPOSEX)
        LLISBA=(ICNIVEG+ICNRSMIN+ICNARG+ICNSAB+ICND2+ICNLAI).GT.0
        IF (LLISBA.AND.(NFPCLI.EQ.2)) THEN
          CALL LFILAF(IREP,IUNTIN,.FALSE.)
          IERR=IERR+1
          WRITE(NULOUT,*) 'ISBA FILE REQUIRES NFPCLI=3'
        ELSEIF ((.NOT.LLISBA).AND.(NFPCLI.GT.2)) THEN 
          CALL LFILAF(IREP,IUNTIN,.FALSE.)
          IERR=IERR+1
          WRITE(NULOUT,*) 'NON-ISBA FILE REQUIRES NFPCLI=2'
        ENDIF
        CALL FAIRME(IREP,IUNTIN,'UNKNOWN')
      ENDIF

      IF (IERR.GT.0) THEN
        CALL ABOR1(' SUFPC: ABOR1 CALLED')
      ENDIF

!*       4.2 Warnings

      IF (LMPHYS.AND..NOT.LNEIGE) THEN
        IWARN=0
        DO JFLD=1,NFPXFU
          IF (CFPXFU(JFLD).EQ.CNXLSS.OR.CFPXFU(JFLD).EQ.CNXCSF) THEN
            IWARN=IWARN+1
          ENDIF
        ENDDO
        DO JFLD=1,NFPCFU
          IF (CFPCFU(JFLD).EQ.CNCLSS.OR.CFPCFU(JFLD).EQ.CNCCSF) THEN
            IWARN=IWARN+1
          ENDIF
        ENDDO
        IF (IWARN.NE.0) THEN
          WRITE(NULOUT,*) 'FULL-POS WARNING : LNEIGE IS FALSE'
        ENDIF
      ENDIF
      IF (LMPHYS.AND..NOT.LHMTO ) THEN
        IWARN=0
        DO JFLD=1,NFPXFU
          IF (CFPXFU(JFLD).EQ.CNX10U.OR.CFPXFU(JFLD).EQ.CNX10V.OR.
     &     CFPXFU(JFLD).EQ.CNX2T .OR.CFPXFU(JFLD).EQ.CNX2SH.OR.
     &     CFPXFU(JFLD).EQ.CNX2RH.OR.CFPXFU(JFLD).EQ.CNXX2T.OR.
     &     CFPXFU(JFLD).EQ.CNXN2T) THEN
            IWARN=IWARN+1
          ENDIF
        ENDDO
        IF (IWARN.NE.0) THEN
          WRITE(NULOUT,*) 'FULL-POS WARNING : LHMTO IS FALSE'
        ENDIF
      ENDIF
      IF (LMPHYS.AND..NOT.LOZONE) THEN
        IWARN=0
        DO JFLD=1,NFPCFU
          IF (CFPCFU(JFLD).EQ.CNCTO3) THEN
            IWARN=IWARN+1
          ENDIF
        ENDDO
        IF (IWARN.NE.0) THEN
          WRITE(NULOUT,*) 'FULL-POS WARNING : LOZONE IS FALSE'
        ENDIF
      ENDIF
      IF (LMPHYS.AND..NOT.LSOLV) THEN
        IWARN=0
        DO JFLD=1,NFPCFU
          IF (CFPCFU(JFLD).EQ.CNCIRU.OR.CFPCFU(JFLD).EQ.CNCETP.OR.
     &     CFPCFU(JFLD).EQ.CNCTP) THEN
            IWARN=IWARN+1
          ENDIF
        ENDDO
        IF (IWARN.NE.0) THEN
          WRITE(NULOUT,*) 'FULL-POS WARNING : LSOLV IS FALSE'
        ENDIF
      ENDIF

      IF (LFPOS.AND..NOT.LFPART2.AND.LARPEGEF) THEN
        CLLEC='CADRE LECTURE   '
        INBARI=0
        CLFNISH='ICMSH'//CNMEXP(1:4)//'INIT'
        IUNTIN=NINISH
        CALL FAITOU(IREP,IUNTIN,.TRUE.,CLFNISH,'OLD',.TRUE.,
     &                .TRUE.,1,1,INBARI,CLLEC)
        CALL LFIMST(IREP,IUNTIN,.FALSE.)
        CALL LFINFO(IREP,IUNTIN,'S001'//CNPD,ILENP,IPOSEX)
        CALL LFINFO(IREP,IUNTIN,'S001'//CNVD,ILEND,IPOSEX)
        IF ( ((ILENP.GT.0).OR.(ILEND.GT.0)).AND..NOT.LNHDYN) THEN
          CALL LFILAF(IREP,IUNTIN,.FALSE.)
          WRITE(NULOUT,*) 'WARNING : INPUT FILE CONTAINS NH FIELDS !'
          WRITE(NULERR,*) 'WARNING : INPUT FILE CONTAINS NH FIELDS !'
        ENDIF
        CALL FAIRME(IREP,IUNTIN,'UNKNOWN')
      ENDIF

!     ------------------------------------------------------------------

!*       5. PRINT OUT FINAL VALUES
!           ----------------------

      WRITE(UNIT=NULOUT,FMT='('' COMMON YOMFPC'')')
      WRITE(UNIT=NULOUT,FMT='('' CFPDIR = '',A180)') CFPDIR
      WRITE(UNIT=NULOUT,FMT='('' CFPIDEN = '',A8,'' CFPFMT = '',A7)')
     &    CFPIDEN, CFPFMT
      WRITE(UNIT=NULOUT,FMT='('' LFPNORM = '',L2,'' LTRACEFP = '',L2,
     &  '' LFPCNT = '',L2,'' LFPBACK = '',L2,'' LFPMOIS = '',L2,
     &  '' NFPGRIB = '',I2,'' LFPSPLIT = '',L2,'' NFPSPLIT = '',I2,
     &  '' LFPNHPD = '',L2,'' LFPNHVD = '',L2,'' LFPNHVW = '',L2)')
     &     LFPNORM,LTRACEFP,LFPCNT,LFPBACK,LFPMOIS,NFPGRIB,LFPSPLIT,
     &     NFPSPLIT,LFPNHPD,LFPNHVD,LFPNHVW
      WRITE(UNIT=NULOUT,FMT='('' LFPHUM = '',L2,'' LFPWAT = '',L2,
     &  '' LFPICE = '',L2,'' LFPCFR = '',L2)')
     & LFPHUM, LFPWAT, LFPICE, LFPCFR
      WRITE(UNIT=NULOUT,FMT='('' LFPGPQ = '',L2,'' LFPGPL = '',L2,
     &  '' LFPGPI = '',L2,'' LFPGPA = '',L2)') 
     & LFPGPQ, LFPGPL, LFPGPI, LFPGPA
      WRITE(UNIT=NULOUT,FMT='('' LFPSPEC = '',L2,'' LFIT2D = '',L2
     &     ,'' LFITP = '',L2,'' LFITH = '',L2,'' LFITT = '',L2
     &     ,'' LFITV = '',L2,'' LFITS = '',L2,'' NFPCLI = '',I1
     &     ,'' NDOMFP = '',I3)')
     &   LFPSPEC, LFIT2D, LFITP, LFITH, LFITT, LFITV, LFITS,
     &   NFPCLI, NDOMFP
      WRITE(UNIT=NULOUT,FMT='('' LFPUVDZ = '',L2,'' LFPUVKP = '',L2
     &     ,'' LFPQ = '',L2,'' LSNOWI = '',L2,'' LSNOWO = '',L2
     &     ,'' WSXO = '',F9.2,'' WDXO = '',F9.2,'' WCXO = '',F9.2
     &     ,'' RFPCSAB = '',F9.6,'' RFPCD2  = '',F9.4
     &     ,'' FPBL = '',F9.2,'' RFPCORR = '',F9.2,'' RFPMXZ = '',
     &         F9.2)')
     &   LFPUVDZ, LFPUVKP, LFPQ, LSNOWI, LSNOWO, WSXO, WDXO, WCXO,
     &   RFPCSAB,RFPCD2,FPBL, RFPCORR, RFPMXZ
      WRITE(UNIT=NULOUT,FMT='('' NFPDOM = '',I2,'' NFP3DF = '',I2
     &     ,'' NFP2DF = '',I2,'' NFPPHY = '',I2,'' NFPCFU = '',I2
     &     ,'' NFPXFU = '',I2)')
     &     NFPDOM, NFP3DF, NFP2DF, NFPPHY, NFPCFU, NFPXFU
      WRITE(UNIT=NULOUT,FMT='('' NFP3P = '',I2,'' NFP3H = '',I2
     &    ,'' NFP3TH = '',I2,'' NFP3PV = '',I2,'' NFP3S = '',I3)')
     &    NFP3P,NFP3H,NFP3TH,NFP3PV,NFP3S

      IF (NFPDOM.GT.0) THEN
        WRITE(UNIT=NULOUT,FMT='('' (JDOM CFPDOM)'')')
        WRITE(UNIT=NULOUT,FMT='(10('' ('',I2,1X,A7,'')''))')
     &   (J,CFPDOM(J), J=1,NFPDOM)
      ENDIF
      IF (NFP3DF.GT.0) THEN
        IF (LECMWF) THEN
          WRITE(NULOUT,'('' THE FOLLOWING '',I3,
     &     '' 3DYN. FIELDS'','' WILL BE WRITTEN OUT '')')NFP3DF
          WRITE(NULOUT,'(20(1X,I3))') (MFP3DF(J),J=1,NFP3DF) 
          WRITE(UNIT=NULOUT,FMT='('' (JF CFP3DF )'')')
          WRITE(UNIT=NULOUT,FMT='(7('' ('',I2,1X,A12,'')''))')
     &     (J,CFP3DF(J), J=1,NFP3DF)       
        ELSE
          WRITE(UNIT=NULOUT,FMT='('' (JF CFP3DF )'')')
          WRITE(UNIT=NULOUT,FMT='(7('' ('',I2,1X,A12,'')''))')
     &     (J,CFP3DF(J), J=1,NFP3DF)
        ENDIF
      ENDIF
      IF (NFP2DF.GT.0) THEN
        IF (LECMWF) THEN
          WRITE(NULOUT,'('' THE FOLLOWING '',I3,
     &     '' DYN.SURFACE FIELDS'','' WILL BE WRITTEN OUT '')')NFP2DF
          WRITE(NULOUT,'(20(1X,I3))') (MFP2DF(J),J=1,NFP2DF)
          WRITE(UNIT=NULOUT,FMT='('' (JF CFP2DF )'')')
          WRITE(UNIT=NULOUT,FMT='(6('' ('',I2,1X,A16,'')''))')
     &     (J,CFP2DF(J), J=1,NFP2DF)
        ELSE
          WRITE(UNIT=NULOUT,FMT='('' (JF CFP2DF )'')')
          WRITE(UNIT=NULOUT,FMT='(6('' ('',I2,1X,A16,'')''))')
     &     (J,CFP2DF(J), J=1,NFP2DF)
        ENDIF
      ENDIF
      IF (NFPPHY.GT.0) THEN
        IF (LECMWF) THEN
          WRITE(NULOUT,'('' THE FOLLOWING '',I3,
     &     '' PHY.SURFACE FIELDS'','' WILL BE WRITTEN OUT '')')NFPPHY
          WRITE(NULOUT,'(20(1X,I3))') (MFPPHY(J),J=1,NFPPHY)
          WRITE(UNIT=NULOUT,FMT='('' (JF CFPPHY )'')')
          WRITE(UNIT=NULOUT,FMT='(6('' ('',I2,1X,A16,'')''))')
     &     (J,CFPPHY(J), J=1,NFPPHY)
        ELSE
          WRITE(UNIT=NULOUT,FMT='('' (JF CFPPHY )'')')
          WRITE(UNIT=NULOUT,FMT='(6('' ('',I2,1X,A16,'')''))')
     &     (J,CFPPHY(J), J=1,NFPPHY)
        ENDIF
      ENDIF
      IF (NFPCFU.GT.0) THEN
        IF (LECMWF) THEN
          WRITE(NULOUT,'('' THE FOLLOWING '',I3,
     &     '' ACCUMULATED FIELDS'','' WILL BE WRITTEN OUT '')')NFPCFU
          WRITE(NULOUT,'(20(1X,I3))') (MFPCFU(J),J=1,NFPCFU)
        ELSE
          WRITE(UNIT=NULOUT,FMT='('' (JF CFPCFU )'')')
          WRITE(UNIT=NULOUT,FMT='(6('' ('',I2,1X,A16,'')''))')
     &     (J,CFPCFU(J), J=1,NFPCFU)
        ENDIF
      ENDIF
      IF (NFPXFU.GT.0) THEN
        IF (LECMWF) THEN
          WRITE(NULOUT,'('' THE FOLLOWING '',I3,
     &     '' INSTANTANIOUS FIELDS'','' WILL BE WRITTEN OUT '')')NFPXFU
          WRITE(NULOUT,'(20(1X,I3))') (MFPXFU(J),J=1,NFPXFU)
        ELSE        
          WRITE(UNIT=NULOUT,FMT='('' (JF CFPXFU )'')')
          WRITE(UNIT=NULOUT,FMT='(6('' ('',I2,1X,A16,'')''))')
     &     (J,CFPXFU(J), J=1,NFPXFU)
        ENDIF
      ENDIF

      IF (NFP3P.GT.0) THEN
        WRITE(UNIT=NULOUT,FMT='('' (JL RFP3P)'')')
        WRITE(UNIT=NULOUT,FMT='(10('' ('',I2,1X,F7.0,'')''))')
     &   (J,RFP3P(J), J=1,NFP3P)
      ENDIF
      IF (NFP3H.GT.0) THEN
        WRITE(UNIT=NULOUT,FMT='('' (JL RFP3H)'')')
        WRITE(UNIT=NULOUT,FMT='(10('' ('',I2,1X,F7.0,'')''))')
     &   (J,RFP3H(J), J=1,NFP3H)
      ENDIF
      IF (NFP3TH.GT.0) THEN
        WRITE(UNIT=NULOUT,FMT='('' (JL RFP3TH)'')')
        WRITE(UNIT=NULOUT,FMT='(10('' ('',I2,1X,F7.0,'')''))')
     &   (J,RFP3TH(J), J=1,NFP3TH)
      ENDIF
      IF (NFP3PV.GT.0) THEN
        WRITE(UNIT=NULOUT,FMT='('' (JL RFP3PV)'')')
        WRITE(UNIT=NULOUT,FMT='(7('' ('',I2,1X,E12.6,'')''))')
     &   (J,RFP3PV(J), J=1,NFP3PV)
      ENDIF
      IF (NFP3S.GT.0) THEN
        WRITE(UNIT=NULOUT,FMT='('' (JL NRFP3S)'')')
        WRITE(UNIT=NULOUT,FMT='(13('' ('',I3,1X,I3,'')''))')
     &   (J,NRFP3S(J), J=1,NFP3S)
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUFPC
