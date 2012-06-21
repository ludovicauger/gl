      SUBROUTINE SUFPOPH


      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : CNMEXP   ,LARPEGEF ,LELAM
      USE YOMFPC   , ONLY : CFPDIR   ,CFPFMT   ,CFPDOM   ,NFPDOM   ,
     &            NDOMFP
      USE YOMFPD   , ONLY : NLAT     ,NLON     ,RLATN    ,RLATS    ,
     &            RLONW    ,RLONE    ,NFPLUN   ,NFPLUX   ,NFPGUN   ,
     &            NFPGUX   ,NFPZONL  ,NFPZONG
      USE YOMFPG   , ONLY : NFPMAX   ,NFPRGRI  ,FPVALH   ,FPVBH    ,
     &            RFPMU    ,RFPDX    ,RFPDY    ,NFPMEN   ,NFPLEV   ,
     &            NFPTTYP  ,NMFPMAX  ,NFPROTEQ ,NFPSOTRP ,NFPGIV0  ,
     &            FPMUCEN  ,FPLOCEN  ,FPSTRET  ,FPBETA   ,FPVP00   ,
     &            FPLX     ,FPLY     ,FPLONR   ,FPLATR   ,FPLON0   ,
     &            FPLAT0   ,FPRPK    ,LFPMAP
      USE YOMFPOP  , ONLY : CFPFN    ,CFPCA
      USE YOMCST   , ONLY : RPI

#ifdef DOC

!**** *SUFPOPH*  - INITIALIZE POST-PROCESSING FILE-HANDLING PARAMETERS

!     PURPOSE.
!     --------
!        INITIALIZE COMMON YOMFPOP WHICH CONTAINS POST-PROCESSING
!            FILE-HANDLING PARAMETERS

!**   INTERFACE.
!     ----------
!       *CALL* *SUFPOPH*

!        EXPLICIT ARGUMENTS
!        --------------------
!        NONE.

!        IMPLICIT ARGUMENTS
!        --------------------
!        YOMFPOP
!        YOMFPC
!        PARFPOS, PARDIM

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
!        g radnoti: 95-02-28: aladin case
!        R. El Khatib : 97-07-17 : 
!         - case ALADIN files : no recomputation of corners by EGGX
!        Modified 98-08-10 by K. YESSAD: removal of LFPOLE option.
!         - removal of LFPOLE in YOMFPG.
!         - removal of LFPOLE in 'CALL SUFRAME'.
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)

      REAL ZVALH(0:NFPLEV)
      CHARACTER CL*39

!*       1. SET FILE NAME FORMATS
!           ---------------------
      ILENPR=INDEX(CFPDIR,' ')-1
      DO J=1, NFPDOM
        CFPFN(J)=CFPDIR(1:ILENPR)//CNMEXP(1:4)//CFPDOM(J)
      ENDDO

      IF (LARPEGEF) THEN


!*       2. INITIALISE OUTPUT FRAME OF FILE *ARPEGE*
!           ----------------------------------------

        DO JLEV=0,NFPLEV
          ZVALH(JLEV)=FPVALH(JLEV)/FPVP00
        ENDDO
        LLGARD = .TRUE.
        IF (CFPFMT.EQ.'GAUSS'.OR.(CFPFMT.EQ.'MODEL'.AND..NOT.LELAM)) 
     &   THEN
          CFPCA(1) = 'CADRE.SORTIE    '
          CALL SUFRAME(CFPCA(1),FPMUCEN,FPLOCEN,FPSTRET,NFPTTYP,
     &     NFPMAX(1),NLAT(1),NLON(1),NFPRGRI,NFPMEN,RFPMU,
     &     LLGARD,NFPLEV,FPVP00,ZVALH,FPVBH)

!*       3. INITIALISE OUTPUT FRAME OF FILE *ALADIN*
!           ----------------------------------------

        ELSEIF (CFPFMT.EQ.'MODEL'.AND.LELAM) THEN
          CFPCA(1) = 'CADRE.SORTIE.E  '
          ZLATN=RLATN(1)*RPI/180.
          ZLATS=RLATS(1)*RPI/180.
          ZLONE=RLONE(1)*RPI/180.
          ZLONW=RLONW(1)*RPI/180.
          ZLONR=FPLONR*RPI/180.
          ZLATR=FPLATR*RPI/180.
          ZLON0=FPLON0*RPI/180.
          ZLAT0=FPLAT0*RPI/180.
          ZBETA=FPBETA*RPI/180.
          ZXWN=2.*RPI/FPLX
          ZYWN=2.*RPI/FPLY
          INSMAX=MIN(NMFPMAX,NFPMAX(1))
          IF (INSMAX.LE.11) THEN
            ISTRON=INSMAX-1
          ELSE
            ISTRON=10
          ENDIF
          ISOTRP=0
          CALL SUEFRAME(CFPCA(1),ZBETA,LFPMAP,NMFPMAX,NFPMAX(1),NLAT(1),
     &     NLON(1),LLGARD,NFPROTEQ,ZLONR,ZLATR,ZLONW,
     &     ZLATS,ZLONE,ZLATN,ZLON0,ZLAT0,FPRPK,ISOTRP,
     &     NFPGIV0,FPLX,FPLY,RFPDX(1),RFPDY(1),ZXWN,ZYWN,
     &     NFPLUN,NFPLUX,NFPGUN,NFPGUX,NFPZONL,NFPZONG,
     &     NFPLEV,FPVP00,ZVALH,FPVBH,NDOMFP,ISTRON)

        ELSEIF (CFPFMT.EQ.'LELAM'.AND.NFPDOM.EQ.1) THEN
          CFPCA(1) = 'CADRE.SORTIE.E  '
          ZLATN=RLATN(1)*RPI/180.
          ZLATS=RLATS(1)*RPI/180.
          ZLONE=RLONE(1)*RPI/180.
          ZLONW=RLONW(1)*RPI/180.
          ZLONR=FPLONR*RPI/180.
          ZLATR=FPLATR*RPI/180.
          ZLON0=FPLON0*RPI/180.
          ZLAT0=FPLAT0*RPI/180.
          ZBETA=FPBETA*RPI/180.
          ZXWN=2.*RPI/FPLX
          ZYWN=2.*RPI/FPLY
          INSMAX=MIN(NMFPMAX,NFPMAX(1))
          IF (INSMAX.LE.11) THEN
            ISTRON=INSMAX-1
          ELSE
            ISTRON=10
          ENDIF
          ISOTRP=0
          CALL SUEFRAME(CFPCA(1),ZBETA,LFPMAP,NMFPMAX,NFPMAX(1),NLAT(1),
     &     NLON(1),LLGARD,NFPROTEQ,ZLONR,ZLATR,ZLONW,
     &     ZLATS,ZLONE,ZLATN,ZLON0,ZLAT0,FPRPK,ISOTRP,
     &     NFPGIV0,FPLX,FPLY,RFPDX(1),RFPDY(1),ZXWN,ZYWN,
     &     NFPLUN,NFPLUX,NFPGUN,NFPGUX,NFPZONL,NFPZONG,
     &     NFPLEV,FPVP00,ZVALH,FPVBH,NDOMFP,ISTRON)

!*       4. INITIALISE OUTPUT FRAMES OF FILE *LATLON*
!           -----------------------------------------

        ELSE
          DO J=1, NFPDOM
            CFPCA(J) = 'CADRE.'//CFPDOM(J)
            IDGL=NLAT(J)
            ZLATN=RLATN(J)*RPI/180.
            ZLATS=RLATS(J)*RPI/180.
            ZLONE=RLONE(J)*RPI/180.
            ZLONW=RLONW(J)*RPI/180.
            ZLONR=FPLONR*RPI/180.
            ZLATR=FPLATR*RPI/180.
            ZLON0=FPLON0*RPI/180.
            ZLAT0=FPLAT0*RPI/180.
            ZBETA=FPBETA*RPI/180.
            ZXWN=0.
            ZYWN=0.
            ITRONC=11 ! arbitrary values since there are no spectral fields in
            ISTRON=10 ! such files
            CALL SUEFRAME(CFPCA(J),ZBETA,LFPMAP,ITRONC,ITRONC,
     &       IDGL,NLON(J),LLGARD,NFPROTEQ,ZLONR,
     &       ZLATR,ZLONW,ZLATS,ZLONE,ZLATN,ZLON0,
     &       ZLAT0,FPRPK,NFPSOTRP,NFPGIV0,FPLX,FPLY,
     &       RFPDX(J),RFPDY(J),ZXWN,ZYWN,1,NLON(J),1,NLAT(J),
     &       NFPZONL,NFPZONG,NFPLEV,FPVP00,ZVALH,FPVBH,NDOMFP,
     &       ISTRON)
          ENDDO
        ENDIF


!*      5. INITIALIZE PARAMETERS FOR GRIB CODING 
!          -------------------------------------

      ELSE         
        CALL SUFPGRIB   
      ENDIF


!*       6. PRINT OUT FILE NAMES AND FRAME NAMES
!           ------------------------------------

      IF (NFPDOM.GE.1) THEN
        WRITE(NULOUT,FMT='('' COMMON YOMFPOPH'')')
        DO JDOM=1, NFPDOM
          WRITE(NULOUT,FMT='('' FRAME ='',A16,''FILE NAME = '',A180)')
     &     CFPCA(JDOM),CFPFN(JDOM)
        ENDDO
      ENDIF

      RETURN
      END SUBROUTINE SUFPOPH
